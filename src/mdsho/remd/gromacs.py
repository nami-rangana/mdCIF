"""GROMACS replica exchange (``gmx mdrun -multidir ... -replex N``): T-REMD and lambda-REMD.

What the files say:

- each directory of ``-multidir`` is one replica *state* (its own ``ref-t``, or its own
  ``init-lambda-state``); the coordinates are exchanged, so a directory's trajectory holds
  that state's samples, written before the exchange of the same step;
- ``md.log`` lists the states (``Replica exchange in temperature`` / ``in lambda``) and every
  exchange: ``Replica exchange at step S time T``, then ``Repl ex  0 x  1    2    3`` (``x`` =
  the two neighbours swapped); following the swaps gives the walker in each directory;
- T-REMD energies: ``Potential`` (+ ``pV``) of each directory's ``.edr`` (pyedr);
- lambda-REMD energies: ``dhdl.xvg`` with ``calc-lambda-neighbors = -1`` holds, for every
  saved step, the energy difference from the current state to **every** lambda state (kJ/mol)
  and ``pV`` under pressure coupling; the per-frame offset (the current state's energy) cancels
  in MBAR, so u_k = (dH_k + pV) / kT is enough. Without all neighbours: RW006.

Frames are paired with energies by time (tolerance 1e-3 ps: XTC times are float32);
``.partNNNN`` restarts that repeat times are not handled here.
"""

import re
from pathlib import Path

import numpy as np

from . import checks
from .run import KB, EnergyTable, FrameTable, RemdRun, ThermoState

_EX_HEAD = re.compile(r"^Replica exchange at step\s+(\d+)\s+time\s+([-\d.eE+]+)")
_EX_LINE = re.compile(r"^Repl ex\s+(.*)$")
_KIND = re.compile(r"^Replica exchange in (\w+)")


def _natural(p):
    return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", p.name)]


def find_dirs(path):
    """The replica directories of a -multidir run, in natural order (rep0, rep1, ...)."""
    root = Path(path)
    dirs = [d for d in sorted(root.iterdir(), key=_natural) if d.is_dir()
            and any("Replica exchange" in _head(f) for f in d.glob("*.log"))]
    if not dirs:
        raise ValueError(f"{root}: no -multidir replica directories (a .log with 'Replica "
                         "exchange' in each)")
    return dirs


def _head(path, n=400_000):
    try:
        with open(path, errors="replace") as fh:
            return fh.read(n)
    except OSError:
        return ""


def _one(d, pattern, what):
    files = sorted(d.glob(pattern))
    files = [f for f in files if not re.search(r"\.part\d+\.", f.name)] or files
    if not files:
        raise ValueError(f"{d}: no {what} ({pattern})")
    return files[0]


def _log(d):
    return next(f for f in sorted(d.glob("*.log")) if "Replica exchange" in _head(f))


def _param(text, name):
    m = re.search(rf"^\s*{re.escape(name)}\s*[=:]\s*(.+)$", text, re.M)
    return m.group(1).strip() if m else None


def lambda_table(text):
    """{component: values per lambda state} from the md.log ``all-lambdas:`` block
    (``coul-lambdas =  0  0.07 ...`` -> ``{"coul": [0.0, 0.07, ...]}``)."""
    m = re.search(r"^all-lambdas:[ \t]*\n((?:[ \t]*[\w-]+-lambdas[ \t]*=.*\n)+)", text, re.M)
    out = {}
    for line in (m.group(1).splitlines() if m else []):
        name, _, values = line.partition("=")
        try:
            out[name.strip().removesuffix("-lambdas")] = [float(v) for v in values.split()]
        except ValueError:
            continue
    return out


def read_exchanges(log):
    """(kind, [(step, time, swapped pairs)]) from an md.log."""
    kind, out = None, []
    with open(log, errors="replace") as fh:
        for line in fh:
            if kind is None:
                m = _KIND.match(line)
                if m:
                    kind = m.group(1).lower()
            m = _EX_HEAD.match(line)
            if m:
                out.append([int(m.group(1)), float(m.group(2)), []])
                continue
            m = _EX_LINE.match(line)
            if m and out:
                tok = m.group(1).split()
                pairs = [(int(tok[i - 1]), int(tok[i + 1])) for i, t in enumerate(tok)
                         if t == "x"]
                out[-1][2] = pairs
    return kind, out


def read_xvg(path):
    """(legends, data) of an .xvg file."""
    legends, rows = {}, []
    with open(path, errors="replace") as fh:
        for line in fh:
            if line.startswith("@"):
                m = re.match(r'@\s+s(\d+)\s+legend\s+"(.*)"', line)
                if m:
                    legends[int(m.group(1))] = m.group(2)
            elif not line.startswith("#") and line.strip():
                rows.append([float(x) for x in line.split()])
    return legends, np.array(rows)


def find_topology(d, log=print):
    """The run input ``*.tpr`` of replica directory ``d``, or, when MDAnalysis cannot parse it
    (a GROMACS newer than its TPR parser: 2026 writes tpx 138, MDAnalysis 2.10 reads up to
    137), the run's own coordinates with the same atoms (``confout.gro``, else a ``.gro`` /
    ``.pdb`` in ``d``)."""
    tpr = _one(d, "*.tpr", "run input")
    try:
        from MDAnalysis.topology.TPRParser import TPRParser
        with TPRParser(str(tpr)) as parser:
            parser.parse()
        return tpr
    except Exception as exc:                    # unsupported tpx version, truncated file, ...
        reason = str(exc).strip().splitlines()[0] if str(exc).strip() else type(exc).__name__
    alt = [d / "confout.gro"] + sorted(d.glob("*.gro")) + sorted(d.glob("*.pdb"))
    alt = [p for p in dict.fromkeys(alt) if p.is_file()]
    if not alt:
        raise ValueError(f"{tpr} cannot be read by MDAnalysis ({reason}). Write the system "
                         f"once as PDB (gmx editconf -f {tpr.name} -o system.pdb) and pass it "
                         "as --topology / topology=")
    log(f"  note: {tpr.name} cannot be read by MDAnalysis ({reason}); atoms taken from "
        f"{alt[0].name} instead")
    return alt[0]


def _xtc_times(xtc):
    """Time (ps) of every frame of an XTC file, from the frame headers alone (magic, natoms,
    step, time as big-endian XDR): the values MDAnalysis's reader gives (float32 widened),
    without decompressing any coordinates. None if a header is not an XTC frame header."""
    from MDAnalysis.lib.formats.libmdaxdr import XTCFile

    with XTCFile(str(xtc)) as f:
        offsets = np.asarray(f.offsets, dtype=np.int64)
    if not len(offsets):
        return np.empty(0)
    raw = np.memmap(xtc, dtype=np.uint8, mode="r")
    if offsets.max() + 16 > len(raw):
        return None
    head = raw[offsets[:, None] + np.arange(16)]
    if np.any(head[:, :4].copy().view(">i4")[:, 0] != 1995):
        return None
    return head[:, 12:16].copy().view(">f4")[:, 0].astype(np.float64)


def _frame_times(topology, xtc):
    times = _xtc_times(xtc)
    if times is not None:
        return times
    from ..trajectory import load_universe
    u = load_universe(topology, str(xtc))
    return np.array([ts.time for ts in u.trajectory])


def open_gromacs(path, *, topology=None, log=print, tol=1e-3, n_jobs=None):
    """Read a GROMACS -multidir T-REMD or lambda-REMD run (``path``: the parent directory).

    Frame times come from the XTC frame headers (no coordinates decoded); ``n_jobs`` is
    accepted for symmetry with the other readers (nothing here needs worker processes).
    """
    dirs = find_dirs(path)
    logs = [_log(d) for d in dirs]
    kinds = set()
    exchanges = None
    for lg in logs:
        kind, ex = read_exchanges(lg)
        kinds.add(kind)
        exchanges = exchanges or ex
    if len(kinds) != 1:
        raise ValueError(f"replica directories disagree on the exchange kind: {kinds}")
    kind = kinds.pop()
    texts = [_head(lg) for lg in logs]
    temps = []
    for t in texts:
        v = _param(t, "ref-t")
        temps.append(float(v.split()[0]) if v else np.nan)
    n = len(dirs)

    # walkers: which replica (walker) is in each directory, before each exchange
    swaps = {s: pairs for s, _, pairs in exchanges}
    ex_steps = np.array(sorted(swaps))

    def walkers_at(steps):
        """Walker in each directory at each step (coordinates written before the swap)."""
        after = np.empty((len(ex_steps) + 1, n), dtype=np.int64)   # after k exchanges
        w = np.arange(n)
        after[0] = w
        for k, s in enumerate(ex_steps):
            for a, b in swaps[s]:
                w[a], w[b] = w[b], w[a]
            after[k + 1] = w
        return after[np.searchsorted(ex_steps, steps, side="left")]   # exchanges before

    top = Path(topology) if topology else find_topology(dirs[0], log)
    xtcs = [_one(d, "*.xtc", "trajectory") for d in dirs]

    if kind == "temperature":
        import pyedr
        if np.any(np.isnan(temps)):
            raise ValueError("ref-t not found in every md.log")
        if np.any(np.diff(temps) <= 0):
            raise ValueError(f"temperatures {temps} are not increasing in directory order; "
                             "give the directories in their -multidir order")
        states = [ThermoState(k, float(t), label=dirs[k].name) for k, t in enumerate(temps)]
        rows_t, rows_u, rows_pv, rows_s = [], [], [], []
        for k, d in enumerate(dirs):
            e = pyedr.edr_to_dict(str(_one(d, "*.edr", "energy file")))
            rows_t.append(np.asarray(e["Time"], dtype=float))
            rows_u.append(np.asarray(e["Potential"], dtype=float))
            rows_pv.append(np.asarray(e["pV"], dtype=float) if "pV" in e
                           else np.zeros(len(e["Time"])))
            rows_s.append(np.full(len(e["Time"]), k))
        time = np.concatenate(rows_t)
        state = np.concatenate(rows_s)
        pv = np.concatenate(rows_pv)
        kw = dict(potential=np.concatenate(rows_u), pv=pv if np.any(pv) else None)
        source = "ener.edr Potential" + (" + pV" if np.any(pv) else "")
        T = np.array(temps)
    elif kind == "lambda":
        T = np.array(temps)
        if np.any(np.isnan(T)) or np.ptp(T) > 1e-6:
            raise ValueError("lambda-REMD with different temperatures is not supported")
        beta = 1.0 / (KB["kJ/mol"] * T[0])
        blocks, times, sts = [], [], []
        n_lam = None
        for k, d in enumerate(dirs):
            legends, data = read_xvg(_one(d, "dhdl*.xvg", "dhdl file"))
            foreign = [i for i, lg in sorted(legends.items()) if " to " in lg and "H" in lg]
            pv_col = [i for i, lg in legends.items() if lg.strip().lower().startswith("pv")]
            if n_lam is None:
                n_lam = len(foreign)
            if len(foreign) != n or n_lam != n:
                checks.error("RW006", f"{d.name}: dhdl.xvg holds energy differences to "
                             f"{len(foreign)} lambda states, not all {n}",
                             "rerun with calc-lambda-neighbors = -1 (all states), or give the "
                             "energies as a table (docs/remd.md)")
            dh = data[:, [1 + i for i in foreign]]
            if pv_col:
                dh = dh + data[:, [1 + pv_col[0]]]
            blocks.append(beta * dh)
            times.append(data[:, 0])
            sts.append(np.full(len(data), k))
        time = np.concatenate(times)
        state = np.concatenate(sts)
        kw = dict(reduced=np.concatenate(blocks))
        varying = {c: v for c, v in lambda_table(texts[0]).items()
                   if len(v) == n and len(set(v)) > 1}

        def label(k):
            parts = ", ".join(f"{c} {v[k]:g}" for c, v in varying.items())
            return f"lambda state {k}" + (f" ({parts})" if parts else "")
        states = [ThermoState(k, float(T[0]), label=label(k)) for k in range(n)]
        source = "dhdl.xvg energy differences to every lambda state"
    else:
        raise ValueError(f"replica exchange in {kind!r} is not supported")

    # energy samples, with the step of each (time / dt) and its walker
    dt = float(_param(texts[0], "dt") or 0.002)
    steps = np.round(time / dt).astype(np.int64)
    walkers = walkers_at(steps)[np.arange(len(steps)), state]
    table = EnergyTable.build(state, walker=walkers, step=steps, time_ps=time, **kw)

    files, frames, energy, labels = [], [], [], []
    n_missing = 0
    for k, x in enumerate(xtcs):
        ft = _frame_times(top, x)
        mine = np.flatnonzero(state == k)
        order = mine[np.argsort(time[mine])]
        pos = np.searchsorted(time[order], ft)
        rows = np.full(len(ft), -1, dtype=np.int64)
        for p in (pos - 1, pos):                    # the energy at or after t wins a tie
            pc = np.clip(p, 0, max(0, len(order) - 1))
            hit = (p >= 0) & (p < len(order))
            hit[hit] = np.abs(time[order[pc[hit]]] - ft[hit]) <= tol
            rows[hit] = order[pc[hit]]
        n_missing += int(np.sum(rows < 0))
        files += [k] * len(ft)
        frames += range(len(ft))
        energy += rows.tolist()
        desc = f"{dirs[k].name} ({states[k].describe()})"
        labels += [f"{desc} frame {i}, t = {t:g} ps"
                   + (f", replica {walkers[row] + 1}" if row >= 0 else "")
                   for i, (t, row) in enumerate(zip(ft.tolist(), rows.tolist(), strict=True))]
    frame_table = FrameTable.build(files, frames, energy, table, label=labels,
                                   state=np.array(files))
    notes = [f"{len(dirs)} replica directories, {len(exchanges)} exchange attempts, "
             f"{len(table)} energy samples"]
    if n_missing:
        notes.append(f"{n_missing} frames have no energy at their time and get no weight")
    return RemdRun(kind="T-REMD" if kind == "temperature" else "H-REMD", engine="gromacs",
                   states=states, energies=table, frames=frame_table, energy_unit="kJ/mol",
                   kB=KB["kJ/mol"], energy_source=source, path=Path(path), topology=top,
                   trajectories=xtcs, notes=notes,
                   details={"dt_ps": dt, "step_name": "MD steps",
                            "replicas": [d.name for d in dirs]})
