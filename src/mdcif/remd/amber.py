"""Amber replica exchange: T-REMD (``-rem 1``) from ``rem.log`` and the replica trajectories.

What the files say (verified on sander T-REMD, docs/notes/remd_sources.md):

- the groupfile has one line per replica (``-rem``, ``-i`` mdin, ``-x`` trajectory, ``-p``
  topology, ``-remlog``); each trajectory follows one replica (walker) while its temperature
  changes;
- ``rem.log`` has one block per exchange, ``# exchange N``, with a line per replica:
  ``Rep#, Velocity Scaling, T, Eptot, Temp0, NewTemp0, Success rate, ResStruct#``. Exchange 1
  comes before any MD; exchange N (N >= 2) follows MD block N - 1 and uses its last
  coordinates, so **Eptot of exchange N is the potential energy of the replica's coordinates
  at the end of block N - 1, which ran at Temp0 of exchange N**;
- frame f (1-based) of a trajectory written every ``ntwx`` steps ends block f*ntwx/nstlim when
  that is a whole number; frames in the middle of a block have no energy in ``rem.log`` and
  get no weight;
- the NetCDF trajectories carry ``remd_indices`` (1-based, the temperature the block ran at)
  and the time; sander's ``remd_values`` is one exchange late and is not used.

H-REMD (``-rem 3``) logs only the energies of neighbouring replicas, not every replica's
Hamiltonian on every frame, so it cannot be reweighted from ``rem.log``: re-evaluate the
frames with each replica's topology and pass the energies as a table (``energies=``,
see docs/remd.md). MELD in pmemd (``-rem 6``) is not supported by this version.
"""

import re
from pathlib import Path

import numpy as np

from ..trajectory import guess_format
from . import checks
from .run import AMBER_KB, EnergyTable, FrameTable, RemdRun, ThermoState

_EXCHANGE = re.compile(r"^#\s*exchange\s+(\d+)")


def read_remlog_exchanges(path):
    """T-REMD rem.log: {exchange: {replica (1-based): (Eptot, Temp0, NewTemp0)}}.

    Values printed as ``****`` (overflow) are NaN.
    """
    out, block = {}, None
    with open(path, errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                m = _EXCHANGE.match(line)
                if m:
                    block = out.setdefault(int(m.group(1)), {})
                continue
            if block is None or not line.strip():
                continue
            tok = line.split()
            if len(tok) < 6:
                continue

            def num(s):
                try:
                    return float(s)
                except ValueError:
                    return float("nan")
            block[int(tok[0])] = (num(tok[3]), num(tok[4]), num(tok[5]))
    return out


def _mdin(path):
    from mddbmeta.engines.amber.mdin import read_mdin

    cntrl = {}
    for name, values in read_mdin(Path(path)).namelists:
        if name.lower() == "cntrl":
            cntrl.update({k.lower(): v for k, v in values.items()})
    return cntrl


def _nc_info(path):
    """Per-frame time and temperature index from an Amber NetCDF trajectory (None if absent)."""
    import netCDF4

    with netCDF4.Dataset(str(path)) as ds:
        v = ds.variables
        n = ds.dimensions["frame"].size
        time = np.asarray(v["time"][:], dtype=np.float64) if "time" in v else None
        idx = None
        if "remd_indices" in v:  # (frame,) or (frame, remd_dimension); 1-based
            idx = np.asarray(v["remd_indices"][:]).reshape(n, -1)[:, 0].astype(np.int64) - 1
        elif "remd_repidx" in v:
            idx = np.asarray(v["remd_repidx"][:]).reshape(n).astype(np.int64)
        temp0 = np.asarray(v["temp0"][:], dtype=np.float64) if "temp0" in v else None
    return n, time, idx, temp0


def _count_frames(topology, path):
    from ..trajectory import load_universe
    return load_universe(topology, str(path)).trajectory.n_frames


def _rerun_recipe(entries, root):
    tops = [e.get("-p", "?") for e in entries]
    return ("H-REMD needs every frame's energy under every replica's Hamiltonian; rem.log only "
            "has the neighbours'. Re-evaluate the frames with each replica's topology (here "
            f"{', '.join(dict.fromkeys(tops))}), e.g. for replica k: `sander -O -i rerun.in "
            "-p <topology k> -c <any inpcrd> -y <trajectory> -o rerun_k.out` with imin=5, "
            "maxcyc=0 and the production settings in rerun.in, then give the energies as a "
            "table: mdcif reweight --energies table.csv (columns file, frame, state, e_1 ... "
            "e_K; see docs/remd.md).")


def open_amber(path, *, topology=None, trajectories=(), frame_numbers=None, log=print):
    """Read an Amber T-REMD run directory (groupfile + rem.log + replica trajectories).

    ``trajectories``: use these files instead of the groupfile's ``-x`` ones (same frames,
    e.g. DCD copies), one per replica in groupfile order; ``frame_numbers``: the original
    1-based frame number of every frame of those files (one list for all, or one per file)
    when they hold a subset of the frames and have no NetCDF times.
    """
    from ..runprov.amber import read_groupfile, read_remlog

    root = Path(path)
    if root.is_file():
        root = root.parent
    groupfiles = sorted(p for p in root.glob("*groupfile*") if p.is_file())
    if not groupfiles:
        raise ValueError(f"{root}: no groupfile; give the run directory of an Amber REMD run")
    entries = read_groupfile(groupfiles[0])
    rem = {e.get("-rem") for e in entries}
    if rem == {"3"}:
        checks.error("RW006", "Amber H-REMD (-rem 3): rem.log has no energies of the frames "
                     "in every replica's Hamiltonian", _rerun_recipe(entries, root))
    if rem == {"6"}:
        raise ValueError("MELD in pmemd (-rem 6) is not supported by this version of "
                         "mdcif.remd; MELD runs on OpenMM are (engine='meld')")
    if rem != {"1"}:
        raise ValueError(f"{groupfiles[0].name}: -rem {sorted(rem)} is not T-REMD (-rem 1)")
    remlog = root / (entries[0].get("-remlog") or "rem.log")
    head = read_remlog(remlog)
    if head.kind not in (None, "T-REMD"):
        raise ValueError(f"{remlog}: a {head.kind} log, not T-REMD")
    n_rep = len(entries)
    mdins = [_mdin(root / e["-i"]) for e in entries]
    nstlim = {int(m["nstlim"]) for m in mdins}
    ntwx = {int(m.get("ntwx", 0)) for m in mdins}
    dt = {float(m.get("dt", 0.001)) for m in mdins}
    if len(nstlim) != 1 or len(ntwx) != 1 or len(dt) != 1:
        raise ValueError("replicas differ in nstlim / ntwx / dt")
    nstlim, ntwx, dt = nstlim.pop(), ntwx.pop(), dt.pop()
    if ntwx <= 0:
        raise ValueError("the mdin files write no coordinates (ntwx = 0)")
    npt = any(int(m.get("ntp", 0)) > 0 for m in mdins)
    if npt:
        raise ValueError("NPT T-REMD (ntp > 0) needs the pV term per frame, which this reader "
                         "does not take from the trajectories yet; give the energies as a "
                         "table with a pv column (docs/remd.md)")
    ladder = sorted({round(float(m["temp0"]), 4) for m in mdins})
    states = [ThermoState(k, t) for k, t in enumerate(ladder)]
    topo = Path(topology) if topology else root / entries[0]["-p"]
    trajs = ([Path(t) for t in trajectories] if trajectories
             else [root / e["-x"] for e in entries])
    if len(trajs) != n_rep:
        raise ValueError(f"{len(trajs)} trajectories for {n_rep} replicas")

    # energy samples: (replica r, exchange N >= 2) -> block N - 1 at Temp0 of exchange N
    exchanges = read_remlog_exchanges(remlog)
    rows = [(n, r, *exchanges[n][r]) for n in sorted(exchanges) if n >= 2
            for r in sorted(exchanges[n])]
    rows = [x for x in rows if np.isfinite(x[2]) and np.isfinite(x[3])]
    if not rows:
        raise ValueError(f"{remlog}: no exchange records with energies")
    ex = np.array([x[0] for x in rows])
    rep = np.array([x[1] for x in rows]) - 1
    temp = np.array([x[3] for x in rows])
    lad = np.array(ladder)
    state = np.abs(lad[None, :] - temp[:, None]).argmin(axis=1)
    if np.any(np.abs(lad[state] - temp) > 0.01):
        bad = temp[np.abs(lad[state] - temp) > 0.01][0]
        checks.error("RW003", f"rem.log Temp0 {bad} is not one of the mdin temperatures "
                     f"{ladder}")
    table = EnergyTable.build(state, walker=rep, step=ex - 1,
                              time_ps=(ex - 1) * nstlim * dt,
                              potential=np.array([x[2] for x in rows]))
    row_of = {(int(r), int(n)): i for i, (r, n) in enumerate(zip(rep, ex, strict=True))}

    # frames of each replica's trajectory
    fpb = nstlim / ntwx
    files, frames, energy, labels, fstate = [], [], [], [], []
    n_mid, n_missing, mismatch = 0, 0, []
    per_file = (None if frame_numbers is None else
                [frame_numbers] * n_rep if np.ndim(frame_numbers[0]) == 0 else frame_numbers)
    for r, t in enumerate(trajs):
        idx = None
        if per_file is not None:
            fnum = np.asarray(per_file[r], dtype=np.float64)
            n = len(fnum)
        elif guess_format(t) == "NC":
            n, time, idx, _ = _nc_info(t)
            fnum = (time / (ntwx * dt) if time is not None and np.ptp(time) > 0
                    else np.arange(1, n + 1, dtype=np.float64))
        else:
            n = _count_frames(topo, t)
            fnum = np.arange(1, n + 1, dtype=np.float64)
        block = fnum / fpb
        for i in range(n):
            b = block[i]
            k, st, label = -1, -1, f"replica {r + 1} frame {i}"
            if abs(b - round(b)) < 1e-6:
                k = row_of.get((r, int(round(b)) + 1), -1)
                if k < 0:
                    n_missing += 1
                else:
                    st = int(table.state[k])
                    if idx is not None and idx[i] != st:
                        mismatch.append((r, i, int(idx[i]), st))
                    label += (f" ({ladder[st]:.2f} K, end of block {int(round(b))}, "
                              f"exchange {int(round(b)) + 1})")
            else:
                n_mid += 1
                if idx is not None and 0 <= idx[i] < len(ladder):
                    st = int(idx[i])
            files.append(r)
            frames.append(i)
            energy.append(k)
            labels.append(label)
            fstate.append(st)
    if mismatch:
        r, i, a, b = mismatch[0]
        checks.error("RW003", f"{len(mismatch)} frame(s) whose NetCDF temperature index "
                     f"disagrees with rem.log (replica {r + 1} frame {i}: {ladder[a]} K in "
                     f"the trajectory, {ladder[b]} K in rem.log)",
                     "the trajectories and rem.log may belong to different runs or segments")
    frame_table = FrameTable.build(files, frames, energy, table, label=labels, state=fstate)
    notes = []
    if n_mid:
        notes.append(f"{n_mid} frames lie inside an MD block (no rem.log energy) and get no "
                     "weight")
    if n_missing:
        notes.append(f"{n_missing} block-end frames have no rem.log record (log trimmed or "
                     "flushed early) and get no weight")
    notes.append(f"{len(table)} energy samples from rem.log exchanges "
                 f"{int(ex.min())}-{int(ex.max())}; "
                 f"{int(np.sum(frame_table.energy >= 0))} of them have a saved frame")
    run = RemdRun(kind="T-REMD", engine="amber", states=states, energies=table,
                  frames=frame_table, energy_unit="kcal/mol", kB=AMBER_KB,
                  energy_source="rem.log Eptot (potential energy at each exchange)",
                  path=root, topology=topo, trajectories=trajs, notes=notes,
                  details={"nstlim": nstlim, "ntwx": ntwx, "dt_ps": dt, "replicas": n_rep,
                           "step_name": "MD blocks"})
    return run

