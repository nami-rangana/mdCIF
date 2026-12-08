"""Amber replica exchange: T-REMD (``-rem 1``) from ``rem.log`` and the replica trajectories.

What the files say (verified on sander and pmemd.cuda T-REMD, docs/notes/remd_sources.md):

- the groupfile has one line per replica (``-rem``, ``-i`` mdin, ``-x`` trajectory, ``-p``
  topology, ``-remlog``); each trajectory follows one replica (walker) while its temperature
  changes;
- ``rem.log`` has one block per exchange, ``# exchange N``, with a line per replica:
  ``Rep#, Velocity Scaling, T, Eptot, Temp0, NewTemp0, Success rate, ResStruct#``. Exchange 1
  comes before any MD; exchange N (N >= 2) follows MD block N - 1 and uses its last
  coordinates, so **Eptot of exchange N is the potential energy of the replica's coordinates
  at the end of block N - 1, which ran at Temp0 of exchange N**. pmemd.cuda.MPI (Amber 24)
  writes the same layout with the same timing (sander ``imin=5`` on its frames gives Eptot of
  exchange N to 0.01 kcal/mol); its exchange 1 holds the energy of the starting coordinates,
  with T = 0.00 when the velocities come from a restart;
- frame f (1-based) of a trajectory written every ``ntwx`` steps ends block f*ntwx/nstlim when
  that is a whole number; frames in the middle of a block have no energy in ``rem.log`` and
  get no weight;
- the NetCDF trajectories carry ``remd_indices`` (1-based, the temperature the block ran at)
  and the time; sander's ``remd_values`` is one exchange late (pmemd's is not) and is not used;
- an overflowed field (``****``) can run into the column before it, so lines holding one are
  read by column position (sander and pmemd write ``(i2, f12.4, f10.2, f15.2, 3f10.2, i8)``).

**Continued runs.** A run continued in segments, each with its own groupfile and outputs
(``remd.groupfile`` + ``rem.log``, then ``ext01.groupfile`` + ``ext01.rem.log``, ...; line R of
every groupfile continues walker R), is read as one run from the folder holding the groupfiles,
or from several folders / groupfiles. A segment starts at t0: the mdin ``t`` when irest = 0
(pmemd keeps it even when the inpcrd says otherwise), else the time in the ``-c`` restart (a
file of that name next to the groupfile first, then the path given), else the first frame of a
complete NetCDF trajectory. Segments are taken in that order; exchange j of a segment is
exchange (t0 - t0 of the first segment) / (nstlim dt) + j of the whole run (blocks counted from
each walker's own start, which may differ in the first segment, never in the advance of a
later one), so EnergyTable ``step`` (the MD block number) and ``time_ps`` run on across
segments, and so do each walker's series (g, burn-in). A single segment that does not start at
0 ps is paired the same way (frame time minus its walker's t0). Exchange 1 of a later segment
is an energy sample: pmemd logs there the energy of the previous segment's last frame
(verified), at the temperature that frame had (its restart's ``remd_values``). A segment's
records and frames at or after the next segment's start get no weight: the next segment
replaces them (so the frame at the very start, whose energy is the next segment's exchange 1,
is not used either). Trajectories are listed walker by walker, segments in time order.
Checks: the segments share replicas, ladder, nstlim, dt and the potential settings (RW012) and
atom counts (RW002); every walker starts a segment no later than one frame interval (or MD
block) after its last record or frame (RW013); its temperature carries over (RW014, warning);
the topology files hold the same text (RW015, warning).

H-REMD (``-rem 3``) logs only the energies of neighbouring replicas, not every replica's
Hamiltonian on every frame, so it cannot be reweighted from ``rem.log``: re-evaluate the
frames with each replica's topology and pass the energies as a table (``energies=``,
see docs/remd.md). MELD in pmemd (``-rem 6``) is not supported by this version.
"""

import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from ..trajectory import guess_format
from . import checks
from .checks import Finding
from .run import AMBER_KB, EnergyTable, FrameTable, RemdRun, ThermoState

_EXCHANGE = re.compile(r"^#\s*exchange\s+(\d+)")
# columns of a T-REMD rem.log line (sander and pmemd): Rep#, Velocity Scaling, T, Eptot, Temp0,
# NewTemp0 of the Fortran format (i2, f12.4, f10.2, f15.2, 3f10.2, i8)
_FIELDS = ((0, 2), (2, 14), (14, 24), (24, 39), (39, 49), (49, 59))
# mdin settings that define the potential energy: segments must agree where both set them
_POTENTIAL = ("igb", "ntb", "cut", "saltcon", "gbsa", "extdiel", "intdiel", "rgbmax", "alpb",
              "ntc", "ntf", "ntr")
TIME_TOL = 1e-3   # ps: times closer than this are the same time


def _num(s):
    try:
        return float(s)
    except ValueError:
        return float("nan")


def read_remlog_table(path):
    """T-REMD rem.log as arrays ``(exchange, replica (1-based), Eptot, Temp0, NewTemp0)``,
    sorted by exchange and replica; a record repeated later in the file replaces the earlier.

    Values printed as ``****`` (overflow) are NaN.
    """
    ex, rep, ept, tmp0, tmp1 = [], [], [], [], []
    current = None
    with open(path, errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                m = _EXCHANGE.match(line)
                if m:
                    current = int(m.group(1))
                continue
            if current is None or not line.strip():
                continue
            if "*" in line:                      # overflow: read the columns by position
                tok = [line[a:b] for a, b in _FIELDS] if len(line.rstrip()) >= 59 else []
                try:
                    int(tok[0])
                except (IndexError, ValueError):
                    continue
            else:
                tok = line.split()
                if len(tok) < 6:
                    continue
            ex.append(current)
            rep.append(int(tok[0]))
            ept.append(_num(tok[3]))
            tmp0.append(_num(tok[4]))
            tmp1.append(_num(tok[5]))
    ex, rep = np.array(ex, dtype=np.int64), np.array(rep, dtype=np.int64)
    cols = [np.array(c, dtype=np.float64) for c in (ept, tmp0, tmp1)]
    if len(ex):
        key = ex * (int(rep.max()) + 1) + rep
        order = np.lexsort((np.arange(len(ex)), key))
        last = np.append(key[order][1:] != key[order][:-1], True)
        keep = order[last]                       # the last record of each (exchange, replica)
        ex, rep, cols = ex[keep], rep[keep], [c[keep] for c in cols]
    return (ex, rep, *cols)


def read_remlog_exchanges(path):
    """T-REMD rem.log: {exchange: {replica (1-based): (Eptot, Temp0, NewTemp0)}}.

    Values printed as ``****`` (overflow) are NaN.
    """
    out = {}
    for n, r, *values in zip(*(c.tolist() for c in read_remlog_table(path)), strict=True):
        out.setdefault(n, {})[r] = tuple(values)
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


def _nc_header(path):
    """(atoms, "program version") of a NetCDF file; (None, "") if it is not one."""
    if guess_format(path) != "NC":
        return None, ""
    import netCDF4

    with netCDF4.Dataset(str(path)) as ds:
        atoms = ds.dimensions["atom"].size if "atom" in ds.dimensions else None
        program = " ".join(str(getattr(ds, a, "")) for a in ("program", "programVersion"))
    return atoms, program.strip()


def _restart_time(path):
    """Time (ps) stored in an Amber restart (NetCDF, or ASCII: second line ``natom time``)."""
    try:
        if guess_format(path) == "NC":
            import netCDF4

            with netCDF4.Dataset(str(path)) as ds:
                return float(ds["time"][:]) if "time" in ds.variables else None
        with open(path, errors="replace") as fh:
            fh.readline()
            tok = fh.readline().split()
        return float(tok[1]) if len(tok) > 1 else None
    except (OSError, ValueError, IndexError, KeyError):
        return None


def _prmtop_natom(path):
    """NATOM from a prmtop's POINTERS (None if it cannot be read)."""
    try:
        with open(path, errors="replace") as fh:
            for line in fh:
                if line.startswith("%FLAG POINTERS"):
                    fh.readline()                         # %FORMAT
                    return int(fh.readline().split()[0])
    except (OSError, ValueError, IndexError):
        return None
    return None


def _prmtop_body(path):
    """A prmtop's text without its first (%VERSION, date) line."""
    try:
        return Path(path).read_text(errors="replace").split("\n", 1)[-1]
    except OSError:
        return None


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


# -- segments ---------------------------------------------------------------------------------
@dataclass
class _Segment:
    """One groupfile of a run and what was read from it."""
    groupfile: Path
    entries: list
    remlog: Path
    mdins: list
    nstlim: int
    ntwx: int
    dt: float
    ladder: list
    topology: Path
    trajs: list
    name: str = ""
    t0: np.ndarray | None = None    # per replica: start time (ps)
    offset: int = 0                 # MD blocks of the run before the segment
    t0_source: str = ""
    table: tuple = ()               # read_remlog_table
    info: list = field(default_factory=list)   # per replica: (n, times or None, idx or None)
    fnum: list = field(default_factory=list)   # per replica: 1-based frame numbers in segment
    frame_times: list = field(default_factory=list)  # per replica: frame times (ps)
    rows: np.ndarray | None = None  # per record of ``table``: its EnergyTable row, -1 not used

    @property
    def block_ps(self):
        return self.nstlim * self.dt


def _groupfiles(path):
    """The groupfiles ``path`` names: a groupfile, a directory (all of its groupfiles), or a
    list of either. Groupfiles without ``-rem`` (e.g. an equilibration) are left out when a
    REMD groupfile is there."""
    from ..runprov.amber import read_groupfile

    found = []
    for item in (path if isinstance(path, (list, tuple)) else [path]):
        p = Path(item)
        if p.is_file() and "groupfile" in p.name:
            found.append(p)
            continue
        d = p.parent if p.is_file() else p
        here = sorted(q for q in d.glob("*groupfile*") if q.is_file())
        if not here:
            raise ValueError(f"{d}: no groupfile; give the run directory of an Amber REMD run")
        found += here
    found = list({q.resolve(): q for q in found}.values())
    if len(found) > 1:
        remd = [q for q in found if any("-rem" in e for e in read_groupfile(q))]
        found = remd or found
    return found


def _segment_names(groupfiles):
    names = [q.name.replace("groupfile", "").strip("._-") or q.parent.name for q in groupfiles]
    if len(set(names)) < len(names):
        names = [f"{q.parent.name}/{n}" for q, n in zip(groupfiles, names, strict=True)]
    return names


def _read_segment(groupfile, topology):
    """Groupfile, mdin files and rem.log header of one segment, with the checks of one run."""
    from ..runprov.amber import read_groupfile, read_remlog

    root = groupfile.parent
    entries = read_groupfile(groupfile)
    rem = {e.get("-rem") for e in entries}
    if rem == {"3"}:
        checks.error("RW006", "Amber H-REMD (-rem 3): rem.log has no energies of the frames "
                     "in every replica's Hamiltonian", _rerun_recipe(entries, root))
    if rem == {"6"}:
        raise ValueError("MELD in pmemd (-rem 6) is not supported by this version of "
                         "mdcif.remd; MELD runs on OpenMM are (engine='meld')")
    if rem != {"1"}:
        raise ValueError(f"{groupfile.name}: -rem {sorted(rem)} is not T-REMD (-rem 1)")
    remlog = root / (entries[0].get("-remlog") or "rem.log")
    head = read_remlog(remlog)
    if head.kind not in (None, "T-REMD"):
        raise ValueError(f"{remlog}: a {head.kind} log, not T-REMD")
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
    topo = Path(topology) if topology else root / entries[0]["-p"]
    return _Segment(groupfile=groupfile, entries=entries, remlog=remlog, mdins=mdins,
                    nstlim=nstlim, ntwx=ntwx, dt=dt, ladder=ladder, topology=topo,
                    trajs=[root / e["-x"] for e in entries])


def _walker_start(seg, r):
    """(start time, source) of replica r of a segment from its mdin or restart; (None, "")."""
    mdin, entry = seg.mdins[r], seg.entries[r]
    if int(float(mdin.get("irest", 0))) == 0:
        return float(mdin.get("t", 0.0)), "mdin t (irest = 0)"
    c = entry.get("-c")
    if c:
        root = seg.groupfile.parent
        for cand in dict.fromkeys([root / Path(c).name,       # this copy of the run first
                                   Path(c) if Path(c).is_absolute() else root / c]):
            if cand.is_file():
                t = _restart_time(cand)
                if t is not None:
                    return t, "restart time (-c)"
    return None, ""


def _start_times(seg):
    """Per replica of a segment: its start time (ps) from the mdin, the restart or a complete
    NetCDF trajectory (frames 1..n), NaN if unknown; ``seg.t0_source`` says which."""
    seg.t0 = np.full(len(seg.entries), np.nan)
    by = {}
    for r in range(len(seg.entries)):
        t, src = _walker_start(seg, r)
        if t is None:
            n, time, _ = seg.info[r]
            step = seg.ntwx * seg.dt
            if time is not None and n >= 2 and np.allclose(np.diff(time), step, rtol=0,
                                                           atol=TIME_TOL):
                t, src = float(time[0]) - step, "first frame"
        if t is not None:
            seg.t0[r] = round(t, 6)                # restarts carry float noise (492.0000000016)
            by.setdefault(src, []).append(str(r + 1))
    seg.t0_source = "; ".join(f"{src} of replica{'s' if len(rs) > 1 else ''} {', '.join(rs)}"
                              for src, rs in by.items())


def _place(segs, multi):
    """Order the segments by start time and set each one's ``offset`` (MD blocks since the
    run's start, the same for every walker) and every walker's ``t0``.

    Walkers may start the first segment at different times (e.g. from restarts of their own
    equilibrations); blocks are counted from each walker's own start.
    """
    if multi:
        for seg in segs:
            if not np.any(np.isfinite(seg.t0)):
                checks.error("RW013", f"cannot tell when segment {seg.name} "
                             f"({seg.groupfile.name}) starts: irest = 1, its restart files "
                             "(-c) are not there, and its trajectories are not complete",
                             "put the -c restart files next to the groupfile")
        segs.sort(key=lambda seg: float(np.nanmin(seg.t0)))
    first = segs[0]
    known = np.isfinite(first.t0)
    if not np.any(known):                       # one segment: as if it started at 0
        first.t0[:] = 0.0
        first.t0_source = "assumed 0 (no restart time found)"
    elif not np.all(known):
        if np.ptp(first.t0[known]) > TIME_TOL:
            r = int(np.flatnonzero(~known)[0])
            checks.error("RW013", f"cannot tell when replica {r + 1} of segment {first.name} "
                         "starts (irest = 1, no restart file, trajectory not complete), and the "
                         "other replicas start at different times",
                         "put the -c restart files next to the groupfile")
        first.t0[~known] = first.t0[known][0]
    base = first.t0
    for seg in segs[1:]:
        L, ok = seg.block_ps, np.isfinite(seg.t0)
        blocks = (seg.t0[ok] - base[ok]) / L
        whole = np.rint(blocks)
        reps = np.flatnonzero(ok) + 1
        if np.ptp(whole) > 0:
            a, b = int(np.argmin(whole)), int(np.argmax(whole))
            checks.error("RW013", f"the walkers of segment {seg.name} start at different "
                         f"points of the run: replica {reps[a]} after {whole[a]:g} MD blocks, "
                         f"replica {reps[b]} after {whole[b]:g} ({seg.t0_source})",
                         "all replicas of a segment continue from the same exchange; check the "
                         "mdin t / restarts")
        if np.any(np.abs(blocks - whole) * L > TIME_TOL):
            r = int(np.argmax(np.abs(blocks - whole)))
            checks.error("RW013", f"replica {reps[r]} of segment {seg.name} starts at "
                         f"{seg.t0[ok][r]:g} ps, inside an MD block of {L:g} ps",
                         "segments continue from restarts written at the end of a block")
        seg.offset = int(whole[0])
        seg.t0 = base + seg.offset * L


def _check_alike(segs):
    """RW012 / RW002 / RW015 across the segments of a continued run."""
    first, findings = segs[0], []
    for seg in segs[1:]:
        what = f"segment {seg.name} differs from {first.name}"
        if len(seg.entries) != len(first.entries):
            checks.error("RW012", f"{what}: {len(seg.entries)} replicas, not "
                         f"{len(first.entries)}", "every segment continues every walker")
        for key, a, b in (("nstlim", first.nstlim, seg.nstlim), ("dt", first.dt, seg.dt),
                          ("the ladder (K)", first.ladder, seg.ladder)):
            if a != b:
                checks.error("RW012", f"{what} in {key}: {b} instead of {a}",
                             "a continued run keeps the exchange interval, time step and "
                             "temperatures; read a run with other settings on its own")
        for key in _POTENTIAL:
            a, b = first.mdins[0].get(key), seg.mdins[0].get(key)
            if a is not None and b is not None and _num(str(a)) != _num(str(b)):
                checks.error("RW012", f"{what} in the potential: {key} = {b} instead of {a}",
                             "the energies of segments with different potentials cannot be "
                             "reweighted together")
    natoms = {}
    for seg in segs:
        own = seg.groupfile.parent / seg.entries[0]["-p"]
        if own.is_file() and (n := _prmtop_natom(own)) is not None:
            natoms[f"{seg.name} topology {own.name}"] = n
        for t in seg.trajs:
            if t.is_file() and (n := _nc_header(t)[0]) is not None:
                natoms[f"{seg.name} trajectory {t.name}"] = n
    if len(set(natoms.values())) > 1:
        ref = next(iter(natoms.items()))
        bad = next((k, v) for k, v in natoms.items() if v != ref[1])
        checks.error("RW002", f"atom counts differ between segments: {ref[0]} has {ref[1]}, "
                     f"{bad[0]} has {bad[1]}", "every segment must simulate the same system")
    tops = {seg.name: seg.groupfile.parent / seg.entries[0]["-p"] for seg in segs}
    bodies = {k: _prmtop_body(p) for k, p in tops.items() if p.is_file()}
    if len({b for b in bodies.values() if b is not None}) > 1:
        names = ", ".join(f"{k}: {tops[k].name}" for k in bodies)
        findings.append(Finding(
            "RW015", "warning", f"the segments' topology files differ in content ({names})",
            "they have the same atom count; check that they hold the same force field and "
            "parameters (a prmtop rebuilt with other settings changes the energies)"))
    return findings


def _walker_ends(seg, nxt):
    """Per replica of ``seg``: (last time with a record or frame, frame spacing, temperature
    of the last block before ``nxt`` starts or None)."""
    ex, rep, _, _, new0 = seg.table
    L = seg.block_ps
    j_end = nxt.offset - seg.offset                # exchange that started that last block
    out = []
    for r in range(len(seg.entries)):
        idx = seg.info[r][2]
        tau = seg.frame_times[r]
        mine = rep == r + 1
        last = seg.t0[r]
        if np.any(mine):
            last = max(last, seg.t0[r] + (int(ex[mine].max()) - 1) * L)
        if len(tau):
            last = max(last, float(tau.max()))
        spacing = float(np.median(np.diff(tau))) if len(tau) > 1 else seg.ntwx * seg.dt
        temp = None
        at = mine & (ex == j_end)
        if np.any(at) and np.isfinite(new0[at][-1]):
            temp = float(new0[at][-1])
        elif idx is not None and len(tau):
            t_next = nxt.t0[r]
            inside = np.flatnonzero((tau > t_next - L + TIME_TOL) & (tau <= t_next + TIME_TOL)
                                    & (idx >= 0) & (idx < len(seg.ladder)))
            if len(inside):
                temp = float(seg.ladder[idx[inside[-1]]])
        out.append((last, spacing, temp))
    return out


def _check_continuity(segs):
    """RW013 (gaps, segments starting together) and RW014 (temperature jumps)."""
    findings = []
    for seg, nxt in zip(segs[:-1], segs[1:], strict=True):
        if nxt.offset == seg.offset:
            checks.error("RW013", f"segments {seg.name} and {nxt.name} both start at "
                         f"{seg.t0.min():g} ps", "a directory holds the groupfiles of one run, "
                         "one per segment; read other runs on their own")
        ex, rep, _, temp0, _ = nxt.table
        jumps = []
        for r, (last, spacing, temp) in enumerate(_walker_ends(seg, nxt)):
            tol, t_next = max(seg.block_ps, spacing), nxt.t0[r]
            if t_next - last > tol + TIME_TOL:
                checks.error("RW013", f"replica {r + 1}: segment {seg.name} ends at {last:g} "
                             f"ps, but {nxt.name} starts at {t_next:g} ps, a gap of "
                             f"{t_next - last:g} ps (more than one frame interval, {tol:g} ps)",
                             "a segment is missing (give every groupfile of the run), or the "
                             "segments belong to different runs")
            at = (rep == r + 1) & (ex == 1)
            start = float(temp0[at][-1]) if np.any(at) else None
            if temp is not None and start is not None and abs(temp - start) > 0.01:
                jumps.append((r, temp, start))
        if jumps:
            r, a, b = jumps[0]
            findings.append(Finding(
                "RW014", "warning", f"{len(jumps)} walker(s) change temperature between "
                f"segments {seg.name} and {nxt.name} (replica {r + 1}: {a:g} K at the end of "
                f"{seg.name}, {b:g} K at the start of {nxt.name})",
                "line R of every groupfile must continue walker R from its own restart, and "
                "an mdin temp0 (irest = 0) must be the walker's temperature; otherwise the "
                "walkers' time series (g, burn-in) are mixed up"))
    return findings


# -- the run ----------------------------------------------------------------------------------
def open_amber(path, *, topology=None, trajectories=(), frame_numbers=None, log=print):
    """Read an Amber T-REMD run (groupfile + rem.log + replica trajectories).

    ``path``: the run directory, a groupfile, or a list of them. Several groupfiles are the
    segments of a run continued in pieces (see the module docstring); they are put in order
    by their start times and read as one run.

    ``trajectories``: use these files instead of the groupfile's ``-x`` ones (same frames,
    e.g. DCD copies), one per replica in groupfile order; ``frame_numbers``: the original
    1-based frame number of every frame of those files (one list for all, or one per file)
    when they hold a subset of the frames and have no NetCDF times. Both only for a run in one
    segment.
    """
    groupfiles = _groupfiles(path)
    multi = len(groupfiles) > 1
    if multi and (len(trajectories) or frame_numbers is not None):
        raise ValueError(f"trajectories= / frame_numbers= replace the files of a run in one "
                         f"segment; this run has {len(groupfiles)} groupfiles")
    segs = [_read_segment(g, topology) for g in groupfiles]
    for seg, name in zip(segs, _segment_names(groupfiles), strict=True):
        seg.name = name
    seg0 = segs[0]
    n_rep = len(seg0.entries)
    if any(len(s.entries) != n_rep for s in segs):
        odd = next(s for s in segs if len(s.entries) != n_rep)
        checks.error("RW012", f"segment {odd.name} has {len(odd.entries)} replicas, "
                     f"{seg0.name} {n_rep}", "every segment continues every walker")
    if len(trajectories):
        seg0.trajs = [Path(t) for t in trajectories]
    if len(seg0.trajs) != n_rep:
        raise ValueError(f"{len(seg0.trajs)} trajectories for {n_rep} replicas")
    per_file = (None if frame_numbers is None else
                [frame_numbers] * n_rep if np.ndim(frame_numbers[0]) == 0 else frame_numbers)

    # what the trajectories hold: (frames, times, temperature index) per replica
    for seg in segs:
        for r, t in enumerate(seg.trajs):
            if per_file is not None:
                seg.info.append((len(per_file[r]), None, None))
            elif guess_format(t) == "NC":
                n, time, idx, _ = _nc_info(t)
                seg.info.append((n, time, idx))
            else:
                seg.info.append((_count_frames(seg.topology, t), None, None))
        _start_times(seg)
    _place(segs, multi)
    seg0 = segs[0]
    findings = _check_alike(segs) if multi else []
    nstlim, dt, ladder = seg0.nstlim, seg0.dt, seg0.ladder
    states = [ThermoState(k, t) for k, t in enumerate(ladder)]
    lad = np.array(ladder)

    # frame numbers (1-based, within the segment) and times of every trajectory
    for seg in segs:
        for r, (n, time, _) in enumerate(seg.info):
            if per_file is not None:
                fnum = np.asarray(per_file[r], dtype=np.float64)
            elif time is not None and np.ptp(time) > 0:
                fnum = (time - seg.t0[r]) / (seg.ntwx * dt)
            else:
                fnum = np.arange(1, n + 1, dtype=np.float64)
            seg.fnum.append(fnum)
            seg.frame_times.append(seg.t0[r] + fnum * (seg.ntwx * dt))
            if multi and time is not None and len(time) and time.min() <= seg.t0[r] + TIME_TOL:
                checks.error("RW013", f"replica {r + 1} of segment {seg.name} starts at "
                             f"{seg.t0[r]:g} ps ({seg.t0_source}), but {seg.trajs[r].name} "
                             f"has a frame at {time.min():g} ps", "the restart files or mdin t "
                             "do not belong to these trajectories")
        seg.table = read_remlog_table(seg.remlog)
    if multi:
        findings += _check_continuity(segs)

    # energy samples: (replica r, exchange N >= 2) -> block N - 1 at Temp0 of exchange N; in a
    # later segment also exchange 1 (the end of the previous one); records at or after the
    # next segment's start are left to it
    ex_all, rep_all, temp_all, pot_all, n_late = [], [], [], [], 0
    for k, seg in enumerate(segs):
        ex, rep, ept, temp0, _ = seg.table
        use = (ex >= (2 if k == 0 else 1)) & np.isfinite(ept) & np.isfinite(temp0)
        if k + 1 < len(segs):
            late = use & (ex > segs[k + 1].offset - seg.offset)
            n_late += int(late.sum())
            use &= ~late
        seg.rows = np.full(len(ex), -1, dtype=np.int64)
        seg.rows[use] = np.arange(use.sum()) + sum(len(x) for x in ex_all)
        ex_all.append(seg.offset + ex[use])
        rep_all.append(rep[use] - 1)
        temp_all.append(temp0[use])
        pot_all.append(ept[use])
    ex, rep, temp = (np.concatenate(x) for x in (ex_all, rep_all, temp_all))
    if not len(ex):
        raise ValueError(f"{seg0.remlog}: no exchange records with energies")
    state = np.abs(lad[None, :] - temp[:, None]).argmin(axis=1)
    if np.any(np.abs(lad[state] - temp) > 0.01):
        bad = temp[np.abs(lad[state] - temp) > 0.01][0]
        checks.error("RW003", f"rem.log Temp0 {bad} is not one of the mdin temperatures "
                     f"{ladder}")
    table = EnergyTable.build(state, walker=rep, step=ex - 1,
                              time_ps=seg0.t0[rep] + (ex - 1) * nstlim * dt,
                              potential=np.concatenate(pot_all))

    # frames of each replica's trajectory, walker by walker (segments in time order)
    blocks = {}
    n_mid, n_missing, n_over, mismatch = 0, 0, 0, []
    for k, seg in enumerate(segs):
        sex, srep = seg.table[0], seg.table[1]
        row_of = np.full((n_rep, int(sex.max()) + 2 if len(sex) else 2), -1, dtype=np.int64)
        row_of[srep - 1, sex] = seg.rows                   # (replica, exchange) -> row
        fpb = nstlim / seg.ntwx
        t_next = segs[k + 1].t0 if k + 1 < len(segs) else np.full(n_rep, np.inf)
        for r in range(n_rep):
            n, _, idx = seg.info[r]
            block = seg.fnum[r] / fpb
            end = np.abs(block - np.rint(block)) < 1e-6           # frame at the end of a block
            nb = np.zeros(n, dtype=np.int64)                       # that block's number
            nb[end] = np.rint(block[end])
            kk = np.full(n, -1, dtype=np.int64)                    # energy row (exchange nb+1)
            has = end & (nb + 1 >= 0) & (nb + 1 < row_of.shape[1])
            kk[has] = row_of[r, nb[has] + 1]
            late = seg.frame_times[r] >= t_next[r] - TIME_TOL      # replaced by the next one
            kk[late] = -1
            st = np.full(n, -1, dtype=np.int64)
            st[kk >= 0] = table.state[kk[kk >= 0]]
            n_missing += int(np.sum(end & (kk < 0) & ~late))
            n_mid += int(np.sum(~end & ~late))
            n_over += int(np.sum(late))
            who = f"{seg.name} replica" if multi else "replica"
            if idx is not None:
                mismatch += [(f"{who} {r + 1} frame {i}", int(idx[i]), int(st[i]))
                             for i in np.flatnonzero((kk >= 0) & (idx != st))]
                mid = ~end & (idx >= 0) & (idx < len(ladder))
                st[mid] = idx[mid]
            if multi:
                labels = [f"{who} {r + 1} frame {i}"
                          + (f" ({ladder[s]:.2f} K, {tau:.1f} ps, exchange {b + 1} of "
                             f"{seg.name})" if e >= 0 else "")
                          for i, (e, s, b, tau) in enumerate(zip(
                              kk.tolist(), st.tolist(), nb.tolist(),
                              seg.frame_times[r].tolist(), strict=True))]
            else:
                labels = [f"replica {r + 1} frame {i}"
                          + (f" ({ladder[s]:.2f} K, end of block {b}, exchange {b + 1})"
                             if e >= 0 else "")
                          for i, (e, s, b) in enumerate(zip(kk.tolist(), st.tolist(),
                                                            nb.tolist(), strict=True))]
            blocks[r, k] = (kk, st, labels, n)
    if mismatch:
        where, a, b = mismatch[0]
        checks.error("RW003", f"{len(mismatch)} frame(s) whose NetCDF temperature index "
                     f"disagrees with rem.log ({where}: {ladder[a]} K in the trajectory, "
                     f"{ladder[b]} K in rem.log)",
                     "the trajectories and rem.log may belong to different runs or segments")
    files, frames, energy, labels, fstate, trajs = [], [], [], [], [], []
    for r in range(n_rep):                                     # file = walker r, segment k
        for k, seg in enumerate(segs):
            kk, st, lab, n = blocks[r, k]
            files += [len(trajs)] * n
            frames += range(n)
            energy += kk.tolist()
            fstate += st.tolist()
            labels += lab
            trajs.append(seg.trajs[r])
    frame_table = FrameTable.build(files, frames, energy, table, label=labels, state=fstate)
    notes = []
    if n_mid:
        notes.append(f"{n_mid} frames lie inside an MD block (no rem.log energy) and get no "
                     "weight")
    if n_missing:
        notes.append(f"{n_missing} block-end frames have no rem.log record (log trimmed or "
                     "flushed early) and get no weight")
    if n_over or n_late:
        notes.append(f"{n_over} frames and {n_late} rem.log records of a segment at or after "
                     "the start of the next one are not used (the next segment continues from "
                     "its own start)")
    n_with = int(np.sum(frame_table.energy >= 0))
    if multi:
        notes.append(f"{len(table)} energy samples from {len(segs)} segments' rem.log files "
                     f"(MD blocks {int(ex.min()) - 1}-{int(ex.max()) - 1} of the whole run); "
                     f"{n_with} of them have a saved frame")
    else:
        notes.append(f"{len(table)} energy samples from rem.log exchanges "
                     f"{int(ex.min())}-{int(ex.max())}; {n_with} of them have a saved frame")
    details = {"nstlim": nstlim, "ntwx": seg0.ntwx, "dt_ps": dt, "replicas": n_rep,
               "step_name": "MD blocks"}
    root = seg0.groupfile.parent
    if multi:
        import os

        root = Path(os.path.commonpath([str(s.groupfile.parent) for s in segs]))
        details["segments"] = [_segment_record(s, segs[k + 1] if k + 1 < len(segs) else None,
                                               table) for k, s in enumerate(segs)]
        for s in segs:
            if "first frame" in s.t0_source:
                notes.append(f"segment {s.name}: start time {s.t0.min():g} ps from "
                             f"{s.t0_source} (its restart files are not here)")
    run = RemdRun(kind="T-REMD", engine="amber", states=states, energies=table,
                  frames=frame_table, energy_unit="kcal/mol", kB=AMBER_KB,
                  energy_source="rem.log Eptot (potential energy at each exchange)",
                  path=root, topology=seg0.topology, trajectories=trajs, notes=notes,
                  findings=findings, details=details)
    return run


def _segment_record(seg, nxt, table):
    """What the run summary says about one segment (JSON-safe)."""
    ex = seg.table[0]
    used = seg.rows[seg.rows >= 0]
    ends = [float(t.max()) for t in seg.frame_times if len(t)]
    if len(used):
        ends.append(float(table.time_ps[used].max()))
    end = max(ends) if ends else float(seg.t0.min())
    if nxt is not None:
        end = min(end, float(nxt.t0.max()))
    return {"name": seg.name, "groupfile": seg.groupfile.name, "remlog": seg.remlog.name,
            "program": _nc_header(seg.trajs[0])[1] if seg.trajs[0].is_file() else "",
            "start_ps": float(seg.t0.min()), "end_ps": end, "start_from": seg.t0_source,
            "exchanges": [int(ex.min()), int(ex.max())] if len(ex) else [],
            "samples_used": int(len(used)), "frames": int(sum(i[0] for i in seg.info)),
            "ntwx": seg.ntwx}
