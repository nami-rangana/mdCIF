"""MELD (OpenMM) runs: the data store's ``Data/Blocks`` read without MELD or pickles.

What the vault holds (MELD 0.6.1, ``meld/vault.py``, ``meld/remd/leader.py``; checked on 1POU):

- ``Data/Blocks/block_NNNNNN.nc`` (NetCDF4). The blocks share one growing time axis: block k's
  variables run from step 0 to its last step, and only the columns after the previous block's
  end hold its own steps.
- per step s: ``alphas[slot, s]`` (the ladder used during step s), ``energy_matrix[i, j, s]`` =
  u_i(x_j), the reduced energy (kT, MELD's R = 8.314e-3 kJ/mol/K) of the structure saved in
  slot j under the Hamiltonian and temperature of slot i (accepted exchanges swap the columns
  in place, so column j belongs to slot j), ``energies[j, s]`` = u_j(x_j), and
  ``permutation_vectors[:, s]``. Slot j at step s is a sample of state j of that step's ladder;
- ``positions[slot, atom, xyz, s]`` in nm.

The ladder adaptor changes the alphas now and then, and MELD stores no energies across ladder
settings: each stretch of steps with identical alphas (a *section*) is a set of thermodynamic
states of its own and is fitted on its own. The restraint ramp (a time-dependent force
constant over the first steps) is read from the setup script; steps inside it are never used.

``Data/*.dat`` are pickles and are never loaded: the temperature scaler and the ramp come from
the setup script (read with ``ast``, never run), the topology from ``Data/trajectory.pdb``'s
first model (or ``topology=``).
"""

import ast
import hashlib
import math
import os
import re
from pathlib import Path

import numpy as np

from . import checks
from .run import MELD_R, EnergyTable, FrameTable, RemdRun, Section, ThermoState

_BLOCK = re.compile(r"block_(\d+)\.nc$")
_RAMPS = ("linear_ramp", "nonlinear_ramp", "constant_ramp")


# -- locating the run -------------------------------------------------------------------------
def find_blocks(path):
    """(run directory, Data directory, block files in order) of a MELD run."""
    p = Path(path)
    for data in (p / "Data", p, p.parent):
        blocks = data / "Blocks"
        if blocks.is_dir():
            files = sorted((f for f in blocks.iterdir() if _BLOCK.search(f.name)),
                           key=lambda f: int(_BLOCK.search(f.name).group(1)))
            if files:
                return data.parent, data, files
    raise ValueError(f"{path}: no MELD Data/Blocks/block_*.nc")


def find_setup(root):
    """The setup script of a MELD run (a .py that imports meld and sets up the data store)."""
    for f in sorted(Path(root).glob("*.py")):
        try:
            text = f.read_text(errors="replace")
        except OSError:
            continue
        if re.search(r"^\s*(import meld\b|from meld\b)", text, re.M) and \
                re.search(r"setup_data_store|DataStore\s*\(", text):
            return f
    return None


# -- the setup script, statically -------------------------------------------------------------
def _number(node, constants):
    if isinstance(node, ast.Constant) and isinstance(node.value, (int, float)):
        return float(node.value)
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
        v = _number(node.operand, constants)
        return None if v is None else -v
    if isinstance(node, ast.Name):
        return constants.get(node.id)
    if isinstance(node, ast.BinOp):  # e.g. 300.0 * u.kelvin, or N_STEPS // 10
        a, b = _number(node.left, constants), _number(node.right, constants)
        if isinstance(node.op, ast.Mult):
            return a if b is None else (b if a is None else a * b)
        if a is not None and b is not None:
            ops = {ast.Add: a + b, ast.Sub: a - b}
            if isinstance(node.op, (ast.Div, ast.FloorDiv)) and b:
                return a / b if isinstance(node.op, ast.Div) else a // b
            return ops.get(type(node.op))
    return None


def _constants(tree):
    out = {}
    for node in ast.walk(tree):
        if isinstance(node, ast.Assign) and len(node.targets) == 1 and \
                isinstance(node.targets[0], ast.Name):
            v = _number(node.value, out)
            if v is not None:
                out[node.targets[0].id] = v
    return out


def read_ramps(path):
    """[(kind, start_time, end_time)] of the restraint ramps a MELD setup script creates."""
    tree = ast.parse(Path(path).read_text(errors="replace"))
    consts = _constants(tree)
    out = []
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        f = node.func
        name = f.attr if isinstance(f, ast.Attribute) else getattr(f, "id", "")
        kw = {k.arg: k.value for k in node.keywords if k.arg}
        if name == "create_scaler" and node.args and isinstance(node.args[0], ast.Constant) \
                and str(node.args[0].value) in _RAMPS:
            kind = str(node.args[0].value)
            start = _number(kw["start_time"], consts) if "start_time" in kw else None
            end = _number(kw["end_time"], consts) if "end_time" in kw else None
            out.append((kind, start, end))
        elif name in ("LinearRamp", "NonLinearRamp"):
            args = list(node.args)
            start = _number(kw.get("start_time", args[0] if args else None), consts) \
                if (args or "start_time" in kw) else None
            end = _number(kw.get("end_time", args[1] if len(args) > 1 else None), consts) \
                if (len(args) > 1 or "end_time" in kw) else None
            out.append((name, start, end))
        elif name == "TimeRampSwitcher":
            sw = kw.get("switching_time", node.args[2] if len(node.args) > 2 else None)
            out.append((name, None, _number(sw, consts) if sw is not None else None))
    return out


def ramp_end_of(path):
    """First step at full restraint strength according to the setup script; 0 if it creates no
    ramp; None if a ramp's end cannot be read."""
    ramps = [r for r in read_ramps(path) if r[0] != "constant_ramp"]
    if not ramps:
        return 0
    ends = [r[2] for r in ramps]
    if any(e is None for e in ends):
        return None
    return int(math.ceil(max(ends)))


# -- the blocks -------------------------------------------------------------------------------
def _filled(var, lo, hi):
    """Steps ``lo:hi`` of a variable (step axis last); NaN / -1 where never written."""
    fill = -1 if np.issubdtype(var.dtype, np.integer) else np.nan
    return np.ma.filled(np.ma.asarray(var[..., lo:hi]), fill)


def _scan_task(task):
    """Consecutive blocks, each opened once: [(timesteps, first own step, {name: steps >=
    first_step} or None)]. ``previous``: the block before the first one (its length tells
    where the first one's own steps start), or None."""
    import netCDF4

    paths, previous, names, first_step = task
    prev = 0
    if previous is not None:
        with netCDF4.Dataset(str(previous)) as ds:
            prev = ds.dimensions["timesteps"].size
    out = []
    for path in paths:
        with netCDF4.Dataset(str(path)) as ds:
            length = ds.dimensions["timesteps"].size
            start = prev if 0 < prev < length else 0
            lo = max(start, first_step)
            arrays = ({n: _filled(ds.variables[n], lo, length) for n in names}
                      if names and length > lo else None)
        out.append((length, start, arrays))
        prev = length
    return out


def scan_blocks(blocks, names=(), first_step=0, n_jobs=None):
    """Ranges ``[(path, first step, stop step)]`` of the blocks on their growing shared time
    axis and, for ``names``, ``{name: array with the step axis last, "step": steps}`` of the
    steps >= ``first_step`` (NaN / -1 if unwritten); ``None`` without names.

    Every block file is opened once. With several workers (``n_jobs``) runs of consecutive
    blocks are read in separate processes (plus one open per run: the block before it, for
    its length); each block is read whole and the parts are joined in block order, so the
    result is the same for any number of workers.
    """
    from .._parallel import process_map, resolve_jobs

    blocks, names = list(blocks), tuple(names)
    n = min(resolve_jobs(n_jobs), len(blocks))
    edges = np.linspace(0, len(blocks), (1 if n <= 1 else min(len(blocks), 4 * n)) + 1)
    edges = np.unique(edges.round().astype(int))
    tasks = [(blocks[a:b], blocks[a - 1] if a else None, names, first_step)
             for a, b in zip(edges[:-1], edges[1:], strict=True)]
    ranges, parts, steps = [], {k: [] for k in names}, []
    for task, res in zip(tasks, process_map(_scan_task, tasks, n), strict=True):
        for path, (length, start, arrays) in zip(task[0], res, strict=True):
            ranges.append((path, start, length))
            if arrays is not None:
                for k in names:
                    parts[k].append(arrays[k])
                steps.append(np.arange(max(start, first_step), length))
    if not names:
        return ranges, None
    out = {k: np.concatenate(p, axis=-1) for k, p in parts.items()}
    out["step"] = np.concatenate(steps)
    return ranges, out


def _block_ranges(blocks, lengths=None):
    """[(path, first step, stop step)] using the growing shared time axis (``lengths``: the
    blocks' timesteps, known from an earlier scan; else every block is opened)."""
    if lengths is None:
        return scan_blocks(blocks, n_jobs=1)[0]
    out, previous = [], 0
    for path, length in zip(blocks, lengths, strict=True):
        start = previous if 0 < previous < length else 0
        out.append((path, start, int(length)))
        previous = length
    return out


def read_blocks(ranges, names, first_step=0):
    """{name: array with the step axis last} for steps >= ``first_step``; NaN / -1 if unwritten."""
    import netCDF4

    parts = {n: [] for n in names}
    steps = []
    for path, start, stop in ranges:
        if stop <= first_step:
            continue
        lo = max(start, first_step)
        with netCDF4.Dataset(str(path)) as ds:
            for n in names:
                parts[n].append(_filled(ds.variables[n], lo, stop))
        steps.append(np.arange(lo, stop))
    out = {n: np.concatenate(p, axis=-1) for n, p in parts.items()}
    out["step"] = np.concatenate(steps)
    return out


def sections_from_alphas(alphas, steps, tol=1e-9):
    """[(first step, stop step)] of the maximal runs of identical alpha ladders."""
    change = np.flatnonzero(np.any(np.abs(np.diff(alphas, axis=1)) > tol, axis=0)) + 1
    edges = np.concatenate([[0], change, [alphas.shape[1]]])
    return [(int(steps[a]), int(steps[b - 1]) + 1) for a, b in zip(edges[:-1], edges[1:],
                                                                      strict=True)]


def _walkers(perm):
    """Walker in each slot at each step, following MELD's extract_trajectory ``follow``."""
    n, t = perm.shape
    ids = np.arange(n)
    out = np.empty((n, t), dtype=np.int64)
    for s in range(t):
        p = perm[:, s]
        if np.all(p >= 0):
            ids = ids[p]
        out[:, s] = ids
    return out


# -- topology ---------------------------------------------------------------------------------
def first_model_pdb(data_dir, n_atoms):
    """The first model of ``Data/trajectory.pdb``, streamed (the file can be gigabytes) and
    cached under ~/.cache/mdcif/meld/ as a PDB of its own."""
    src = Path(data_dir) / "trajectory.pdb"
    if not src.exists():
        raise ValueError(f"{data_dir}: no trajectory.pdb; give the topology (topology=)")
    lines, atoms = [], 0
    with open(src, errors="replace") as fh:
        for line in fh:
            rec = line[:6]
            if rec.startswith(("ATOM", "HETATM")):
                atoms += 1
            if rec.startswith(("ENDMDL", "END")) and atoms:
                break
            if not rec.startswith("MODEL"):
                lines.append(line)
    if atoms != n_atoms:
        checks.error("RW002", f"{src}'s first model has {atoms} atoms, the data store "
                     f"{n_atoms}", "give the topology of the simulated system (topology=)")
    text = "".join(lines) + "END\n"
    base = Path(os.environ.get("MDCIF_CACHE") or Path.home() / ".cache" / "mdcif") / "meld"
    base.mkdir(parents=True, exist_ok=True)
    out = base / f"{hashlib.sha1(text.encode()).hexdigest()[:16]}.pdb"
    if not out.exists():
        out.write_text(text)
    return out


# -- the run ----------------------------------------------------------------------------------
def open_vault(path, *, topology=None, setup=None, ramp_end=None, log=print, first_step=1,
               tol=1e-6, n_jobs=None):
    """Read a MELD (OpenMM) run: states per section, energy samples, frames.

    ``setup``: the setup script (default: the run directory's .py that sets up the data
    store); ``ramp_end``: first step at full restraint strength (default: from the setup
    script); ``first_step``: skip steps before it (step 0 is the starting structure);
    ``n_jobs``: processes reading the block files (see :mod:`mdcif._parallel`).
    """
    from mddbmeta.engines.meld.files import read_setup, temperature_of

    root, data, blocks = find_blocks(path)
    ranges, v = scan_blocks(blocks, ["alphas", "energies", "energy_matrix",
                                     "permutation_vectors"], first_step=first_step,
                            n_jobs=n_jobs)
    ok = (np.all(np.isfinite(v["alphas"]), axis=0)
          & np.all(np.isfinite(v["energy_matrix"]), axis=(0, 1)))
    if not ok.any():
        raise ValueError(f"{data}: no step with alphas and energies stored")
    alphas, emat, steps = v["alphas"][:, ok], v["energy_matrix"][..., ok], v["step"][ok]
    energies, perm = v["energies"][:, ok], v["permutation_vectors"][:, ok]
    n_rep = alphas.shape[0]
    diag = np.einsum("iit->it", emat)
    bad = np.abs(diag - energies) > tol * np.maximum(1.0, np.abs(energies))
    if bad.any():
        s = int(steps[np.flatnonzero(bad.any(axis=0))[0]])
        checks.error("RW024", f"step {s}: the diagonal of energy_matrix differs from energies "
                     "(MELD builds that do not swap energy columns on exchange)",
                     "this vault's cross energies cannot be paired with its structures")

    setup = Path(setup) if setup else find_setup(root)
    scaler, ps_per_step, notes = None, None, []
    if setup is not None:
        info = read_setup(setup)
        scaler = info.temperature_scaler
        if info.timesteps:
            ps_per_step = info.timesteps * info.timestep_fs[0] / 1000.0
        if ramp_end is None:
            ramp_end = ramp_end_of(setup)
            notes.append(f"restraint RAMP from {setup.name}: "
                         + ("none" if ramp_end == 0 else
                            f"full strength from step {ramp_end}" if ramp_end is not None
                            else "end not readable"))
    else:
        notes.append("no setup script found: temperatures unknown, RAMP end asked for")

    secs = sections_from_alphas(alphas, steps)
    col = {int(s): i for i, s in enumerate(steps)}
    states, sections = [], []
    for k, (a, b) in enumerate(secs):
        ladder = alphas[:, col[a]]
        idx = []
        for j, al in enumerate(ladder):
            t = temperature_of(scaler, float(al)) if scaler else None
            states.append(ThermoState(len(states), t, alpha=float(al), section=k,
                                      label=f"slot {j + 1}"))
            idx.append(states[-1].index)
        sections.append(Section(k, a, b, idx, label=f"steps {a}-{b - 1}"))

    # samples: (step, slot), section-major then step then slot
    sec_of = np.searchsorted([a for a, _ in secs], steps, side="right") - 1
    walkers = _walkers(perm)
    n = len(steps) * n_rep
    step_col = np.repeat(np.arange(len(steps)), n_rep)
    slot = np.tile(np.arange(n_rep), len(steps))
    first = int(ranges[0][1])
    state = np.array([sec.states for sec in sections], dtype=np.int64)[sec_of[step_col], slot]
    reduced = emat[:, slot, step_col].T                       # (n, n_rep): u_i(x) per slot i
    column_of = np.tile(np.arange(n_rep), len(sections))      # state -> its slot's column
    table = EnergyTable.build(state, section=sec_of[step_col],
                              walker=walkers[slot, step_col], step=steps[step_col],
                              time_ps=(steps[step_col] * ps_per_step if ps_per_step else None),
                              reduced=reduced)
    table.column_of = column_of
    frame_index = (steps[step_col] - first) * n_rep + slot
    labels = np.char.add(np.char.add("step ", steps[step_col].astype(str)),
                         np.char.add(" slot ", (slot + 1).astype(str)))
    labels = labels.astype(f"<U{max(1, int(np.char.str_len(labels).max()))}")
    frames = FrameTable.build(np.zeros(n, dtype=np.int64), frame_index, np.arange(n), table,
                              index=frame_index, label=labels)
    natoms = _n_atoms(blocks[0])
    topo = Path(topology) if topology else first_model_pdb(data, natoms)
    notes.append(f"{len(blocks)} blocks, steps {int(steps[0])}-{int(steps[-1])}, {n_rep} "
                 f"replicas, {natoms} atoms, {len(sections)} constant-alpha sections")
    return RemdRun(kind="MELD", engine="meld", states=states, energies=table, frames=frames,
                   energy_unit="kT", kB=MELD_R,
                   energy_source="Data/Blocks energy_matrix (reduced energies stored by MELD)",
                   path=root, topology=topo, trajectories=[data / "Blocks"], reader="meld",
                   sections=sections, ramp_end=ramp_end, notes=notes,
                   details={"n_replicas": n_rep, "first_step": first, "n_atoms": natoms,
                            "ps_per_step": ps_per_step, "step_name": "steps",
                            "setup": str(setup) if setup else None,
                            # timesteps of every block: the reader then opens none up front
                            "block_lengths": [int(r[2]) for r in ranges]})


def _n_atoms(block):
    import netCDF4
    with netCDF4.Dataset(str(block)) as ds:
        return ds.dimensions["n_atoms"].size


# -- MDAnalysis reader ------------------------------------------------------------------------
READ_BUDGET = 256 * 2 ** 20   # bytes of positions decoded per read call in read_atoms


def _changed(path, stop, length):
    return OSError(f"{path} has {length} timesteps, not {stop} as when the run was read: the "
                   "data store changed; read the run (and reweight) again")


def _read_positions(task):
    """Positions (angstrom, float64) of ``atoms`` at (step, slot) pairs of one block file.

    Runs of consecutive steps are read with one call each, cut at ``READ_BUDGET``; values go
    through the same casts as frames read by the reader (nm * 10 -> float32 -> float64)."""
    import netCDF4

    path, stop, steps, slots, atoms = task
    out = np.empty((len(steps), len(atoms), 3))
    with netCDF4.Dataset(str(path)) as ds:
        if ds.dimensions["timesteps"].size != stop:
            raise _changed(path, stop, ds.dimensions["timesteps"].size)
        var = ds.variables["positions"]
        chunks = var.chunking()
        chunk = int(chunks[-1]) if isinstance(chunks, (list, tuple)) else 1
        per_step = int(np.prod(var.shape[:-1])) * var.dtype.itemsize
        most = max(chunk, READ_BUDGET // max(1, per_step) // chunk * chunk)
        uniq = np.unique(steps)
        cuts = np.flatnonzero(np.diff(uniq) != 1) + 1
        for run in np.split(uniq, cuts):
            for a in range(int(run[0]), int(run[-1]) + 1, most):
                b = min(a + most, int(run[-1]) + 1)
                pos = np.ma.filled(np.ma.asarray(var[..., a:b]), np.nan)
                rows = np.flatnonzero((steps >= a) & (steps < b))
                x = pos[slots[rows][:, None], atoms[None, :], :, (steps[rows] - a)[:, None]]
                out[rows] = (10.0 * x).astype(np.float32)          # nm -> angstrom
    return out


def _reader_class():
    from MDAnalysis.coordinates.base import ReaderBase

    class MeldBlocksReader(ReaderBase):
        """Frames of a MELD data store: frame = (step - first step) * n_replicas + slot.

        Positions are read one stored chunk window at a time (all slots; MELD chunks them one
        step per chunk) and kept until a frame of another window is asked for, so step-ordered
        access decodes each chunk once and a strided selection reads only its own steps. The
        current block file stays open until a frame of another block is asked for.
        ``block_lengths``: every block's timesteps from an earlier scan (``open_vault``
        details), so that no block is opened up front; checked when a block is opened.
        :meth:`read_atoms` reads many frames at once, block by block in worker processes.
        """
        format = "MELDBLOCKS"
        units = {"time": "ps", "length": "Angstrom"}

        def __init__(self, filename, ps_per_step=None, block_lengths=None, **kwargs):
            super().__init__(filename, **kwargs)
            _, _, blocks = find_blocks(filename)
            known = block_lengths is not None and len(block_lengths) == len(blocks)
            self._ranges = _block_ranges(blocks, block_lengths if known else None)
            import netCDF4
            with netCDF4.Dataset(str(blocks[0])) as ds:
                self._n_rep = ds.dimensions["n_replicas"].size
                self._n_atoms = ds.dimensions["n_atoms"].size
            self._first = self._ranges[0][1]
            self.n_frames = (self._ranges[-1][2] - self._first) * self._n_rep
            self._ps = ps_per_step
            self._cache = (None, None)            # ((block, first step), positions)
            self._ds = self._ds_block = None      # the open block file
            self._chunk = None                    # steps per stored chunk in that file
            self.ts = self._Timestep(self._n_atoms, **self._ts_kwargs)
            self._read_frame(0)

        @property
        def n_atoms(self):
            return self._n_atoms

        def _block_of(self, step):
            for b, (_, start, stop) in enumerate(self._ranges):
                if start <= step < stop:
                    return b
            raise IndexError(f"step {step} is in no block")

        def _read_frame(self, frame):
            import netCDF4

            if not 0 <= frame < self.n_frames:
                raise OSError(f"frame {frame} out of range")
            step, slot = divmod(int(frame), self._n_rep)
            step += self._first
            b = self._block_of(step)
            path, start, stop = self._ranges[b]
            if self._ds_block != b:
                self._close_file()
                self._ds = netCDF4.Dataset(str(path))
                self._ds_block = b
                if self._ds.dimensions["timesteps"].size != stop:
                    length = self._ds.dimensions["timesteps"].size
                    self._close_file()
                    raise _changed(path, stop, length)
                chunks = self._ds.variables["positions"].chunking()
                self._chunk = (int(chunks[-1]) if isinstance(chunks, (list, tuple))
                               else None)         # None: contiguous, read the block's range
            if self._chunk:
                lo = max(start, (step // self._chunk) * self._chunk)
                hi = min(stop, (step // self._chunk + 1) * self._chunk)
            else:
                lo, hi = start, stop
            if self._cache[0] != (b, lo):
                var = self._ds.variables["positions"]
                pos = np.ma.filled(np.ma.asarray(var[..., lo:hi]), np.nan)
                self._cache = ((b, lo), pos)
            pos = self._cache[1]
            self.ts.frame = int(frame)
            self.ts.positions = 10.0 * pos[slot, :, :, step - lo]  # nm -> angstrom
            self.ts.time = step * self._ps if self._ps else float(step)
            return self.ts

        def read_atoms(self, frames, atoms, n_jobs=None):
            """``(positions, times)`` of atoms ``atoms`` (0-based indices) in ``frames``.

            Same values as reading each frame with the reader (angstrom, float32 precision,
            returned as float64), without moving it. Frames are grouped by block file, one
            task per block in worker processes (``n_jobs``); results go back in the order
            asked, so they do not depend on the number of workers.
            """
            from .._parallel import process_map

            frames = np.asarray(frames, dtype=np.int64)
            atoms = np.asarray(atoms, dtype=np.int64)
            if len(frames) and (frames.min() < 0 or frames.max() >= self.n_frames):
                raise OSError("frame out of range")
            step, slot = np.divmod(frames, self._n_rep)
            step += self._first
            uniq, inv = np.unique(step, return_inverse=True)
            block_of = np.full(len(uniq), -1, dtype=np.int64)
            for b, (_, start, stop) in enumerate(self._ranges):   # first block holding it
                free = (block_of < 0) & (uniq >= start) & (uniq < stop)
                block_of[free] = b
            if np.any(block_of < 0):
                raise IndexError(f"step {int(uniq[block_of < 0][0])} is in no block")
            blk = block_of[inv]
            order = np.argsort(blk, kind="stable")
            cuts = np.flatnonzero(np.diff(blk[order])) + 1
            groups = np.split(order, cuts) if len(order) else []
            tasks = [(self._ranges[blk[g[0]]][0], self._ranges[blk[g[0]]][2], step[g], slot[g],
                      atoms) for g in groups]
            out = np.empty((len(frames), len(atoms), 3))
            for g, res in zip(groups, process_map(_read_positions, tasks, n_jobs), strict=True):
                out[g] = res
            times = step * self._ps if self._ps else step.astype(np.float64)
            return out, times

        def _read_next_timestep(self, ts=None):
            if self.ts.frame + 1 >= self.n_frames:
                raise OSError("end of the MELD data store")
            return self._read_frame(self.ts.frame + 1)

        def _reopen(self):
            self.ts.frame = -1

        def _close_file(self):
            if self._ds is not None:
                self._ds.close()
            self._ds = self._ds_block = None

        def close(self):
            self._cache = (None, None)
            self._close_file()

    return MeldBlocksReader


_READER = None


def meld_reader():
    global _READER
    if _READER is None:
        _READER = _reader_class()
    return _READER


def meld_universe(topology, blocks, details=None):
    """An MDAnalysis Universe over a MELD data store (topology: PDB/prmtop of the system)."""
    import MDAnalysis as mda

    details = details or {}
    return mda.Universe(str(topology), str(blocks), format=meld_reader(),
                        ps_per_step=details.get("ps_per_step"),
                        block_lengths=details.get("block_lengths"))
