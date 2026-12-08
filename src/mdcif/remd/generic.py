"""Replica-exchange runs from any engine, through a table of energies or plain arrays.

One row per energy sample. Columns (CSV with a header, or an .npz/.npy structured array):

- ``state``: the state the sample was drawn from (1-based, as in the ladder);
- ``file``, ``frame``: where its coordinates are (1-based file number or a file name among the
  trajectories, and the 0-based frame in that file); ``frame = -1`` for an energy without
  coordinates (it still counts for MBAR);
- T-REMD: ``energy`` (potential energy) and optionally ``pv`` (pressure x volume, NPT), in
  ``energy_unit`` (required: kJ/mol or kcal/mol, no default), with the ladder given as
  ``temperatures``;
- H-REMD: ``u_1 ... u_K``, the reduced energy (kT) of the sample in every state, or
  ``e_1 ... e_K``, energies in ``energy_unit`` (reduced with ``temperatures``: one per state,
  or one for all);
- optional: ``walker`` (the replica that carried the coordinates, 1-based), ``step``
  (exchange number), ``time`` (ps).

Recipes for engines without a reader of their own (NAMD, openmmtools, GROMACS through
``gmx energy``, H-REMD reruns with sander ``imin=5`` or ``gmx mdrun -rerun``) are in
docs/remd.md.
"""

import csv
from pathlib import Path

import numpy as np

from .prompt import PromptError
from .run import KB, EnergyTable, FrameTable, RemdRun, ThermoState

NO_UNIT = ("the energy unit of the table is not given: pass --energy-unit kJ/mol or "
           "--energy-unit kcal/mol (Python: energy_unit=). There is no default: kcal/mol "
           "energies read as kJ/mol give wrong weights without any error.")


def from_arrays(*, kind, state, temperatures=None, potential=None, pv=None, reduced=None,
                energies=None, energy_unit=None, kB=None, walker=None, step=None,
                time_ps=None, file=None, frame=None, trajectories=(), topology=None,
                labels=None, energy_source="arrays", engine="generic", path=None,
                one_based=False) -> RemdRun:
    """A run from arrays, one entry per energy sample (indices 0-based unless ``one_based``).

    T-REMD: ``potential`` (+ ``pv``) and ``temperatures``. H-REMD: ``reduced`` (n, K) in kT, or
    ``energies`` (n, K) in ``energy_unit`` with ``temperatures``. ``energy_unit`` ("kJ/mol" or
    "kcal/mol") is required with ``potential`` or ``energies`` (``PromptError`` without it:
    the reweighting asks for the unit as it asks for the target temperature, and never
    assumes one). ``file``/``frame`` give the coordinates of each sample (frame -1 = none);
    without them no frame can be weighted.
    """
    off = 1 if one_based else 0
    state = np.asarray(state, dtype=np.int64) - off
    if kind not in ("T-REMD", "H-REMD"):
        raise ValueError("generic input is for T-REMD or H-REMD runs")
    if energy_unit is None:
        if potential is not None or energies is not None:     # energies in physical units
            raise PromptError(NO_UNIT)
        energy_unit = "kT"                                    # reduced energies only
    if kB is None and energy_unit != "kT":
        if energy_unit not in KB:
            raise ValueError(f"energy_unit must be one of {sorted(KB)} or 'kT'")
        kB = KB[energy_unit]
    if kind == "T-REMD":
        if potential is None or temperatures is None:
            raise ValueError("T-REMD needs potential energies and the temperature ladder")
        temps = np.asarray(temperatures, dtype=np.float64)
        K = len(temps)
        table = EnergyTable.build(state, walker=_shift(walker, off), step=step,
                                  time_ps=time_ps, potential=potential, pv=pv)
        states = [ThermoState(k, float(temps[k])) for k in range(K)]
    else:
        if reduced is None:
            if energies is None or temperatures is None:
                raise ValueError("H-REMD needs reduced energies, or energies + temperatures")
            energies = np.asarray(energies, dtype=np.float64)
            temps = np.broadcast_to(np.asarray(temperatures, dtype=np.float64),
                                    (energies.shape[1],))
            reduced = energies / (kB * temps[None, :])
        else:
            temps = (np.broadcast_to(np.asarray(temperatures, dtype=np.float64),
                                     (np.shape(reduced)[1],))
                     if temperatures is not None else None)
        K = np.shape(reduced)[1]
        table = EnergyTable.build(state, walker=_shift(walker, off), step=step,
                                  time_ps=time_ps, reduced=reduced)
        states = [ThermoState(k, None if temps is None else float(temps[k]),
                              label=(labels[k] if labels is not None else f"Hamiltonian {k + 1}"))
                  for k in range(K)]
    if np.any((state < 0) | (state >= K)):
        raise ValueError(f"state indices must be within the {K} states")
    if file is None or frame is None:
        rows = np.zeros(0, dtype=np.int64)
        ffile = fframe = rows
    else:
        fframe = np.asarray(frame, dtype=np.int64)
        rows = np.flatnonzero(fframe >= 0)
        ffile = np.asarray(file, dtype=np.int64)[rows] - off
        fframe = fframe[rows]
    frames = FrameTable.build(ffile, fframe, rows, table)
    unit = "kT" if kind == "H-REMD" and energies is None and energy_unit == "kT" else energy_unit
    return RemdRun(kind=kind, engine=engine, states=states, energies=table, frames=frames,
                   energy_unit=unit, kB=kB, energy_source=energy_source, path=path,
                   topology=Path(topology) if topology else None,
                   trajectories=[Path(t) for t in trajectories])


def _shift(a, off):
    return None if a is None else np.asarray(a, dtype=np.int64) - off


def read_table(path):
    """Columns of a CSV (header row) / .npz / .npy table as a dict of arrays."""
    path = Path(path)
    if path.suffix == ".npz":
        with np.load(path, allow_pickle=False) as z:
            return {k: z[k] for k in z.files}
    if path.suffix == ".npy":
        a = np.load(path, allow_pickle=False)
        if a.dtype.names is None:
            raise ValueError(f"{path}: a .npy table must be a structured array with named "
                             "columns")
        return {k: a[k] for k in a.dtype.names}
    with open(path, newline="", encoding="utf-8") as fh:
        rows = [r for r in csv.reader(line for line in fh if not line.lstrip().startswith("#"))
                if r]
    if not rows:
        raise ValueError(f"{path}: empty table")
    header = [h.strip() for h in rows[0]]
    columns = list(zip(*rows[1:], strict=True)) if len(rows) > 1 else [() for _ in header]
    out = {}
    for name, values in zip(header, columns, strict=True):
        values = [v.strip() for v in values]
        for dtype in (np.int64, np.float64):
            try:
                out[name] = np.array(values, dtype=dtype)
                break
            except ValueError:
                continue
        else:
            out[name] = np.array(values, dtype=str)
    return out


def _file_numbers(values, trajectories):
    """1-based file numbers from numbers or names."""
    v = np.asarray(values)
    if v.dtype.kind in "iu":
        return v.astype(np.int64)
    if v.dtype.kind == "f":
        return v.astype(np.int64)
    names = {}
    for i, t in enumerate(trajectories):
        names[str(t)] = i + 1
        names.setdefault(Path(t).name, i + 1)
    try:
        return np.array([names[str(x)] for x in v], dtype=np.int64)
    except KeyError as exc:
        raise ValueError(f"file {exc.args[0]!r} in the table is not among the trajectories "
                         f"({', '.join(Path(t).name for t in trajectories)})") from None


def from_table(path, *, kind=None, temperatures=None, energy_unit=None, trajectories=(),
               topology=None, labels=None, run_path=None) -> RemdRun:
    """A run from an energy table (see the module docstring for the columns).

    ``energy_unit`` ("kJ/mol" | "kcal/mol") is required for ``energy`` and ``e_K`` columns
    (:class:`~mdcif.remd.prompt.PromptError` without it), not for ``u_K`` columns (kT).
    """
    cols = read_table(path)
    names = set(cols)
    u_cols = sorted((c for c in names if c.startswith("u_")), key=lambda c: int(c[2:]))
    e_cols = sorted((c for c in names if c.startswith("e_")), key=lambda c: int(c[2:]))
    if kind is None:
        kind = "H-REMD" if (u_cols or e_cols) else "T-REMD"
    if "state" not in names:
        raise ValueError(f"{path}: the table needs a 'state' column")
    kw = dict(kind=kind, state=cols["state"], temperatures=temperatures,
              energy_unit=energy_unit, walker=cols.get("walker"), step=cols.get("step"),
              time_ps=cols.get("time"), trajectories=trajectories, topology=topology,
              labels=labels, energy_source=f"table {Path(path).name}", path=run_path,
              one_based=True)
    if "frame" in names:
        if "file" in names:
            kw["file"] = _file_numbers(cols["file"], trajectories)
        else:
            kw["file"] = np.ones(len(cols["frame"]), dtype=np.int64)
        kw["frame"] = cols["frame"]
    if kind == "T-REMD":
        if "energy" not in names:
            raise ValueError(f"{path}: a T-REMD table needs an 'energy' column")
        kw.update(potential=cols["energy"], pv=cols.get("pv"))
    elif u_cols:
        kw.update(reduced=np.column_stack([cols[c] for c in u_cols]), energy_unit="kT")
    elif e_cols:
        kw.update(energies=np.column_stack([cols[c] for c in e_cols]))
    else:
        raise ValueError(f"{path}: an H-REMD table needs u_1..u_K or e_1..e_K columns")
    if kw.get("walker") is not None:
        kw["walker"] = np.asarray(kw["walker"], dtype=np.int64)
    return from_arrays(**kw)
