"""Replica exchange in mdcif: MBAR reweighting of T-REMD, H-REMD and MELD (OpenMM) runs.

mdcif counts every frame equally, so frames from several thermodynamic states (the replicas
of a replica-exchange run) must first be reweighted to one target state. This subpackage
reads a run, fits MBAR (pymbar) and gives every frame its weight at the target; the weights
then drive a weighted ``mdcif build`` (weighted PCA and modes, populations = summed weights).

    from mdcif import remd
    rw = remd.reweight("run/")             # asks for what it needs; prints every step
    rw.save("weights.npz")
    traj = remd.load_trajectory(rw)        # a weighted pipeline.Trajectory

Readers: Amber T-REMD (``rem.log`` + NetCDF; sander or pmemd, also a run continued in
segments, one groupfile each), GROMACS T-REMD / lambda-REMD (``-multidir``),
OpenMM-MELD (``Data/Blocks``), and any engine through a table of energies (``generic``). See
docs/remd.md.
"""

from pathlib import Path

from .checks import Finding, ReweightError
from .core import reweight
from .prompt import PromptError
from .result import ReweightResult
from .run import EnergyTable, FrameTable, RemdRun, Section, ThermoState

__all__ = ["open_run", "reweight", "load_trajectory", "ReweightResult", "RemdRun",
           "ThermoState", "EnergyTable", "FrameTable", "Section", "Finding", "ReweightError",
           "PromptError", "load"]


def load(path) -> ReweightResult:
    """A saved reweighting (``ReweightResult.save``)."""
    return ReweightResult.load(path)


def open_run(path=None, *, engine=None, energies=None, trajectories=(), topology=None,
             temperatures=None, energy_unit=None, kind=None, log=print, n_jobs=None,
             **kw) -> RemdRun:
    """Read a replica-exchange run.

    - ``energies``: a table of energies (any engine; see ``generic``) for the
      ``trajectories``, with ``energy_unit`` ("kJ/mol" | "kcal/mol"; required for energies,
      ``PromptError`` without it);
    - ``engine="amber"`` or a directory with a groupfile / ``rem.log``: Amber. A run continued
      in segments: the folder with all of its groupfiles, or a list of folders / groupfiles;
    - ``engine="gromacs"`` or the parent of ``-multidir`` replica directories: GROMACS;
    - ``engine="meld"`` or a directory with ``Data/Blocks``: MELD (OpenMM).

    ``n_jobs``: worker processes reading MELD block files / GROMACS trajectories (see
    :mod:`mdcif._parallel`; the run read is the same for any number).
    """
    if energies is not None or engine == "generic":
        from .generic import from_table
        if energies is None:
            raise ValueError("engine 'generic' needs an energy table (energies=)")
        return from_table(energies, kind=kind, temperatures=temperatures,
                          energy_unit=energy_unit, trajectories=trajectories,
                          topology=topology, run_path=path)
    if path is None:
        raise ValueError("give a run directory, or an energy table (energies=)")
    if isinstance(path, (list, tuple)):          # the segments of a continued (Amber) run
        if len(path) == 1:
            path = path[0]
        else:
            engine = engine or detect_engine(Path(path[0]))
            if engine != "amber":
                raise ValueError(f"several run paths are read as the segments of one Amber "
                                 f"run, not engine {engine!r}")
            return _open_amber(path, topology, trajectories, log, kw)
    p = Path(path)
    if engine is None:
        engine = detect_engine(p)
    if engine == "meld":
        from .meld import open_vault
        return open_vault(p, topology=topology, log=log, n_jobs=n_jobs, **kw)
    if engine == "amber":
        return _open_amber(p, topology, trajectories, log, kw)
    if engine == "gromacs":
        from .gromacs import open_gromacs
        return open_gromacs(p, topology=topology, log=log, n_jobs=n_jobs, **kw)
    raise ValueError(f"no replica-exchange reader for engine {engine!r}; use a table of "
                     "energies (energies=, see docs/remd.md)")


def _open_amber(path, topology, trajectories, log, kw):
    from .amber import open_amber
    return open_amber(path, topology=topology, trajectories=trajectories, log=log, **kw)


def detect_engine(path: Path):
    """'meld', 'amber' or None, from the files in ``path``."""
    d = path if path.is_dir() else path.parent
    if (d / "Data" / "Blocks").is_dir() or d.name == "Data" and (d / "Blocks").is_dir():
        return "meld"
    if any(d.glob("*groupfile*")) or (d / "rem.log").exists():
        return "amber"
    for sub in (x for x in d.iterdir() if x.is_dir()):
        for log in sub.glob("*.log"):
            with open(log, errors="replace") as fh:
                if "Replica exchange" in fh.read(400_000):
                    return "gromacs"
    raise ValueError(f"{d}: no replica-exchange run recognised (no Data/Blocks, groupfile or "
                     "rem.log); give engine= or a table of energies (energies=)")


def load_trajectory(rw, **kw):
    """The weighted ``pipeline.Trajectory`` of a reweighting (keywords go to
    ``pipeline.load_trajectory``)."""
    from .weighted import load_weighted
    return load_weighted(rw, **kw)
