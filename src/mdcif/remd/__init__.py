"""Replica exchange in mdcif: MBAR reweighting of T-REMD, H-REMD and MELD (OpenMM) runs.

mdcif counts every frame equally, so frames from several thermodynamic states (the replicas
of a replica-exchange run) must first be reweighted to one target state. This subpackage
reads a run, fits MBAR (pymbar) and gives every frame its weight at the target; the weights
then drive a weighted ``mdcif build`` (weighted PCA and modes, populations = summed weights).

    from mdcif import remd
    rw = remd.reweight("run/")             # asks for what it needs; prints every step
    rw.save("weights.npz")
    traj = remd.load_trajectory(rw)        # a weighted pipeline.Trajectory

Readers: Amber T-REMD (``rem.log`` + NetCDF), GROMACS T-REMD / lambda-REMD (``-multidir``),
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
             temperatures=None, energy_unit="kJ/mol", kind=None, log=print, **kw) -> RemdRun:
    """Read a replica-exchange run.

    - ``energies``: a table of energies (any engine; see ``generic``) for the
      ``trajectories``;
    - ``engine="amber"`` or a directory with a groupfile / ``rem.log``: Amber;
    - ``engine="gromacs"`` or the parent of ``-multidir`` replica directories: GROMACS;
    - ``engine="meld"`` or a directory with ``Data/Blocks``: MELD (OpenMM).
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
    p = Path(path)
    if engine is None:
        engine = detect_engine(p)
    if engine == "meld":
        from .meld import open_vault
        return open_vault(p, topology=topology, log=log, **kw)
    if engine == "amber":
        from .amber import open_amber
        return open_amber(p, topology=topology, trajectories=trajectories, log=log, **kw)
    if engine == "gromacs":
        from .gromacs import open_gromacs
        return open_gromacs(p, topology=topology, log=log, **kw)
    raise ValueError(f"no replica-exchange reader for engine {engine!r}; use a table of "
                     "energies (energies=, see docs/remd.md)")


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
