"""The weighted ``pipeline.Trajectory`` of a reweighting: its frames, weights and labels."""

import dataclasses

import numpy as np


def _universe(rw, topology, trajectories, traj_format):
    from ..trajectory import load_universe

    if rw.reader == "meld":
        from .meld import meld_universe
        return meld_universe(topology, trajectories[0], rw.meta.get("details", {}))
    files = [str(t) for t in trajectories]
    return load_universe(topology, files if len(files) > 1 else files[0], format=traj_format)


def frame_indices(rw, universe):
    """Index of every weighted frame in the (chained) reader of ``universe``."""
    idx = np.asarray(rw.frames.index, dtype=np.int64)
    if np.all(idx >= 0):
        return idx
    readers = getattr(universe.trajectory, "readers", None)
    n_per = ([r.n_frames for r in readers] if readers else [universe.trajectory.n_frames])
    table = dataclasses.replace(rw.frames)
    table.resolve_index(n_per)
    return table.index


def load_weighted(rw, *, topology=None, trajectories=None, traj_format=None, **kw):
    """Read the frames ``rw`` weighted and return a weighted ``pipeline.Trajectory``.

    ``topology`` / ``trajectories`` default to the run's own (e.g. give the DCD copies of the
    same frames instead); keywords go to :func:`mdcif.pipeline.load_trajectory`.
    """
    from ..pipeline import load_trajectory

    topology = topology or rw.topology
    trajectories = list(trajectories or rw.trajectories)
    if not topology or not trajectories:
        raise ValueError("the reweighting names no topology / trajectories; give topology= "
                         "and trajectories=")
    u = _universe(rw, topology, trajectories, traj_format)
    idx = frame_indices(rw, u)
    order = np.argsort(idx, kind="stable")
    traj = load_trajectory(None, None, universe=u, frames=idx[order],
                           weights=np.asarray(rw.weights)[order],
                           frame_labels=np.asarray(rw.frames.label)[order], **kw)
    traj.reweighting = rw
    return traj
