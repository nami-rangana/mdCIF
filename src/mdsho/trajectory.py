"""Load and align MD trajectories (MDAnalysis).

Any topology/trajectory pair MDAnalysis can read (GROMACS, AMBER, CHARMM/NAMD,
OpenMM, ...) is supported. Several trajectory files (e.g. replicas) are read
back to back. NetCDF, DCD, XTC and TRR files are recognised by their contents
whatever their name (Amber replica-exchange files such as ``meld.nc.001``,
GROMACS backups such as ``#traj.xtc.1#``); other files by their extension, or
by the extension before a numeric suffix (``meld.mdcrd.001``). Coordinates are
returned as arrays of shape ``(n_frames, n_atoms, 3)`` in angstroms.
"""

from pathlib import Path

import numpy as np


def _sniff(path):
    """MDAnalysis format from the first bytes of a binary trajectory file, else None."""
    try:
        with open(path, "rb") as fh:
            head = fh.read(8)
    except OSError:
        return None
    if head[:4] in (b"CDF\x01", b"CDF\x02"):         # NetCDF 3 (Amber, MELD)
        return "NC"
    if head[:4] in (b"T\0\0\0", b"\0\0\0T") and head[4:8] == b"CORD":   # record of 84 bytes
        return "DCD"
    if len(head) >= 4:                               # GROMACS magic numbers, big-endian
        return {1995: "XTC", 1993: "TRR"}.get(int.from_bytes(head[:4], "big"))
    return None


def _has_reader(path, format=None):
    from MDAnalysis.coordinates.core import get_reader_for

    try:
        get_reader_for(str(path), format=format)
    except ValueError:
        return False
    return True


def guess_format(path):
    """MDAnalysis format of a trajectory file, or None to leave it to MDAnalysis.

    The first bytes decide for NetCDF, DCD, XTC and TRR. Otherwise, for names
    with a numeric suffix (``meld.mdcrd.001``), the extension before it, if
    MDAnalysis has a reader for it.
    """
    fmt = _sniff(path)
    if fmt:
        return fmt
    suffixes = Path(path).suffixes
    if not suffixes or not suffixes[-1][1:].isdigit():
        return None
    while suffixes and suffixes[-1][1:].isdigit():
        suffixes.pop()
    if suffixes and _has_reader(path, suffixes[-1][1:].upper()):
        return suffixes[-1][1:].upper()
    return None


def load_universe(topology, trajectory, format=None):
    """Return an ``MDAnalysis.Universe`` for a topology and one or more trajectory files."""
    import MDAnalysis as mda

    files = ([str(t) for t in trajectory] if isinstance(trajectory, (list, tuple))
             else [str(trajectory)])
    formats = [format or guess_format(f) for f in files]
    for f, fmt in zip(files, formats, strict=True):
        if fmt is None and not _has_reader(f):
            raise ValueError(f"can't tell the trajectory format of {f}; give it with format= / "
                             "--format (e.g. NC, DCD, XTC, MDCRD)")
    if len(files) == 1:
        kwargs = {"format": formats[0]} if formats[0] else {}
        return mda.Universe(str(topology), files[0], **kwargs)
    if any(formats):
        return mda.Universe(str(topology), [(f, fmt) if fmt else f
                                            for f, fmt in zip(files, formats, strict=True)])
    return mda.Universe(str(topology), files)


def read_frames(universe, selection, start=0, stop=None, step=1, frames=None, n_jobs=None):
    """Coordinates of ``selection`` for frames ``start:stop:step`` (or the listed ``frames``).

    Returns ``(coords, frames, times)``: ``(n, n_atoms, 3)`` coordinates, the
    0-based index of each frame in the (chained) trajectory and its time in ps
    (NaN if the trajectory stores the same time for every frame, e.g. 0).
    ``frames``: explicit 0-based indices (e.g. the reweighted frames of a
    replica-exchange run), read in the order given. Readers with a ``read_atoms`` method
    (MELD data stores) read all frames at once, with ``n_jobs`` worker processes.
    """
    atoms = universe.select_atoms(selection)
    if len(atoms) == 0:
        raise ValueError(f"selection {selection!r} matched no atoms")
    if frames is not None:
        frames = np.asarray(frames, dtype=np.int64)
        n = universe.trajectory.n_frames
        if len(frames) == 0 or frames.min() < 0 or frames.max() >= n:
            raise ValueError(f"frame indices must be within the {n} frames of the trajectory")
        iterator = universe.trajectory[frames]
    else:
        frames = np.arange(universe.trajectory.n_frames)[start:stop:step]
        if len(frames) == 0:
            raise ValueError(f"no frames in range start={start} stop={stop} step={step}")
        iterator = universe.trajectory[start:stop:step]
    read_atoms = getattr(universe.trajectory, "read_atoms", None)
    if read_atoms is not None:
        out, times = read_atoms(frames, atoms.ix, n_jobs=n_jobs)
    else:
        out = np.empty((len(frames), len(atoms), 3), dtype=np.float64)
        times = np.empty(len(frames))
        for i, ts in enumerate(iterator):
            out[i] = atoms.positions
            times[i] = ts.time
    if len(times) > 1 and np.ptp(times) == 0:
        times[:] = np.nan
    return out, frames, times


def standard_masses(elements):
    """Standard atomic masses (amu) of element symbols (any case); NaN if unknown.

    MDAnalysis's table, so a file's quasi-harmonic modes are read back with the
    masses they were computed with (see :func:`element_masses`).
    """
    from MDAnalysis.guesser.tables import masses

    table = {k.upper(): v for k, v in masses.items()}
    return np.array([table.get(str(e).strip().upper(), np.nan) for e in elements])


def element_masses(atoms):
    """Standard atomic masses (amu) of an AtomGroup, from its elements.

    Not the topology masses: hydrogen mass repartitioning (HMR) moves mass from
    heavy atoms to their hydrogens (CA 9.99 instead of 12.01, 7.98 in Gly), which
    changes the dynamics but not the sampled ensemble, so it must not change the
    quasi-harmonic modes. Elements come from the topology (e.g. Amber's atomic
    numbers), else are guessed from the atom names (e.g. PSF).
    """
    from MDAnalysis.exceptions import NoDataError
    from MDAnalysis.guesser.default_guesser import DefaultGuesser

    try:
        elements = atoms.elements
    except NoDataError:
        elements = [DefaultGuesser(None).guess_atom_element(n) for n in atoms.names]
    out = standard_masses(elements)
    if np.isnan(out).any():
        unknown = sorted({f"{a.name} ({e})" for a, e, m in zip(atoms, elements, out, strict=True)
                          if np.isnan(m)})
        raise ValueError(f"no standard mass for atoms {', '.join(unknown)}")
    return out


CHUNK = 4096  # frames per batch in superpose / rmsd_to (bounds the temporaries)


def kabsch(mobile, target):
    """Optimal rotations of centred frames ``mobile`` ``(F, n, 3)`` onto centred ``target``.

    Returns ``R`` ``(F, 3, 3)`` minimizing ``|mobile[f] @ R[f] - target|`` (Kabsch: SVD of
    the 3x3 correlation matrices ``mobile[f]^T target``, sign of the last singular vector
    flipped where ``det < 0`` so that no frame is reflected). Every frame is computed on its
    own, so the result does not depend on how frames are batched. Same rotation as
    MDAnalysis's QCP (``align.rotation_matrix``) to round-off.
    """
    h = np.matmul(mobile.transpose(0, 2, 1), target)    # (F, 3, 3)
    u, _, vt = np.linalg.svd(h)
    flip = np.linalg.det(u) * np.linalg.det(vt) < 0
    u[flip, :, 2] *= -1.0
    return u @ vt


def superpose(coords, reference):
    """Superpose every frame of ``coords`` ``(n_frames, n_atoms, 3)`` onto ``reference``.

    Returns ``(aligned, rotations, centres, reference_centre)`` with
    ``aligned[f] = (coords[f] - centres[f]) @ rotations[f] + reference_centre``.
    The same transform can be applied to other atoms of a frame with
    :func:`apply_transform`. Rotations: :func:`kabsch`, in batches of ``CHUNK`` frames.
    """
    coords = np.asarray(coords, dtype=np.float64)
    reference = np.asarray(reference, dtype=np.float64)
    ref_c = reference.mean(axis=0)
    target = reference - ref_c
    centres = coords.mean(axis=1)
    aligned = coords - centres[:, None, :]            # centred frames, aligned in place
    rot = np.empty((len(coords), 3, 3))
    for a in range(0, len(coords), CHUNK):
        m = aligned[a:a + CHUNK]
        rot[a:a + CHUNK] = kabsch(m, target)
        aligned[a:a + CHUNK] = m @ rot[a:a + CHUNK] + ref_c
    return aligned, rot, centres, ref_c


def apply_transform(coords, rotation, centre, reference_centre):
    """Apply one frame's transform from :func:`superpose` to other atoms of that frame."""
    return (coords - centre) @ rotation + reference_centre


def rmsd_to(coords, reference):
    """RMSD of each frame of ``coords`` to ``reference`` after optimal superposition."""
    coords = np.asarray(coords, dtype=np.float64)
    reference = np.asarray(reference, dtype=np.float64)
    target = reference - reference.mean(axis=0)
    out = np.empty(len(coords))
    for a in range(0, len(coords), CHUNK):
        m = coords[a:a + CHUNK]
        m = m - m.mean(axis=1, keepdims=True)
        d = m @ kabsch(m, target) - target
        out[a:a + CHUNK] = np.sqrt(np.einsum("fij,fij->f", d, d) / len(target))
    return out
