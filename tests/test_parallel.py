"""Parallel and batched code paths give the same results as the serial ones: worker pools
(:mod:`mdsho._parallel`), batched Kabsch superposition vs MDAnalysis's QCP, row-blocked medoid
distances, MELD block reads, the threaded run-file inventory, XTC frame times, and whole
builds with any ``n_jobs``."""

import shutil
from pathlib import Path

import numpy as np
import pytest

from mdsho import _parallel

DATA = Path(__file__).parent / "data"
VAULT = DATA / "remd_openmm_meld"
needs_vault = pytest.mark.skipif(not (VAULT / "fixture.json").exists(),
                                 reason="OpenMM-MELD fixture not present")


def _rotation(rng):
    q, r = np.linalg.qr(rng.normal(size=(3, 3)))
    q *= np.sign(np.diag(r))
    if np.linalg.det(q) < 0:
        q[:, 0] *= -1.0
    return q


def test_resolve_jobs(monkeypatch):
    cpus = _parallel.available_cpus()
    monkeypatch.delenv("MDSHO_JOBS", raising=False)
    assert _parallel.resolve_jobs() == _parallel.resolve_jobs(0) == cpus
    assert _parallel.resolve_jobs(3) == 3
    assert _parallel.resolve_jobs(-1) == cpus
    assert _parallel.resolve_jobs(-cpus - 5) == 1
    monkeypatch.setenv("MDSHO_JOBS", "2")
    assert _parallel.resolve_jobs() == 2 and _parallel.resolve_jobs(5) == 5


def test_maps_keep_task_order():
    items = list(range(40))
    assert _parallel.thread_map(lambda x: x * x, items, n_jobs=8) == [x * x for x in items]
    assert _parallel.thread_map(lambda x: -x, items, n_jobs=1) == [-x for x in items]
    assert list(_parallel.process_map(abs, [-3, 2, -1, 5], n_jobs=2)) == [3, 2, 1, 5]


def test_kabsch_matches_qcp_including_a_reflection():
    """Batched Kabsch = MDAnalysis QCP (the rotations used before) to round-off; a mirror
    image needs the sign correction (det < 0), and still gets a proper rotation."""
    from MDAnalysis.analysis.align import rotation_matrix
    from MDAnalysis.analysis.rms import rmsd

    from mdsho.trajectory import kabsch, rmsd_to

    rng = np.random.default_rng(1)
    target = rng.normal(size=(40, 3)) * [5.0, 3.0, 1.0]
    target -= target.mean(axis=0)
    frames = [target @ _rotation(rng) + rng.normal(scale=0.5, size=target.shape) + 3.0
              for _ in range(30)]
    frames.append((target * [1.0, 1.0, -1.0]) @ _rotation(rng) - 2.0)       # mirror image
    frames = np.array(frames)
    m = frames - frames.mean(axis=1, keepdims=True)
    assert np.linalg.det(m[-1].T @ target) < 0                              # needs the flip
    rot = kabsch(m, target)
    np.testing.assert_allclose(np.linalg.det(rot), 1.0, atol=1e-12)
    for f in range(len(m)):
        np.testing.assert_allclose(rot[f], rotation_matrix(m[f], target)[0].T, atol=1e-10)
    ref = target + 7.0
    np.testing.assert_allclose(rmsd_to(frames, ref),
                               [rmsd(x, ref, center=True, superposition=True) for x in frames],
                               atol=1e-10)


def test_superposition_does_not_depend_on_batches(monkeypatch):
    from mdsho import trajectory

    rng = np.random.default_rng(2)
    ref = rng.normal(size=(25, 3)) * 4.0
    coords = np.array([ref @ _rotation(rng) + rng.normal(scale=0.3, size=ref.shape) + f
                       for f in range(50)])
    whole = trajectory.superpose(coords, ref)
    dist = trajectory.rmsd_to(coords, ref)
    monkeypatch.setattr(trajectory, "CHUNK", 7)
    for a, b in zip(whole, trajectory.superpose(coords, ref), strict=True):
        assert np.array_equal(a, b)
    assert np.array_equal(dist, trajectory.rmsd_to(coords, ref))


def test_medoid_distances_same_for_any_n_jobs():
    """Row-blocked helpers equal one call on all rows, and medoids do not depend on n_jobs
    (more rows than one block, more frames than the exact all-pairs limit)."""
    from mdsho import clustering

    rng = np.random.default_rng(3)
    X = np.cumsum(rng.normal(size=(20000, 12)), axis=0) * 0.05 + rng.normal(size=(20000, 12))
    g = X.mean(axis=0)
    rows = rng.permutation(len(X))[:15000]
    for nj in (1, 3, 8):
        assert np.array_equal(clustering._sq_norms(X, nj), (X ** 2).sum(axis=1))
        assert np.array_equal(clustering._distances(X, g, n_jobs=nj),
                              np.linalg.norm(X - g, axis=1))
        assert np.array_equal(clustering._distances(X, g, rows, nj),
                              np.linalg.norm(X[rows] - g, axis=1))
    w = rng.random(len(X))
    assert len({clustering.medoid(X, 4, n_jobs=nj) for nj in (1, 3, 8)}) == 1
    assert len({clustering.weighted_medoid(X, 4, w, n_jobs=nj) for nj in (1, 3, 8)}) == 1


def test_cluster_same_for_any_n_jobs(adk_files):
    from mdsho import pipeline

    traj = pipeline.load_trajectory(*adk_files, n_jobs=1)
    one = pipeline.cluster(traj, min_cluster_size=5, n_jobs=1)
    many = pipeline.cluster(traj, min_cluster_size=5, n_jobs=8)
    for k in ("labels", "representatives", "populations", "precision"):
        assert np.array_equal(getattr(one, k), getattr(many, k)), k
    # the opt-in HDBSCAN cap: a subset, every frame labelled, same for any n_jobs
    capped = [pipeline.cluster(traj, min_cluster_size=5, hdbscan_max_frames=60, n_jobs=nj)
              for nj in (1, 8)]
    assert capped[0].params["subset"] == 60 and len(capped[0].labels) == traj.n_frames
    assert np.array_equal(capped[0].labels, capped[1].labels)
    assert "drawn at random" in capped[0].details


def test_build_and_cli_same_bytes_for_any_n_jobs(adk_files, tmp_path):
    from typer.testing import CliRunner

    from mdsho.cli import app
    from mdsho.pipeline import build_mdsho
    from mdsho.provenance import Provenance

    outs = []
    for nj in (1, 4):
        out = tmp_path / f"py_{nj}.cif"
        build_mdsho(*adk_files, Provenance(), out, min_cluster_size=5, n_jobs=nj)
        outs.append(out.read_bytes())
    cli = tmp_path / "cli.cif"
    r = CliRunner().invoke(app, ["build", str(adk_files[0]), str(adk_files[1]),
                                 "--min-cluster-size", "5", "--jobs", "2",
                                 "--output", str(cli)])
    assert r.exit_code == 0, r.output
    assert outs[0] == outs[1] == cli.read_bytes()


@needs_vault
def test_meld_parallel_reads_equal_the_serial_reader(monkeypatch):
    """open_vault and MeldBlocksReader.read_atoms with worker processes = one process = the
    reader's own frame-by-frame values, exactly."""
    pytest.importorskip("netCDF4")
    pytest.importorskip("mddbmeta")
    from mdsho import remd
    from mdsho.remd import meld

    runs = [remd.open_run(VAULT, n_jobs=nj, log=lambda *a: None) for nj in (1, 3)]
    for k in ("state", "section", "walker", "step", "reduced", "time_ps"):
        a, b = getattr(runs[0].energies, k), getattr(runs[1].energies, k)
        assert (a is None and b is None) or np.array_equal(a, b), k
    for k in runs[0].frames.__dataclass_fields__:
        assert np.array_equal(getattr(runs[0].frames, k), getattr(runs[1].frames, k)), k
    blocks = meld.find_blocks(VAULT)[2]
    names = ["alphas", "energy_matrix"]
    r1, v1 = meld.scan_blocks(blocks, names, first_step=1, n_jobs=1)
    r3, v3 = meld.scan_blocks(blocks, names, first_step=1, n_jobs=3)
    assert r1 == r3 == meld._block_ranges(blocks)
    assert all(np.array_equal(v1[k], v3[k], equal_nan=True) for k in (*names, "step"))
    old = meld.read_blocks(r1, names, first_step=1)       # the per-block reader used before
    assert all(np.array_equal(v1[k], old[k], equal_nan=True) for k in (*names, "step"))

    run = runs[0]
    u = meld.meld_universe(run.topology, run.trajectories[0], run.details)
    rng = np.random.default_rng(4)
    frames = np.concatenate([rng.choice(u.trajectory.n_frames, 150, replace=False),
                             [0, u.trajectory.n_frames - 1, 5, 5]])   # unsorted, repeats
    atoms = u.select_atoms("name CA")
    serial, times = [], []
    for ts in u.trajectory[frames]:
        serial.append(atoms.positions.astype(np.float64))
        times.append(ts.time)
    serial = np.array(serial)
    for nj in (1, 3):
        pos, t = u.trajectory.read_atoms(frames, atoms.ix, n_jobs=nj)
        assert np.array_equal(pos, serial) and np.array_equal(t, times)
    monkeypatch.setattr(meld, "READ_BUDGET", 1)          # one stored chunk per read call
    pos, _ = u.trajectory.read_atoms(frames, atoms.ix, n_jobs=1)
    assert np.array_equal(pos, serial)
    u.trajectory.close()


def test_inventory_threads_keep_the_serial_order():
    from mdsho.runprov.inventory import scan

    root = DATA / "runprov"
    one = scan([root], n_jobs=1)
    many = scan([root], n_jobs=8)
    assert len(one.files) > 20
    assert one.files == many.files
    assert list(one.skipped.items()) == list(many.skipped.items())


def test_xtc_times_from_frame_headers(tmp_path):
    """GROMACS frame times read from the XTC headers = MDAnalysis's reader."""
    from MDAnalysis.coordinates.XTC import XTCReader

    from mdsho.remd.gromacs import _xtc_times

    src = DATA / "remd_gromacs_trem"
    if not src.exists():
        pytest.skip("GROMACS fixture not present")
    xtcs = sorted(src.rglob("*.xtc"))
    assert xtcs
    for xtc in xtcs:
        copy = tmp_path / xtc.parent.name / xtc.name    # the reader writes an offsets file
        copy.parent.mkdir(exist_ok=True)
        shutil.copy(xtc, copy)
        reader = XTCReader(str(copy))
        expected = np.array([ts.time for ts in reader])
        reader.close()
        assert np.array_equal(_xtc_times(copy), expected)
