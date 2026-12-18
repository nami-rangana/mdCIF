"""Weighted builds: frame weights (MBAR, mdcif.remd) through PCA, clustering and the file."""

import numpy as np
import pytest

from mdcif.clustering import medoid, weighted_medoid
from mdcif.modes import cluster_modes, weighted_modes
from mdcif.provenance import Provenance


def test_equal_weights_reproduce_unweighted_modes(adk_universe):
    coords = np.array([adk_universe.select_atoms("name CA").positions
                       for _ in adk_universe.trajectory[:40]], dtype=np.float64)
    a = cluster_modes(coords, n_modes=3, reference=coords[0])
    b = weighted_modes(coords, np.ones(len(coords)), n_modes=3, reference=coords[0])
    assert np.allclose(a.eigenvalues, b.eigenvalues, rtol=1e-10)
    assert np.allclose(a.eigenvectors, b.eigenvectors, atol=1e-10)
    assert np.isclose(a.total_variance, b.total_variance, rtol=1e-10)
    assert np.allclose(a.origin, b.origin, atol=1e-10)


def test_equal_weights_reproduce_unweighted_medoid():
    rng = np.random.default_rng(2)
    X = rng.normal(size=(300, 30))
    assert weighted_medoid(X, 10, np.ones(300)) == medoid(X, 10)


def test_weighted_medoid_ignores_frames_without_weight():
    X = np.zeros((5, 3))
    X[4] = 0.01                         # the true medoid of the bulk...
    w = np.array([1.0, 1.0, 1.0, 1.0, 1e-9])
    X[:4] = [[0, 0, 0], [0.02, 0, 0], [0, 0.02, 0], [0.02, 0.02, 0]]
    assert weighted_medoid(X, 1, w) != 4    # ...but it carries no weight


def _weights(n, seed=0):
    rng = np.random.default_rng(seed)
    w = rng.gamma(0.7, size=n)
    w[: n // 5] *= 1e-6                 # frames that barely count at the target
    return w / w.sum()


def test_weighted_build_round_trip(adk_files, tmp_path):
    from mdcif.pipeline import cluster, load_trajectory, save_mdcif
    from mdcif.reader import read_mdcif
    from mdcif.validate import check_modes

    w = _weights(98)
    traj = load_trajectory(*adk_files, weights=w)
    assert traj.weighted and np.isclose(traj.weights.sum(), 1)
    clusters = cluster(traj, min_cluster_size=5)
    assert clusters.weighted
    assert np.all(np.diff(clusters.weighted_population) <= 1e-12)   # ordered by weight
    out = tmp_path / "adk_weighted.cif"
    summary = save_mdcif(out, traj, clusters, Provenance(name="AdK weighted"),
                         min_population=0.0)
    assert "at the target" in summary.report()
    data = read_mdcif(out)
    assert data.reweighting["method"] == "user-supplied"
    pops = [data.populations[int(m._id)][0] for _, m in data.system._all_models()]
    assert np.allclose(pops, clusters.weighted_population[:len(pops)], atol=1e-5)
    assert np.isclose(data.projection["weight"].sum(), 1, atol=1e-4)
    assert check_modes(out) == []


def test_min_population_drops_small_clusters(adk_files, tmp_path):
    from mdcif.pipeline import cluster, load_trajectory, save_mdcif

    traj = load_trajectory(*adk_files, weights=_weights(98, seed=4))
    clusters = cluster(traj, min_cluster_size=5)
    big = int(np.sum(clusters.weighted_population >= 0.3))
    summary = save_mdcif(tmp_path / "a.cif", traj, clusters, Provenance(name="x"),
                         min_population=0.3)
    assert summary.n_models == big


def test_subset_clustering_labels_every_frame(adk_files):
    """HDBSCAN sees as many frames as the Kish effective number (at most ``subset``), drawn
    by weight; every frame gets a label."""
    from mdcif.pipeline import cluster, load_trajectory

    traj = load_trajectory(*adk_files, weights=_weights(98, seed=7))
    w = traj.weights
    ess = int(round(w.sum() ** 2 / np.dot(w, w)))
    assert 20 < ess < 60
    clusters = cluster(traj, min_cluster_size=5, subset=60, seed=1)
    assert clusters.params["subset"] == ess and clusters.params["seed"] == 1
    assert len(clusters.labels) == 98
    assert np.isclose(clusters.weighted_population.sum() + clusters.noise_fraction, 1.0)
    capped = cluster(traj, min_cluster_size=5, subset=20, seed=1)     # the cap still holds
    assert capped.params["subset"] == 20 and len(capped.labels) == 98


def test_projection_rows_store_horvitz_thompson_weights():
    """Stored rows of many weighted frames: a systematic draw with inclusion probabilities
    pi = min(1, c w) storing w / pi, so the rows' weights estimate shares of all frames (the
    weight is not counted twice); the medoids are always stored; all frames when they fit."""
    from mdcif.pipeline import _weighted_rows, inclusion_probabilities

    rng = np.random.default_rng(5)
    n = 100_000
    group = rng.random(n) < 0.5                      # two states, frames interleaved
    w = rng.gamma(2.0, size=n) * np.where(group, 1.5, 1.0)
    w /= w.sum()
    truth = w[group].sum()                           # 0.60; Kish ESS 64 000 > 5000 rows
    pi = inclusion_probabilities(w, 5000)
    assert np.isclose(pi.sum(), 5000) and pi.max() <= 1.0
    rows, stored = _weighted_rows(w, 5000)
    assert len(rows) == 5000 and np.all(np.diff(rows) > 0) and np.isclose(stored.sum(), 1)
    assert abs(stored[group[rows]].sum() - truth) < 0.01
    twice = w[rows] / w[rows].sum()                  # the column before: biased to 0.69
    assert twice[group[rows]].sum() - truth > 0.05
    again, stored2 = _weighted_rows(w, 5000)         # deterministic
    assert np.array_equal(rows, again) and np.array_equal(stored, stored2)
    heavy = rng.pareto(1.2, size=n) + 1e-3           # heavy frames are taken for certain
    pi = inclusion_probabilities(heavy, 5000)
    assert np.sum(pi >= 1.0) > 100 and np.isclose(pi.sum(), 5000)
    assert len(_weighted_rows(heavy, 5000)[0]) == 5000
    with_medoids, _ = _weighted_rows(w, 5000, certain=[3, 7])
    assert len(with_medoids) == 5002 and {3, 7} <= set(with_medoids.tolist())
    few = w[:3000] * np.r_[0.0, np.ones(2999)]       # fits: every frame with weight, w / sum
    rows, stored = _weighted_rows(few, 5000)
    assert np.array_equal(rows, np.arange(1, 3000))
    assert np.allclose(stored, few[1:] / few[1:].sum(), rtol=1e-14)


def test_weighted_projection_keeps_medoids_and_legend_uses_populations(adk_files, tmp_path):
    """A weighted file storing fewer rows than frames: every medoid frame is a row, the rows'
    weights sum to 1, and the landscape legend gives the populations of all frames
    (_mdcif_ensemble_population), noise / undeposited = 1 - their sum."""
    pytest.importorskip("matplotlib")
    from matplotlib.text import Text

    from mdcif.pipeline import cluster, load_trajectory, save_mdcif
    from mdcif.plot import plot_landscape
    from mdcif.reader import read_mdcif

    traj = load_trajectory(*adk_files, weights=_weights(98))
    clusters = cluster(traj, min_cluster_size=5)
    out = tmp_path / "rows.cif"
    summary = save_mdcif(out, traj, clusters, Provenance(name="AdK rows"), min_population=0.0,
                         max_projection_points=20)
    data = read_mdcif(out)
    p = data.projection
    medoids = traj.frames[clusters.representatives[:summary.n_models]]
    assert set(medoids.tolist()) <= set(p["frame"].tolist())
    assert 20 <= len(p["frame"]) <= 20 + summary.n_models
    assert np.all(np.diff(p["frame"]) > 0) and np.isclose(p["weight"].sum(), 1, atol=1e-4)
    fig = plot_landscape(out)
    texts = {t.get_text() for t in fig.findobj(Text)}
    pops = {m: pop for m, (pop, _) in data.populations.items()}
    for m in sorted(pops)[:3]:
        assert f"model {m} ({100 * pops[m]:.0f}%)" in texts
    if np.any(p["model_id"] == 0):
        rest = max(0.0, 1.0 - sum(pops.values()))
        assert f"noise / undeposited ({100 * rest:.0f}%)" in texts


def _generic_run(adk_files):
    """A T-REMD-shaped run over the AdK frames: two 'temperatures', fake energies."""
    from mdcif.remd import generic

    n = 98
    rng = np.random.default_rng(11)
    state = (np.arange(n) >= 49).astype(int)
    energy = rng.normal(-1000.0, 5.0, n) + 15.0 * state
    return generic.from_arrays(kind="T-REMD", state=state, temperatures=(300.0, 320.0),
                               potential=energy, energy_unit="kJ/mol",
                               file=np.zeros(n, dtype=int), frame=np.arange(n),
                               step=np.arange(n) % 49, trajectories=[adk_files[1]],
                               topology=adk_files[0])


def test_reweight_then_build(adk_files, tmp_path):
    pytest.importorskip("pymbar")
    from mdcif import remd
    from mdcif.pipeline import build_mdcif
    from mdcif.reader import read_mdcif
    from mdcif.validate import check_modes

    rw = remd.reweight(_generic_run(adk_files), temperature=300.0, verbose=False)
    path = rw.save(tmp_path / "w.npz")
    out = tmp_path / "adk_remd.cif"
    summary = build_mdcif(None, None, Provenance(name="AdK REMD"), out,
                          reweighting=path, min_cluster_size=5, min_population=0.0)
    assert summary.n_frames == 98
    data = read_mdcif(out)
    assert data.reweighting["method"] == "MBAR"
    assert data.reweighting["sampling_method"] == "T-REMD"
    assert data.reweighting["temperature"] == 300.0
    assert data.simulation["temperature"] == 300.0
    assert data.simulation["num_replicas"] == 2
    assert 0 < data.reweighting["min_neighbour_overlap"] <= 1
    assert 0 < data.reweighting["overlap_scalar"] <= 1
    assert data.reweighting["effective_sample_size"] > 1
    assert check_modes(out) == []
    assert "MBAR reweighting of 98 frames from 2 states to 300 K" in out.read_text()


def test_cli_reweight_and_build(adk_files, tmp_path):
    pytest.importorskip("pymbar")
    from typer.testing import CliRunner

    from mdcif.cli import app

    run = _generic_run(adk_files)
    e = run.energies
    table = tmp_path / "energies.csv"
    with open(table, "w") as fh:
        fh.write("file,frame,state,energy,step\n")
        for i in range(len(e)):
            fh.write(f"1,{i},{e.state[i] + 1},{float(e.potential[i])!r},{e.step[i]}\n")
    w = tmp_path / "w.npz"
    runner = CliRunner()
    res = runner.invoke(app, ["reweight", str(adk_files[1]), "--energies", str(table),
                              "--temperatures", "300,320", "--topology", str(adk_files[0]),
                              "--energy-unit", "kJ/mol", "--temperature", "300", "--yes",
                              "-o", str(w)])
    assert res.exit_code == 0, res.output
    assert "pymbar |" in res.output and w.exists() and w.with_suffix(".log").exists()
    # no temperature, no terminal: refuse, naming the flag
    res = runner.invoke(app, ["reweight", str(adk_files[1]), "--energies", str(table),
                              "--temperatures", "300,320", "--topology", str(adk_files[0]),
                              "--energy-unit", "kJ/mol", "-o", str(tmp_path / "x.npz")])
    assert res.exit_code == 2 and "--temperature" in res.output
    # no energy unit: refuse, naming the option (never a default unit for a table)
    res = runner.invoke(app, ["reweight", str(adk_files[1]), "--energies", str(table),
                              "--temperatures", "300,320", "--topology", str(adk_files[0]),
                              "--temperature", "300", "--yes", "-o", str(tmp_path / "y.npz")])
    assert res.exit_code == 2 and "--energy-unit" in res.output
    assert not (tmp_path / "y.npz").exists()
    out = tmp_path / "remd.cif"
    res = runner.invoke(app, ["build", "--weights", str(w), "--output", str(out),
                              "--min-cluster-size", "5", "--min-population", "0"])
    assert res.exit_code == 0, res.output
    res = runner.invoke(app, ["info", str(out)])
    assert "reweighting: MBAR (T-REMD) to 300 K" in res.output and "% weighted" in res.output
    res = runner.invoke(app, ["reweight", "--report", str(w)])
    assert res.exit_code == 0 and "MBAR reweighting" in res.output


def test_unweighted_build_has_no_reweighting(adk_mdcif):
    from mdcif.reader import read_mdcif

    out, _ = adk_mdcif
    text = out.read_text()
    assert "_mdcif_reweighting" not in text and "_mdcif_projection.weight" not in text
    data = read_mdcif(out)
    assert data.reweighting is None and data.populations == {}
    assert "weight" not in data.projection
