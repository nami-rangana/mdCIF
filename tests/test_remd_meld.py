"""mdsho.remd on MELD (OpenMM): ramp parsing, sections, walkers, and the vault fixture
(tests/data/remd_openmm_meld: a tiny run made for it, see tests/make_meld_fixture.sh)."""

import json
from pathlib import Path

import numpy as np
import pytest

from mdsho.remd import meld

DATA = Path(__file__).parent / "data"
VAULT = DATA / "remd_openmm_meld"

SETUP = '''
import meld
from meld import unit as u
N_REPLICAS = 30
RAMP_END = 200
def setup_system():
    s = build()
    ramp = s.restraints.create_scaler("nonlinear_ramp", start_time=1, end_time=RAMP_END,
                                      start_weight=1e-3, end_weight=1, factor=4.0)
    other = s.restraints.create_scaler("linear_ramp", start_time=1, end_time=50,
                                       start_weight=1e-3, end_weight=1)
    const = s.restraints.create_scaler("constant")
    meld.setup_data_store(s, options, remd)
'''


def test_ramp_end_from_setup_script(tmp_path):
    f = tmp_path / "setup_meld.py"
    f.write_text(SETUP)
    assert meld.find_setup(tmp_path) == f
    assert meld.ramp_end_of(f) == 200
    kinds = [r[0] for r in meld.read_ramps(f)]
    assert kinds == ["nonlinear_ramp", "linear_ramp"]


def test_ramp_classes_and_unreadable_ends(tmp_path):
    f = tmp_path / "s.py"
    f.write_text("from meld.system.scalers import LinearRamp, NonLinearRamp\n"
                 "a = LinearRamp(0, 120, 0.0, 1.0)\nb = NonLinearRamp(0, end_time=80.5, "
                 "start_weight=0, end_weight=1, factor=2)\n")
    assert meld.ramp_end_of(f) == 120             # max(120, ceil(80.5))
    f.write_text("x = s.restraints.create_scaler('nonlinear_ramp', start_time=1, "
                 "end_time=get_end())\n")
    assert meld.ramp_end_of(f) is None          # asked for later
    f.write_text("x = s.restraints.create_scaler('nonlinear', alpha_min=0.4, alpha_max=1)\n")
    assert meld.ramp_end_of(f) == 0             # no ramp at all


def test_sections_from_alphas():
    steps = np.arange(1, 11)
    a = np.zeros((3, 10))
    a[1] = [0.5] * 4 + [0.4] * 6
    a[2] = 1.0
    assert meld.sections_from_alphas(a, steps) == [(1, 5), (5, 11)]


def test_walkers_follow_meld_permutations():
    # step 1 swaps slots 0 and 1; step 2 swaps slots 1 and 2
    perm = np.array([[1, 0], [0, 2], [2, 1]])
    w = meld._walkers(perm)
    assert w[:, 0].tolist() == [1, 0, 2] and w[:, 1].tolist() == [1, 2, 0]


# -- the vault fixture ----------------------------------------------------------------------
needs_fixture = pytest.mark.skipif(not VAULT.exists(), reason="MELD vault fixture not built")


@pytest.fixture(scope="module")
def info():
    return json.loads((VAULT / "fixture.json").read_text())


@needs_fixture
def test_open_vault(info):
    pytest.importorskip("netCDF4")
    pytest.importorskip("mddbmeta")
    from mdsho import remd

    run = remd.open_run(VAULT)
    assert run.kind == "MELD" and run.reader == "meld"
    assert run.ramp_end == info["ramp_end"]
    assert [(s.first_step, s.stop_step) for s in run.sections] == \
        [tuple(x) for x in info["sections"]]
    n_rep = info["n_replicas"]
    assert len(run.energies) == n_rep * info["n_steps_stored"]
    # alpha = 0 at T_min in every section; temperatures from the setup script's scaler
    for sec in run.sections:
        first = run.states[sec.states[0]]
        assert first.alpha == 0.0 and first.temperature_K == pytest.approx(300.0)


@needs_fixture
def test_reweight_last_two_sections(info, tmp_path):
    pytest.importorskip("pymbar")
    from mdsho import remd

    rw = remd.reweight(VAULT, assume_yes=True, verbose=False)
    assert [s.index for s in rw.sections] == [len(info["sections"]) - 2,
                                              len(info["sections"]) - 1]
    assert np.isclose(sum(s.coefficient for s in rw.sections), 1.0)
    assert rw.frames.step.min() >= info["ramp_end"]
    assert rw.target["alpha"] == 0.0 and rw.target["temperature_K"] == pytest.approx(300.0)
    # the alpha = 0 slot carries the most weight
    slot = rw.frames.frame % info["n_replicas"]
    assert np.argmax(np.bincount(slot, weights=rw.weights)) == 0
    # every section of the run is kept, also through save / load
    assert rw.meta["run_sections"] == info["sections"]
    rw.save(tmp_path / "w.npz")
    assert remd.load(tmp_path / "w.npz").meta["run_sections"] == info["sections"]


@needs_fixture
def test_ramp_overlap_is_asked_then_dropped(info, monkeypatch):
    pytest.importorskip("pymbar")
    from mdsho import remd

    n, ramp = len(info["sections"]), info["ramp_end"]
    (a1, b1), (a2, b2) = info["sections"][:2]
    assert b1 == ramp and a2 == ramp            # section 1 inside the ramp, 2 right after it
    asked = []

    def answer_with(*replies):
        it = iter(replies)
        monkeypatch.setattr("builtins.input", lambda q="": asked.append(q) or next(it))

    # section 1 lies wholly inside: other sections are asked for (a bad answer is re-asked)
    answer_with("p", f"{n}")
    rw = remd.reweight(VAULT, sections="1,2", prompt_mode=True, burn_in=0, verbose=False)
    assert [s.index for s in rw.sections] == [n - 1] and len(asked) == 2
    # a later ramp end makes section 2 overlap: drop its ramp steps [d] or pick others [p]
    asked.clear()
    answer_with("d")
    rw = remd.reweight(VAULT, sections="2,3", ramp_end=ramp + 10, prompt_mode=True,
                       burn_in=0, verbose=False)
    assert len(asked) == 1 and "[d]" in asked[0]
    assert [(s.index, s.first_step, s.ramp_dropped) for s in rw.sections][0] == \
        (1, ramp + 10, 10)
    assert rw.frames.step.min() == ramp + 10
    # without prompts: section 1 skipped, ramp steps dropped
    rw = remd.reweight(VAULT, sections="1,2", assume_yes=True, burn_in=0, verbose=False)
    assert [s.index for s in rw.sections] == [1]
    assert all(s.first_step >= ramp for s in rw.sections)


@needs_fixture
def test_meld_reader_positions_match_the_vault(info):
    pytest.importorskip("netCDF4")
    from mdsho import remd

    run = remd.open_run(VAULT)
    u = meld.meld_universe(run.topology, run.trajectories[0], run.details)
    n_rep = info["n_replicas"]
    assert u.trajectory.n_frames % n_rep == 0 and u.atoms.n_atoms == info["n_atoms"]
    import netCDF4
    ranges = meld._block_ranges(meld.find_blocks(VAULT)[2])
    path, start, stop = ranges[-1]
    with netCDF4.Dataset(str(path)) as ds:
        ref = np.asarray(ds.variables["positions"][2, :, :, stop - 1]) * 10.0
    u.trajectory[(stop - 1 - ranges[0][1]) * n_rep + 2]
    np.testing.assert_allclose(u.atoms.positions, ref, atol=1e-4)
    # out of order, across blocks and back (the reader keeps one block file and step open)
    first = ranges[0][1]
    for path, start, stop in (ranges[3], ranges[0], ranges[3], ranges[-1]):
        for step, slot in ((start, 0), (stop - 1, n_rep - 1), (start, 1)):
            with netCDF4.Dataset(str(path)) as ds:
                ref = np.asarray(ds.variables["positions"][slot, :, :, step]) * 10.0
            u.trajectory[(step - first) * n_rep + slot]
            np.testing.assert_allclose(u.atoms.positions, ref, atol=1e-4)
    u.trajectory.close()


@needs_fixture
def test_meld_build(tmp_path):
    pytest.importorskip("pymbar")
    from mdsho import remd
    from mdsho.pipeline import build_mdsho
    from mdsho.provenance import Provenance
    from mdsho.reader import read_mdsho
    from mdsho.validate import check_modes

    rw = remd.reweight(VAULT, assume_yes=True, verbose=False)
    out = tmp_path / "meld.cif"
    build_mdsho(None, None, Provenance(name="MELD fixture"), out, reweighting=rw,
                min_cluster_size=10, min_population=0.0)
    data = read_mdsho(out)
    assert data.reweighting["sampling_method"] == "MELD"
    assert data.reweighting["target_state"] == "alpha 0 (restrained ensemble)"
    assert "RAMP ends at step" in data.reweighting["details"]
    assert check_modes(out) == []
