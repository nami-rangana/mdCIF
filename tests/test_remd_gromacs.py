"""mdcif.remd on GROMACS -multidir replica exchange (tests/data/remd_gromacs_{trem,lambda},
tiny runs made by tests/make_gromacs_fixtures.py: GROMACS 2026.0, 4 replicas)."""

import json
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("pymbar")
pytest.importorskip("pyedr")

from mdcif import remd  # noqa: E402
from mdcif.remd import gromacs  # noqa: E402

DATA = Path(__file__).parent / "data"
TREM, LAMBDA = DATA / "remd_gromacs_trem", DATA / "remd_gromacs_lambda"
pytestmark = pytest.mark.skipif(not TREM.exists(), reason="GROMACS fixtures not built")


def _copy(src, tmp_path):
    """MDAnalysis writes XTC offset caches next to the file: work on a copy."""
    import shutil
    dst = tmp_path / src.name
    shutil.copytree(src, dst)
    return dst


def test_trem_states_frames_and_walkers(tmp_path):
    info = json.loads((TREM / "fixture.json").read_text())
    run = remd.open_run(_copy(TREM, tmp_path))
    assert run.kind == "T-REMD" and run.engine == "gromacs"
    assert [s.temperature_K for s in run.states] == [r["ref_t"] for r in info["replicas"]]
    n_frames = sum(len(r["frame_times_ps"]) for r in info["replicas"])
    assert len(run.frames) == n_frames and np.all(run.frames.energy >= 0)
    # a frame's energy sample is the same directory (state) at the same time
    e = run.energies
    k = run.frames.energy
    assert np.array_equal(e.state[k], run.frames.file)
    times = np.concatenate([r["frame_times_ps"] for r in info["replicas"]])
    assert np.allclose(e.time_ps[k], times, atol=1e-3)
    # walkers: a permutation of the replicas at every step
    for t in np.unique(e.step):
        assert sorted(e.walker[e.step == t]) == list(range(4))


def test_trem_reweight_and_build(tmp_path):
    from mdcif.pipeline import build_mdcif
    from mdcif.provenance import Provenance
    from mdcif.validate import check_modes

    rw = remd.reweight(_copy(TREM, tmp_path), temperature=305.0, verbose=False)
    by_t = np.bincount(rw.frames.state, weights=rw.weights, minlength=4)
    assert by_t[0] > by_t[-1]
    out = tmp_path / "trem.cif"
    build_mdcif(None, None, Provenance(name="GROMACS T-REMD"), out, reweighting=rw,
                min_cluster_size=5, min_population=0.0)
    assert check_modes(out) == []


def test_lambda_remd_reads_every_foreign_energy(tmp_path):
    run = remd.open_run(_copy(LAMBDA, tmp_path))
    assert run.kind == "H-REMD" and len(run.states) == 4
    assert [s.label for s in run.states] == [f"lambda state {k} (coul {c:g})" for k, c in
                                             enumerate((0, 0.07, 0.14, 0.21))]
    e = run.energies
    own = e.reduced[np.arange(len(e)), e.state]
    assert np.allclose(own, 0.0, atol=1e-6)          # dH to the current state is zero
    rw = remd.reweight(run, target_state=1, verbose=False)
    f = rw.sections[0].f_k
    assert np.all(np.isfinite(f)) and f[0] == 0.0


def test_lambda_without_all_neighbours_is_refused(tmp_path):
    d = _copy(LAMBDA, tmp_path)
    for x in d.glob("rep*/dhdl.xvg"):
        lines = x.read_text().splitlines()
        # drop the legend of the last foreign state: as if calc-lambda-neighbors were 1
        last = max(i for i, line in enumerate(lines) if " to " in line and "legend" in line)
        x.write_text("\n".join(lines[:last] + lines[last + 1:]) + "\n")
    with pytest.raises(remd.ReweightError, match="RW006"):
        remd.open_run(d)


def test_exchange_lines():
    kind, ex = gromacs.read_exchanges(TREM / "rep0" / "md.log")
    assert kind == "temperature" and ex
    assert all(abs(a - b) == 1 for _, _, pairs in ex for a, b in pairs)
