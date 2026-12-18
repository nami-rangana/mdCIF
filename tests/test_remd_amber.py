"""mdcif.remd on Amber T-REMD (tests/data/remd_trem_2f4k: sander, 6 replicas, rem.log)."""

import json
import shutil
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("pymbar")
pytest.importorskip("mddbmeta")
pytest.importorskip("netCDF4")

from mdcif import remd  # noqa: E402

DATA = Path(__file__).parent / "data"
TREM = DATA / "remd_trem_2f4k"
LADDER = [300.0, 308.5, 317.3, 326.3, 335.5, 345.0]


def test_open_run_reads_the_ladder_and_pairs_frames_with_exchanges():
    run = remd.open_run(TREM)
    info = json.loads((TREM / "fixture.json").read_text())
    assert run.kind == "T-REMD" and run.engine == "amber"
    assert [s.temperature_K for s in run.states] == LADDER
    assert len(run.frames) == 6 * len(info["frame_numbers"])
    assert np.all(run.frames.energy >= 0)          # every fixture frame ends a block
    # replica 1, frame 40 (1-based; 20 ps) ends block 20: energy and temperature of exchange 21
    first = np.flatnonzero((run.frames.file == 0) & (run.frames.frame == 0))[0]
    k = run.frames.energy[first]
    assert run.energies.step[k] == 20 and run.energies.walker[k] == 0
    assert run.energies.potential[k] == pytest.approx(-709.21)
    assert run.states[run.energies.state[k]].temperature_K == 317.3
    assert "exchange 21" in run.frames.label[first]


def test_sampled_rung_target_weights_follow_temperature():
    rw = remd.reweight(TREM, temperature=300.0, verbose=False)
    by_t = np.bincount(rw.frames.state, weights=rw.weights, minlength=6)
    assert np.all(np.diff(by_t) <= 1e-12)            # colder frames weigh more at 300 K
    assert rw.target["state"] == 1 and rw.kind == "T-REMD"
    assert rw.sections[0].n_samples == 1572          # every rem.log sample, not just frames


def test_prompt_for_the_reference_temperature(monkeypatch):
    answers = iter(["310"])
    monkeypatch.setattr("builtins.input", lambda q="": next(answers))
    rw = remd.reweight(TREM, prompt_mode=True, verbose=False)
    assert rw.target["temperature_K"] == 310.0 and rw.target["state"] is None


def test_build_from_the_fixture(tmp_path):
    from mdcif.pipeline import build_mdcif
    from mdcif.provenance import Provenance
    from mdcif.reader import read_mdcif
    from mdcif.validate import check_modes

    rw = remd.reweight(TREM, temperature=300.0, verbose=False)
    out = tmp_path / "2f4k.cif"
    # Kish ESS 30: HDBSCAN sees 30 frames drawn by weight
    build_mdcif(None, None, Provenance(name="2F4K T-REMD"), out, reweighting=rw,
                min_cluster_size=5, min_samples=2, min_population=0.0)
    data = read_mdcif(out)
    assert data.simulation["engine"] == "AMBER"              # from the run when unstated
    assert data.simulation["temperature"] == 300.0           # the reference temperature
    assert data.simulation["sampling_method"] == "T-REMD"
    assert check_modes(out) == []


def test_cli_asks_or_refuses(tmp_path, monkeypatch):
    from typer.testing import CliRunner

    from mdcif.cli import app
    from mdcif.remd import prompt

    runner = CliRunner()
    w = tmp_path / "w.npz"
    res = runner.invoke(app, ["reweight", str(TREM), "-o", str(w)])
    assert res.exit_code == 2 and "--temperature" in res.output and not w.exists()
    res = runner.invoke(app, ["reweight", str(TREM), "--temperature", "300", "-o", str(w)])
    assert res.exit_code == 3 and not w.exists()     # warnings, no terminal, no --yes
    monkeypatch.setattr(prompt, "interactive", lambda: True)
    res = runner.invoke(app, ["reweight", str(TREM), "-o", str(w), "--quiet"],
                        input="300\ny\n")
    assert res.exit_code == 0, res.output
    assert "Reference temperature" in res.output and w.exists()


def _copy_run(tmp_path, rem):
    d = tmp_path / "run"
    shutil.copytree(TREM, d)
    g = d / "remd.groupfile"
    g.write_text(g.read_text().replace("-rem 1", f"-rem {rem}"))
    return d


def test_hremd_without_cross_energies_is_refused_with_a_recipe(tmp_path):
    with pytest.raises(remd.ReweightError, match="RW006") as exc:
        remd.open_run(_copy_run(tmp_path, 3))
    assert "imin=5" in exc.value.finding.advice and "--energies" in exc.value.finding.advice


def test_pmemd_meld_is_not_read():
    with pytest.raises(ValueError, match="-rem 6"):
        remd.open_run(DATA / "remd_meld_2n2u")
