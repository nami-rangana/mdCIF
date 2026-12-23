"""`mdsho upgrade`: files from before MDShO 1.0 (mdCIF 1.0, draft 0.5) to 1.0, from the file.

Fixtures (tests/data/legacy_v05): 2RBL from the MDDB viewer examples (HELM clustering,
Cartesian feature) and the villin T-REMD file (MBAR weights, populations, runprov details).
"""

import gzip
import shutil
from pathlib import Path

import numpy as np
import pytest

gemmi = pytest.importorskip("gemmi")

from mdsho import upgrade as up  # noqa: E402
from mdsho.ihm_ext import LegacyFileError  # noqa: E402
from mdsho.reader import read_mdsho  # noqa: E402
from mdsho.validate import validate_mdsho  # noqa: E402

LEGACY = Path(__file__).parent / "data" / "legacy_v05"


@pytest.fixture
def old(tmp_path):
    def get(name):
        dst = tmp_path / name
        with gzip.open(LEGACY / f"{name}.gz", "rb") as src, open(dst, "wb") as out:
            shutil.copyfileobj(src, out)
        return dst
    return get


def _table(block, cat, cols):
    t = block.find(f"_{cat}.", cols)
    return [[t[i][j] for j in range(len(cols))] for i in range(len(t))]


def test_old_files_are_refused_with_the_way_out(old):
    path = old("2RBL.cif")
    assert up.is_legacy(path)
    with pytest.raises(LegacyFileError, match="mdsho upgrade"):
        read_mdsho(path)


def test_upgrade_keeps_every_vector(old, tmp_path):
    """Each old (mode, _atom_site.id) component is the new (mode, asym, seq, atom) one."""
    src = old("2RBL.cif")
    dst = tmp_path / "2RBL_v1.cif"
    report = up.upgrade(src, dst)
    assert not up.is_legacy(dst) and not report.already_current
    a, b = gemmi.cif.read(str(src)).sole_block(), gemmi.cif.read(str(dst)).sole_block()
    site = {r[0]: tuple(r[1:]) for r in _table(
        a, "atom_site", ["id", "label_asym_id", "label_seq_id", "label_atom_id"])}
    old_vec = {(r[0], site[r[1]]): tuple(map(float, r[2:])) for r in _table(
        a, "mdcif_mode_vector", ["mode_id", "atom_id", "dx", "dy", "dz"])}
    new_vec = {(r[0], tuple(r[1:4])): tuple(map(float, r[4:])) for r in _table(
        b, "mdsho_mode_vector", ["mode_id", "asym_id", "seq_id", "atom_id", "dx", "dy", "dz"])}
    # modes keep their eigenvalue: match old and new mode ids through it
    ev = {r[0]: r[1] for r in _table(a, "mdcif_mode", ["id", "eigenvalue"])}
    new_id = {r[1]: r[0] for r in _table(b, "mdsho_mode", ["id", "eigenvalue"])}
    assert len(old_vec) == len(new_vec)
    for (mode, atom), v in old_vec.items():
        assert np.allclose(new_vec[(new_id[ev[mode]], atom)], v, atol=2e-6)


def test_upgraded_file_is_valid_and_complete(old, tmp_path):
    dst = tmp_path / "2RBL_v1.cif"
    report = up.upgrade(old("2RBL.cif"), dst)
    validate_mdsho(dst)
    data = read_mdsho(dst)
    assert data.clustering["method"] == "HELM" and data.clustering["feature"] == "Cartesian"
    # HELM is hierarchical: the IHM class now says so (draft 0.5 wrote 'Other')
    assert {e.clustering_method for e in data.system.ensembles} == {"Hierarchical"}
    assert any("ensemble_clustering_method 'Other' -> 'Hierarchical'" in n
               for n in report.notes)
    assert any("'MDDB (MDposit)' -> 'MDDB'" in n for n in report.notes)
    s = data.simulation
    assert s["timestep"] == pytest.approx(0.004)          # 4 fs
    assert s["solvent_type"] == "explicit" and s["force_fields"]


def test_reweighted_remd_file(old, tmp_path):
    dst = tmp_path / "villin_v1.cif"
    report = up.upgrade(old("villin_300K.cif"), dst)
    data = read_mdsho(dst)
    s, r = data.simulation, data.reweighting
    assert (s["sampling_method"], s["temperature"], s["num_replicas"]) == ("T-REMD", 300.0, 6)
    assert (s["solvent_type"], s["implicit_solvent_model"]) == ("implicit", "GB-OBC(II)")
    # runprov's details pieces became items
    assert (s["thermostat"], s["constraints"], s["electrostatics"]) == \
        ("Langevin", "h-bonds", "generalized-Born")
    assert s["length"] == pytest.approx(250292.0)          # 250.292 ns
    assert r["method"] == "MBAR" and r.get("target_state") is None   # '300 K' is the temperature
    assert r["num_frames_read"] == 1351746                 # from the IHM rescore step
    assert sum(p for p, _ in data.populations.values()) <= 1.0
    assert np.isclose(data.projection["weight"].sum(), 1, atol=1e-3)
    assert any("overlap_scalar" in n for n in report.notes)
    # the share of the weight in no cluster, as the 0.5 cluster step stated it (52.0%), not
    # the share of projection rows marked '.' (0.594: a weighted subsample)
    assert data.clustering["noise_fraction"] == pytest.approx(0.52)
    assert (s["electrostatics_details"], s["thermostat_details"]) == \
        ("none", "Langevin thermostat (ntt=3, gamma_ln=1 ps^-1)")
    rep = validate_mdsho(dst)
    assert any("mdsho-mbar-quality-reported" in w for w in rep.warnings)


def test_current_files_are_copied(old, tmp_path):
    v1 = tmp_path / "v1.cif"
    up.upgrade(old("2RBL.cif"), v1)
    report = up.upgrade(v1, tmp_path / "again.cif")
    assert report.already_current
    assert np.allclose(read_mdsho(tmp_path / "again.cif").global_modes.eigenvectors,
                       read_mdsho(v1).global_modes.eigenvectors)


def _as_mdcif_10(src, dst):
    """``src`` (MDShO 1.0) as mdCIF 1.0 wrote it: the same tables under the old prefix."""
    text = src.read_text(encoding="utf-8")
    text = (text.replace("_mdsho_", "_mdcif_").replace("mdsho_ext.dic", "mdcif_ext.dic")
            .replace("/src/mdsho/", "/src/mdcif/"))
    assert "_mdsho_" not in text
    dst.write_text(text, encoding="utf-8")
    return dst


def test_mdcif_10_files_are_refused_with_the_way_out(old, tmp_path):
    v1 = up.upgrade(old("2RBL.cif"), tmp_path / "v1.cif").output
    mdcif = _as_mdcif_10(v1, tmp_path / "mdcif.cif")
    assert not up.is_legacy(mdcif)                       # mdCIF 1.0 is not draft 0.5
    with pytest.raises(LegacyFileError, match="rename of mdCIF to MDShO.*mdsho upgrade"):
        read_mdsho(mdcif)


def test_mdcif_10_files_only_change_prefix(old, tmp_path):
    v1 = up.upgrade(old("2RBL.cif"), tmp_path / "v1.cif").output
    mdcif = _as_mdcif_10(v1, tmp_path / "mdcif.cif")
    report = up.upgrade(mdcif, tmp_path / "renamed.cif")
    assert report.renamed and not report.already_current and not report.notes
    assert "renamed _mdsho_" in str(report)
    assert (tmp_path / "renamed.cif").read_text() == v1.read_text()
    validate_mdsho(tmp_path / "renamed.cif")
    # BinaryCIF out, and back in
    bcif = up.upgrade(mdcif, tmp_path / "renamed.bcif").output
    again = up.upgrade(bcif, tmp_path / "again.bcif")
    assert again.already_current
    assert np.allclose(read_mdsho(bcif).global_modes.eigenvectors,
                       read_mdsho(v1).global_modes.eigenvectors, atol=1e-6)


def test_file_without_tables_is_refused(tmp_path):
    plain = tmp_path / "plain.cif"
    plain.write_text("data_plain\n_entry.id plain\n", encoding="utf-8")
    with pytest.raises(up.UpgradeError, match="no MDShO"):
        up.upgrade(plain, tmp_path / "out.cif")


def test_bcif_output(old, tmp_path):
    dst = up.upgrade(old("2RBL.cif"), tmp_path / "2RBL.bcif").output
    validate_mdsho(dst)
    assert read_mdsho(dst).clustering["method"] == "HELM"


def test_cli(old, tmp_path):
    from typer.testing import CliRunner

    from mdsho.cli import app

    src = old("2RBL.cif")
    r = CliRunner().invoke(app, ["upgrade", str(src), "-o", str(tmp_path / "new.cif")])
    assert r.exit_code == 0, r.output
    assert "valid" in r.output and "ensemble_id" in r.output
    r = CliRunner().invoke(app, ["upgrade", str(src)])
    assert r.exit_code == 2                                  # where to write is required
    r = CliRunner().invoke(app, ["upgrade", str(src), "--in-place"])
    assert r.exit_code == 0 and not up.is_legacy(src)
