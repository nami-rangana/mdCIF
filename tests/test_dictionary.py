"""The MDShO extension dictionary (src/mdsho/dictionary/mdsho_ext.dic): its own consistency,
its fit with PDBx + IHM, the vocabularies read from it, and the files mdsho writes."""

import subprocess
import sys
from pathlib import Path

import pytest

from mdsho import vocab

gemmi = pytest.importorskip("gemmi")
REPO = Path(__file__).resolve().parents[1]

PHYSICAL = {  # item -> unit code: every physical quantity declares its unit
    "_mdsho_simulation.temperature": "kelvins", "_mdsho_simulation.pressure": "bars",
    "_mdsho_simulation.timestep": "picoseconds", "_mdsho_simulation.length": "picoseconds",
    "_mdsho_simulation.frame_interval": "picoseconds",
    "_mdsho_simulation.nonbonded_cutoff": "angstroms",
    "_mdsho_ensemble.reference_rmsd": "angstroms", "_mdsho_projection.time": "picoseconds",
    "_mdsho_projection.proj_1": "angstroms", "_mdsho_mode_origin.x": "angstroms"}

# items of draft 0.5 that restated IHM (or each other): gone in 1.0
REMOVED = ["_mdsho_simulation.details", "_mdsho_simulation.software_id",
           "_mdsho_simulation.enhanced_sampling", "_mdsho_simulation.force_field",
           "_mdsho_reweighting.remd_type", "_mdsho_reweighting.target_temperature",
           "_mdsho_reweighting.engine", "_mdsho_reweighting.software_id",
           "_mdsho_reweighting.num_frames_read", "_mdsho_reweighting.num_frames_used",
           "_mdsho_mode_set.model_id", "_mdsho_mode_set.num_frames",
           "_mdsho_mode_set.atom_selection", "_mdsho_projection.model_id",
           "_mdsho_ensemble_population.population"]


@pytest.fixture(scope="module")
def combined():
    from mdsho import validate
    return validate.load_dictionary()


def test_dictionary_parses_and_is_versioned():
    import ihm.dictionary

    with open(vocab.DICTIONARY, encoding="utf-8") as fh:
        d = ihm.dictionary.read(fh)
    assert all(c.startswith("mdsho_") for c in d.categories)
    assert vocab.dictionary_version() == "1.0.0"
    block = gemmi.cif.read(str(vocab.DICTIONARY)).sole_block()
    history = block.find_values("_dictionary_history.version")
    assert "1.0.0" in list(history)


def test_every_item_is_typed_and_every_category_keyed():
    items = vocab.items()
    assert len(items) > 90
    assert all(it.type for it in items.values()), [n for n, it in items.items() if not it.type]
    block = gemmi.cif.read(str(vocab.DICTIONARY)).sole_block()
    for frame in block:
        if frame.frame and not frame.frame.find_value("_item.name") and \
                frame.frame.find_value("_category.id"):
            assert list(frame.frame.find_values("_category_key.name")), frame.frame.name


def test_units_follow_amber():
    items = vocab.items()
    for name, unit in PHYSICAL.items():
        assert items[name].units == unit, name


def test_no_item_restates_ihm():
    items = vocab.items()
    assert not [n for n in REMOVED if n in items]


def test_other_needs_a_description():
    for name, it in vocab.items().items():
        if vocab.OTHER in it.enumeration:
            assert it.details_item in vocab.items(), name


def test_details_that_only_restate_the_value_are_none():
    sim = "_mdsho_simulation."
    assert vocab.details(sim + "electrostatics", "generalized-Born", "generalized Born") == "none"
    assert vocab.details(sim + "thermostat", "Langevin", "Langevin integrator") == "none"
    assert vocab.details("_mdsho_force_field.name", "ff14SB", "leaprc.protein.ff14SB") == "none"
    kept = "Langevin thermostat (gamma 2/ps)"
    assert vocab.details(sim + "thermostat", "Langevin", kept) == kept
    assert vocab.details(sim + "thermostat", "other", "my own") == "my own"
    with pytest.raises(vocab.VocabularyError):
        vocab.details(sim + "thermostat", "other", "none")


def test_aliases_point_into_the_dictionary():
    for name in vocab._ALIASES:
        accepted = set(vocab.item(name).enumeration)
        for alias, value in vocab.aliases(name).items():
            assert value in accepted, (name, alias, value)
            assert vocab.normalize(name, alias) == value


def test_normalize_explains_a_bad_value():
    with pytest.raises(vocab.VocabularyError, match="Did you mean 'HDBSCAN'"):
        vocab.normalize("_mdsho_clustering.method", "HDBSAN")
    with pytest.raises(vocab.VocabularyError, match="thermostat_details"):
        vocab.normalize("_mdsho_simulation.thermostat", "my own thermostat")
    assert vocab.normalize("_mdsho_force_field.name", "leaprc.protein.ff14SB") == "ff14SB"
    assert vocab.normalize("_mdsho_simulation.water_model", "tip3p") == "TIP3P"
    assert vocab.md_engine("pmemd.cuda") == "AMBER" and vocab.md_engine("gmx") == "GROMACS"
    assert vocab.md_database("MDposit") == "MDDB"
    assert vocab.MDDB_ACCESSION.match("MD-A007ZX.1") and not vocab.MDDB_ACCESSION.match("A007ZX")


def test_links_and_ihm_classes_exist_in_pdbx_and_ihm(combined):
    for name, it in vocab.items().items():
        if it.parent:
            cat, _, kw = it.parent[1:].partition(".")
            assert cat in combined.categories and kw in combined.categories[cat].keywords, name
    ihm_cat = combined.categories["ihm_ensemble_info"].keywords
    for item, ihm_item in (("_mdsho_clustering.method", "ensemble_clustering_method"),
                           ("_mdsho_clustering.feature", "ensemble_clustering_feature")):
        allowed = set(ihm_cat[ihm_item].enumeration)
        for value in vocab.values(item):
            if value != vocab.OTHER:
                assert vocab.ihm_class(item, value) in allowed, (item, value)


def test_written_items_are_defined(adk_mdsho):
    """Every _mdsho_ item of a built file is in the dictionary; nothing undeclared."""
    block = gemmi.cif.read(str(adk_mdsho[0])).sole_block()
    written = {f"{t}" for item in block for t in
               ((item.loop.tags if item.loop else [item.pair[0]]) if (item.loop or item.pair)
                else []) if t.startswith("_mdsho_")}
    assert written and written <= set(vocab.items())


def test_file_names_its_dictionaries(adk_mdsho):
    """_audit_conform holds python-ihm's IHMCIF row and the MDShO dictionary's version."""
    block = gemmi.cif.read(str(adk_mdsho[0])).sole_block()
    rows = {gemmi.cif.as_string(r[0]): gemmi.cif.as_string(r[1])
            for r in block.find("_audit_conform.", ["dict_name", "dict_version"])}
    assert rows["mdsho_ext.dic"] == vocab.dictionary_version() == "1.0.0"
    assert "mmcif_ihm.dic" in rows


def test_dumper_refuses_a_bad_value(adk_mdsho, tmp_path):
    from mdsho.ihm_ext import extension
    from mdsho.reader import read_system
    from mdsho.writer import write_system

    system = read_system(adk_mdsho[0])
    sim = extension(system).simulations[0]
    sim.temperature = -5.0
    with pytest.raises(ValueError, match="temperature"):
        write_system(tmp_path / "bad.cif", system)
    sim.temperature, sim.thermostat, sim.thermostat_details = 300.0, "other", None
    with pytest.raises(ValueError, match="thermostat_details"):
        write_system(tmp_path / "bad.cif", system)


def test_generated_docs_and_rules_are_current():
    r = subprocess.run([sys.executable, str(REPO / "scripts" / "build_dictionary_docs.py"),
                        "--check"], capture_output=True, text=True)
    assert r.returncode == 0, r.stdout + r.stderr
