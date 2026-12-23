"""The MDShO data rules (src/mdsho/dictionary/mdsho_data_rules*.cif), run by ihm.data_rules.

Each rule has a broken fixture: a valid file (the AdK build, or the T-REMD villin file
upgraded from mdsho 0.5) with one edit, made with gemmi; the rule must name it, and the
unedited file must pass. The procedural rules run through ``validate_mdsho``.
"""

import gzip
import shutil
import warnings
from pathlib import Path

import pytest

gemmi = pytest.importorskip("gemmi")

from mdsho import validate  # noqa: E402

DATA = Path(__file__).parent / "data"


@pytest.fixture(scope="module")
def run_rules():
    if not validate.data_rules_available():
        pytest.skip("python-ihm without ihm.data_rules (newer than 2.13 needed)")
    import ihm.data_rules

    rules = validate.load_rules()
    dictionary = validate.load_dictionary()

    def run(path, context="deposition"):
        messages = []
        with open(path, encoding="utf-8") as fh, warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            try:
                rules.validate(fh, format="mmCIF", dictionary=dictionary, context=context)
            except ihm.data_rules.RuleError as exc:
                messages += [str(v) for v in exc.violations]
        messages += [str(w.message) for w in caught
                     if issubclass(w.category, ihm.data_rules.RuleWarning)]
        return messages

    return run


@pytest.fixture(scope="module")
def remd_file(tmp_path_factory):
    """The villin T-REMD file (MBAR-weighted frames, populations, implicit solvent), 1.0."""
    from mdsho.upgrade import upgrade

    d = tmp_path_factory.mktemp("rules")
    old = d / "villin_v05.cif"
    with gzip.open(DATA / "legacy_v05" / "villin_300K.cif.gz", "rb") as src, open(old, "wb") as dst:
        shutil.copyfileobj(src, dst)
    upgrade(old, d / "villin.cif")
    return d / "villin.cif"


@pytest.fixture(scope="module")
def bases(adk_mdsho, remd_file):
    return {"adk": adk_mdsho[0], "remd": remd_file}


# ---------------------------------------------------------------- editing helpers

def _cat(block, name):
    return block.get_mmcif_category(f"_{name}.")


def _put(block, name, data):
    block.set_mmcif_category(f"_{name}.", data)


def setv(block, category, /, row=0, **values):
    """Set items of row ``row`` of ``category`` (adding columns as needed)."""
    d = _cat(block, category)
    n = max((len(v) for v in d.values()), default=0)
    for k, v in values.items():
        d.setdefault(k, [None] * n)[row] = v
    _put(block, category, d)


def setall(block, name, **values):
    d = _cat(block, name)
    n = max(len(v) for v in d.values())
    for k, v in values.items():
        d[k] = [v(i, d) if callable(v) else v for i in range(n)]
    _put(block, name, d)


def add_row(block, name, **values):
    d = _cat(block, name)
    n = max((len(v) for v in d.values()), default=0)
    for k in set(d) | set(values):
        d.setdefault(k, [None] * n).append(values.get(k))
    _put(block, name, d)


def step_id(block, kind):
    d = _cat(block, "ihm_modeling_post_process")
    return next(i for i, t in zip(d["id"], d["type"], strict=True) if t == kind)


def md_software_row(block):
    sim = _cat(block, "mdsho_simulation")
    det = _cat(block, "ihm_modeling_protocol_details")
    sw = next(s for p, st, s in zip(det["protocol_id"], det["step_id"], det["software_id"],
                                    strict=True)
              if p == sim["protocol_id"][0] and st == sim["step_id"][0])
    return _cat(block, "software")["pdbx_ordinal"].index(sw)


def add_db_reference(block, details, accession):
    refs = _cat(block, "ihm_dataset_related_db_reference")
    ids = [int(i) for i in refs.get("id", [])] or [0]
    dataset = (refs.get("dataset_list_id") or _cat(block, "ihm_dataset_list")["id"])[0]
    add_row(block, "ihm_dataset_related_db_reference", id=str(max(ids) + 1),
            dataset_list_id=dataset, db_name="Other", accession_code=accession,
            version=False, details=details)


# ---------------------------------------------------------------- the broken fixtures

def explicit_no_water(b):
    setv(b, "mdsho_simulation", solvent_type="explicit")


def implicit_no_model(b):
    setv(b, "mdsho_simulation", solvent_type="implicit")


def implicit_with_water(b):
    setv(b, "mdsho_simulation", water_model="TIP3P", water_model_details="none")


def explicit_with_implicit(b):
    setv(b, "mdsho_simulation", solvent_type="explicit", water_model="TIP3P",
         water_model_details="none", implicit_solvent_model="GBn",
         implicit_solvent_model_details="none")


def vacuum_with_water(b):
    setv(b, "mdsho_simulation", solvent_type="vacuum", water_model="TIP3P",
         water_model_details="none")


def npt_no_pressure(b):
    setv(b, "mdsho_simulation", ensemble="NPT", ensemble_details="none", pressure=None)


def nvt_with_barostat(b):
    setv(b, "mdsho_simulation", ensemble="NVT", ensemble_details="none",
         barostat="Monte-Carlo", barostat_details="none")


def remd_no_temperature(b):
    setv(b, "mdsho_simulation", sampling_method="T-REMD", sampling_method_details="none",
         temperature=None)


def weights_without_reweighting(b):
    n = len(_cat(b, "mdsho_projection")["frame"])
    setall(b, "mdsho_projection", weight=f"{1 / n:.8f}")


def populations_without_reweighting(b):
    ens = _cat(b, "ihm_ensemble_info")["ensemble_id"]
    _put(b, "mdsho_ensemble", {"ensemble_id": list(ens),
                               "weighted_population": ["0.1"] * len(ens)})


def no_global_set(b):
    ens = _cat(b, "ihm_ensemble_info")["ensemble_id"][0]
    sets = _cat(b, "mdsho_mode_set")
    row = sets["ensemble_id"].index(False)
    setv(b, "mdsho_mode_set", row=row, ensemble_id=ens)


def no_origin(b):
    b.find_mmcif_category("_mdsho_mode_origin.").erase()


def weights_sum_2(b):
    setall(b, "mdsho_projection", weight=lambda i, d: f"{2 * float(d['weight'][i]):.8g}")


def populations_over_1(b):
    setall(b, "mdsho_ensemble", weighted_population="0.9")


def eigenvalues_over_total(b):
    setall(b, "mdsho_mode_set", total_variance="0.001")


def frames_reversed(b):
    setv(b, "mdsho_clustering", first_frame="50", last_frame="10")


def clustering_on_rescore(b):
    setv(b, "mdsho_clustering", post_process_id=step_id(b, "rescore"))


def reweighting_on_cluster(b):
    setv(b, "mdsho_reweighting", post_process_id=step_id(b, "cluster"))


def mbar_metrics(b, overlap="0.2", neighbour="0.05", ess="4277.65"):
    setv(b, "mdsho_reweighting", overlap_scalar=overlap, min_neighbour_overlap=neighbour,
         effective_sample_size=ess)


def poor_neighbour_overlap(b):
    mbar_metrics(b, neighbour="0.001")


def few_effective_frames(b):
    mbar_metrics(b, ess="12")


def bad_mddb_accession(b):
    add_db_reference(b, "MDDB", "A007ZX")


def free_text_database(b):
    add_db_reference(b, "MDDB (MDposit)", "MD-A007ZX.1")


def engine_alias(b):
    setv(b, "software", row=md_software_row(b), name="pmemd.cuda")


def ihm_class_disagrees(b):
    setall(b, "ihm_ensemble_info", ensemble_clustering_method="Hierarchical")


def ihm_feature_disagrees(b):
    setall(b, "ihm_ensemble_info", ensemble_clustering_feature="dRMSD")


def negative_temperature(b):
    setv(b, "mdsho_simulation", temperature="-5")


def zero_timestep(b):
    setv(b, "mdsho_simulation", timestep="0")


def noise_over_1(b):
    setv(b, "mdsho_clustering", noise_fraction="1.5")


def overlap_over_1(b):
    mbar_metrics(b, overlap="1.5")


def thermostat_other_undescribed(b):
    setv(b, "mdsho_simulation", thermostat="other", thermostat_details="none")


def force_field_other_undescribed(b):
    sim = _cat(b, "mdsho_simulation")["id"][0]
    _put(b, "mdsho_force_field", {"simulation_id": [sim], "ordinal": ["1"],
                                  "name": ["other"], "details": ["none"]})


def method_other_undescribed(b):
    setv(b, "mdsho_clustering", method="other", method_details=None)


CASES = [
    ("mdsho-solvent-explicit-water", "adk", explicit_no_water),
    ("mdsho-solvent-implicit-model", "adk", implicit_no_model),
    ("mdsho-solvent-implicit-no-water", "remd", implicit_with_water),
    ("mdsho-solvent-explicit-no-implicit", "adk", explicit_with_implicit),
    ("mdsho-solvent-vacuum", "adk", vacuum_with_water),
    ("mdsho-ensemble-pressure", "adk", npt_no_pressure),
    ("mdsho-ensemble-barostat", "adk", nvt_with_barostat),
    ("mdsho-reference-temperature", "adk", remd_no_temperature),
    ("mdsho-weights-need-reweighting", "adk", weights_without_reweighting),
    ("mdsho-populations-need-reweighting", "adk", populations_without_reweighting),
    ("mdsho-projection-global-set", "adk", no_global_set),
    ("mdsho-global-set-origin", "adk", no_origin),
    ("mdsho-weights-sum", "remd", weights_sum_2),
    ("mdsho-populations-sum", "remd", populations_over_1),
    ("mdsho-eigenvalues-total", "adk", eigenvalues_over_total),
    ("mdsho-clustering-frames", "adk", frames_reversed),
    ("mdsho-clustering-step", "remd", clustering_on_rescore),
    ("mdsho-reweighting-step", "remd", reweighting_on_cluster),
    ("mdsho-mbar-neighbour-overlap", "remd", poor_neighbour_overlap),
    ("mdsho-mbar-effective-sample-size", "remd", few_effective_frames),
    ("mdsho-mddb-accession", "remd", bad_mddb_accession),
    ("mdsho-md-database", "remd", free_text_database),
    ("mdsho-md-engine", "remd", engine_alias),
    ("mdsho-ihm-clustering-method-density", "adk", ihm_class_disagrees),
    ("mdsho-range-simulation-temperature", "adk", negative_temperature),
    ("mdsho-range-simulation-timestep", "remd", zero_timestep),
    ("mdsho-range-clustering-noise-fraction", "adk", noise_over_1),
    ("mdsho-range-reweighting-overlap-scalar", "remd", overlap_over_1),
    ("mdsho-other-simulation-thermostat", "adk", thermostat_other_undescribed),
    ("mdsho-other-force-field-name", "adk", force_field_other_undescribed),
    ("mdsho-other-clustering-method", "adk", method_other_undescribed),
]


def _edited(src, tmp_path, fn):
    doc = gemmi.cif.read(str(src))
    fn(doc.sole_block())
    out = tmp_path / f"{fn.__name__}.cif"
    doc.write_file(str(out))
    return out


def _named(messages, rid):
    return [m for m in messages if rid in m]


def test_valid_files_pass(run_rules, bases):
    assert run_rules(bases["adk"]) == []
    # a 0.5 file holds no MBAR quality metrics: the only remark, a warning
    msgs = run_rules(bases["remd"])
    assert len(msgs) == 1 and "mdsho-mbar-quality-reported" in msgs[0]
    assert msgs[0].startswith("WARNING")


@pytest.mark.parametrize("rid, base, fn", CASES, ids=[c[0] for c in CASES])
def test_rule_names_its_violation(run_rules, bases, tmp_path, rid, base, fn):
    assert not _named(run_rules(bases[base]), rid)
    assert _named(run_rules(_edited(bases[base], tmp_path, fn)), rid), rid


def test_every_declarative_rule_has_a_fixture(run_rules):
    """Rules generated per item (ranges, 'other' descriptions, IHM classes) are covered by
    a sample; every hand-written declarative rule has its own case."""
    rules = validate.load_rules()
    covered = {c[0] for c in CASES} | {"mdsho-mbar-quality-reported"}
    generated = ("mdsho-range-", "mdsho-other-", "mdsho-ihm-clustering-")
    hand = {rid for rid, r in rules.rules.items()
            if r.family != "procedural" and not rid.startswith(generated)}
    assert hand <= covered, sorted(hand - covered)


def test_mbar_quality(run_rules, bases, tmp_path):
    assert not run_rules(_edited(bases["remd"], tmp_path, mbar_metrics))
    msgs = run_rules(_edited(bases["remd"], tmp_path, poor_neighbour_overlap))
    assert _named(msgs, "mdsho-mbar-neighbour-overlap")[0].startswith("WARNING")
    # archive: the same finding is a note, not a warning
    msgs = run_rules(_edited(bases["remd"], tmp_path, poor_neighbour_overlap), "archive")
    assert _named(msgs, "mdsho-mbar-neighbour-overlap")[0].startswith("INFO")


def test_ihm_feature_class(run_rules, bases, tmp_path):
    msgs = run_rules(_edited(bases["adk"], tmp_path, ihm_feature_disagrees))
    assert any("mdsho-ihm-clustering-feature" in m for m in msgs)


# ---------------------------------------------------------------- procedural rules

def test_keys_resolve(bases, tmp_path):
    def dangling(b):
        setv(b, "mdsho_mode_vector", atom_id="XX")

    with pytest.raises(validate.MdshoValidationError) as err:
        validate.validate_mdsho(_edited(bases["adk"], tmp_path, dangling))
    assert any("mdsho-keys-resolve" in p for p in err.value.problems)


def test_unit_vectors(bases, tmp_path):
    def stretched(b):
        setall(b, "mdsho_mode_vector", dx=lambda i, d: f"{3 * float(d['dx'][i]):.6g}")

    with pytest.raises(validate.MdshoValidationError) as err:
        validate.validate_mdsho(_edited(bases["adk"], tmp_path, stretched))
    assert any("mdsho-unit-vectors" in p for p in err.value.problems)


def test_validate_reports_rules_checked(bases):
    report = validate.validate_mdsho(bases["adk"])
    if validate.data_rules_available():
        assert report.rules_checked > 70 and report.warnings == []
    else:
        assert report.notes
