"""_mdsho_ keys are python-ihm's: records hold IHM objects, the dumper writes their IDs and the
handlers resolve keys through the reader's ID mappers, so row order and ID values do not
matter and a key that names nothing is an error."""

import numpy as np
import pytest

gemmi = pytest.importorskip("gemmi")

from mdsho.ihm_ext import extension  # noqa: E402
from mdsho.reader import read_mdsho, read_system  # noqa: E402
from mdsho.writer import write_system  # noqa: E402


def _rewrite(src, dst, fn):
    doc = gemmi.cif.read(str(src))
    fn(doc.sole_block())
    doc.write_file(str(dst))
    return dst


def _same_modes(a, b):
    assert a.mode_sets.keys() == b.mode_sets.keys()
    for m in a.mode_sets:
        assert np.array_equal(a.mode_sets[m].atom_indices, b.mode_sets[m].atom_indices)
        assert np.allclose(a.mode_sets[m].eigenvectors, b.mode_sets[m].eigenvectors, atol=1e-6)
    assert np.allclose(a.global_modes.eigenvectors, b.global_modes.eigenvectors, atol=1e-6)
    assert np.allclose(a.global_modes.origin, b.global_modes.origin, atol=1e-3)
    assert np.array_equal(a.projection["model_id"], b.projection["model_id"])


def test_records_hold_ihm_objects(adk_mdsho):
    system = read_system(adk_mdsho[0])
    ext = extension(system)
    sim = ext.simulations[0]
    assert sim.step in list(system._all_protocol_steps())
    assert ext.clusterings[0].post_process in list(system._all_analysis_steps())
    ensembles = list(system.ensembles)
    assert all(ms.ensemble is None or ms.ensemble in ensembles for ms in ext.mode_sets)
    atom = ext.global_mode_set.atoms[0]
    assert atom.asym in system.asym_units and atom.id == "CA"


def test_row_order_does_not_matter(adk_mdsho, tmp_path):
    rng = np.random.default_rng(0)

    def shuffle(b):
        for cat in ("_mdsho_mode_vector.", "_mdsho_mode_origin.", "_mdsho_mode.",
                    "_mdsho_projection."):
            d = b.get_mmcif_category(cat)
            order = rng.permutation(len(next(iter(d.values()))))
            b.set_mmcif_category(cat, {k: [v[i] for i in order] for k, v in d.items()})

    ref = read_mdsho(adk_mdsho[0])
    _same_modes(ref, read_mdsho(_rewrite(adk_mdsho[0], tmp_path / "shuffled.cif", shuffle)))


def test_renumbered_ensembles_resolve(adk_mdsho, tmp_path):
    """Swap the IDs of ensembles 1 and 2 everywhere they appear: every mode set, projection
    row and population still belongs to the same model."""
    swap = {"1": "2", "2": "1"}

    def renumber(b):
        for cat, item in (("_ihm_ensemble_info.", "ensemble_id"),
                          ("_mdsho_mode_set.", "ensemble_id"),
                          ("_mdsho_projection.", "ensemble_id")):
            d = b.get_mmcif_category(cat)
            d[item] = [swap.get(v, v) if isinstance(v, str) else v for v in d[item]]
            b.set_mmcif_category(cat, d)

    ref = read_mdsho(adk_mdsho[0])
    _same_modes(ref, read_mdsho(_rewrite(adk_mdsho[0], tmp_path / "renum.cif", renumber)))


@pytest.mark.parametrize("category, item, value", [
    ("_mdsho_mode_vector.", "seq_id", "9999"),
    ("_mdsho_mode_set.", "ensemble_id", "77"),
    ("_mdsho_clustering.", "post_process_id", "42"),
    ("_mdsho_simulation.", "step_id", "9"),
])
def test_dangling_key_is_an_error(adk_mdsho, tmp_path, category, item, value):
    def dangle(b):
        d = b.get_mmcif_category(category)
        d[item][0] = value
        b.set_mmcif_category(category, d)

    with pytest.raises(ValueError, match="do not resolve|not in"):
        read_mdsho(_rewrite(adk_mdsho[0], tmp_path / "dangling.cif", dangle))


def test_cif_bcif_round_trip(adk_mdsho, tmp_path):
    ref = read_mdsho(adk_mdsho[0])
    bcif = write_system(tmp_path / "adk.bcif", read_system(adk_mdsho[0]))
    via_bcif = read_mdsho(bcif)
    _same_modes(ref, via_bcif)
    assert via_bcif.simulation["engine"] == ref.simulation["engine"]
    assert via_bcif.clustering == ref.clustering
    again = write_system(tmp_path / "again.cif", read_system(bcif))
    _same_modes(ref, read_mdsho(again))


def test_object_not_in_the_system_is_refused(adk_mdsho, tmp_path):
    import ihm.model

    system = read_system(adk_mdsho[0])
    ms = extension(system).mode_sets[-1]
    ms.ensemble = ihm.model.Ensemble(model_group=None, num_models=1)   # never added
    with pytest.raises(ValueError, match="ensemble"):
        write_system(tmp_path / "x.cif", system)
