import numpy as np
import pytest

from mdcif.view import MdcifViewer, pdb_text


@pytest.fixture(scope="module")
def viewer(adk_mdcif_mw):
    """Viewer of the mass-weighted AdK file: 2 models with their own modes, 3 global modes."""
    return MdcifViewer(adk_mdcif_mw[0])


def test_viewer_collects_models(viewer):
    data = viewer.data
    assert viewer.model_ids == [1, 2] == sorted(data.mode_sets)
    for m in viewer.model_ids:
        atoms, xyz = viewer.atoms(m), viewer.coordinates(m)
        assert len(atoms) == len(xyz) > len(data.mode_sets[m].atom_indices)
        assert {atoms[i].name for i in data.mode_sets[m].atom_indices} == {"CA"}


def test_directions_follow_the_residue_mode_atom(viewer):
    ms = viewer.mode_set(1)
    d, own = viewer.directions(1, 2)
    assert np.flatnonzero(own).tolist() == sorted(ms.atom_indices)
    assert np.allclose(d[ms.atom_indices], ms.eigenvectors[1])
    # every other atom moves with its residue's CA
    atoms = viewer.atoms(1)
    ca = {(a.chain, a.resnum): d[i] for i, a in enumerate(atoms) if own[i]}
    assert all(np.allclose(d[i], ca[(a.chain, a.resnum)]) for i, a in enumerate(atoms))


def test_arrows_are_scale_sigma_long(viewer):
    ms = viewer.mode_set(2)
    sigma = np.sqrt(ms.cartesian_variance)     # mass-weighted: not sqrt(eigenvalue)
    assert not np.allclose(sigma ** 2, ms.eigenvalues)
    starts, ends = viewer.arrows(2, 1, scale=2.0, min_length=0.0)
    assert len(starts) == len(ms.atom_indices)
    assert np.allclose(starts, viewer.coordinates(2)[ms.atom_indices])
    assert np.allclose(ends - starts, 2.0 * sigma[0] * ms.eigenvectors[0])
    short = viewer.arrows(2, 1, scale=2.0, min_length=1.0)
    assert np.linalg.norm(short[1] - short[0], axis=1).min() >= 1.0


def test_mode_frames_swing_to_amplitude_sigma(viewer):
    ms = viewer.mode_set(1)
    frames = viewer.mode_frames(1, 1, amplitude=3.0, n_frames=8)
    assert frames.shape == (8, *viewer.coordinates(1).shape)
    assert np.allclose(frames[0], viewer.coordinates(1))
    out = frames[2][ms.atom_indices] - frames[0][ms.atom_indices]       # sin = 1
    assert np.allclose(out, 3.0 * np.sqrt(ms.cartesian_variance[0]) * ms.eigenvectors[0])


def test_global_modes_on_any_model(viewer):
    g = viewer.data.global_modes
    assert viewer.mode_set(2, "global") is g
    d, own = viewer.directions(2, 1, "global")
    assert own.sum() == len(g.atom_indices)
    assert np.isclose(np.linalg.norm(d[own]), 1.0)


def test_bad_requests(viewer):
    with pytest.raises(ValueError, match="no model 3"):
        viewer.atoms(3)
    with pytest.raises(ValueError, match="not in 1..3"):
        viewer.arrows(1, 4)
    with pytest.raises(ValueError, match="scope"):
        viewer.mode_set(1, "local")


def test_pdb_text_columns(viewer):
    gemmi = pytest.importorskip("gemmi")
    atoms, xyz = viewer.atoms(1), viewer.coordinates(1)
    st = gemmi.read_pdb_string(pdb_text(atoms, xyz))
    read = [(a.name, r.name, r.seqid.num, a.pos.tolist()) for r in st[0][0] for a in r]
    assert [(a.name, a.resname, a.resnum) for a in atoms] == [r[:3] for r in read]
    assert np.allclose([r[3] for r in read], xyz, atol=1e-3)


def test_views(viewer):
    py3Dmol = pytest.importorskip("py3Dmol")
    view = viewer.models()
    assert isinstance(view, py3Dmol.view) and view.startjs.count("addModel(") == 2
    view = viewer.models(2)                                    # one model on its own
    assert view.startjs.count("addModel(") == 1 and "model 2" in view.startjs
    assert viewer.color(2) in view.startjs                     # keeps its own colour

    view = viewer.porcupine(1)                                 # one panel per mode
    assert view.viewergrid == (1, 3)
    n_arrows = sum(len(viewer.arrows(1, k)[0]) for k in (1, 2, 3))
    assert view.startjs.count(".addArrow(") == n_arrows
    view = viewer.porcupine(2, mode=2, scope="global", scale=1.0)
    assert view.viewergrid == (1, 1) and "global mode 2" in view.startjs
    assert view.startjs.count(".addArrow(") == len(viewer.arrows(2, 2, "global", 1.0)[0])

    view = viewer.movie(2, mode=[1, 3], n_frames=4)
    assert view.viewergrid == (1, 2) and view.startjs.count(".addModelsAsFrames(") == 2
    assert view.startjs.count("MODEL ") == 2 * 4
