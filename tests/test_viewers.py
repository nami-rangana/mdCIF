"""Viewer-side code: the shared mdsho_data module, the PyMOL plugin, the ChimeraX commands.

The viewers must not import the mdsho package, so they are loaded from their own
directories. The ChimeraX commands run here against minimal stand-ins for the
chimerax modules (ChimeraX itself is not installable with pip): this checks the
command logic, not the ChimeraX API.
"""

import csv
import importlib.util
import os
import sys
import types
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
PYMOL_DIR = ROOT / "viewers" / "pymol-mdsho" / "pymol"
CHIMERAX_SRC = ROOT / "viewers" / "chimerax" / "src"


def _load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def vdata():
    return _load("viewer_mdsho_data", PYMOL_DIR / "mdsho_data.py")


def test_viewer_copies_are_identical():
    a = (PYMOL_DIR / "mdsho_data.py").read_bytes()
    b = (CHIMERAX_SRC / "mdsho_data.py").read_bytes()
    assert a == b, "viewers/*/mdsho_data.py differ: copy one over the other"


def test_tokenizer_handles_quotes_and_text_fields(vdata, tmp_path):
    path = tmp_path / "t.cif"
    path.write_text(
        "data_x\n_mdsho_mode_set.id 1\n_mdsho_mode_set.details\n;two\nlines\n;\n"
        "loop_\n_mdsho_mode.id\n_mdsho_mode.method\n_mdsho_mode.note\n"
        "1 'it''s fine' .\n2 \"a b\" ?   # comment\n3 x 'q'\n"
        "_other.item value\n")
    t = vdata.read_tables(path, ["_mdsho_mode_set", "_mdsho_mode"])
    assert t["_mdsho_mode_set"] == {"id": ["1"], "details": ["two\nlines"]}
    assert t["_mdsho_mode"]["method"] == ["it''s fine", "a b", "x"]
    assert t["_mdsho_mode"]["note"] == [None, None, "q"]
    assert "_other" not in t


def test_viewer_reader_matches_core_reader(vdata, adk_mdsho):
    from mdsho.reader import read_mdsho

    path, summary = adk_mdsho
    core = read_mdsho(path)
    f = vdata.MdshoFile(path)
    assert f.models == list(range(1, summary.n_models + 1))
    g, cg = f.global_set, core.global_modes
    assert np.allclose(g.eigenvalues, cg.eigenvalues, rtol=1e-5)
    assert np.allclose(g.variance_fraction, cg.variance_fraction, rtol=1e-5)
    assert g.scope == "global" and all(f.cluster_set(m).scope == "cluster" for m in core.mode_sets)
    assert np.allclose(g.vectors, cg.eigenvectors, atol=1e-5)
    assert np.allclose(g.origin, cg.origin, atol=1e-3)
    for m, ms in core.mode_sets.items():
        vs = f.cluster_set(m)
        assert np.allclose(vs.vectors, ms.eigenvectors, atol=1e-5)
        assert len(vs.keys) == len(ms.atom_indices) and {k[2] for k in vs.keys} == {"CA"}
    assert np.array_equal(f.projection["model"], core.projection["model_id"])
    assert np.allclose(f.projection["coords"], core.projection["coords"], atol=1e-3)
    assert "global set" in f.summary()


def test_displacements_mode_frames_and_arrows(vdata, adk_mdsho):
    f = vdata.MdshoFile(adk_mdsho[0])
    ms = f.cluster_set(1)
    keys = f.model_keys[1]
    d, own = vdata.displacements(keys, ms, 1)
    assert own.sum() == len(ms.keys)
    # side-chain atoms move with their residue's CA
    res = {}
    for k, v in zip(keys, d, strict=True):
        res.setdefault(k[:2], []).append(v)
    assert all(np.allclose(vs, vs[0]) for vs in res.values())
    xyz = np.random.default_rng(0).normal(size=(len(keys), 3))
    frames = vdata.mode_frames(xyz, keys, ms, 1, amplitude=2.0, n_frames=20)
    assert frames.shape == (20, len(keys), 3) and np.allclose(frames[0], xyz)
    peak = np.abs(frames - xyz).max()
    assert ms.sigma(1) == pytest.approx(np.sqrt(ms.eigenvalues[0]))   # PCA: sqrt(lambda)
    assert peak == pytest.approx(2.0 * ms.sigma(1) * np.abs(d).max(), rel=0.05)
    starts, ends = vdata.arrows(xyz, keys, ms, 1, scale=3.0, min_length=0.0)
    assert len(starts) == len(ms.keys)
    lengths = np.linalg.norm(ends - starts, axis=1)
    assert np.sqrt((lengths ** 2).sum()) == pytest.approx(3.0 * ms.sigma(1))
    va, na, ta = vdata.arrow_mesh(starts[:5], ends[:5], sides=8)
    assert va.shape == na.shape and ta.max() < len(va)
    assert np.allclose(np.linalg.norm(na, axis=1), 1.0, atol=1e-5)
    with pytest.raises(ValueError):
        vdata.displacements(keys, ms, ms.n_modes + 1)



def test_mass_weighted_modes_are_drawn_in_angstrom(vdata, adk_mdsho_mw):
    """Quasi-harmonic sets: arrows in A from the eigenvalue and the elements' masses."""
    from mdsho.reader import read_mdsho

    f = vdata.MdshoFile(adk_mdsho_mw[0])
    ms = f.cluster_set(1)
    assert ms.mass_weighted and not f.global_set.mass_weighted
    core = read_mdsho(adk_mdsho_mw[0]).mode_sets[1]
    assert np.allclose(ms.cartesian_variance, core.cartesian_variance, rtol=1e-6)
    assert "amu A^2" in ms.summary()
    keys = f.model_keys[1]
    xyz = np.zeros((len(keys), 3))
    starts, ends = vdata.arrows(xyz, keys, ms, 1, scale=3.0, min_length=0.0)
    rms = np.sqrt((np.linalg.norm(ends - starts, axis=1) ** 2).sum())
    assert rms == pytest.approx(3.0 * np.sqrt(ms.cartesian_variance[0]), rel=1e-5)
    assert rms == pytest.approx(3.0 * np.sqrt(ms.eigenvalues[0] / 12.011), rel=1e-5)  # CA only
    ms.cartesian_variance[:] = np.nan          # as for an element without a standard mass
    with pytest.raises(ValueError, match="standard mass"):
        vdata.arrows(xyz, keys, ms, 1)


def test_morph_frames(vdata):
    a, b = np.zeros((4, 3)), np.ones((4, 3))
    frames = vdata.morph_frames([a, b], steps=4)
    assert frames.shape == (8, 4, 3) and np.allclose(frames[2], 0.5)
    assert vdata.morph_frames([a, b], steps=4, wrap=False).shape == (5, 4, 3)


def test_measure(vdata):
    distances = pytest.importorskip("MDAnalysis.lib.distances")
    assert vdata.measure([[[0, 0, 0], [3, 4, 0]]], "distance") == pytest.approx([5.0])
    assert vdata.measure([[[1, 0, 0], [0, 0, 0], [0, 2, 0]]], "angle") == pytest.approx([90.0])
    assert vdata.measure([[[1, 0, 0], [0, 0, 0], [-1, 0, 0]]], "angle") == pytest.approx([180.0])
    p = np.random.default_rng(2).normal(size=(50, 4, 3))
    ref = np.degrees(distances.calc_dihedrals(*(p[:, i] for i in range(4))))   # IUPAC sign
    one_by_one = np.array([vdata.measure(f[None], "dihedral")[0] for f in p])
    np.testing.assert_allclose(one_by_one, ref, atol=1e-3)        # MDAnalysis: float32
    ref_angle = np.degrees(distances.calc_angles(*(p[:, i] for i in range(3))))
    np.testing.assert_allclose(vdata.measure(p[:, :3], "angle"), ref_angle, atol=1e-3)
    # a dihedral swinging across 180: unwrapped along the frames, frame 1 in (-180, 180]
    t = np.radians(np.arange(150, 260, 10))
    sweep = np.zeros((len(t), 4, 3))
    sweep[:, 0], sweep[:, 2] = (1, 0, 0), (0, 0, 1)
    sweep[:, 3] = np.column_stack([np.cos(t), np.sin(t), np.ones_like(t)])
    d = vdata.measure(sweep, "dihedral")
    assert d[0] == pytest.approx(150) and np.allclose(np.diff(d), 10)    # 150 ... 250
    wrapped = np.degrees(distances.calc_dihedrals(*sweep.transpose(1, 0, 2)))   # -180 ... 180
    assert np.abs(np.diff(wrapped)).max() > 300
    np.testing.assert_allclose(180 - (180 - d) % 360, wrapped, atol=1e-3)
    flat = [[[1, 0, 0], [0, 0, 0], [0, 0, 1], [-1, 0, 1]]]       # trans: +180, never -180
    assert vdata.measure(flat, "dihedral")[0] == 180.0
    with pytest.raises(ValueError, match="unknown"):
        vdata.measure(p, "torsion")
    with pytest.raises(ValueError, match="needs points"):
        vdata.measure(p[:, :3], "dihedral")


# --------------------------------------------------------------------------- PyMOL

@pytest.fixture(scope="module")
def pymol_plugin():
    """viewers/pymol-mdsho loaded by file as the package mdsho_pymol (as PyMOL loads an
    installed plugin: the folder's name is not a Python name)."""
    pytest.importorskip("pymol")
    spec = importlib.util.spec_from_file_location("mdsho_pymol", PYMOL_DIR / "__init__.py")
    mdsho_pymol = importlib.util.module_from_spec(spec)
    sys.modules["mdsho_pymol"] = mdsho_pymol
    spec.loader.exec_module(mdsho_pymol)
    from pymol import cmd

    mdsho_pymol.__init_plugin__()
    yield mdsho_pymol, cmd
    cmd.reinitialize()


@pytest.fixture()
def pm(pymol_plugin):
    """The PyMOL plugin on an empty scene (no objects, no plots)."""
    from mdsho_pymol import plot as pplot

    mp, cmd = pymol_plugin
    cmd.reinitialize()
    pplot._PLOTS.clear()
    yield mp, cmd
    cmd.mstop()


def _sel(obj, key):
    """A PyMOL selection of one atom by its (chain, resi, name) key."""
    chain, resi, name = key
    return f"/{obj}//{chain}/{resi}/{name}"


def test_pymol_plugin_commands(pm, adk_mdsho):
    """Each model is an object in a group; the old calls on the group still work."""
    from pymol import CmdException

    mp, cmd = pm
    path, summary = adk_mdsho
    n = summary.n_models
    objects = mp.mdsho_load(str(path), "adk", quiet=1)
    assert objects == [f"adk_m{m}" for m in range(1, n + 1)]
    assert cmd.get_type("adk") == "object:group"
    assert all(cmd.count_states(o) == 1 for o in objects)
    morph = mp.mdsho_morph("adk", steps=3, quiet=1)
    assert morph == "adk_morph" and cmd.count_states(morph) == 3 * n
    anim = mp.mdsho_animate("adk", model=2, mode=1, amplitude=2.0, frames=8, quiet=1)
    assert anim == "adk_m2_mode1" and cmd.count_states(anim) == 8
    moved = cmd.get_coords(anim, state=3) - cmd.get_coords("adk_m2", state=1)
    assert np.abs(moved).max() > 0.1
    assert "adk_m2" not in cmd.get_names("objects", enabled_only=1)     # the model is hidden
    g = mp.mdsho_animate("adk", model=1, mode=2, frames=6, scope="global", quiet=1)
    assert g == "adk_m1_global2" and cmd.count_states(g) == 6
    porc = mp.mdsho_porcupine("adk", model=1, mode=1, quiet=1)
    assert porc == "adk_m1_mode1_porcupine" and porc in cmd.get_names("objects")
    assert mp.mdsho_porcupine("adk_m2", mode=2, quiet=1) == "adk_m2_mode2_porcupine"
    with pytest.raises(CmdException, match="scope must be"):
        mp.mdsho_animate("adk", scope="sideways")
    with pytest.raises(CmdException, match="frames must be at least 3"):
        mp.mdsho_animate("adk_m1", frames=2)
    with pytest.raises(CmdException, match="has no model 99"):
        mp.mdsho_animate("adk", model=99)
    with pytest.raises(CmdException, match="no object"):
        mp.mdsho_porcupine("nothing_here")
    with pytest.raises(CmdException, match="need at least two models"):
        mp.mdsho_morph("adk_m1")


def test_pymol_load_hook(pm, adk_mdsho, adk_reference):
    """'load' of an MDShO file makes the group and its objects; plain mmCIF loads as before."""
    from mdsho_pymol import attach

    _, cmd = pm
    path, summary = adk_mdsho
    cmd.load(str(path))
    name = path.stem
    assert cmd.get_type(name) == "object:group"
    e = attach.entry(f"{name}_m1")
    assert e.model == 1 and e.group == name and e.data.models == list(
        range(1, summary.n_models + 1))
    cmd.load(str(adk_reference))
    assert cmd.get_type(adk_reference.stem) == "object:molecule"
    assert attach.entry(adk_reference.stem) is None
    assert attach.is_hooked()


def test_pymol_animate_retune_and_arrows(pm, adk_mdsho):
    """Animate frames and porcupine arrows are those of mdsho_data; a copy is retuned in
    place."""
    from mdsho_pymol import attach
    from mdsho_pymol import commands as c
    from mdsho_pymol import mdsho_data as md
    from pymol import CmdException

    mp, cmd = pm
    mp.mdsho_load(str(adk_mdsho[0]), "adk", quiet=1)
    model = attach.entry("adk_m1")
    keys, xyz = c._keys("adk_m1"), cmd.get_coords("adk_m1", 1)
    ms = model.data.cluster_set(1)
    name = mp.mdsho_animate("adk_m1", mode=1, amplitude=2.0, frames=10, quiet=1)
    got = np.array([cmd.get_coords(name, k) for k in range(1, 11)])
    np.testing.assert_allclose(got, md.mode_frames(xyz, keys, ms, 1, 2.0, 10), atol=2e-3)
    copy = attach.entry(name)
    assert (copy.copy, copy.mode, copy.scope, copy.amplitude, copy.source) == (
        True, 1, "cluster", 2.0, "adk_m1")
    assert c.retune_animation(copy, mode=2, frames=12) is copy
    assert copy.name == "adk_m1_mode2" and cmd.count_states(copy.name) == 12
    got = np.array([cmd.get_coords(copy.name, k) for k in range(1, 13)])
    np.testing.assert_allclose(got, md.mode_frames(xyz, keys, ms, 2, 2.0, 12), atol=2e-3)
    cgo, n, n_short, _ = c.porcupine_cgo(model, 1, 3.0, "cluster", 0.5, 0.15)
    starts, ends = md.arrows(xyz, keys, ms, 1, 3.0, 0.5)
    assert n == len(starts) and n + n_short == len(ms.keys)
    arrows = np.array(cgo, float).reshape(n, 31)        # a cylinder (14) and a cone (17) each
    np.testing.assert_allclose(arrows[:, 1:4], starts, atol=1e-4)
    np.testing.assert_allclose(arrows[:, 18:21], ends, atol=1e-4)
    on_copy = c.porcupine_cgo(copy, 1, 3.0, "cluster", 0.5, 0.15)[0]    # from its state 1
    np.testing.assert_allclose(on_copy, cgo, atol=2e-3)
    with pytest.raises(CmdException, match="radius must be positive"):
        mp.mdsho_porcupine("adk_m1", radius=0)
    with pytest.raises(CmdException, match="no arrows to draw"):
        mp.mdsho_porcupine("adk_m1", min_length=1000)
    assert c._rgb("0x228b22") == pytest.approx((34 / 255, 139 / 255, 34 / 255))
    assert c._rgb("#228b22") == c._rgb((34, 139, 34))
    assert c.porcupine_command("adk_m1", 2, 2.0, (34, 139, 34)) == (
        "mdsho_porcupine adk_m1, mode=2, scale=2, color=0x228b22, scope=cluster, "
        "min_length=0.5, radius=0.15")


def test_pymol_plot(pm, adk_mdsho, tmp_path):
    """mdsho_plot: values equal PyMOL's own measurements at every frame; panels, reuse, files."""
    from mdsho_pymol import attach
    from mdsho_pymol import commands as c
    from mdsho_pymol.plot import plots
    from pymol import CmdException

    mp, cmd = pm
    mp.mdsho_load(str(adk_mdsho[0]), "adk", quiet=1)
    ca = [k for k in c._keys("adk_m1") if k[2] == "CA"]
    a, b, d, f = ca[10], ca[60], ca[11], ca[12]
    values = mp.mdsho_plot("distance", _sel("adk_m1", a), _sel("adk_m1", b), quiet=1)
    plot = plots()[-1]
    copy = plot.entry
    assert copy.name == "adk_m1_mode1" and copy.made == "plot" and plot.source.name == "adk_m1"
    ref = [cmd.get_distance(_sel(copy.name, a), _sel(copy.name, b), state=k) for k in range(1, 31)]
    np.testing.assert_allclose(values, ref, atol=1e-4)
    angle = mp.mdsho_plot("angle", _sel(copy.name, a), _sel(copy.name, d), _sel(copy.name, f),
                          quiet=1)
    ref = [cmd.get_angle(_sel(copy.name, a), _sel(copy.name, d), _sel(copy.name, f), state=k)
           for k in range(1, 31)]
    np.testing.assert_allclose(angle, ref, atol=1e-3)
    four = [_sel(copy.name, k) for k in (a, d, f, ca[13])]
    dihedral = mp.mdsho_plot("dihedral", *four, quiet=1)
    ref = [cmd.get_dihedral(*four, state=k) for k in range(1, 31)]
    np.testing.assert_allclose((np.array(dihedral) - ref + 180) % 360 - 180, 0, atol=1e-3)
    assert plots() == [plot] and plot.kinds == ["distance", "angle", "dihedral"]
    mp.mdsho_plot("distance", _sel("adk_m1", b), _sel("adk_m1", a), quiet=1)  # reversed: same
    assert len(plot.series) == 3 and plots() == [plot]
    csv_path, png_path = tmp_path / "p.csv", tmp_path / "p.png"
    mp.mdsho_plot("distance", _sel(copy.name, a), _sel(copy.name, b), save_data=str(csv_path),
                  quiet=1)
    lines = csv_path.read_text().splitlines()
    assert lines[0] == f"# mdsho plot (mdsho_pymol {mp.__version__})"
    assert "PyMOL's get_dihedral" in lines[8] and lines[9].startswith("frame,")
    assert len(lines) == 10 + 30
    if importlib.util.find_spec("matplotlib") is not None:
        mp.mdsho_plot("distance", _sel(copy.name, a), _sel(copy.name, b), save_image=str(png_path),
                      quiet=1)
        assert png_path.stat().st_size > 1000
    new = mp.mdsho_plot("distance", _sel("adk_m1", a), _sel("adk_m1", b), new=1, quiet=1)
    assert len(plots()) == 2 and plots()[-1].entry.name == "adk_m1_mode1_2"
    np.testing.assert_allclose(new, values)
    mp.mdsho_plot("distance", _sel("adk_m1", a), _sel("adk_m1", b), mode=2, quiet=1)
    assert plots()[-1].entry.name == "adk_m1_mode2" and len(plots()) == 3
    sele = f"{_sel('adk_m1', a)} or {_sel('adk_m1', b)}"           # one selection of 2 atoms
    assert mp.mdsho_plot("distance", sele, mode=1, quiet=1) == pytest.approx(values)
    with pytest.raises(CmdException, match="needs 3 atoms"):
        mp.mdsho_plot("angle", _sel("adk_m1", a), _sel("adk_m1", b))
    with pytest.raises(CmdException, match="must be in one object"):
        mp.mdsho_plot("distance", _sel("adk_m1", a), _sel("adk_m2", b))
    with pytest.raises(CmdException, match="selects 0 atoms"):
        mp.mdsho_plot("distance", _sel("adk_m1", a), "/adk_m1//Z/9999/CA")
    with pytest.raises(CmdException, match="save_image"):
        mp.mdsho_plot("distance", _sel("adk_m1", a), _sel("adk_m1", b), save_image="x.gif")
    assert attach.entry("adk_m1_mode1").made == "plot"


def test_pymol_plot_reanimate(pm, adk_mdsho):
    """Another setting animates anew and measures again; the plot's own copy is deleted."""
    from mdsho_pymol import attach
    from mdsho_pymol import commands as c

    mp, cmd = pm
    mp.mdsho_load(str(adk_mdsho[0]), "adk", quiet=1)
    ca = [k for k in c._keys("adk_m1") if k[2] == "CA"]
    plot = c.plot_for(attach.entry("adk_m1"))
    c.add_series(plot, [ca[10], ca[60]], quiet=1)
    first, old = plot.series[0].values.copy(), plot.entry
    copy = c.reanimate(plot, amplitude=1.0)
    assert plot.entry is copy and plot.amplitude == 1.0 and not old.alive
    assert np.ptp(plot.series[0].values) < np.ptp(first)
    copy2 = c.reanimate(plot, model=2, frames=12)
    assert copy2.model == 2 and plot.n_frames == 12 and len(plot.series[0].values) == 12
    assert plot.source.name == "adk_m2" and not copy.alive


def test_pymol_session_round_trip(pm, adk_mdsho, tmp_path):
    """A .pse keeps the MDShO data of models and copies; a file that is gone is reported."""
    import shutil

    from mdsho_pymol import attach
    from pymol import CmdException

    mp, cmd = pm
    moved = tmp_path / "adk.cif"
    shutil.copy(adk_mdsho[0], moved)
    mp.mdsho_load(str(moved), "adk", quiet=1)
    anim = mp.mdsho_animate("adk_m1", mode=2, amplitude=1.5, frames=6, quiet=1)
    session = tmp_path / "s.pse"
    cmd.save(str(session))
    cmd.reinitialize()
    assert attach.entries() == []
    cmd.load(str(session))
    copy = attach.entry(anim)
    assert (copy.copy, copy.model, copy.mode, copy.amplitude) == (True, 1, 2, 1.5)
    assert attach.entry("adk_m2").model == 2
    assert mp.mdsho_porcupine(anim, mode=1, quiet=1) == f"{anim}_mode1_porcupine"
    cmd.reinitialize()
    moved.unlink()
    cmd.load(str(session))
    with pytest.raises(CmdException, match="is gone"):
        mp.mdsho_porcupine("adk_m1")


def test_pymol_movie(pm, adk_mdsho, tmp_path):
    """mdsho_movie: one GIF frame per state of the copy (ray-traced without the GUI)."""
    from pymol import CmdException

    image = pytest.importorskip("PIL.Image")
    mp, cmd = pm
    mp.mdsho_load(str(adk_mdsho[0]), "adk", quiet=1)
    anim = mp.mdsho_animate("adk_m1", frames=5, quiet=1)
    gif = mp.mdsho_movie(str(tmp_path / "m.gif"), anim, width=80, height=60, quiet=1)
    with image.open(gif) as im:
        assert im.n_frames == 5 and im.size == (80, 60)
    with pytest.raises(CmdException, match="a movie must be"):
        mp.mdsho_movie(str(tmp_path / "m.avi"), anim)


@pytest.fixture
def deps():
    """The PyMOL plugin's deps.py on its own (no PyMOL needed), with a fresh state."""
    path = PYMOL_DIR / "deps.py"
    if not path.exists():       # added in c12f69d, left out when the gui branch was merged
        pytest.skip("viewers/pymol-mdsho/pymol/deps.py is not in the plugin")
    return _load("mdsho_pymol_deps", path)


def test_pymol_deps_python_and_pip_command(deps, monkeypatch):
    """PyMOL's Python: sys.executable when it is a Python, else found in sys.prefix (PyMOL's own
    program); pip keeps the numpy PyMOL has and installs wheels only."""
    from importlib.metadata import version

    exe = deps.python_exe()
    assert exe and deps._probe(exe) is None                     # this Python, with pip
    monkeypatch.setattr(sys, "executable", os.path.join(sys.prefix, "PyMOLWin.exe"))
    found = deps.python_exe()
    assert found and found != sys.executable and deps._probe(found) is None
    args = deps.pip_command(found)
    assert args[:4] == [found, "-m", "pip", "install"]
    assert "--only-binary=:all:" in args and "matplotlib" in args
    assert f"numpy=={version('numpy')}" in args
    assert deps.hint() == f"{deps._quoted(found)} -m pip install matplotlib"


def test_pymol_deps_install(deps, monkeypatch):
    """install(): pip's main lines go to the log, success imports matplotlib, a failure says
    pip's error and how to install by hand. Nothing is downloaded (pip is stubbed)."""
    pytest.importorskip("matplotlib")
    runs, logged = [], []

    def pip(result):
        def stream(args, log):
            runs.append(args)
            log("   Successfully installed matplotlib")
            return result
        return stream

    monkeypatch.setattr(deps, "available", lambda: bool(runs))   # missing until pip ran
    monkeypatch.setattr(deps, "_stream", pip((0, [])))
    ok, message = deps.install(log=logged.append)
    assert ok and len(runs) == 1 and runs[0][1:4] == ["-m", "pip", "install"]
    assert logged == ["   Successfully installed matplotlib"]
    assert message.startswith("matplotlib ") and " installed" in message
    assert deps._state["status"] == "done" and deps.status().startswith("matplotlib ")

    runs.clear()
    monkeypatch.setattr(deps, "_stream", pip((1, [
        "Collecting matplotlib", "ERROR: No matching distribution found for matplotlib"])))
    ok, message = deps.install(log=logged.append)
    assert not ok and "No matching distribution" in message
    assert deps._state["status"] == "failed"
    assert deps.hint() in deps.failure_text(message) and deps.hint() in deps.missing_text()


def test_pymol_deps_system_python(deps, monkeypatch, tmp_path):
    """A Python owned by the system's package manager (PEP 668): no pip, the package manager's
    command instead."""
    (tmp_path / "EXTERNALLY-MANAGED").write_text("[externally-managed]\n")
    monkeypatch.setattr(sys, "base_prefix", sys.prefix)
    monkeypatch.setattr(deps.sysconfig, "get_paths", lambda: {"stdlib": str(tmp_path)})
    monkeypatch.setattr(deps.shutil, "which", lambda t: "/usr/bin/apt" if t == "apt" else None)
    monkeypatch.setattr(deps, "available", lambda: False)
    monkeypatch.setattr(deps, "_stream", lambda *a: pytest.fail("pip must not run"))
    assert deps.externally_managed()
    assert deps.hint() == "sudo apt install python3-matplotlib"
    ok, message = deps.install()
    assert not ok and "sudo apt install python3-matplotlib" in message
    assert deps._state["status"] == "system"


def test_pymol_windows_offscreen(pm, adk_mdsho, tmp_path, monkeypatch):
    """The three windows without a screen: arrows drawn, kept and cleared; a copy retuned in
    place, or made anew when a plot measures on it; typed atoms; a click's frame."""
    pytest.importorskip("matplotlib")
    monkeypatch.setenv("QT_QPA_PLATFORM", "offscreen")
    qt = pytest.importorskip("pymol.Qt")
    app = qt.QtWidgets.QApplication.instance() or qt.QtWidgets.QApplication([])

    from mdsho_pymol import commands as c
    from mdsho_pymol.porcupine_tool import MdshoPorcupine

    def spin():
        for _ in range(5):
            app.processEvents()

    mp, cmd = pm
    mp.mdsho_load(str(adk_mdsho[0]), "adk", quiet=1)
    p = MdshoPorcupine()
    spin()
    assert p.entry.name == "adk_m1" and p.live == {1: "adk_m1_mode1_porcupine"}
    p.tick(2, True)
    spin()
    assert sorted(p.live) == [1, 2] and p.drawn[2][0] > 0
    p.keep()
    p.set_settings(radius=0.3)
    spin()
    assert p.live[1] == "adk_m1_mode1_porcupine_2" and "adk_m1_mode1_porcupine" in cmd.get_names()
    p.clear()
    assert "adk_m1_mode1_porcupine_2" not in cmd.get_names()
    a = p.animate_mode()                                # the Animate window, on mode 1
    spin()
    assert a.copy.name == "adk_m1_mode1" and a.copy.made == c.ANIMATE_MADE
    a.set_settings(mode=2, frames=12)
    assert a.copy.name == "adk_m1_mode2" and cmd.count_states("adk_m1_mode2") == 12
    a.go_to_frame(5)
    assert cmd.get_frame() == 5 and not c.playing()
    host = a.plot_geometry()
    tab = host.geometry
    ca = [k for k in c._keys("adk_m1") if k[2] == "CA"]
    tab.add_text(f"{ca[10][1]}CA", f"{ca[60][1]}CA")
    assert tab.plot.entry is a.copy and len(tab.plot.series) == 1
    tab.go_to_frame(4)
    assert cmd.get_frame() == 4 and tab.info.text().startswith("frame 4 / 12")
    tab.save_plot(str(tmp_path / "w.png"))
    assert (tmp_path / "w.png").stat().st_size > 1000
    old = a.copy
    a.set_settings(amplitude=1.0)                       # the plot measures on the copy: new one
    assert a.copy.name == "adk_m1_mode2_2" and old.alive and tab.plot.entry is old
    for window in (p, a, host):
        window.delete()
    spin()


# --------------------------------------------------------------------------- ChimeraX

class _Residues:
    def __init__(self, keys):
        self.chain_ids = [k[0] for k in keys]
        self.numbers = [int(k[1]) for k in keys]


class _Atoms:
    def __init__(self, keys, coords):
        self.names = [k[2] for k in keys]
        self.residues = _Residues(keys)
        self.coords = coords
        self.coord_indices = np.arange(len(keys))

    def __len__(self):
        return len(self.names)


class _Picked:
    """What AtomsArg gives a command: atoms in the order typed and their structures."""

    def __init__(self, *pairs):                 # (structure, key) pairs
        keys = [k for _, k in pairs]
        self.names = [k[2] for k in keys]
        self.residues = _Residues(keys)
        self.unique_structures = list(dict.fromkeys(s for s, _ in pairs))

    def __len__(self):
        return len(self.names)


def _pick(structure, *indices):
    return _Picked(*[(structure, structure.keys[i]) for i in indices])


class _Model:
    _next = [1]

    def __init__(self, name=""):
        self.name, self.children, self.display, self.parent = name, [], True, None
        self.deleted = False
        self.id = (_Model._next[0],)
        self.scene_position = object()          # stand-in for a Place
        _Model._next[0] += 1

    @property
    def id_string(self):
        return ".".join(map(str, self.id))

    @property
    def visible(self):
        return self.display

    def all_models(self):
        out = [self]
        for c in self.children:
            out.extend(c.all_models())
        return out

    def child_models(self):
        return list(self.children)

    def add(self, models):
        for k, m in enumerate(models, start=len(self.children) + 1):
            m.parent, m.id = self, self.id + (k,)
        self.children.extend(models)


class _Structure(_Model):
    registered = []                             # AtomicStructure.register_attr calls

    def __init__(self, keys, coords, name="s", filename=None):
        super().__init__(name)
        self.keys, self.atoms, self.coordsets = keys, _Atoms(keys, coords), None
        self.filename, self.active_coordset_id = filename, 1

    @classmethod
    def register_attr(cls, session, name, registrant, attr_type=None):
        cls.registered.append((name, registrant, attr_type))

    def copy(self, name):
        c = _Structure(self.keys, self.atoms.coords.copy(), name)
        c.atoms.coord_indices = self.atoms.coord_indices.copy()
        return c

    def add_coordsets(self, xyz, replace=False):
        assert xyz.shape[1] == len(self.atoms)              # as ChimeraX checks
        self.coordsets = xyz

    def remove_coordsets(self):
        self.coordsets = None

    def add_coordset(self, cs_id, xyz):
        assert cs_id == self.num_coordsets + (self.coordsets is not None)
        self.coordsets = xyz[None] if self.coordsets is None else np.concatenate(
            [self.coordsets, xyz[None]])

    @property
    def num_coordsets(self):
        return 1 if self.coordsets is None else len(self.coordsets)

    @property
    def coordset_ids(self):
        return list(range(1, self.num_coordsets + 1))

    def coordset(self, cs_id):
        xyz = self.atoms.coords if self.coordsets is None else self.coordsets[cs_id - 1]
        return types.SimpleNamespace(xyzs=xyz)


class _Surface(_Model):
    SESSION_SAVE_DRAWING = False                # as ChimeraX's Model: geometry not in sessions

    def __init__(self, name, session):
        super().__init__(name)

    def set_geometry(self, va, na, ta):
        self.geometry = (va, na, ta)


@pytest.fixture()
def chimerax_cmd(monkeypatch):
    """Import viewers/chimerax/src/cmd.py against stand-in chimerax modules."""
    ran = []

    class UserError(Exception):
        pass

    commands = types.ModuleType("chimerax.core.commands")
    for n in ("BoolArg", "ColorArg", "FloatArg", "IntArg", "OpenFileNameArg", "SaveFileNameArg"):
        setattr(commands, n, n)
    commands.log_equivalent_command = lambda session, text: session.logger.commands.append(text)
    commands.CmdDesc = lambda **kw: kw
    commands.EnumOf = lambda values: ("EnumOf", tuple(values))
    commands.FileNameArg = types.SimpleNamespace(unparse=lambda path: f"<{path}>")
    commands.StringArg = types.SimpleNamespace(unparse=lambda text: f'"{text}"')
    commands.run = lambda session, text, log=True: (ran.append(text), session.run(text))[1]
    modules = {
        "chimerax": types.ModuleType("chimerax"),
        "chimerax.core": types.ModuleType("chimerax.core"),
        "chimerax.core.commands": commands,
        "chimerax.core.errors": types.ModuleType("chimerax.core.errors"),
        "chimerax.core.models": types.ModuleType("chimerax.core.models"),
        "chimerax.core.toolshed": types.ModuleType("chimerax.core.toolshed"),
        "chimerax.core.triggerset": types.ModuleType("chimerax.core.triggerset"),
        "chimerax.atomic": types.ModuleType("chimerax.atomic"),
    }
    modules["chimerax.core.errors"].UserError = UserError
    modules["chimerax.core.models"].Surface = _Surface
    modules["chimerax.core.models"].ADD_MODELS = "add models"
    toolshed = types.SimpleNamespace(triggers=_Triggers())
    modules["chimerax.core.toolshed"].BundleAPI = object
    modules["chimerax.core.toolshed"].TOOLSHED_BUNDLE_UNINSTALLED = "bundle uninstalled"
    modules["chimerax.core.toolshed"].get_toolshed = lambda: toolshed
    modules["chimerax.core.triggerset"].DEREGISTER = _DEREGISTER
    modules["chimerax.atomic"].AtomicStructure = _Structure
    modules["chimerax.atomic"].AtomicStructureArg = "AtomicStructureArg"
    modules["chimerax.atomic"].AtomicStructuresArg = "AtomicStructuresArg"
    modules["chimerax.atomic"].AtomsArg = "AtomsArg"
    for k, v in modules.items():
        monkeypatch.setitem(sys.modules, k, v)
    pkg = types.ModuleType("mdsho_chimerax")
    pkg.__path__ = [str(CHIMERAX_SRC)]
    monkeypatch.setitem(sys.modules, "mdsho_chimerax", pkg)
    for sub in ("__init__", "mdsho_data", "attach", "plot", "cmd", "menu"):
        name = "mdsho_chimerax" if sub == "__init__" else f"mdsho_chimerax.{sub}"
        spec = importlib.util.spec_from_file_location(name, CHIMERAX_SRC / f"{sub}.py")
        module = importlib.util.module_from_spec(spec)
        monkeypatch.setitem(sys.modules, name, module)
        spec.loader.exec_module(module)
        if sub == "__init__":
            pkg = module
    return sys.modules["mdsho_chimerax.cmd"], ran, UserError


class _Logger:
    def __init__(self):
        self.lines, self.commands = [], []      # commands: log_equivalent_command

    def info(self, text, **kw):
        self.lines.append(text)

    warning = info


_DEREGISTER = "delete handler"                  # chimerax.core.triggerset.DEREGISTER


class _Triggers:
    def __init__(self):
        self.handlers = {}

    def add_handler(self, name, func):
        handler = (name, func)
        self.handlers.setdefault(name, []).append(handler)
        return handler

    def remove_handler(self, handler):
        self.handlers[handler[0]].remove(handler)

    def activate_trigger(self, name, data):
        for handler in list(self.handlers.get(name, [])):
            if handler[1](name, data) == _DEREGISTER:
                self.remove_handler(handler)


class _Session:
    """Stand-in session: ``open`` makes one structure per model of the file (random
    coordinates) under a group model and fires "add models", as ChimeraX's mmCIF reader does."""

    def __init__(self, vdata, seed=1, bundle_init=True):
        self.logger, self.models_added, self.triggers = _Logger(), [], _Triggers()
        self.models = types.SimpleNamespace(add=self.add_models, list=self.list_models,
                                            close=self.close_models)
        self.ui = types.SimpleNamespace(is_gui=False)
        self._vdata, self._rng = vdata, np.random.default_rng(seed)
        if bundle_init:
            sys.modules["mdsho_chimerax"].bundle_api.initialize(self, None)

    def add_models(self, models):
        self.models_added.extend(models)
        self.triggers.activate_trigger("add models", [a for m in models for a in m.all_models()])

    def list_models(self, type=None):
        found = [a for m in self.models_added for a in m.all_models() if not a.deleted]
        return [m for m in found if type is None or isinstance(m, type)]

    def close_models(self, models):
        for m in models:
            for a in m.all_models():
                a.deleted = True

    def structures_for(self, path, n=None):
        f = self._vdata.MdshoFile(path)
        models = f.models if n is None else f.models[:n]
        return [_Structure(f.model_keys[m], self._rng.normal(size=(len(f.model_keys[m]), 3)),
                           name=Path(path).name, filename=str(path)) for m in models]

    def open_file(self, path, n=None):
        """Plain 'open FILE'; ``n`` structures instead of one per model."""
        structures = self.structures_for(path, n)
        group = _Model(f"{Path(path).name} group")
        group.add(structures)
        self.add_models([group])
        return structures

    def run(self, text):
        if text.startswith("open <"):
            return self.open_file(text[len("open <"):text.index(">")])
        return None


def _open_standins(cmd, vdata, path, seed=1, bundle_init=True):
    """``mdsho open`` on stand-in structures."""
    session = _Session(vdata, seed, bundle_init)
    return vdata.MdshoFile(path), session, cmd.mdsho_open(session, str(path))


def _summaries(session, path):
    return [line for line in session.logger.lines if line.startswith(f"{path}: ")]


def test_chimerax_commands(chimerax_cmd, vdata, adk_mdsho):
    cmd, ran, UserError = chimerax_cmd
    path = adk_mdsho[0]
    f, session, opened = _open_standins(cmd, vdata, path)
    assert [s.mdsho_model for s in opened] == f.models
    assert [s.name for s in opened] == [f.model_label(m) for m in f.models]
    assert {s.mdsho_path for s in opened} == {str(path)}
    assert ran[0] == f"open <{path}> format mmcif"          # path quoted by FileNameArg
    assert len(_summaries(session, path)) == 1               # attached and logged once
    assert ("mdsho_model", "MDShO", int) in _Structure.registered
    cmd.mdsho_modes(session, opened)
    assert len(_summaries(session, path)) == 2
    cmd.mdsho(session)                                       # bare 'mdsho': status, the menu
    assert session.logger.lines[-1].endswith(
        "Windows: menu MDShO > Porcupine, Animate, Analyze, File info "
        "(when ChimeraX has its window).")

    n_added = len(session.models_added)
    copy = cmd.mdsho_animate(session, opened[0], mode=1, amplitude=-2.0, frames=12)
    assert copy.coordsets.shape == (12, len(f.model_keys[1]), 3)
    assert session.models_added[n_added:] == [copy] and opened[0].display is False
    assert ran[-1] == f"coordset #{copy.id_string} 1,12 loop 1000"
    assert session.logger.lines[-1].endswith(
        f"+/-2 sd ('coordset stop #{copy.id_string}' to stop)")
    assert copy.position is opened[0].scene_position
    assert (copy.mdsho_data, copy.mdsho_model) == (opened[0].mdsho_data, 1)
    assert copy.mdsho_copy is True and copy.mdsho_path == str(path)
    assert (copy.mdsho_mode, copy.mdsho_scope, copy.mdsho_amplitude) == (1, "cluster", -2.0)
    assert ("mdsho_amplitude", "MDShO", float) in _Structure.registered
    assert len(_summaries(session, path)) == 2               # the handler left the copy alone
    copy2 = cmd.mdsho_animate(session, opened[1], mode=1, frames=6, scope="global")
    assert copy2.coordsets.shape[0] == 6 and copy2.name != copy.name
    assert copy2.name == f"{path.name} model 2 global mode 1"

    surf = cmd.mdsho_porcupine(session, opened[0], mode=1, scale=3.0, min_length=0.0)
    va, na, ta = surf.geometry
    assert len(va) > 0 and surf in opened[0].children
    assert "is hidden" in session.logger.lines[-1]           # animate hid opened[0]
    copy.atoms.coords = copy.coordsets[3]                    # the copy mid-swing
    on_copy = cmd.mdsho_porcupine(session, copy, mode=1, scale=3.0, min_length=0.0)
    np.testing.assert_array_equal(on_copy.geometry[0], va)   # drawn from coordset 1

    cmd.mdsho_morph(session, [copy, *opened[::-1]], frames=5)
    assert ran[-1].startswith("morph #") and "frames 5" in ran[-1]
    assert ran[-1].split(" frames")[0].split()[1:] == [f"#{s.id_string}" for s in opened]
    with pytest.raises(UserError, match="no MDShO data"):
        cmd.mdsho_animate(session, _Structure([], np.zeros((0, 3))), mode=1)


def test_chimerax_plain_open_attaches(chimerax_cmd, vdata, adk_mdsho, tmp_path):
    cmd, ran, UserError = chimerax_cmd
    path = adk_mdsho[0]
    f = vdata.MdshoFile(path)
    session = _Session(vdata)
    opened = session.open_file(str(path))                    # 'open FILE', File > Open, ...
    assert [s.mdsho_model for s in opened] == f.models
    assert [s.name for s in opened] == [f.model_label(m) for m in f.models]
    assert len(_summaries(session, path)) == 1
    copy = cmd.mdsho_animate(session, opened[0], mode=1, frames=4)
    assert copy.mdsho_data is opened[0].mdsho_data and ran == [ran[-1]]

    plain = tmp_path / "plain.cif"                           # an ordinary mmCIF file
    plain.write_text(Path(path).read_text().split("_mdsho_")[0].rsplit("loop_", 1)[0])
    n_lines = len(session.logger.lines)
    others = session.open_file(str(plain))
    assert all(getattr(s, "mdsho_data", None) is None for s in others)
    assert len(session.logger.lines) == n_lines              # silent
    with pytest.raises(UserError, match="no MDShO data"):
        cmd.mdsho_porcupine(session, others[0])
    forced = cmd.mdsho_open(session, str(plain))             # 'mdsho open' still attaches
    assert [s.mdsho_model for s in forced] == f.models
    assert len(_summaries(session, plain)) == 1

    one = session.open_file(str(path), n=1)                  # e.g. 'coordsets true'
    assert getattr(one[0], "mdsho_data", None) is None
    assert "the mdsho commands need one structure per model" in session.logger.lines[-1]


def test_chimerax_lazy_and_restored(chimerax_cmd, vdata, adk_mdsho):
    cmd, _, UserError = chimerax_cmd
    path = adk_mdsho[0]
    f = vdata.MdshoFile(path)
    session = _Session(vdata, bundle_init=False)             # no handler: opened before init
    opened = session.open_file(str(path))
    assert all(getattr(s, "mdsho_data", None) is None for s in opened)
    copy = cmd.mdsho_animate(session, opened[1], mode=1, frames=4)   # attached on first use
    assert [s.mdsho_model for s in opened] == f.models and copy.mdsho_model == 2
    assert len(_summaries(session, path)) == 1
    cmd.mdsho_open(session, str(path))                       # attached without the handler
    assert len(_summaries(session, path)) == 2

    restored = _Session(vdata)                               # a session restore: the saved
    structures = restored.structures_for(path)               # attributes come back, the data
    for s, m in zip(structures, f.models[::-1], strict=True):    # are read again
        s.mdsho_model, s.mdsho_path, s.filename = m, str(path), None
    group = _Model("group")
    group.add(structures)
    restored.add_models([group])
    assert [s.mdsho_model for s in structures] == f.models[::-1]
    assert all(s.mdsho_data is structures[0].mdsho_data for s in structures)
    assert restored.logger.lines[-1].startswith(f"mdsho: data of {path.name} attached to #")
    assert structures[0].name == path.name                   # names are not reset

    gone = restored.structures_for(path, n=1)[0]             # the file moved since the save
    gone.mdsho_model, gone.mdsho_path = 1, str(path.parent / "moved.cif")
    with pytest.raises(UserError, match="is gone"):
        cmd.mdsho_porcupine(restored, gone)


def test_chimerax_animate_after_deleting_atoms(chimerax_cmd, vdata, adk_mdsho):
    cmd, _, _ = chimerax_cmd
    _, session, opened = _open_standins(cmd, vdata, adk_mdsho[0])
    source = opened[0]
    source.atoms.coord_indices = 2 * np.arange(len(source.atoms))   # deleted atoms' slots
    copy = cmd.mdsho_animate(session, source, mode=1, frames=4)
    ci = copy.atoms.coord_indices
    assert copy.coordsets.shape == (4, 2 * len(ci) - 1, 3)
    np.testing.assert_array_equal(copy.coordset(1).xyzs[ci], source.atoms.coords)
    np.testing.assert_array_equal(cmd._rest_coords(copy), source.atoms.coords)
    again = cmd.mdsho_animate(session, copy, mode=2, frames=3)    # a copy of the copy
    np.testing.assert_array_equal(again.coordset(1).xyzs[ci], source.atoms.coords)


def test_chimerax_morph_orders_by_file(chimerax_cmd, vdata, adk_mdsho):
    cmd, ran, _ = chimerax_cmd
    _, session, first = _open_standins(cmd, vdata, adk_mdsho[0], seed=1)
    second = cmd.mdsho_open(session, str(adk_mdsho[0]))
    assert first[0].mdsho_data is not second[0].mdsho_data   # one MdshoFile per open
    mixed = [s for pair in zip(second, first, strict=False) for s in pair]
    cmd.mdsho_morph(session, mixed)
    order = ran[-1].split(" frames")[0].split()[1:]
    assert order == [f"#{s.id_string}" for s in first + second]


def test_chimerax_input_checks(chimerax_cmd, vdata, adk_mdsho, tmp_path):
    cmd, ran, UserError = chimerax_cmd
    _, session, opened = _open_standins(cmd, vdata, adk_mdsho[0])
    n_ran, n_added = len(ran), len(session.models_added)
    with pytest.raises(UserError):
        cmd.mdsho_open(session, str(tmp_path))               # a directory: OSError
    for frames in (0, -5, 2):
        with pytest.raises(UserError, match="frames"):
            cmd.mdsho_animate(session, opened[0], frames=frames)
    with pytest.raises(UserError, match="frames"):
        cmd.mdsho_morph(session, opened, frames=0)
    for kw in ({"radius": 0}, {"radius": -0.1}, {"min_length": -1},
               {"scale": 0, "min_length": 0}, {"min_length": 1e6}):
        with pytest.raises(UserError):
            cmd.mdsho_porcupine(session, opened[0], **kw)
    assert len(ran) == n_ran and len(session.models_added) == n_added   # nothing ran or added
    assert all(not s.children for s in opened)


def test_mdsho_byte_scan(chimerax_cmd, adk_mdsho, tmp_path):
    attach = chimerax_cmd[0].attach
    assert attach.has_mdsho_categories(adk_mdsho[0])
    big = tmp_path / "split.cif"                             # the mark across a block edge
    big.write_bytes(b"x" * 13 + b"_mdsho_mode_set.id 1\n")
    assert attach.has_mdsho_categories(big, chunk=16)
    big.write_bytes(b"x" * 13 + b"_mdsho" + b"\n" * 40)
    assert not attach.has_mdsho_categories(big, chunk=16)
    assert not attach.has_mdsho_categories(tmp_path / "missing.cif")


def _ca(structure):
    return [i for i, k in enumerate(structure.keys) if k[2] == "CA"]


def _distance(structure, i, j):
    xyz = structure.coordsets
    return np.linalg.norm(xyz[:, i] - xyz[:, j], axis=1)


def test_chimerax_plot(chimerax_cmd, vdata, adk_mdsho, tmp_path):
    cmd, ran, UserError = chimerax_cmd
    plot_module = sys.modules["mdsho_chimerax.plot"]
    path = adk_mdsho[0]
    _, session, opened = _open_standins(cmd, vdata, path)
    model, ca = opened[0], _ca(opened[0])
    n_added = len(session.models_added)
    d1 = cmd.mdsho_plot(session, "distance", _pick(model, ca[9], ca[39]))
    copy = session.models_added[-1]                          # animated for the plot (defaults)
    assert len(session.models_added) == n_added + 1 and copy.mdsho_copy and model.display is False
    assert session.logger.commands == [f"mdsho animate #{model.id_string} mode 1 amplitude 3 "
                                       "frames 30 scope cluster"]
    assert ran[-1] == f"coordset #{copy.id_string} 1,30 loop 1000"
    assert d1.shape == (30,) and np.ptp(d1) > 0
    np.testing.assert_allclose(d1, _distance(copy, ca[9], ca[39]))
    [plot] = plot_module.plots(session)
    assert plot.structure is copy and plot.source is model and plot.kinds == ["distance"]
    label = plot.series[0].label
    assert label == f"/4AKE:{model.keys[ca[9]][1]}@CA - /4AKE:{model.keys[ca[39]][1]}@CA"
    assert session.logger.lines[-1].startswith(f"#{copy.id_string} distance {label} along "
                                               "cluster mode 1 of model 1, +/-3 sd, 30 frames")
    assert session.logger.lines[-1].endswith(f"mean {d1.mean():.2f} A")

    # the model again (no settings: any of its plot copies) and the copy itself: same plot
    cmd.mdsho_plot(session, "distance", _pick(model, ca[11], ca[37]))
    cmd.mdsho_plot(session, "distance", _pick(copy, ca[0], ca[50]))
    cmd.mdsho_plot(session, "distance", _pick(copy, ca[0], ca[50]))      # not added twice,
    cmd.mdsho_plot(session, "distance", _pick(copy, ca[50], ca[0]))      # also not reversed
    assert session.logger.lines[-1].endswith("is already plotted")
    assert len(session.models_added) == n_added + 1 and len(plot.series) == 3
    assert [s.color for s in plot.series] == plot_module.COLORS[:3]
    np.testing.assert_allclose(plot.series[2].values, _distance(copy, ca[0], ca[50]))
    # the whole plot (every series) as CSV and as an image
    data, image = tmp_path / "d.csv", tmp_path / "d.png"
    again = cmd.mdsho_plot(session, "distance", _pick(model, ca[9], ca[39]),
                           save_data=str(data), save_image=str(image))
    np.testing.assert_array_equal(again, d1)                 # the first series, not added again
    lines = data.read_text().splitlines()
    version = sys.modules["mdsho_chimerax"].__version__
    assert lines[0] == f"# mdsho plot (ChimeraX-MDShO {version})"
    for item in (f"# file: {path}", "# model: 1 (", "# scope: cluster", "# mode: 1",
                 "# amplitude: 3 sd", "# frames: 30", "# kind: distance (A)"):
        assert any(line.startswith(item) for line in lines if line.startswith("#")), item
    rows = list(csv.reader(line for line in lines if not line.startswith("#")))
    assert rows[0] == ["frame"] + [s.label for s in plot.series]
    table = np.array(rows[1:], float)
    assert table.shape == (30, 4) and np.array_equal(table[:, 0], np.arange(1, 31))
    np.testing.assert_allclose(table[:, 1:].T, [s.values for s in plot.series], rtol=1e-5)
    png = image.read_bytes()
    assert png[:8] == b"\x89PNG\r\n\x1a\n"
    assert (int.from_bytes(png[16:20], "big"), int.from_bytes(png[20:24], "big")) == (1800, 1050)
    for suffix, magic in ((".svg", b"<?xml"), (".pdf", b"%PDF")):
        plot_module.save_image(plot, tmp_path / f"d{suffix}")
        assert (tmp_path / f"d{suffix}").read_bytes().startswith(magic)
    assert plot_module.frame_ticks(30) == [1, 5, 10, 15, 20, 25, 30]     # frame 1 labelled
    assert plot_module.frame_ticks(12) == [1, 2, 4, 6, 8, 10, 12]
    assert plot_module.frame_ticks(3) == [1, 2, 3]
    assert [plot_module.frame_minor_step(n) for n in (3, 12, 30, 100, 1000)] == [None, 1, 1, 2,
                                                                                20]
    from matplotlib.figure import Figure

    figure = Figure()
    marker = plot_module.draw(figure, plot, current=4)
    assert len(figure.axes) == 1 and len(marker.artists) == 4    # the line + a dot each
    assert all(a.get_animated() for a in marker.artists)     # left out of full draws: blitted
    from matplotlib.lines import Line2D

    assert all(isinstance(a, Line2D) for a in marker.artists)   # no scatter: 1.8 ms per draw
    assert marker.line is marker.panels["distance"][0] and len(marker.dots) == 3
    assert plot_module.draw(Figure(), plot_module.Plot(copy), current=4) is None

    # other kinds: panels of the same plot (one plot per animation), also picked on the model
    angle = cmd.mdsho_plot(session, "angle", _pick(model, ca[5], ca[6], ca[7]))
    dihedral = cmd.mdsho_plot(session, "dihedral", _pick(copy, *ca[5:9]))
    assert len(session.models_added) == n_added + 1 and plot_module.plots(session) == [plot]
    assert plot.kinds == ["distance", "angle", "dihedral"]
    assert session.logger.lines[-1].startswith(f"#{copy.id_string} dihedral /4AKE:")
    assert session.logger.lines[-1].endswith(" deg")
    assert np.all((angle > 0) & (angle < 180))
    np.testing.assert_allclose(dihedral, vdata.measure(copy.coordsets[:, ca[5:9]], "dihedral"))
    cmd.mdsho_plot(session, "angle", _pick(copy, ca[7], ca[6], ca[5]))   # reversed: the same
    cmd.mdsho_plot(session, "dihedral", _pick(copy, *ca[8:4:-1]))
    assert [len(plot.series_of(k)) for k in plot.kinds] == [3, 1, 1]
    assert [s.color for s in plot.series_of("angle")] == plot_module.COLORS[:1]   # per panel
    both, image3 = tmp_path / "t.csv", tmp_path / "t.png"
    cmd.mdsho_plot(session, "angle", _pick(copy, *ca[5:8]), save_data=str(both),
                   save_image=str(image3))
    assert session.logger.lines[-1] == (f"#{copy.id_string} distance + angle + dihedral plot: "
                                        f"image saved to {image3}")
    text = both.read_text()
    assert "# kind: distance (A), angle (deg), dihedral (deg)\n" in text
    assert "# dihedrals unwrapped from frame 1" in text and "unwrapped" not in data.read_text()
    rows = list(csv.reader(line for line in text.splitlines() if not line.startswith("#")))
    assert rows[0] == ["frame"] + [s.label for s in plot.series]       # 2, 3, 4 atoms
    png = image3.read_bytes()                                # 3 panels: 3.5 + 2 * 2.2 in high
    assert (int.from_bytes(png[16:20], "big"), int.from_bytes(png[20:24], "big")) == (1800, 2370)
    figure = Figure()
    marker = plot_module.draw(figure, plot, current=4)
    assert len(figure.axes) == 3 and len(marker.artists) == 3 + 5
    assert [ax.get_ylabel() for ax in figure.axes] == ["Distance (Å)", "Angle (°)",
                                                       "Dihedral (°)"]
    marker.set(7)
    for kind, (line, _) in marker.panels.items():
        assert list(line.get_xdata()) == [7, 7]
        np.testing.assert_array_equal(marker.points(kind),
                                      [[7, s.values[6]] for s in plot.series_of(kind)])
    marker.set(31)                                           # past the end: no dots
    assert np.isnan(marker.points("angle")[:, 1]).all()
    # new true: another plot of the same copy; other settings: a new animation (of the copy)
    cmd.mdsho_plot(session, "distance", _pick(copy, ca[1], ca[2]), new=True)
    assert len(plot_module.plots(session)) == 2 and len(session.models_added) == n_added + 1
    cmd.mdsho_plot(session, "distance", _pick(copy, ca[1], ca[2]), mode=2, frames=10)
    copy2 = session.models_added[-1]
    assert copy2 is not copy and (copy2.mdsho_mode, copy2.num_coordsets) == (2, 10)
    assert plot_module.plots(session)[-1].structure is copy2

    # bad input: nothing animated, nothing added
    n_added, n_plots = len(session.models_added), len(plot_module.plots(session))
    with pytest.raises(UserError, match="a dihedral needs 4 atoms, got 3"):
        cmd.mdsho_plot(session, "dihedral", _pick(copy, *ca[:3]))
    with pytest.raises(UserError, match="must be in one structure"):
        cmd.mdsho_plot(session, "distance", _Picked((opened[0], opened[0].keys[ca[0]]),
                                                    (opened[1], opened[1].keys[ca[1]])))
    with pytest.raises(UserError, match="must be in one structure"):    # before the count
        cmd.mdsho_plot(session, "distance", _Picked(*[(s, s.keys[ca[0]]) for s in opened[:3]]))
    with pytest.raises(UserError, match="image must be"):
        cmd.mdsho_plot(session, "distance", _pick(model, ca[3], ca[4]), save_image="d.jpg")
    with pytest.raises(UserError, match="no MDShO data"):
        cmd.mdsho_plot(session, "distance",
                       _pick(_Structure([("A", "1", "CA"), ("A", "2", "CA")], np.zeros((2, 3))),
                             0, 1))
    locked = tmp_path / "locked"
    locked.mkdir(mode=0o500)
    targets = [({"save_data": str(tmp_path / "missing" / "d.csv")}, "there is no folder"),
               ({"save_image": str(tmp_path / "missing" / "d.png")}, "there is no folder"),
               ({"save_data": str(tmp_path)}, "that is a folder")]
    if not os.access(locked, os.W_OK):                      # (root can write anywhere)
        targets.append(({"save_image": str(locked / "d.png")}, "not allowed to write there"))
    for kw, message in targets:                              # checked before animating
        with pytest.raises(UserError, match=message):
            cmd.mdsho_plot(session, "distance", _pick(model, ca[3], ca[4]), mode=3, **kw)
    with pytest.raises(UserError, match="is given twice"):
        cmd.add_series(session, plot, [model.keys[ca[3]], model.keys[ca[3]]])
    assert len(session.models_added) == n_added
    assert len(plot_module.plots(session)) == n_plots and len(plot.series) == 5


def test_chimerax_plot_typed_atoms(chimerax_cmd):
    """The window's atom boxes: residue number + atom name, matched to a structure's keys."""
    plot_module = sys.modules["mdsho_chimerax.plot"]
    parse, match = plot_module.parse_atom, plot_module.match_key
    for text in ("38CA", "38 CA", "38@CA", ":38@CA", " 38ca ", "038CA"):
        assert parse(text) == (None, 38, "CA"), text
    for text in ("A:38CA", "/A:38@CA", "A:38 CA", "/A:38ca"):
        assert parse(text) == ("A", 38, "CA"), text
    assert parse("38@1HB") == (None, 38, "1HB") and parse("-2@CA") == (None, -2, "CA")
    assert parse("4AKE:5@OD1") == ("4AKE", 5, "OD1") and parse("12C4'") == (None, 12, "C4'")
    for text in ("abc", "CA38", "38", "38@", "381HB CA", "#2/A:38@CA", "A38CA", "", "  "):
        with pytest.raises(ValueError, match="e.g. 38CA"):
            parse(text)

    keys = [("A", "38", "N"), ("A", "38", "CA"), ("A", "38", "CB"), ("A", "39", "CA"),
            ("B", "39", "CA"), ("b", "40", "CA"), ("A", "41", "Zn")]
    assert match(parse("38CA"), keys) == ("A", "38", "CA")              # one chain: no chain
    assert match(parse("A:38@CB"), keys) == ("A", "38", "CB")
    assert match(parse("B:39CA"), keys) == ("B", "39", "CA")
    assert match(parse("B:40CA"), keys) == ("b", "40", "CA")            # case only: taken
    assert match(parse("41ZN"), keys) == ("A", "41", "Zn")
    with pytest.raises(ValueError, match="39CA is in chains A, B: write A:39CA for chain A"):
        match(parse("39CA"), keys)
    with pytest.raises(ValueError, match=r"no atom /A:38@XX \(residue 38 has N, CA, CB\)"):
        match(parse("38XX"), keys)
    with pytest.raises(ValueError, match="no residue :99"):
        match(parse("99CA"), keys)
    with pytest.raises(ValueError, match="no residue /C:38"):
        match(parse("C:38CA"), keys)

    # '381HB' is residue 381, atom HB: the window then hints at the '@' rule
    hint, rule = plot_module.digit_hint, "; a name that starts with a digit needs @, e.g. 38@1HB"
    keys += [("A", "38", "1HB"), ("A", "9", "CA")]
    assert hint("381HB", parse("381HB"), keys) == ("; did you mean 38@1HB? (a name that starts "
                                                   "with a digit needs @)")
    assert hint("A:381HB", parse("A:381HB"), keys).startswith("; did you mean A:38@1HB?")
    for text in ("382HB", "99CA"):                           # no such residue: the rule
        assert hint(text, parse(text), keys) == rule, text
    for text in ("38@XX", "38XX", "5XX"):                    # '@' typed; residue 38 is there;
        assert hint(text, parse(text), keys) == "", text     # one digit
    no_digits = [k for k in keys if not k[2][:1].isdigit()]  # no such names: no reminder
    assert hint("99CA", parse("99CA"), no_digits) == ""


def test_chimerax_plot_panels(chimerax_cmd, vdata, adk_mdsho):
    """Kinds by atom count, eight colours per panel, figure sizes."""
    cmd, _, _ = chimerax_cmd
    plot_module = sys.modules["mdsho_chimerax.plot"]
    _, session, opened = _open_standins(cmd, vdata, adk_mdsho[0])
    ca = _ca(opened[0])
    copy = cmd.mdsho_animate(session, opened[0], frames=12)
    plot = plot_module.Plot(copy)
    keys = [copy.keys[i] for i in ca]
    for k in range(8):
        plot.add(keys[k:k + 2], np.zeros(12))
    with pytest.raises(ValueError, match="at most 8 distances"):
        plot.add(keys[20:22], np.zeros(12))
    assert plot.add(keys[:4], np.zeros(12)).color == plot_module.COLORS[0]   # own panel
    assert plot.kinds == ["distance", "dihedral"] and plot.series[-1].kind == "dihedral"
    with pytest.raises(ValueError, match="needs 2, 3 or 4 atoms, got 5"):
        plot.add(keys[:5], np.zeros(12))
    assert plot_module.figure_size(1) == plot_module.IMAGE_SIZE == plot_module.figure_size(0)
    assert plot_module.figure_size(3) == pytest.approx((6.0, 7.9))
    assert plot_module.header(plot)[7] == "kind: distance (A), dihedral (deg)"
    from matplotlib.figure import Figure

    # legends: as many columns as fit across the panel
    assert plot_module.legend_layout(Figure(figsize=(6, 3.5)), plot) == {"distance": 2}
    assert plot_module.legend_layout(Figure(figsize=(16, 3.5)), plot) == {"distance": 4}
    assert plot_module.legend_layout(Figure(figsize=(3.2, 2)), plot) == {"distance": 1}


def test_chimerax_plot_reanimate(chimerax_cmd, vdata, adk_mdsho):
    cmd, ran, UserError = chimerax_cmd
    plot_module = sys.modules["mdsho_chimerax.plot"]
    _, session, opened = _open_standins(cmd, vdata, adk_mdsho[0])
    ca = _ca(opened[0])
    cmd.mdsho_plot(session, "distance", _pick(opened[0], ca[9], ca[39]))
    [plot] = plot_module.plots(session)
    first, heard = plot.structure, []
    plot.listeners.append(heard.append)                      # as a window does
    new = cmd.reanimate(session, plot, mode=2, frames=12)
    assert first.deleted and plot.structure is new and heard == [plot]   # its own copy: closed
    assert (plot.mode, plot.n_frames, new.num_coordsets, plot.source) == (2, 12, 12, opened[0])
    np.testing.assert_allclose(plot.series[0].values, _distance(new, ca[9], ca[39]))
    other = cmd.reanimate(session, plot, model=2)            # from model 2's structure
    assert other.mdsho_model == 2 and plot.source is opened[1] and new.deleted
    assert (plot.model, plot.mode, plot.n_frames) == (2, 2, 12)
    with pytest.raises(UserError, match="no structure of model 3"):
        opened[2].deleted = True
        cmd.reanimate(session, plot, model=3)
    assert plot.structure is other and not other.deleted

    user = cmd.mdsho_animate(session, opened[0], mode=1, frames=8)     # a copy the user made
    cmd.mdsho_plot(session, "angle", _pick(user, *ca[5:8]))
    uplot = plot_module.plots(session)[-1]
    assert uplot.structure is user and not uplot.own
    cmd.reanimate(session, uplot, amplitude=1.5)
    assert not user.deleted and user.display is False                  # stopped and hidden
    assert f"coordset stop #{user.id_string}" in ran and uplot.amplitude == 1.5

    session.models.close([uplot.structure])                  # the animation is closed
    assert not uplot.alive and uplot not in plot_module.plots(session)  # no window: dropped
    with pytest.raises(UserError, match="was closed"):
        cmd.add_series(session, uplot, uplot.series[0].keys)
    plot.listeners.clear()
    session.models.close([plot.structure])
    plot.listeners.append(heard.append)                      # a window keeps a closed plot
    assert plot in plot_module.plots(session) and len(plot.series[0].values) == 12
    revived = cmd.reanimate(session, plot)                   # animated again from model 2
    assert plot.alive and revived.mdsho_model == 2 and plot.source is opened[1]


def test_chimerax_plot_reuses_shown_copies(chimerax_cmd, vdata, adk_mdsho):
    """Atoms on a model are measured on a copy already on screen (one the user made, one a
    closed window's plot made, one restored from a session) instead of a second copy."""
    cmd, ran, _ = chimerax_cmd
    plot_module = sys.modules["mdsho_chimerax.plot"]
    _, session, opened = _open_standins(cmd, vdata, adk_mdsho[0])
    model, ca = opened[0], _ca(opened[0])
    user = cmd.mdsho_animate(session, model, mode=2, frames=10)       # 'mdsho animate' by hand
    n_added = len(session.models_added)
    cmd.mdsho_plot(session, "distance", _pick(model, ca[9], ca[39]))  # no settings: any copy
    [plot] = plot_module.plots(session)
    assert len(session.models_added) == n_added and plot.structure is user
    assert plot.source is model and not plot.own
    np.testing.assert_allclose(plot.series[0].values, _distance(user, ca[9], ca[39]))
    cmd.reanimate(session, plot, frames=12)                  # the user's copy: stopped, hidden
    assert not user.deleted and user.display is False and f"coordset stop #{user.id_string}" in ran
    assert plot.own and len(session.models_added) == n_added + 1

    cmd.mdsho_plot(session, "angle", _pick(model, *ca[5:8]), mode=1)  # no copy with mode 1
    made = session.models_added[-1]
    assert len(session.models_added) == n_added + 2 and made.mdsho_mode == 1
    plot_module.plots(session).clear()                       # windows closed / session restored
    cmd.mdsho_plot(session, "dihedral", _pick(model, *ca[5:9]), mode=1)
    found = plot_module.plots(session)[-1]
    assert len(session.models_added) == n_added + 2          # found on screen again
    assert found.structure is made and found.own and found.source is model
    plot_module.plots(session).clear()
    made.display = False                                     # hidden copies are not used
    cmd.mdsho_plot(session, "dihedral", _pick(model, *ca[5:9]), mode=1)
    assert len(session.models_added) == n_added + 3
    cmd.mdsho_plot(session, "dihedral", _pick(model, *ca[5:9]), mode=1, new=True)
    assert len(session.models_added) == n_added + 4          # new true: always a new copy
    other = cmd.mdsho_animate(session, opened[1], mode=1, frames=30)  # another model's copy
    shown = cmd._shown_copies(session, model)
    assert other not in shown and made not in shown and user not in shown and len(shown) == 3

    # a restored session attaches the copies' data apart from the models': matched by file
    other.mdsho_data = vdata.MdshoFile(adk_mdsho[0])
    assert other.mdsho_data is not opened[1].mdsho_data
    assert cmd._shown_copies(session, opened[1]) == [other]
    plot_module.plots(session).clear()
    n_added = len(session.models_added)
    cmd.mdsho_plot(session, "distance", _pick(opened[1], ca[9], ca[39]))
    restored = plot_module.plots(session)[-1]
    assert len(session.models_added) == n_added and restored.structure is other
    cmd.reanimate(session, restored, model=1)                # the model found by file, too
    assert restored.source is model and len(session.models_added) == n_added + 1


# --------------------------------------------------------------------------- ChimeraX: windows

def test_chimerax_porcupine_geometry(chimerax_cmd, vdata, adk_mdsho):
    """The Porcupine window draws through ``porcupine_geometry``: the command's mesh."""
    cmd, _, UserError = chimerax_cmd
    _, session, opened = _open_standins(cmd, vdata, adk_mdsho[0])
    s = opened[0]
    n_short_seen = 0
    for mode, scale, min_length, radius in ((1, 3.0, 0.5, 0.15), (2, 2.0, 0.0, 0.3),
                                            (1, -4.0, 1.5, 0.1)):
        va, na, ta, n, n_short, ms, model = cmd.porcupine_geometry(session, s, mode, scale,
                                                                   "cluster", min_length, radius)
        surf = cmd.mdsho_porcupine(session, s, mode=mode, scale=scale, min_length=min_length,
                                   radius=radius)
        for mine, drawn in zip((va, na, ta), surf.geometry, strict=True):
            np.testing.assert_array_equal(mine, drawn)
        assert surf.SESSION_SAVE_DRAWING is True             # arrows come back from sessions
        kept = vdata.arrows(s.atoms.coords, s.keys, ms, mode, scale, min_length)[0]
        every = vdata.arrows(s.atoms.coords, s.keys, ms, mode, scale, 0.0)[0]
        assert (n, n_short) == (len(kept), len(every) - len(kept))
        assert (ms.scope, model) == ("cluster", 1)
        assert session.logger.lines[-1].startswith(f"#{surf.id_string}: {n} arrows, cluster mode")
        n_short_seen += n_short
    assert n_short_seen > 0
    glob = cmd.porcupine_geometry(session, opened[1], 1, 3.0, "global", 0.5, 0.15)
    assert (glob[5].scope, glob[6]) == ("global", 2)
    with pytest.raises(UserError, match="radius must be positive"):
        cmd.porcupine_geometry(session, s, radius=0)
    with pytest.raises(UserError, match="no arrows to draw"):
        cmd.porcupine_geometry(session, s, min_length=1e6)

    # the command the window logs for each mode
    assert cmd.porcupine_command(s) == (f"mdsho porcupine #{s.id_string} mode 1 scale 3 color "
                                        "#ff8c00 radius 0.15 minLength 0.5 scope cluster")
    rgba = np.array([42, 120, 214, 255], dtype=np.uint8)
    assert cmd.porcupine_command(s, 2, 2.5, rgba, "global", 0.25, 0.2) == (
        f"mdsho porcupine #{s.id_string} mode 2 scale 2.5 color #2a78d6 radius 0.2 "
        "minLength 0.25 scope global")


def test_chimerax_retune_animation(chimerax_cmd, vdata, adk_mdsho):
    """The Animate window changes its copy's frames in place, unless a plot measures on it."""
    cmd, ran, UserError = chimerax_cmd
    path = adk_mdsho[0]
    _, session, opened = _open_standins(cmd, vdata, path)
    model, ca = opened[0], _ca(opened[0])
    rest, data = model.atoms.coords.copy(), model.mdsho_data
    copy = cmd.mdsho_animate(session, model, mode=1, amplitude=3.0, frames=12)
    n_added = len(session.models_added)
    copy.active_coordset_id = 5                              # stopped on frame 5
    assert cmd.retune_animation(session, copy, mode=2, amplitude=-1.5, frames=8) is copy
    np.testing.assert_allclose(copy.coordsets, vdata.mode_frames(
        rest, model.keys, data.mode_set(1), 2, -1.5, 8))
    assert (copy.mdsho_mode, copy.mdsho_scope, copy.mdsho_amplitude) == (2, "cluster", -1.5)
    assert copy.num_coordsets == 8 and copy.active_coordset_id == 5
    assert copy.name == f"{path.name} model 1 cluster mode 2"
    assert len(session.models_added) == n_added               # in place: no new model
    cmd.retune_animation(session, copy, scope="global")      # None keeps the others
    np.testing.assert_allclose(copy.coordsets, vdata.mode_frames(
        rest, model.keys, data.mode_set(1, True), 2, -1.5, 8))
    assert copy.name == f"{path.name} model 1 global mode 2" and copy.mdsho_amplitude == -1.5

    # a retuned copy is found by its new settings, from the model and as itself
    assert cmd.copy_for(session, model, 2, "global", -1.5, 8) == (copy, model)
    assert cmd.copy_for(session, copy, 2, "global", -1.5, 8)[0] is copy
    assert len(session.models_added) == n_added

    # playing: as many frames, the loop goes on; other frames, it starts again at its speed
    session._coord_set_players = [types.SimpleNamespace(structure=copy, pause_frames=3)]
    n_ran = len(ran)
    cmd.retune_animation(session, copy, amplitude=2.0)
    assert len(ran) == n_ran and copy.mdsho_amplitude == 2.0
    cmd.retune_animation(session, copy, frames=10)
    assert ran[n_ran:] == [f"coordset stop #{copy.id_string}",
                           f"coordset #{copy.id_string} 1,10 loop 1000 pauseFrames 3"]
    session._coord_set_players = []
    copy.active_coordset_id = 10
    cmd.retune_animation(session, copy, frames=4)            # stopped past the new end
    assert copy.active_coordset_id == 4

    # bad settings change nothing
    before = copy.coordsets.copy()
    for kw, message in (({"frames": 2}, "frames must be at least 3"),
                        ({"mode": 99}, "mode 99 not in")):
        with pytest.raises(UserError, match=message):
            cmd.retune_animation(session, copy, **kw)
    np.testing.assert_array_equal(copy.coordsets, before)
    assert (copy.mdsho_mode, copy.num_coordsets) == (2, 4)
    with pytest.raises(UserError, match="not an 'mdsho animate' copy"):
        cmd.retune_animation(session, model, mode=1)

    # a plot measures on the copy: refused (None), the copy unchanged
    cmd.mdsho_plot(session, "distance", _pick(copy, ca[9], ca[39]))
    assert sys.modules["mdsho_chimerax.plot"].plots(session)[-1].structure is copy
    assert cmd.retune_animation(session, copy, mode=1) is None
    np.testing.assert_array_equal(copy.coordsets, before)
    assert copy.mdsho_mode == 2

    assert cmd.loop_command(copy) == f"coordset #{copy.id_string} 1,4 loop 1000"
    assert cmd.loop_command(copy, 2) == f"coordset #{copy.id_string} 1,4 loop 1000 pauseFrames 2"
    assert cmd.animate_command(model, 2, 1.5, 20, "global") == (
        f"mdsho animate #{model.id_string} mode 2 amplitude 1.5 frames 20 scope global")


def test_chimerax_retire_copy(chimerax_cmd, vdata, adk_mdsho):
    """A window closes the copies it made and no plot uses; others are stopped and hidden."""
    cmd, ran, _ = chimerax_cmd
    plot_module = sys.modules["mdsho_chimerax.plot"]
    _, session, opened = _open_standins(cmd, vdata, adk_mdsho[0])
    ca = _ca(opened[0])
    own = cmd._animate(session, opened[0], frames=6, mark=cmd.ANIMATE_MADE)
    assert session.logger.commands[-1] == (f"mdsho animate #{opened[0].id_string} mode 1 "
                                           "amplitude 3 frames 6 scope cluster")
    assert getattr(own, cmd.ANIMATE_MADE) and not getattr(own, plot_module.PLOT_MADE, False)
    user = cmd.mdsho_animate(session, opened[0], mode=2, frames=6)     # 'mdsho animate' by hand
    cmd.retire_copy(session, own, own=True)
    assert own.deleted
    cmd.retire_copy(session, user, own=False)
    assert not user.deleted and user.display is False
    assert ran[-1] == f"coordset stop #{user.id_string}"
    plotted = cmd._animate(session, opened[1], frames=6, mark=cmd.ANIMATE_MADE)
    cmd.mdsho_plot(session, "distance", _pick(plotted, ca[0], ca[5]))
    cmd.retire_copy(session, plotted, own=True)               # a plot measures on it: kept
    assert not plotted.deleted and plotted.display is False
    n_ran = len(ran)
    cmd.retire_copy(session, own, own=True)                   # closed already: nothing
    assert len(ran) == n_ran


class _QObject:
    """Stand-in for the Qt objects the MDShO menu touches (names, deleteLater)."""

    def __init__(self, name=""):
        self._name, self.deleted_later = name, False

    def objectName(self):
        return self._name

    def setObjectName(self, name):
        self._name = name

    def deleteLater(self):
        self.deleted_later = True


class _Action(_QObject):
    def __init__(self, text, callback, tip):
        super().__init__()
        self.text, self.callback, self.tip = text, callback, tip


class _Menu(_QObject):
    def __init__(self, name):
        super().__init__(name)
        self._actions, self._menu_action, self.kids = [], _QObject(name), []
        self.tips_visible = False

    def actions(self):
        return list(self._actions)

    def addAction(self, action):
        self._actions.append(action)

    def removeAction(self, action):
        self._actions.remove(action)

    def menuAction(self):
        return self._menu_action

    def children(self):
        return list(self.kids)

    def addSeparator(self):
        """QMenu.addSeparator: an action that draws a line."""
        action = _Action("-", None, None)
        self._actions.append(action)
        return action

    def addMenu(self, title):
        """QMenu.addMenu(title): a child menu without an object name; its action, showing the
        title, at the bottom."""
        sub = _Menu("")
        sub._menu_action = _Action(title, None, None)
        self.kids.append(sub)
        self._actions.append(sub.menuAction())
        return sub

    def setToolTipsVisible(self, on):
        self.tips_visible = on


class _MenuBar:
    def __init__(self):
        self.kids, self.shown = [], [_QObject("Help")]      # shown: the bar's entries

    def children(self):
        return list(self.kids)

    def removeAction(self, action):
        self.shown.remove(action)


class _MainWindow:
    """ChimeraX's ``MainWindow.add_menu_entry`` (ui/gui.py, 1.12): a top-level menu is found by
    object name among the menu bar's children, else made just before Help; a submenu by object
    name among its menu's children, else made (``_get_target_menu``). A menu Qt has not deleted
    yet (``deleteLater``) is still a child."""

    def __init__(self):
        self.bar = _MenuBar()

    def menuBar(self):
        return self.bar

    def add_menu_entry(self, menu_names, entry_name, callback, *, tool_tip=None,
                       insertion_point=None, shortcut=None):
        name, *sub_names = menu_names
        menu = next((c for c in self.bar.children() if c.objectName() == name), None)
        if menu is None:
            menu = _Menu(name)
            self.bar.kids.append(menu)
            self.bar.shown.insert(len(self.bar.shown) - 1, menu.menuAction())
        for sub_name in sub_names:
            sub = next((c for c in menu.children() if c.objectName() == sub_name), None)
            if sub is None:
                sub = menu.addMenu(sub_name)
                sub.setObjectName(sub_name)
            menu = sub
        action = _Action(entry_name, callback, tool_tip)
        menu.addAction(action)
        return action


def _mdsho_menus(main_window):
    """The MDShO menus a user sees in the menu bar."""
    return [m for m in main_window.bar.kids
            if m.objectName() == "MDShO" and m.menuAction() in main_window.bar.shown]


def test_chimerax_menu(chimerax_cmd):
    _, ran, _ = chimerax_cmd
    menu = sys.modules["mdsho_chimerax.menu"]
    labels = ["Porcupine...", "Animate...", "Analyze..."]
    shown = labels + ["-", "File info"]          # then a line and the File info submenu
    sections = sys.modules["mdsho_chimerax.mdsho_data"].INFO_SECTIONS

    def gui(main_window):
        ui = types.SimpleNamespace(is_gui=True, main_window=main_window, triggers=_Triggers())
        return types.SimpleNamespace(ui=ui, run=lambda text: None)

    nogui = types.SimpleNamespace(ui=types.SimpleNamespace(is_gui=False))
    menu.register(nogui)                                     # no window: nothing
    assert not menu.is_registered(nogui)
    menu.unregister(nogui)

    # installed during a session: the window exists, the entries come at once, before Help
    window = _MainWindow()
    session = gui(window)
    menu.register(session)
    [first] = _mdsho_menus(window)
    assert [a.text for a in first.actions()] == shown and all(a.tip for a in first.actions()[:3])
    [info] = first.children()                                # one File info submenu
    assert info.objectName() == "File info" and info.tips_visible
    assert [a.text for a in info.actions()] == [name for _, name in sections]
    assert all(a.tip for a in info.actions())
    assert [e.objectName() for e in window.bar.shown] == ["MDShO", "Help"]
    assert session.ui.triggers.handlers.get("ready", []) == []
    first.actions()[0].callback(False)                       # QAction.triggered(checked)
    assert ran[-1] == 'ui tool show "MDShO Porcupine"'
    first.actions()[1].callback()
    assert ran[-1] == 'ui tool show "MDShO Animate"'
    info.actions()[1].callback()
    assert ran[-1] == f"mdsho info section {sections[1][0]}"

    menu.register(session)                                   # again: still one menu
    [second] = _mdsho_menus(window)
    assert second is not first and len(second.actions()) == len(shown)
    assert first.deleted_later and first.actions() == [] and first.objectName() != "MDShO"
    assert info.actions() == [] and info.objectName() != "File info"

    # 'toolshed uninstall': gone at once, not just scheduled; 'devel install' right after
    # (the old menu not deleted yet) makes one new menu with its entries
    old_actions = second.actions()[:3] + second.children()[0].actions()
    menu.unregister(session)
    assert _mdsho_menus(window) == [] and not menu.is_registered(session)
    assert all(m.objectName() != "MDShO" for m in window.bar.kids)
    assert all(a.deleted_later for a in old_actions) and second.actions() == []
    assert [e.objectName() for e in window.bar.shown] == ["Help"]
    menu.register(session)
    [third] = _mdsho_menus(window)
    assert third not in (first, second) and [a.text for a in third.actions()] == shown
    assert len(third.children()) == 1 and len(third.children()[0].actions()) == len(sections)
    menu.unregister(session)

    # at startup the bundle is initialized before the main window: entries on 'ready'
    session = gui(None)
    menu.register(session)
    assert len(session.ui.triggers.handlers["ready"]) == 1 and menu.is_registered(session)
    session.ui.main_window = window = _MainWindow()
    session.ui.triggers.activate_trigger("ready", None)
    [m] = _mdsho_menus(window)
    assert [a.text for a in m.actions()] == shown
    menu.register(session)                                   # again after 'ready'
    assert len(_mdsho_menus(window)) == 1
    assert len(_mdsho_menus(window)[0].actions()) == len(shown)
    assert session.ui.triggers.handlers["ready"] == []
    menu.unregister(session)

    session = gui(None)                                      # unloaded before the GUI is ready
    menu.register(session)
    menu.unregister(session)
    assert session.ui.triggers.handlers["ready"] == []
    session.ui.main_window = window = _MainWindow()
    session.ui.triggers.activate_trigger("ready", None)
    assert _mdsho_menus(window) == []


def test_chimerax_uninstall(chimerax_cmd, monkeypatch):
    """'toolshed uninstall' (ChimeraX 1.12 calls no ``finish`` then): the toolshed's "bundle
    uninstalled" trigger removes the MDShO menu and the "add models" handler and closes the
    MDShO windows without logging what they had pending."""
    init = sys.modules["mdsho_chimerax"]
    attach, menu = sys.modules["mdsho_chimerax.attach"], sys.modules["mdsho_chimerax.menu"]
    toolshed = sys.modules["chimerax.core.toolshed"].get_toolshed()
    uninstalled = toolshed.triggers.handlers.setdefault("bundle uninstalled", [])

    class Tool:
        def __init__(self, name):
            self.tool_name, self.deleted, self.discarded = name, False, False

        def discard_pending(self):
            self.discarded = True

        def delete(self):
            self.deleted = True

    tools = [Tool("MDShO Porcupine"), Tool("MDShO Animate"), Tool("MDShO Analyze"), Tool("Log")]
    window = _MainWindow()
    session = types.SimpleNamespace(
        ui=types.SimpleNamespace(is_gui=True, main_window=window, triggers=_Triggers()),
        triggers=_Triggers(), run=lambda text: None,
        tools=types.SimpleNamespace(list=lambda: list(tools)))
    bundle = types.SimpleNamespace(name="ChimeraX-MDShO")
    init.bundle_api.initialize(session, bundle)
    init.bundle_api.initialize(session, bundle)              # again (reinstall): one handler
    assert len(uninstalled) == 1 and attach.is_registered(session)
    assert len(_mdsho_menus(window)) == 1

    toolshed.triggers.activate_trigger("bundle uninstalled", types.SimpleNamespace(name="X"))
    assert attach.is_registered(session) and len(_mdsho_menus(window)) == 1   # not this one
    toolshed.triggers.activate_trigger("bundle uninstalled", bundle)
    assert not attach.is_registered(session) and not menu.is_registered(session)
    assert _mdsho_menus(window) == [] and session.triggers.handlers["add models"] == []
    assert [t.deleted for t in tools] == [True, True, True, False]
    assert all(t.discarded for t in tools[:3])
    assert uninstalled == []                                 # the handler removed itself

    init.bundle_api.initialize(session, bundle)              # finish (unload) removes it too
    init.bundle_api.finish(session, bundle)
    assert uninstalled == [] and not attach.is_registered(session)

    # uninstalled without the trigger (a restart pending): the "add models" handler stops
    # itself once the bundle's own modules can't be imported, and only then
    attach.register(session)

    def missing(name):
        def on_add_models(session, models):
            raise ModuleNotFoundError(f"No module named '{name}'", name=name)
        return on_add_models

    monkeypatch.setattr(attach, "on_add_models", missing("numpy"))
    with pytest.raises(ModuleNotFoundError):
        session.triggers.activate_trigger("add models", [])
    assert attach.is_registered(session)
    monkeypatch.setattr(attach, "on_add_models", missing(f"{attach.__package__}.mdsho_data"))
    session.triggers.activate_trigger("add models", [])
    assert not attach.is_registered(session)
