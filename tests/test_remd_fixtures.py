"""The committed replica-exchange fixtures (tests/data/remd_*, built by tests/make_fixtures.sh).

Every format copy must load with the NetCDF's frame and atom counts and match its coordinates
within 1e-3 A, and every file must still be the one fixture.json describes (sha256). The MBAR
weights of the T-REMD set must not depend on the format the frames are read from (the MELD set
is pmemd-MELD, which mdcif.remd does not read yet).
"""

import hashlib
import json
import shutil
from pathlib import Path

import numpy as np
import pytest

DATA = Path(__file__).parent / "data"
SETS = {  # set: (topology, NetCDF name pattern, rungs)
    "remd_meld_2n2u": ("2N2U_HMR.prmtop", "meld.nc.{:03d}", (27, 28, 29, 30)),
    "remd_trem_2f4k": ("2f4k.prmtop", "remd.nc.{:03d}", (1, 2, 3, 4, 5, 6)),
}
FORMATS = {"dcd": "DCD", "mdcrd": "TRJ", "pdb": "PDB", "xtc": "XTC"}


def _positions(top, traj, fmt, tmp_path):
    mda = pytest.importorskip("MDAnalysis")
    if fmt == "XTC":  # MDAnalysis writes an offset cache next to the file: read a copy
        traj = shutil.copy(traj, tmp_path / Path(traj).name)
    u = mda.Universe(str(top), str(traj), format=fmt)
    return np.array([ts.positions.copy() for ts in u.trajectory])


@pytest.mark.parametrize("name", SETS)
def test_fixture_files_unchanged(name):
    d = DATA / name
    info = json.loads((d / "fixture.json").read_text())
    on_disk = sorted(str(p.relative_to(d)) for p in d.rglob("*")  # skip hidden caches
                     if p.is_file() and p.name != "fixture.json" and not p.name.startswith("."))
    assert on_disk == sorted(info["sha256"])
    for rel, digest in info["sha256"].items():
        assert hashlib.sha256((d / rel).read_bytes()).hexdigest() == digest, rel


@pytest.mark.parametrize("name", SETS)
@pytest.mark.parametrize("ext", FORMATS)
def test_format_copies_match_netcdf(name, ext, tmp_path):
    top, nc, rungs = SETS[name]
    d = DATA / name
    info = json.loads((d / "fixture.json").read_text())
    for r in rungs:
        ref = _positions(d / top, d / nc.format(r), "NCDF", tmp_path)
        assert ref.shape == (len(info["frame_numbers"]), info["source_layout"]["atoms"], 3)
        got = _positions(d / top, d / "formats" / f"test_small.r{r:03d}.{ext}", FORMATS[ext],
                         tmp_path)
        assert got.shape == ref.shape
        np.testing.assert_allclose(got[0], ref[0], rtol=0, atol=1e-3)
        np.testing.assert_allclose(got, ref, rtol=0, atol=1e-3)


@pytest.mark.parametrize("ext", FORMATS)
def test_trem_weights_do_not_depend_on_the_format(ext, tmp_path):
    pytest.importorskip("pymbar")
    pytest.importorskip("mddbmeta")
    from mdcif import remd

    d = DATA / "remd_trem_2f4k"
    info = json.loads((d / "fixture.json").read_text())
    ref = remd.reweight(d, temperature=310.0, verbose=False)
    copies = []
    for r in range(1, 7):   # MDAnalysis may write offset caches next to a file: read copies
        copies.append(shutil.copy(d / "formats" / f"test_small.r{r:03d}.{ext}", tmp_path))
    rw = remd.reweight(d, trajectories=copies, frame_numbers=info["frame_numbers"],
                       temperature=310.0, verbose=False)
    np.testing.assert_array_equal(rw.weights, ref.weights)
    np.testing.assert_array_equal(rw.frames.frame, ref.frames.frame)
    traj_ref = remd.load_trajectory(ref)
    traj = remd.load_trajectory(rw, traj_format=FORMATS[ext])
    np.testing.assert_allclose(traj.raw, traj_ref.raw, rtol=0, atol=1e-3)
    np.testing.assert_array_equal(traj.weights, traj_ref.weights)
