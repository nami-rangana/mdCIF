"""mdsho.mddb without the network: MDDB records copied from the API, downloads stood in by AdK."""

import copy
import json

import pytest

from mdsho import mddb
from mdsho.provenance import load_provenance, save_provenance

# The parts of the MDDB record of MD-A000GI (2026-11-27) that mdsho reads. One MD of 1 us at
# 1 ps per frame, while the entry's LENGTH still says 10 ns.
GB1 = {
    "accession": "MD-A000GI", "mdcount": 1, "mds": ["replica 1"], "mdref": 0, "mdNumber": 1,
    "metadata": {
        "PDBIDS": ["2GB1"], "NAME": "MoDEL 2GB1",
        "DESCRIPTION": "10 ns simulation of 2GB1 pdb structure from MoDEL dataset",
        "AUTHORS": ["Tim Meyer", "Marco D'Abramo", "Modesto Orozco"],
        "PROGRAM": "Amber", "VERSION": "8", "METHOD": "Classical MD",
        "LICENSE": "This trajectory dataset is released under a Creative Commons Attribution "
                   "4.0 International Public License",
        "CITATION": "DOI: 10.1016/j.str.2010.07.013", "LENGTH": 10, "TIMESTEP": 2,
        "FF": ["Amber Parm99"], "TEMP": 300, "WAT": "TIP3P", "BOXTYPE": "Octahedral",
        "ENSEMBLE": "NPT", "PROTRES": 56, "NA": 0, "CL": 0, "LIGANDS": [], "FRAMESTEP": 0.001,
        "mdName": "replica 1", "mdFrames": 1000000, "mdTime": 1000, "mdAtoms": 855,
    },
}


def _md7_of_25():
    """MD 7 of an mdCATH entry, where each MD has its own temperature."""
    rec = copy.deepcopy(GB1)
    rec.update(accession="MD-A0081H", mdcount=25, mdNumber=7, mds=[f"md{i}" for i in range(25)])
    rec["metadata"].update(NAME="mdCATH 1bikA00", TEMP=348, mdName="348_rep2", LENGTH=None,
                           mdFrames=450, mdTime=450, FRAMESTEP=1, PROGRAM="ACEMD")
    return rec


def test_split_accession():
    assert mddb._split("MD-A000GI", None) == ("MD-A000GI", None)
    assert mddb._split(" MD-A000GI.2 ", None) == ("MD-A000GI", 2)
    assert mddb._split("MD-A000GI", 3) == ("MD-A000GI", 3)
    with pytest.raises(ValueError):
        mddb._split("MD-A000GI.2", 3)


def test_provenance_from_mddb():
    p = mddb.provenance_from_mddb(GB1, stride=100, selection="protein and not _H")
    s = p.simulation
    assert (s.engine, s.engine_version, s.water_model, s.ensemble) == (
        "AMBER", "8", "TIP3P", "NPT")
    assert [(f.name, f.details) for f in s.force_fields] == [("Parm99", "none")]
    assert s.solvent_type == "explicit"
    assert (s.temperature, s.timestep, s.num_replicas, s.sampling_method) == (
        300, 0.002, 1, "unbiased")                   # MDDB fs -> ps
    assert s.length == 1_000_000                     # ps: this MD's 1000 ns, not the stale LENGTH
    assert s.box_type == "truncated-octahedron"      # 'Octahedral' in the MDDB
    assert "LENGTH 10 ns" in s.details and "box octahedral" not in s.details
    assert "10.1016/j.str.2010.07.013" in s.details
    assert s.frame_interval == pytest.approx(100)    # 1 ps per frame x stride 100
    assert p.trajectory_accession == "MD-A000GI"     # one MD: the entry
    assert p.trajectory_database == "MDDB" and p.trajectory_doi == ""
    assert p.source_structure == "2GB1" and p.reference_PDB_id == ""
    assert p.authors == ["Tim Meyer", "Marco D'Abramo", "Modesto Orozco"]
    assert p.composition == "protein (56 residues) in TIP3P water"
    assert p.frames_used.startswith("1 frame in 100 of the 1000000 frames of MD-A000GI, "
                                    "10000 frames")
    assert p.modes.method == "PCA" and p.clustering.method == ""   # template defaults

    q = mddb.provenance_from_mddb(_md7_of_25())
    assert q.trajectory_accession == "MD-A0081H.7"
    assert q.simulation.temperature == 348
    assert "MD 7 of 25 (348_rep2)" in q.simulation.details
    assert q.simulation.frame_interval == 1000 and q.frames_used.startswith("every frame")


def test_save_provenance_round_trip(tmp_path):
    p = mddb.provenance_from_mddb(GB1, stride=100)
    path = tmp_path / "provenance.yaml"
    save_provenance(p, path, header="first line\nsecond line")
    text = path.read_text(encoding="utf-8")
    assert text.startswith("# first line\n# second line\ndataset:\n")
    assert load_provenance(path) == p


@pytest.fixture()
def offline(monkeypatch, adk_files, tmp_path_factory):
    """mddb.project and mddb._download stood in: 'MD-TEST01' has one MD of 196 frames, and its
    downloads are protein heavy atoms of AdK (98 frames)."""
    mda = pytest.importorskip("MDAnalysis")
    src = tmp_path_factory.mktemp("adk")
    u = mda.Universe(*adk_files)
    heavy = u.select_atoms("protein and not name H*")
    heavy.write(src / "adk.pdb")
    with mda.Writer(str(src / "adk.xtc"), heavy.n_atoms) as w:
        for _ in u.trajectory:
            w.write(heavy)
    record = copy.deepcopy(GB1)
    record["accession"] = "MD-TEST01"
    record["metadata"].update(mdFrames=196, mdTime=196, FRAMESTEP=0.01)
    calls = []

    def project(accession, md=None, *, api=mddb.API):
        if not accession.startswith("MD-TEST01"):
            raise KeyError(f"{accession} is not in the MDDB")
        return copy.deepcopy(record)

    def download(url, dest):
        calls.append(url)
        dest.write_bytes((src / ("adk.pdb" if "/structure?" in url else "adk.xtc")).read_bytes())
        return dest

    monkeypatch.setattr(mddb, "project", project)
    monkeypatch.setattr(mddb, "_download", download)
    return calls, heavy.n_atoms


def test_fetch(offline, tmp_path):
    calls, n_atoms = offline
    prov_path = tmp_path / "provenance.yaml"
    dl = mddb.fetch("MD-TEST01", tmp_path / "mddb", max_frames=100, provenance=prov_path)
    assert dl.accession == "MD-TEST01.1" and (dl.stride, dl.n_frames) == (2, 98)
    assert dl.n_atoms == n_atoms and dl.n_frames_total == 196
    assert dl.topology == tmp_path / "mddb" / "MD-TEST01" / "md1.pdb"
    assert dl.trajectory.name == "md1.xtc"
    assert calls[0].endswith("/projects/MD-TEST01.1/structure?selection=protein%20and%20not%20_H")
    assert "/projects/MD-TEST01.1/trajectory?" in calls[1] and "frames=1:196:2" in calls[1]
    info = json.loads((dl.topology.parent / "md1.json").read_text(encoding="utf-8"))
    assert info["request"]["frames"] == "1:196:2"
    assert info["record"]["accession"] == "MD-TEST01"
    assert load_provenance(prov_path) == dl.provenance
    assert prov_path.read_text(encoding="utf-8").startswith("# Drafted by mdsho")
    assert dl.provenance.simulation.frame_interval == pytest.approx(20)
    assert "MD-TEST01.1" in dl.report()

    mddb.fetch("MD-TEST01", tmp_path / "mddb", max_frames=100, provenance=prov_path)
    assert len(calls) == 2                       # same request: nothing downloaded again
    with pytest.raises(RuntimeError, match="expected 196"):   # another stride: fetched again
        mddb.fetch("MD-TEST01", tmp_path / "mddb", max_frames=1000, provenance=prov_path)
    assert len(calls) == 4

    from mdsho.pipeline import load_trajectory

    traj = load_trajectory(dl.topology, dl.trajectory)   # format told from the file
    assert traj.n_frames == 98 and len(traj.analysis) == 214


def test_cli_fetch(offline, tmp_path):
    from typer.testing import CliRunner

    from mdsho.cli import app

    out = tmp_path / "mddb"
    result = CliRunner().invoke(app, ["fetch", "MD-TEST01", "--out", str(out),
                                      "--max-frames", "100"])
    assert result.exit_code == 0, result.output
    assert "98 frames, 1 in 2" in result.output
    assert f"next: mdsho build {out / 'MD-TEST01' / 'md1.pdb'}" in result.output
    assert (out / "MD-TEST01" / "md1_provenance.yaml").exists()

    result = CliRunner().invoke(app, ["fetch", "MD-NOPE00", "--out", str(out)])
    assert result.exit_code == 2 and "not in the MDDB" in result.output
