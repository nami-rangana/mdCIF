"""mdcif.autoprov / `mdcif provenance --pdb/--mddb`, without the network.

The answers of RCSB (GraphQL, search) and the MDDB about 3GB1 were recorded on 2026-11-27 in
tests/data/dbprov/gb1_responses.json; the run files are tests/data/runprov/amber_meld_3gb1.
"""

import copy
import json
from pathlib import Path

import pytest
import yaml

pytest.importorskip("mddbmeta")

from typer.testing import CliRunner  # noqa: E402

from mdcif import autoprov, databases  # noqa: E402
from mdcif import mddb as mddb_mod  # noqa: E402
from mdcif.cli import app  # noqa: E402
from mdcif.provenance import load_provenance  # noqa: E402

DATA = Path(__file__).parent / "data"
GB1_RUN = DATA / "runprov" / "amber_meld_3gb1"
ANSWERS = json.loads((DATA / "dbprov" / "gb1_responses.json").read_text(encoding="utf-8"))
GB1_NAME = "Immunoglobulin G-binding protein G, B1 domain"

# the parts of the MDDB record of MD-A000GI that provenance_from_mddb reads (as in test_mddb)
MD_A000GI = {
    "accession": "MD-A000GI", "mdcount": 1, "mdNumber": 1,
    "metadata": {
        "PDBIDS": ["2GB1"], "NAME": "MoDEL 2GB1", "AUTHORS": ["Tim Meyer", "Modesto Orozco"],
        "PROGRAM": "Amber", "VERSION": "8", "METHOD": "Classical MD", "LENGTH": 10,
        "TIMESTEP": 2, "FF": ["Amber Parm99"], "TEMP": 300, "WAT": "TIP3P", "ENSEMBLE": "NPT",
        "PROTRES": 56, "FRAMESTEP": 0.001, "mdFrames": 1000000, "mdTime": 1000,
    },
}


@pytest.fixture
def offline(monkeypatch):
    """Recorded database answers; returns the list of requests sent."""
    sent = []

    def answer(url, *, body=None, params=None, timeout=60):
        sent.append({"url": url, "body": body, "params": params})
        if url == databases.RCSB_GRAPHQL:
            key = "graphql_" + "_".join(body["variables"]["ids"])
            return copy.deepcopy(ANSWERS[key]["answer"]) if key in ANSWERS else \
                {"data": {"entries": []}}
        if url == databases.RCSB_SEARCH:
            return copy.deepcopy(ANSWERS["search_ihm"]["answer"])
        if url.endswith("/projects"):
            return copy.deepcopy(ANSWERS["mddb_search"]["answer"])
        raise AssertionError(f"unexpected request {url}")

    monkeypatch.setattr(databases, "request_json", answer)
    return sent


def test_run_files_and_pdb(offline):
    d = autoprov.draft([GB1_RUN], pdb="3gb1", show=False)
    # system, from the PDB entry and the run's tleap input
    assert d.value("system.reference_PDB_id") == "3GB1"
    assert d.values["system.reference_PDB_id"].confidence == "high"
    assert d.value("system.name") == GB1_NAME
    assert d.md.chains == ["MTYKLILNGKTLKGETTTEAVDAATAEKVFKQYANDNGVDGEWTYDDATKTFTVTE"]
    assert "tleap sequence" in d.md.source                # this fixture has no prmtop
    assert any("identical (56 residues)" in c for c in d.checks)
    assert d.value("system.composition") == (
        f"{GB1_NAME} (56 residues, UniProt P06654); implicit solvent")
    assert d.value("system.source_structure").startswith("built from sequence by tleap")
    # dataset: a composed title to review, nothing else (no database knows who ran it)
    assert d.values["dataset.title"].confidence == "low"
    assert d.value("dataset.title").startswith(f"{GB1_NAME} (PDB 3GB1): AMBER ff19SB")
    assert any("dataset.title" in r for r in d.review)
    for key in ("dataset.authors", "dataset.trajectory_doi", "dataset.trajectory_accession"):
        assert key in d.missing()
    # simulation: the run files' values, untouched
    assert d.value("simulation.length") == 403650.0 and d.value("simulation.num_replicas") == 30
    assert d.value("simulation.temperature") is None
    # related entries are listed, not copied
    assert [r.accession for r in d.related if r.database == "MDDB"][:2] == ["MD-A000CW",
                                                                            "MD-A000GI"]
    ihm = [r for r in d.related if r.database == "PDB-IHM"]
    assert [r.accession for r in ihm] == ["9A1C", "9A1D"]
    assert "80% identical to 3GB1" in ihm[0].summary
    # only public accessions leave the machine
    text = json.dumps(offline)
    for word in ("3GB1", "P06654"):
        assert word in text
    for private in ("runprov", "meld.mdout", str(Path.home()), "leap"):
        assert private not in text


def test_yaml_and_report(offline, tmp_path):
    d = autoprov.draft([GB1_RUN], pdb="3GB1", show=False)
    out, rep = tmp_path / "p.yaml", tmp_path / "p_report.md"
    d.write_yaml(out, report_name=rep.name)
    d.write_report(rep)
    text = out.read_text()
    assert text.startswith("# Drafted by `mdcif provenance` from the AMBER run files")
    raw = yaml.safe_load(text)
    assert raw["system"]["reference_PDB_id"] == "3GB1"
    assert raw["dataset"]["authors"] == [] and raw["dataset"]["trajectory_doi"] == ""
    assert raw["simulation"]["temperature"] is None
    assert all(v is None for v in raw["clustering"].values())
    prov = load_provenance(out)
    assert prov.name == GB1_NAME and prov.simulation.engine == "AMBER"
    report = rep.read_text()
    for word in ("## Values", "## Dataset and system", "### Checks",
                 "## Related entries (listed, not copied)", "[9A1C](https://pdb-ihm.org/",
                 "MD-A000GI", "## For review", "rewrite it as you like", "## Limits"):
        assert word in report
    js = tmp_path / "p.json"
    d.write_report(js)
    j = json.loads(js.read_text())
    assert j["draft"]["values"]["system.name"]["source"] == "RCSB 3GB1 [entity 1]"
    assert j["fields"]["timestep"]["chosen"]["confidence"] == "high"


def test_cli_prints_values_as_found(offline, tmp_path):
    out = tmp_path / "p.yaml"
    r = CliRunner().invoke(app, ["provenance", str(GB1_RUN), "--pdb", "3GB1", "-o", str(out)])
    assert r.exit_code == 0, r.output
    lines = r.output.splitlines()
    first = {key: next(i for i, line in enumerate(lines) if key in line)
             for key in ("engine_version", "system.reference_PDB_id", "PDB-IHM:",
                         "dataset.title")}
    assert first["engine_version"] < first["system.reference_PDB_id"] < first["PDB-IHM:"] \
        < first["dataset.title"]
    assert yaml.safe_load(out.read_text())["system"]["name"] == GB1_NAME
    # no run files: databases only
    r = CliRunner().invoke(app, ["provenance", "--pdb", "3GB1", "--no-related", "-o",
                                 str(tmp_path / "q.yaml")])
    assert r.exit_code == 0, r.output
    raw = yaml.safe_load((tmp_path / "q.yaml").read_text())
    assert raw["system"]["reference_PDB_id"] == "3GB1"
    assert all(v is None for v in raw["simulation"].values())
    assert not any(q["url"] == databases.RCSB_SEARCH for q in offline[-1:])
    # nothing to work from / an unknown entry
    r = CliRunner().invoke(app, ["provenance", "-o", str(tmp_path / "x.yaml")])
    assert r.exit_code == 2
    r = CliRunner().invoke(app, ["provenance", "--pdb", "9ZZZ", "-o", str(tmp_path / "y.yaml")])
    assert r.exit_code == 2 and "not in the PDB" in r.output
    assert not (tmp_path / "y.yaml").exists()


def test_pdb_only_composition_is_to_review(offline):
    d = autoprov.draft(None, pdb="3GB1", related=False, show=False)
    assert d.values["system.composition"].confidence == "low"
    assert any("system.composition" in r for r in d.review)
    assert d.value("system.name") == GB1_NAME and d.extraction is None
    assert d.value("dataset.title") == f"{GB1_NAME} (PDB 3GB1)"


def test_wrong_entry_is_flagged(offline, monkeypatch):
    other = copy.deepcopy(ANSWERS["graphql_3GB1"]["answer"])
    entity = other["data"]["entries"][0]["polymer_entities"][0]
    entity["entity_poly"]["pdbx_seq_one_letter_code_can"] = "MKVLAAGIVGLLLAGCSSHKEE" * 3
    monkeypatch.setitem(ANSWERS, "graphql_3GB1", {"answer": other})
    d = autoprov.draft([GB1_RUN], pdb="3GB1", related=False, show=False)
    assert any("is 3GB1 the right entry?" in r for r in d.review)
    assert d.values["system.name"].confidence == "low"
    assert d.value("system.composition").startswith("protein chain (56 residues)")


def test_databases_not_reached(monkeypatch, tmp_path):
    def down(url, **kwargs):
        raise databases.DatabaseError("no network")

    monkeypatch.setattr(databases, "request_json", down)
    out = tmp_path / "p.yaml"
    r = CliRunner().invoke(app, ["provenance", str(GB1_RUN), "--pdb", "3GB1", "-o", str(out)])
    assert r.exit_code == 0, r.output                     # the run files' draft is still written
    assert "not reached" in r.output
    raw = yaml.safe_load(out.read_text())
    assert raw["simulation"]["engine"] == "AMBER" and raw["system"]["reference_PDB_id"] == ""


def test_trajectory_held_by_the_mddb(offline, monkeypatch):
    monkeypatch.setattr(mddb_mod, "project", lambda acc, md=None, **kw: copy.deepcopy(MD_A000GI))
    d = autoprov.draft([GB1_RUN], pdb="3GB1", mddb="MD-A000GI", related=False, show=False)
    assert d.value("dataset.trajectory_database") == "MDDB"
    assert d.value("dataset.trajectory_accession") == "MD-A000GI"
    assert d.value("dataset.authors") == ["Tim Meyer", "Modesto Orozco"]
    assert d.values["dataset.title"].confidence == "medium"
    assert d.value("system.name") == GB1_NAME                  # PDB (medium) over MDDB (low)
    ff19 = [{"name": "ff19SB", "details": "none"}]
    assert d.value("simulation.force_fields") == ff19          # run files kept, the MDDB noted
    assert any("simulation.force_fields differs" in r for r in d.review)
    # no run files, no --pdb: the MDDB fills the simulation and names the PDB entry (2GB1,
    # not among the recorded answers, so it is noted and not looked up)
    d = autoprov.draft(None, mddb="MD-A000GI", related=False, show=False)
    assert d.value("simulation.force_fields") == [{"name": "Parm99", "details": "none"}]
    assert d.value("simulation.length") == 1_000_000
    assert "simulation.num_replicas" not in d.values
    assert any("2GB1, named by the MDDB entry, is not in the PDB" in e for e in d.errors)


def test_topology_counts_water_and_ions():
    from MDAnalysisTests.datafiles import PRMncdf

    md = autoprov._read_topology(Path(PRMncdf), "PRMTOP", "bala.prmtop")
    assert md.waters == 870 and md.ions == {"Na+": 1}
    assert len(md.chains) == 1 and set(md.chains[0]) <= set("ACDEFGHIKLMNPQRSTVWY")
    comp = autoprov._composition(md, [], None, "TIP3P")
    assert comp.endswith("870 TIP3P waters, 1 Na+")


def test_sequence_comparison():
    ref = "MTYKLILNGKTLKGETTTEAVDAATAEKVFKQYANDNGVDGEWTYDDATKTFTVTE"
    assert autoprov.match_sequence(ref, ref) == (56, "identical (56 residues)")
    assert autoprov.match_sequence(ref[1:], ref)[1] == "residues 2-56 of its 56"
    mutant = ref[:24] + "A" + ref[25:]
    assert autoprov.match_sequence(mutant, ref)[1].endswith("(1 differ: T25A)")
    assert databases.readable("B1 DOMAIN") == "B1 domain"
    assert databases.readable("Immunoglobulin G") == "Immunoglobulin G"
