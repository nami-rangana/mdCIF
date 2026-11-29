"""Look-ups in public databases for the provenance draft (:mod:`mdcif.autoprov`).

- **RCSB PDB** (data API, GraphQL): an entry's title and method, its polymer entities (name,
  sequence, organism, UniProt accession) and its ligands.
- **PDB-IHM**: integrative structures of the same proteins, found through the RCSB search API,
  which indexes the PDB-IHM archive (``structure_determination_methodology = integrative``).
- **MDDB** (``mdposit.mddbr.eu``): simulations of the same proteins (UniProt accession) or
  built from the same PDB entry.

Requests carry only public accessions (a PDB ID, UniProt accessions); nothing about the user
or the run is sent. Network failures raise :class:`DatabaseError`.
"""

from __future__ import annotations

import json
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass, field

from . import __version__
from .mddb import API as MDDB_API

RCSB_GRAPHQL = "https://data.rcsb.org/graphql"
RCSB_SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
RCSB_URL = "https://www.rcsb.org/structure/{}"
IHM_URL = "https://pdb-ihm.org/entry.html?{}"
MDDB_URL = "https://mdposit.mddbr.eu/#/id/{}/overview"
TIMEOUT = 60
MAX_RELATED = 25            # entries listed per database


class DatabaseError(Exception):
    """A database could not be reached or answered with something unreadable."""


def request_json(url, *, body=None, params=None, timeout=TIMEOUT):
    """GET (or POST ``body`` as JSON) and decode the JSON answer; ``None`` for an empty one."""
    if params:
        url += "?" + urllib.parse.urlencode(params)
    headers = {"User-Agent": f"mdcif/{__version__}"}
    data = None
    if body is not None:
        data = json.dumps(body).encode()
        headers["Content-Type"] = "application/json"
    req = urllib.request.Request(url, data=data, headers=headers)
    host = urllib.parse.urlsplit(url).netloc
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            text = r.read()
    except (urllib.error.URLError, OSError) as exc:
        raise DatabaseError(f"{host}: {exc}") from exc
    try:
        return json.loads(text) if text.strip() else None
    except ValueError as exc:
        raise DatabaseError(f"{host}: answer is not JSON") from exc


# ---------------------------------------------------------------- RCSB PDB

@dataclass
class Entity:
    """A polymer entity of a PDB entry."""

    id: str                     # entity id within the entry ("1")
    name: str                   # readable name: UniProt name (+ fragment), else description
    description: str            # pdbx_description as deposited
    sequence: str               # one-letter, canonical
    kind: str                   # Protein | DNA | RNA | ...
    copies: int = 1
    chains: list[str] = field(default_factory=list)
    organism: str = ""
    uniprot: list[str] = field(default_factory=list)


@dataclass
class Ligand:
    id: str                     # chemical component id (BTN)
    name: str
    copies: int = 1


@dataclass
class PdbEntry:
    id: str
    title: str
    method: str                 # "SOLUTION NMR", ...; "integrative" for PDB-IHM entries
    methodology: str            # experimental | integrative | computational
    entities: list[Entity] = field(default_factory=list)
    ligands: list[Ligand] = field(default_factory=list)
    citation: str = ""          # "title (journal year), doi:..."
    year: int | None = None
    doi: str = ""

    @property
    def url(self) -> str:
        return (IHM_URL if self.methodology == "integrative" else RCSB_URL).format(self.id)

    @property
    def uniprot(self) -> list[str]:
        return list(dict.fromkeys(u for e in self.entities for u in e.uniprot))


_ENTRY_QUERY = """query($ids: [String!]!) { entries(entry_ids: $ids) {
  rcsb_id  struct { title }  exptl { method }
  rcsb_entry_info { structure_determination_methodology }
  rcsb_primary_citation { title year pdbx_database_id_DOI rcsb_journal_abbrev }
  polymer_entities {
    rcsb_polymer_entity_container_identifiers { entity_id uniprot_ids auth_asym_ids }
    entity_poly { pdbx_seq_one_letter_code_can rcsb_entity_polymer_type }
    rcsb_polymer_entity { pdbx_description pdbx_fragment pdbx_number_of_molecules
                          rcsb_polymer_name_combined { names } }
    rcsb_entity_source_organism { scientific_name } }
  nonpolymer_entities {
    rcsb_nonpolymer_entity { pdbx_description pdbx_number_of_molecules }
    nonpolymer_comp { chem_comp { id name } } }
} }"""


def readable(text: str | None) -> str:
    """'B1 DOMAIN' -> 'B1 domain': all-caps PDB text in sentence case (mixed case is kept)."""
    text = " ".join((text or "").split())
    if not text or text != text.upper():
        return text
    words = [w if len(w) == 1 or any(c.isdigit() for c in w) else w.lower()
             for w in text.split()]
    out = " ".join(words)
    return out[:1].upper() + out[1:]


def _entity(pe: dict) -> Entity:
    ids = pe.get("rcsb_polymer_entity_container_identifiers") or {}
    poly = pe.get("entity_poly") or {}
    info = pe.get("rcsb_polymer_entity") or {}
    names = (info.get("rcsb_polymer_name_combined") or {}).get("names") or []
    description = " ".join((info.get("pdbx_description") or "").split())
    fragment = readable(info.get("pdbx_fragment"))
    if names:
        name = names[0] + (f", {fragment}" if fragment and fragment.lower() not in
                           names[0].lower() else "")
    else:
        name = readable(description)
    organisms = [o.get("scientific_name") for o in pe.get("rcsb_entity_source_organism") or []
                 if o.get("scientific_name")]
    return Entity(id=str(ids.get("entity_id") or ""), name=name, description=description,
                  sequence=(poly.get("pdbx_seq_one_letter_code_can") or "").replace("\n", ""),
                  kind=poly.get("rcsb_entity_polymer_type") or "",
                  copies=int(info.get("pdbx_number_of_molecules") or 1),
                  chains=list(ids.get("auth_asym_ids") or []),
                  organism=organisms[0] if organisms else "",
                  uniprot=list(ids.get("uniprot_ids") or []))


def _entry(d: dict) -> PdbEntry:
    info = d.get("rcsb_entry_info") or {}
    methodology = info.get("structure_determination_methodology") or ""
    methods = [m.get("method") for m in d.get("exptl") or [] if m.get("method")]
    cit = d.get("rcsb_primary_citation") or {}
    doi = cit.get("pdbx_database_id_DOI") or ""
    year = cit.get("year")
    where = " ".join(str(x) for x in (cit.get("rcsb_journal_abbrev"), year) if x)
    citation = (cit.get("title") or "").strip()
    if citation:
        citation += (f" ({where})" if where else "") + (f", doi:{doi}" if doi else "")
    ligands = []
    for ne in d.get("nonpolymer_entities") or []:
        comp = (ne.get("nonpolymer_comp") or {}).get("chem_comp") or {}
        info_ne = ne.get("rcsb_nonpolymer_entity") or {}
        if comp.get("id"):
            ligands.append(Ligand(comp["id"], comp.get("name") or info_ne.get("pdbx_description")
                                  or "", int(info_ne.get("pdbx_number_of_molecules") or 1)))
    entities = sorted((_entity(pe) for pe in d.get("polymer_entities") or []),
                      key=lambda e: int(e.id) if e.id.isdigit() else 0)
    return PdbEntry(id=d["rcsb_id"], title=" ".join(((d.get("struct") or {}).get("title")
                                                     or "").split()),
                    method=", ".join(methods) or methodology, methodology=methodology,
                    entities=entities, ligands=ligands, citation=citation, year=year, doi=doi)


def pdb_entries(ids) -> dict[str, PdbEntry]:
    """RCSB entries by ID (experimental or integrative); unknown IDs are left out."""
    ids = [str(i).upper() for i in ids]
    if not ids:
        return {}
    d = request_json(RCSB_GRAPHQL, body={"query": _ENTRY_QUERY, "variables": {"ids": ids}})
    if not d or "data" not in d:
        raise DatabaseError(f"data.rcsb.org: unexpected answer {str(d)[:200]}")
    return {e["rcsb_id"]: _entry(e) for e in (d["data"].get("entries") or []) if e}


def pdb_entry(pdb_id: str) -> PdbEntry:
    """One RCSB entry; ``KeyError`` when the PDB does not hold it."""
    found = pdb_entries([pdb_id])
    if pdb_id.upper() not in found:
        raise KeyError(f"{pdb_id} is not in the PDB")
    return found[pdb_id.upper()]


def _search_ids(nodes, return_type="entry") -> list[str]:
    body = {"query": {"type": "group", "logical_operator": "and", "nodes": nodes},
            "return_type": return_type,
            "request_options": {"return_all_hits": True,
                                "results_content_type": ["experimental", "computational"]}}
    d = request_json(RCSB_SEARCH, body=body)      # no hits: an empty answer (HTTP 204)
    return [r["identifier"] for r in (d or {}).get("result_set") or []]


def _text(attribute, operator, value):
    return {"type": "terminal", "service": "text",
            "parameters": {"attribute": attribute, "operator": operator, "value": value}}


# ---------------------------------------------------------------- related entries

@dataclass
class Related:
    """An entry of another database about the same molecule (listed, never copied)."""

    database: str               # "MDDB" | "PDB-IHM"
    accession: str
    title: str
    summary: str
    url: str


def ihm_entries(uniprot, exclude=()) -> tuple[int, list[PdbEntry]]:
    """Integrative (PDB-IHM) entries holding any of these UniProt accessions.

    Returns the number of hits and the details of the first :data:`MAX_RELATED`.
    """
    if not uniprot:
        return 0, []
    ids = _search_ids([
        _text("rcsb_entry_info.structure_determination_methodology", "exact_match",
              "integrative"),
        _text("rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers."
              "database_accession", "in", list(uniprot))])
    ids = [i for i in ids if i.upper() not in {x.upper() for x in exclude}]
    found = pdb_entries(ids[:MAX_RELATED])
    return len(ids), [found[i] for i in ids[:MAX_RELATED] if i in found]


def mddb_simulations(uniprot=(), pdb_id=None, *, api=MDDB_API) -> tuple[int, list[dict]]:
    """MDDB projects of these UniProt accessions or built from ``pdb_id``.

    Returns the number of matching projects and the records of the first
    :data:`MAX_RELATED` (each with ``accession``, ``mdcount`` and ``metadata``).
    """
    conditions = []
    if uniprot:
        conditions.append("uniprotId=eq=" + ",".join(f"'{u}'" for u in uniprot))
    if pdb_id:
        conditions.append(f"pdbId=eq='{pdb_id.upper()}'")
    if not conditions:
        return 0, []
    d = request_json(f"{api}/projects", params={"filter": ";".join(conditions),
                                                "limit": MAX_RELATED})
    if not isinstance(d, dict):
        raise DatabaseError(f"MDDB: unexpected answer {str(d)[:200]}")
    return int(d.get("filteredCount") or 0), list(d.get("projects") or [])


def mddb_summary(record: dict) -> str:
    """'Amber 8, Amber Parm99, TIP3P, 1000 ns at 300 K, from PDB 2GB1'."""
    m = record.get("metadata") or {}
    length = m.get("mdTime") or m.get("LENGTH")
    parts = [" ".join(str(x) for x in (m.get("PROGRAM"), m.get("VERSION")) if x),
             ", ".join(m.get("FF") or []), m.get("WAT") or "",
             (f"{length:g} ns" if isinstance(length, (int, float)) else "")
             + (f" at {m['TEMP']:g} K" if isinstance(m.get("TEMP"), (int, float)) else "")]
    method = (m.get("METHOD") or "").strip()
    if method and "classical" not in method.lower():
        parts.append(method)
    if (record.get("mdcount") or 1) > 1:
        parts.append(f"{record['mdcount']} MDs")
    if m.get("PDBIDS"):
        parts.append("from PDB " + ", ".join(m["PDBIDS"]))
    return ", ".join(p for p in parts if p)


def related_mddb(record: dict) -> Related:
    m = record.get("metadata") or {}
    acc = record.get("accession") or ""
    return Related("MDDB", acc, m.get("NAME") or acc, mddb_summary(record), MDDB_URL.format(acc))


def related_ihm(entry: PdbEntry, identity: str = "") -> Related:
    bits = [f"{entry.year}" if entry.year else "", f"doi:{entry.doi}" if entry.doi else "",
            identity]
    return Related("PDB-IHM", entry.id, entry.title, ", ".join(b for b in bits if b), entry.url)
