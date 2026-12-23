"""Draft a whole provenance YAML from the run's files and public databases, shown as it fills in.

``mdsho provenance [RUN ...] --pdb 3GB1 [--mddb MD-...]`` (or :func:`draft`) goes through:

1. **run files** (:func:`mdsho.runprov.extract`): the ``simulation`` block; and from the run's
   topology and tleap input, what was simulated (protein chains, water, ions) and what it was
   built from (``system.source_structure``);
2. **the PDB entry** (RCSB): ``system.reference_PDB_id``, ``system.name`` and the molecule in
   ``system.composition``, after checking that the simulated sequence is the entry's;
3. **the MDDB entry** that holds this trajectory, if there is one (``mddb=``): the ``dataset``
   block (authors, database, accession) and what the run files did not give;
4. **related entries**: MDDB simulations and PDB-IHM integrative structures of the same
   protein (UniProt accession). They are other people's simulations and models, so they are
   listed in the report and nothing is copied from them;
5. ``dataset.title``, composed from the values above (low confidence, to be rewritten).

Every value keeps its source and a confidence (high / medium / low, as in runprov); a value no
file or database states stays empty. Who ran the simulation and the trajectory's DOI are in no
database unless the trajectory was deposited (``mddb=``).
"""

from __future__ import annotations

import dataclasses
import difflib
import re
import warnings
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from . import units
from .provenance import (
    QUANTITIES,
    Provenance,
    SimulationInfo,
    provenance_from_dict,
    provenance_to_dict,
)

DATASET = ("title", "authors", "trajectory_doi", "trajectory_database", "trajectory_accession")
SYSTEM = ("name", "source_structure", "reference_PDB_id", "composition")
SIMULATION = tuple(f.name for f in dataclasses.fields(SimulationInfo))
# the run-file field (runprov) each simulation key is read from
RUN_FIELD = {"force_fields": "force_field", "solvent_type": "water_model",
             "implicit_solvent_model": "water_model", "engine_details": "engine"}
KEYS = ([f"dataset.{f}" for f in DATASET] + [f"system.{f}" for f in SYSTEM]
        + [f"simulation.{f}" for f in SIMULATION])
RANK = {"high": 2, "medium": 1, "low": 0}
WHY_EMPTY = {
    "dataset.title": "needs a system name (pass --pdb)",
    "dataset.authors": "who ran the simulation is in no database unless the trajectory was "
                       "deposited (--mddb)",
    "dataset.trajectory_doi": "deposit the trajectory (e.g. Zenodo) and add its DOI",
    "dataset.trajectory_database": "only for a trajectory held by a database (--mddb)",
    "dataset.trajectory_accession": "only for a trajectory held by a database (--mddb)",
    "system.name": "pass --pdb, or name the system yourself",
    "system.source_structure": "no tleap input states it (and no --mddb entry)",
    "system.reference_PDB_id": "pass --pdb",
    "system.composition": "no readable topology or tleap input, and no --pdb",
}

# residue names in MD topologies
WATERS = {"WAT", "HOH", "SOL", "TIP3", "TIP3P", "TP3", "T3P", "TIP4", "TIP4P", "T4P", "T4E",
          "TIP5", "TIP5P", "SPC", "SPCE", "OPC", "OPC3", "H2O", "TIP"}
IONS = {"NA": "Na+", "NA+": "Na+", "SOD": "Na+", "CL": "Cl-", "CL-": "Cl-", "CLA": "Cl-",
        "K": "K+", "K+": "K+", "POT": "K+", "MG": "Mg2+", "MG2": "Mg2+", "CAL": "Ca2+",
        "CA2": "Ca2+", "ZN": "Zn2+", "ZN2": "Zn2+", "LI": "Li+", "RB": "Rb+", "CS": "Cs+",
        "BR": "Br-", "IOD": "I-", "F": "F-"}
CAPS = {"ACE", "NME", "NHE", "NH2", "FOR"}
TOPOLOGY_FORMATS = {"prmtop": "PRMTOP", "psf": "PSF", "tpr": "TPR", "gro": "GRO", "pdb": "PDB"}
_SEQUENCE = re.compile(r"=\s*sequence\s*\{([^}]*)\}", re.I | re.S)
_LOADPDB = re.compile(r"=\s*loadpdb\s+[\"']?([^\s\"']+)", re.I)


@dataclass
class Value:
    value: Any
    confidence: str             # high | medium | low
    source: str                 # file, database entry, or "--pdb"
    note: str = ""


@dataclass
class MdSystem:
    """What the run's topology (or tleap input) says was simulated."""

    source: str                 # file read
    chains: list[str]           # one-letter sequences of the protein chains
    waters: int | None = None   # None: unknown (a tleap sequence holds no solvent)
    ions: dict[str, int] = field(default_factory=dict)
    other: dict[str, int] = field(default_factory=dict)

    def describe(self) -> str:
        n = len(self.chains)
        lengths = "/".join(str(len(c)) for c in self.chains)
        text = f"{n} protein chain{'s' if n != 1 else ''} ({lengths} residues)" if n else \
            "no protein"
        if self.waters:
            text += f", {self.waters:,} waters"
        if self.ions:
            text += ", " + ", ".join(f"{c} {k}" for k, c in self.ions.items())
        if self.other:
            text += ", " + ", ".join(f"{c} {k}" for k, c in self.other.items())
        return f"{text}, from {self.source}"


@dataclass
class ChainMatch:
    chain: int                  # index into MdSystem.chains
    entity: Any                 # databases.Entity
    same: int                   # identical residues
    length: int                 # residues of the simulated chain
    text: str                   # human-readable comparison

    @property
    def good(self) -> bool:
        """At least 90% of the simulated chain is found in the entity."""
        return self.same >= 0.9 * max(self.length, 1)


@dataclass
class Draft:
    """The provenance drafted by :func:`draft`, with the source of every value."""

    values: dict[str, Value] = field(default_factory=dict)
    alternatives: dict[str, list[Value]] = field(default_factory=dict)
    extraction: Any = None      # runprov.Extraction, or None without run files
    md: MdSystem | None = None
    entry: Any = None           # databases.PdbEntry
    mddb_record: dict | None = None
    checks: list[str] = field(default_factory=list)
    review: list[str] = field(default_factory=list)
    related: list = field(default_factory=list)          # databases.Related
    related_counts: dict[str, str] = field(default_factory=dict)
    errors: list[str] = field(default_factory=list)
    sources: list[str] = field(default_factory=list)

    # ------------------------------------------------------------ values
    def value(self, key: str):
        v = self.values.get(key)
        return v.value if v else None

    def missing(self) -> list[str]:
        return [k for k in KEYS if k not in self.values]

    def to_dict(self) -> dict:
        """The provenance YAML layout; unknown values empty, analysis/clustering/modes null."""
        d = provenance_to_dict(Provenance())
        for block in ("dataset", "system"):
            for name in d[block]:
                v = self.value(f"{block}.{name}")
                d[block][name] = v if v is not None else ([] if name == "authors" else "")
        d["simulation"] = {name: self.value(f"simulation.{name}") for name in d["simulation"]}
        for block in ("analysis", "clustering", "modes"):
            d[block] = {k: None for k in d[block]}
        return d

    def provenance(self) -> Provenance:
        return provenance_from_dict(self.to_dict())

    # ------------------------------------------------------------ output
    def header(self, report_name: str | None = None) -> str:
        return "\n".join([
            f"Drafted by `mdsho provenance` from {', '.join(self.sources) or 'nothing'}.",
            "Empty (null / \"\") = not found in the files or databases; nothing was guessed."
            + (f" Sources and confidence: {report_name}." if report_name else ""),
            "Check the items marked for review in the report; fill in what no file or database "
            "holds.",
            "analysis / clustering / modes are left empty: `mdsho build` then uses its defaults.",
        ])

    def write_yaml(self, path, report_name: str | None = None) -> None:
        import yaml

        text = yaml.safe_dump(self.to_dict(), sort_keys=False, allow_unicode=True, width=100)
        head = "".join(f"# {line}".rstrip() + "\n"
                       for line in self.header(report_name).splitlines())
        Path(path).write_text(head + text, encoding="utf-8")

    def write_report(self, path) -> None:
        import json

        path = Path(path)
        if path.suffix.lower() == ".json":
            d = {}
            if self.extraction is not None:
                from .runprov.output import report_dict
                d = report_dict(self.extraction)
            d["draft"] = self.report_dict()
            path.write_text(json.dumps(d, indent=1, default=str) + "\n", encoding="utf-8")
        else:
            path.write_text(self.report_markdown(), encoding="utf-8")

    def report_dict(self) -> dict:
        return {
            "sources": self.sources,
            "values": {k: {"value": v.value, "confidence": v.confidence, "source": v.source,
                           "note": v.note} for k, v in self.values.items()},
            "alternatives": {k: [vars(a) for a in alts] for k, alts in self.alternatives.items()},
            "missing": {k: WHY_EMPTY.get(k, "") for k in self.missing()},
            "pdb_entry": None if self.entry is None else {
                "id": self.entry.id, "title": self.entry.title, "method": self.entry.method,
                "url": self.entry.url, "citation": self.entry.citation,
                "uniprot": self.entry.uniprot},
            "md_system": None if self.md is None else vars(self.md),
            "checks": self.checks, "review": self.review,
            "related": [vars(r) for r in self.related], "related_counts": self.related_counts,
            "errors": self.errors,
        }

    def _sections(self) -> list[str]:
        L = ["## Dataset and system", ""]
        if self.entry is not None:
            e = self.entry
            L += [f"PDB entry [{e.id}]({e.url}): {e.title} ({e.method})"
                  + (f". Citation: {e.citation}" if e.citation else ""), ""]
        if self.md is not None:
            L += [f"Simulated system: {self.md.describe()}", ""]
        L += ["| field | value | confidence | source | notes |", "|---|---|---|---|---|"]
        for key in KEYS[:len(DATASET) + len(SYSTEM)]:
            v = self.values.get(key)
            alts = "; ".join(f"{a.value} ({a.source}, {a.confidence})"
                             for a in self.alternatives.get(key, []))
            notes = "; ".join(x for x in ((v.note if v else WHY_EMPTY.get(key, "")),
                                          f"also: {alts}" if alts else "") if x)
            L.append("| " + " | ".join(_cell(x) for x in (
                key, _fmt(v.value) if v else "—", v.confidence if v else "",
                v.source if v else "", notes)) + " |")
        L += ["", "### Checks", ""] + ([f"- {_cell(c)}" for c in self.checks] or ["- none"])
        if self.errors:
            L += ["", "### Not reached", ""] + [f"- {_cell(x)}" for x in self.errors]
        L += ["", "## Related entries (listed, not copied)", "",
              "Simulations and models of the same protein by others: useful to compare with, "
              "but they do not describe this run.", ""]
        for db in ("MDDB", "PDB-IHM"):
            rows = [r for r in self.related if r.database == db]
            if db in self.related_counts:
                L.append(f"**{db}:** {self.related_counts[db]}")
                L.append("")
            if rows:
                L += ["| entry | title | summary |", "|---|---|---|"]
                L += [f"| [{r.accession}]({r.url}) | {_cell(r.title)} | {_cell(r.summary)} |"
                      for r in rows]
                L.append("")
        return L

    def report_markdown(self) -> str:
        if self.extraction is not None:
            from .runprov.output import report_markdown
            return report_markdown(self.extraction, extra_sections=self._sections(),
                                   extra_review=self.review,
                                   sources=", ".join(self.sources))
        L = ["# Provenance draft report", "", f"- **Sources:** {', '.join(self.sources)}", ""]
        L += self._sections()
        L += ["## For review", ""] + ([f"- {_cell(x)}" for x in self.review] or ["- nothing"])
        L.append("")
        return "\n".join(L)

    def summary(self) -> str:
        filled = [k for k in KEYS if k in self.values]
        lines = [f"{len(filled)}/{len(KEYS)} fields filled from {', '.join(self.sources)}"]
        empty = self.missing()
        if empty:
            lines.append("  empty: " + ", ".join(empty))
        lines += [f"  review: {x}" for x in self.review]
        lines += [f"  not reached: {x}" for x in self.errors]
        return "\n".join(lines)

    def table(self, status: str = "") -> str:
        """Markdown table of every field (the notebook's live view)."""
        L = [f"**Provenance draft**{' · ' + status if status else ''}", "",
             "| block | field | value | confidence | source |", "|---|---|---|---|---|"]
        last = None
        for key in KEYS:
            block, name = key.split(".")
            v = self.values.get(key)
            val = "—" if v is None else _fmt(v.value, name)
            if len(val) > 90:
                val = val[:88] + "…"
            L.append("| " + " | ".join(_cell(x) for x in (
                block if block != last else "", name, val, v.confidence if v else "",
                v.source if v else "")) + " |")
            last = block
        notes = self.checks + [f"review: {x}" for x in self.review] + \
            [f"not reached: {x}" for x in self.errors]
        if notes:
            L += [""] + [f"- {_cell(n)}" for n in notes]
        if self.related_counts:
            L += [""] + [f"- related in {db}: {_cell(text)}"
                         for db, text in self.related_counts.items()]
        return "\n".join(L)

    def _repr_markdown_(self) -> str:
        return self.table()


def _cell(v) -> str:
    return ("" if v is None else str(v)).replace("|", "\\|").replace("\n", " ")


def _fmt(v, name: str | None = None) -> str:
    if v is None:
        return "—"
    if name in QUANTITIES and isinstance(v, (int, float)) and not isinstance(v, bool):
        return units.describe(v, QUANTITIES[name])
    if isinstance(v, float):
        return f"{v:g}"
    if isinstance(v, list):
        return "; ".join(_ff(x) for x in v) or "—"
    return str(v)


def _ff(x) -> str:
    """A force-field row as one label: its name, or its description when it is 'other'."""
    if isinstance(x, dict):
        name, details = x.get("name"), x.get("details")
        return str(details if name == "other" else name)
    return str(x)


# ---------------------------------------------------------------- live views

class _Quiet:
    def status(self, text): pass
    def extraction(self, ex): pass
    def set(self, key, v): pass
    def note(self, text): pass
    def done(self, d): pass



class _Printer(_Quiet):
    """Terminal: one line per value as it is found."""

    def __init__(self, echo=print):
        self.echo = echo

    def status(self, text):
        self.echo(text)

    def extraction(self, ex):
        self.echo(ex.summary())

    def set(self, key, v):
        val = _fmt(v.value)
        val = val if len(val) <= 60 else val[:59] + "…"
        self.echo(f"  {key:29s} {val:60s} {v.confidence:6s} {v.source}".rstrip())

    def note(self, text):
        self.echo(f"  {text}")

    def done(self, d):
        self.echo(d.summary())


class _Notebook(_Quiet):
    """Jupyter: a table of every field, updated in place as values arrive."""

    def __init__(self, d: Draft):
        from IPython.display import Markdown, display

        self.d, self.Markdown, self.state = d, Markdown, "starting"
        self.handle = display(Markdown(d.table(self.state)), display_id=True)

    def _show(self):
        self.handle.update(self.Markdown(self.d.table(self.state)))

    def status(self, text):
        self.state = text
        self._show()

    def extraction(self, ex):
        self._show()

    def set(self, key, v):
        self._show()

    def note(self, text):
        self._show()

    def done(self, d):
        self.state = f"done: {len(KEYS) - len(d.missing())}/{len(KEYS)} fields filled"
        self._show()


def _in_notebook() -> bool:
    try:
        from IPython import get_ipython
    except ImportError:
        return False
    shell = get_ipython()
    return shell is not None and type(shell).__name__ == "ZMQInteractiveShell"


# ---------------------------------------------------------------- run files: what was simulated

def match_sequence(md: str, ref: str) -> tuple[int, str]:
    """Identical residues of ``md`` in ``ref`` and a one-line comparison."""
    sm = difflib.SequenceMatcher(None, md, ref, autojunk=False)
    blocks = [b for b in sm.get_matching_blocks() if b.size]
    same = sum(b.size for b in blocks)
    if md == ref:
        return same, f"identical ({len(md)} residues)"
    if same == len(md) and blocks:
        first, last = blocks[0].b + 1, blocks[-1].b + blocks[-1].size
        if last - first + 1 == len(md):
            return same, f"residues {first}-{last} of its {len(ref)}"
    if len(md) == len(ref):
        diffs = [f"{r}{i + 1}{m}" for i, (m, r) in enumerate(zip(md, ref, strict=True))
                 if m != r]
        shown = ", ".join(diffs[:6]) + (" ..." if len(diffs) > 6 else "")
        return len(md) - len(diffs), (f"{len(md) - len(diffs)} of {len(md)} residues identical "
                                      f"({len(diffs)} differ: {shown})")
    return same, f"{same} of {len(md)} residues match its {len(ref)} ({100 * same / len(md):.0f}%)"


def _read_topology(path: Path, fmt: str, rel: str) -> MdSystem:
    import MDAnalysis as mda

    from .writer import residue_code

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        u = mda.Universe(str(path), topology_format=fmt)
    names = [str(r).upper() for r in u.residues.resnames]
    is_protein = [residue_code(n) is not None for n in names]
    chains = []
    if any(is_protein):
        prot = u.residues[is_protein].atoms
        try:
            groups = [f.residues for f in prot.fragments]
        except Exception:               # no bonds (gro, pdb): chain IDs / segments instead
            groups = [s.residues for s in prot.segments]
        for g in groups:
            seq = "".join(residue_code(n) or "" for n in g.resnames)
            if seq:
                chains.append(seq)
    counts = Counter(n for n, p in zip(names, is_protein, strict=True) if not p)
    waters = sum(c for n, c in counts.items() if n in WATERS)
    ions: dict[str, int] = {}
    other: dict[str, int] = {}
    for n, c in counts.items():
        if n in WATERS or n in CAPS:
            continue
        if n in IONS:
            ions[IONS[n]] = ions.get(IONS[n], 0) + c
        else:
            other[n] = c
    return MdSystem(source=rel, chains=chains, waters=waters, ions=ions, other=other)


def _leap_files(ex):
    return [f for f in ex.inventory.files if any(c.format == "leap" for c in f.claims)]


def md_system(ex) -> MdSystem | None:
    """The simulated chains, water and ions: from the run's topology, else a tleap sequence."""
    used = ex.facts.used
    cands = [f for f in ex.inventory.files
             if (c := f.claim(ex.engine) or f.best) is not None and c.format in TOPOLOGY_FORMATS]
    order = list(TOPOLOGY_FORMATS)
    cands.sort(key=lambda f: (f.rel not in used, order.index((f.claim(ex.engine) or f.best)
                                                             .format), f.rel))
    for f in cands:
        fmt = TOPOLOGY_FORMATS[(f.claim(ex.engine) or f.best).format]
        try:
            md = _read_topology(f.path, fmt, f.rel)
        except Exception:               # truncated, or a format MDAnalysis cannot read
            continue
        if md.chains or md.waters:
            return md
    from .writer import residue_code

    for f in _leap_files(ex):
        text = f.path.read_text(errors="replace")
        seqs = ["".join(residue_code(r) or "" for r in m.group(1).split())
                for m in _SEQUENCE.finditer(text)]
        seqs = [s for s in seqs if s]
        if seqs:
            return MdSystem(source=f"{f.rel} (tleap sequence)", chains=seqs)
    return None


def _source_structure(ex) -> tuple[str, str] | None:
    """What tleap built the system from: a PDB file it loaded, or a sequence."""
    found = {}
    for f in _leap_files(ex):
        text = f.path.read_text(errors="replace")
        pdbs = _LOADPDB.findall(text)
        if pdbs:
            found.setdefault(f"{Path(pdbs[0]).name} (loaded by tleap)", f.rel)
        elif _SEQUENCE.search(text):
            found.setdefault("built from sequence by tleap (no starting structure)", f.rel)
    if len(found) == 1:
        return next(iter(found.items()))
    return None


# ---------------------------------------------------------------- composition and title

def _composition(md: MdSystem | None, matches: list[ChainMatch], entry, water_model,
                 solvent_type=None) -> str:
    parts = []
    if md is not None and md.chains:
        by_label: dict[str, list[int]] = {}
        names = {m.chain: m for m in matches if m.good}
        for i, seq in enumerate(md.chains):
            m = names.get(i)
            label = (f"{m.entity.name} ({{n}} residues"
                     + (f", UniProt {', '.join(m.entity.uniprot)}" if m.entity.uniprot else "")
                     + ")") if m else "protein chain ({n} residues)"
            by_label.setdefault(label, []).append(len(seq))
        for label, lens in by_label.items():
            n = "/".join(str(x) for x in dict.fromkeys(lens))
            text = label.format(n=n)
            parts.append(f"{len(lens)} x {text}" if len(lens) > 1 else text)
        others = {}
        ligands = {lg.id.upper(): lg for lg in (entry.ligands if entry else [])}
        for name, c in md.other.items():
            lg = ligands.get(name)
            others[f"{name} ({lg.name.lower()})" if lg else name] = c
        parts += [f"{c} {name}" for name, c in others.items()]
    elif entry is not None:
        for e in entry.entities:
            text = f"{e.name} ({len(e.sequence)} residues" + (
                f", UniProt {', '.join(e.uniprot)}" if e.uniprot else "") + ")"
            parts.append(f"{e.copies} x {text}" if e.copies > 1 else text)
    solvent = []
    wm = str(water_model or "")
    if wm.lower().startswith("implicit") or solvent_type == "implicit":
        solvent.append("implicit solvent")
    elif md is not None and md.waters:
        solvent.append(f"{md.waters:,} {wm + ' ' if wm and wm != 'none' else ''}waters")
    elif wm and wm.lower() not in ("none", "vacuum"):
        solvent.append(f"{wm} water")
    if md is not None and md.ions:
        solvent.append(", ".join(f"{c} {k}" for k, c in md.ions.items()))
    text = "; ".join(parts)
    if solvent:
        text += ("; " if text else "") + ", ".join(solvent)
    return text


def _title(name: str, pdb: str | None, sim: dict) -> str:
    engine = sim.get("engine_details") if sim.get("engine") == "other" else sim.get("engine")
    ffs = ", ".join(_ff(x) for x in sim.get("force_fields") or [])
    engine = " ".join(str(x) for x in (engine, ffs) if x)
    sampling = sim.get("sampling_method")
    if sampling == "other":
        sampling = sim.get("sampling_method_details")
    sampling = sampling if sampling and sampling not in ("none", "unbiased") else \
        ("MD" if engine else "")
    how = ", ".join(x for x in (engine, sampling) if x)
    return f"{name}" + (f" (PDB {pdb})" if pdb else "") + (f": {how}" if how else "")


# ---------------------------------------------------------------- draft

def draft(paths=None, *, pdb: str | None = None, mddb: str | None = None,
          engine: str | None = None, max_depth: int = 4, exclude=(), related: bool = True,
          show: bool = True, echo=print, n_jobs=None) -> Draft:
    """Draft the provenance from run files (``paths``) and public databases.

    :param paths: run folders and/or files (any mix), or None for databases only
    :param pdb: PDB ID of the simulated molecule (RCSB; integrative PDB-IHM entries too)
    :param mddb: MDDB accession, if this trajectory is held by the MDDB
    :param related: also list MDDB simulations and PDB-IHM entries of the same protein
    :param show: show the values as they are found: a live table in a notebook, lines in a
        terminal (``echo``)
    :param n_jobs: 1 reads the run files' heads one after the other, anything else in
        threads (same draft either way; see :func:`mdsho.runprov.extract`)

    Raises ``KeyError`` for a PDB ID or MDDB accession the databases do not hold, and
    :class:`mdsho.runprov.ExtractionError` when run files are given but none is recognised.
    A database that cannot be reached is recorded in ``Draft.errors``.
    """
    from . import databases as db

    d = Draft()
    view = _Quiet() if not show else (_Notebook(d) if _in_notebook() else _Printer(echo))

    def put(key, value, confidence, source, note=""):
        if value is None or value == "" or value == []:
            return
        new = Value(value, confidence, source, note)
        old = d.values.get(key)
        if old is not None and RANK[confidence] <= RANK[old.confidence]:
            if _fmt(old.value).lower() != _fmt(value).lower():
                d.alternatives.setdefault(key, []).append(new)
            return
        if old is not None and _fmt(old.value).lower() != _fmt(value).lower():
            d.alternatives.setdefault(key, []).append(old)
        d.values[key] = new
        view.set(key, new)

    # 1. run files
    ex = None
    if isinstance(paths, (str, Path)):
        paths = [paths]
    if paths:
        from .runprov import extract

        view.status("reading the run files ...")
        ex = extract(paths, engine=engine, max_depth=max_depth, exclude=exclude,
                     n_jobs=n_jobs)
        d.extraction = ex
        from .runprov.names import ENGINES
        d.sources.append(f"the {ENGINES.get(ex.engine, ex.engine)} run files in "
                         f"{ex.inventory.root.name}/")
        found = ex.values()
        for name in SIMULATION:
            value = found.get(name)
            if value is None or value == "" or value == []:
                continue
            if name == "details":
                d.values["simulation.details"] = Value(value, "medium", "run files")
                continue
            field_ = RUN_FIELD.get(name) or (name[:-len("_details")]
                                             if name.endswith("_details") else name)
            r = ex.results.get(field_)
            if r is None or r.chosen is None:
                d.values[f"simulation.{name}"] = Value(value, "medium", "run files")
            else:
                d.values[f"simulation.{name}"] = Value(value, r.chosen.confidence.value,
                                                       r.chosen.where())
        view.extraction(ex)
        d.md = md_system(ex)
        if d.md is not None:
            view.note(f"simulated system: {d.md.describe()}")
        src = _source_structure(ex)
        if src:
            put("system.source_structure", src[0], "medium", src[1])

    # the MDDB record first: it may name the PDB entry
    record = None
    if mddb:
        from . import mddb as mddb_mod

        view.status(f"MDDB {mddb} ...")
        try:
            record = mddb_mod.project(mddb)    # KeyError: not in the MDDB
        except KeyError:
            raise
        except Exception as exc:            # network
            d.errors.append(f"MDDB {mddb}: {exc}")
            view.note(f"MDDB not reached: {exc}")
    pdb_from_mddb = False
    if record is not None and not pdb:
        ids = (record.get("metadata") or {}).get("PDBIDS") or []
        if len(ids) == 1:                   # the entry the MDDB system was built from
            pdb, pdb_from_mddb = ids[0], True

    # 2. the PDB entry
    matches: list[ChainMatch] = []
    if pdb:
        pdb = pdb.strip().upper()
        view.status(f"PDB {pdb} (RCSB) ...")
        try:
            d.entry = db.pdb_entry(pdb)
        except db.DatabaseError as exc:
            d.errors.append(f"RCSB: {exc}")
            view.note(f"RCSB not reached: {exc}")
        except KeyError:
            if not pdb_from_mddb:
                raise                       # a PDB ID the user gave: a typo, say so
            d.errors.append(f"RCSB: {pdb}, named by the MDDB entry, is not in the PDB")
        if d.entry is not None:
            e = d.entry
            d.sources.append(f"PDB {e.id} (RCSB)")
            view.note(f"PDB {e.id}: {e.title} ({e.method})")
            how = "MDDB PDBIDS" if pdb_from_mddb else "--pdb"
            put("system.reference_PDB_id", e.id, "medium" if pdb_from_mddb else "high", how)
            if d.md is not None and d.md.chains:
                for i, seq in enumerate(d.md.chains):
                    best = None
                    for ent in e.entities:
                        if not ent.sequence:
                            continue
                        same, text = match_sequence(seq, ent.sequence)
                        if best is None or same > best.same:
                            best = ChainMatch(i, ent, same, len(seq), text)
                    if best is None:
                        continue
                    matches.append(best)
                    msg = (f"simulated chain {i + 1} ({len(seq)} residues, {d.md.source}) vs "
                           f"entity {best.entity.id} of {e.id}: {best.text}")
                    d.checks.append(msg)
                    view.note(f"check: {msg}")
                    if not best.good:
                        d.review.append(f"the simulated chain {i + 1} is not entity "
                                        f"{best.entity.id} of {e.id} ({best.text}): is {e.id} "
                                        "the right entry?")
            good = [m for m in matches if m.good]
            if good:
                names = list(dict.fromkeys(m.entity.name for m in good))
                put("system.name", " + ".join(names), "medium",
                    f"RCSB {e.id} [entity {', '.join(dict.fromkeys(m.entity.id for m in good))}]")
            elif e.entities:
                names = list(dict.fromkeys(ent.name for ent in e.entities))
                text = " + ".join(names) if len(names) <= 3 else db.readable(e.title)
                put("system.name", text, "low", f"RCSB {e.id} [polymer entities]",
                    "" if not matches else "the simulated sequence does not match the entry")

    # composition: the run's topology + the entry's names + the solvent
    water_model = d.value("simulation.water_model")
    if water_model == "other":
        water_model = d.value("simulation.water_model_details")
    if d.md is not None or d.entry is not None:
        comp = _composition(d.md, matches, d.entry, water_model,
                            d.value("simulation.solvent_type"))
        if comp:
            if d.md is not None:
                src = d.md.source + (f" + RCSB {d.entry.id}" if d.entry is not None and
                                     any(m.good for m in matches) else "")
                put("system.composition", comp, "medium", src)
            else:
                put("system.composition", comp, "low", f"RCSB {d.entry.id} [entities]",
                    "the PDB entry's molecules; the simulated system may differ")
                d.review.append("system.composition lists the PDB entry's molecules (no run "
                                "topology was read): check it against what you simulated")

    # 3. the MDDB entry that holds this trajectory
    if record is not None:
        from . import mddb as mddb_mod

        p = mddb_mod.provenance_from_mddb(record)
        acc = p.trajectory_accession
        d.sources.append(f"MDDB {acc}")
        src = f"MDDB {acc}"
        put("dataset.trajectory_database", p.trajectory_database, "high", src)
        put("dataset.trajectory_accession", acc, "high", src)
        put("dataset.authors", list(p.authors), "medium", f"{src} [AUTHORS]")
        put("dataset.title", p.title, "medium", f"{src} [NAME]")
        put("system.name", p.name, "low", f"{src} [NAME]")
        put("system.source_structure", p.source_structure, "medium", f"{src} [PDBIDS]")
        put("system.composition", p.composition, "medium", f"{src} [residue counts]")
        for name in SIMULATION:
            if name == "num_replicas":
                continue                # provenance_from_mddb sets 1, the MDDB does not say
            v = getattr(p.simulation, name)
            if name == "force_fields":
                v = [{"name": f.name, "details": f.details} for f in v]
            if v is None or v == "" or v == []:
                continue
            key = f"simulation.{name}"
            if key not in d.values:
                put(key, v, "medium", src)
            elif not name.endswith("details") and \
                    _fmt(d.values[key].value).lower() != _fmt(v).lower():
                d.checks.append(f"{key}: the run files say {_fmt(d.values[key].value)}, "
                                f"{src} says {_fmt(v)}")
                d.review.append(f"{key} differs between the run files and {src}")

    # 4. related entries: same protein, other simulations and models
    if related and d.entry is not None and d.entry.uniprot:
        uni = d.entry.uniprot
        view.status(f"MDDB: simulations of UniProt {', '.join(uni)} ...")
        try:
            n, recs = db.mddb_simulations(uni, d.entry.id)
            recs = [r for r in recs if not record or r.get("accession") !=
                    record.get("accession")]
            d.related += [db.related_mddb(r) for r in recs]
            d.related_counts["MDDB"] = (
                f"{n} simulation(s) of UniProt {', '.join(uni)} or built from {d.entry.id}"
                + (f" (first {len(recs)} listed)" if n > len(recs) else ""))
            d.sources.append("MDDB search")
            view.note(f"MDDB: {d.related_counts['MDDB']}")
            for r in d.related[-len(recs):] if recs else []:
                view.note(f"  {r.accession}  {r.title}: {r.summary}")
        except db.DatabaseError as exc:
            d.errors.append(f"MDDB search: {exc}")
            view.note(f"MDDB not reached: {exc}")
        view.status(f"PDB-IHM: integrative structures of UniProt {', '.join(uni)} ...")
        try:
            n, entries = db.ihm_entries(uni, exclude=[d.entry.id])
            ref_seqs = {u: ent.sequence for ent in d.entry.entities for u in ent.uniprot}
            for ie in entries:
                ident = ""
                for ent in ie.entities:
                    shared = [u for u in ent.uniprot if u in ref_seqs]
                    if shared and ent.sequence and ref_seqs[shared[0]]:
                        same, _ = match_sequence(ent.sequence, ref_seqs[shared[0]])
                        ident = (f"entity '{ent.name}', {len(ent.sequence)} residues, "
                                 f"{100 * same / max(len(ent.sequence), 1):.0f}% identical to "
                                 f"{d.entry.id}")
                        break
                d.related.append(db.related_ihm(ie, ident))
            d.related_counts["PDB-IHM"] = (
                f"{n} integrative entr{'y' if n == 1 else 'ies'} of UniProt {', '.join(uni)}"
                + (f" (first {len(entries)} listed)" if n > len(entries) else ""))
            d.sources.append("PDB-IHM search (RCSB)")
            view.note(f"PDB-IHM: {d.related_counts['PDB-IHM']}")
            for r in [r for r in d.related if r.database == "PDB-IHM"]:
                view.note(f"  {r.accession}  {r.title}")
        except db.DatabaseError as exc:
            d.errors.append(f"PDB-IHM search: {exc}")
            view.note(f"PDB-IHM not reached: {exc}")

    # 5. a title to start from
    name = d.value("system.name")
    if name and "dataset.title" not in d.values:
        sim = {k.split(".")[1]: v.value for k, v in d.values.items()
               if k.startswith("simulation.")}
        put("dataset.title", _title(name, d.value("system.reference_PDB_id"), sim), "low",
            "composed from system and simulation")
        d.review.append("dataset.title was composed from the system and simulation values: "
                        "rewrite it as you like")
    view.done(d)
    return d
