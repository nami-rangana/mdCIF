"""Writers: the provenance YAML (template layout), the report (Markdown or JSON) and the
terminal summary."""

from __future__ import annotations

import json
import posixpath
import re
from pathlib import Path

from ..units import describe
from .core import FIELDS, Extraction
from .names import ENGINES

# the Amber units runprov keeps its numbers in (the MDShO dictionary's units)
UNITS = {"temperature": "K", "pressure": "bar", "timestep": "ps", "length": "ps",
         "frame_interval": "ps", "nonbonded_cutoff": "Å"}
QUANTITY = {"temperature": "temperature", "pressure": "pressure", "timestep": "time",
            "length": "time", "frame_interval": "time", "nonbonded_cutoff": "length"}

LIMITS = {
    "amber": [
        "The force field is known only from tleap input/log files (a prmtop does not record it).",
        "Amber engine defaults are never assumed: a keyword missing from the mdin (with no mdout) "
        "stays unknown.",
        "Replica-exchange rungs other than the first are checked through their mdins only; their "
        "mdouts are not read.",
        "ASCII mdcrd trajectories are not timed (they store no times).",
    ],
    "gromacs": [
        "Settings come from md.log or .mdp only: the .tpr is read for its header (version, atoms), "
        ".edr and .cpt are not read.",
        "-multidir replica exchange is counted from the log's command line only.",
    ],
    "namd": [
        "Replica exchange / multi-copy NAMD runs are not modelled (replicas not counted).",
        "Tcl loops and expressions ([expr ...]) in a config are not evaluated; the log is needed.",
    ],
    "openmm": [
        "Scripts are read statically: values computed at run time, openmmtools samplers and "
        "CHARMM-GUI openmm_run.py + .inp inputs are not resolved.",
        "The OpenMM version is known only from serialized XML (openmmVersion).",
        "Checkpoints (.chk) are binary and not read.",
    ],
    "meld": [
        "Data/*.dat files are pickles and are never loaded: settings stored only there stay "
        "unknown.",
        "MELD's version-dependent defaults (force field, solvent model, timestep) are not "
        "assumed when the setup script does not state them.",
    ],
}
COMMON_LIMITS = [
    "Not in the run files: dataset (title, authors, DOI/accession) and most of system (name, "
    "reference PDB entry). `mdsho provenance --pdb ID` fills what the PDB holds and `--mddb ACC` "
    "what the MDDB holds (mdsho.autoprov); the rest is yours, as are the analysis, clustering "
    "and modes choices.",
    "Replica exchange: temperature is left empty when the replicas run at different "
    "temperatures; it is the reference (target) temperature, which `mdsho build --reweight` "
    "sets (300 K by default for T-REMD).",
    "num_replicas counts the replicas of a replica-exchange run (1 for a plain run).",
    "Labels the dictionary does not list are written as 'other' with the label in the "
    "matching *_details key: check them before building.",
    "CHARMM (as an engine), LAMMPS, Desmond, GROMOS and ACEMD runs are not supported.",
]


# ---------------------------------------------------------------- YAML

def yaml_dict(ex: Extraction) -> dict:
    from ..provenance import Provenance, provenance_to_dict

    d = provenance_to_dict(Provenance())
    values = ex.values()
    d["simulation"] = {name: values.get(name) for name in d["simulation"]}
    for block in ("analysis", "clustering", "modes"):
        d[block] = {k: None for k in d[block]}
    return d


def header(ex: Extraction, report_name: str | None) -> str:
    eng = ENGINES.get(ex.engine, ex.engine)
    lines = [
        f"Drafted by `mdsho provenance` from the {eng} run files in {ex.inventory.root.name}/.",
        "Empty (null / \"\") = not found in the files; nothing was guessed."
        + (f" Sources and confidence: {report_name}." if report_name else ""),
        "Check the items marked for review in the report, fill dataset and system yourself.",
        "analysis / clustering / modes are left empty: `mdsho build` then uses its defaults.",
    ]
    return "\n".join(lines)


def write_yaml(ex: Extraction, path, report_name: str | None = None) -> None:
    import yaml

    text = yaml.safe_dump(yaml_dict(ex), sort_keys=False, allow_unicode=True, width=100)
    head = "".join(f"# {line}".rstrip() + "\n" for line in header(ex, report_name).splitlines())
    Path(path).write_text(head + text, encoding="utf-8")


# ---------------------------------------------------------------- report data

_NUM = re.compile(r"\d+")


def _file_rows(ex: Extraction) -> list[dict]:
    rows = []
    for f in ex.inventory.files:
        best = f.claim(ex.engine) or f.best
        if f.rel in ex.facts.not_read:
            status = f"not read: {ex.facts.not_read[f.rel]}"
        elif f.rel in ex.facts.ignored:
            status = f"not used: {ex.facts.ignored[f.rel]}"
        elif f.rel in ex.facts.used:
            status = "read"
        elif best is None:
            status = "unrecognised"
        else:
            status = "recognised, not needed"
        claims = sorted({f"{c.engine}:{c.format} ({c.score:.2f})" for c in f.claims})
        rows.append({"file": f.rel, "size": f.size, "role": best.role if best else "",
                     "format": best.format if best else "", "how": best.reason if best else "",
                     "claims": claims, "ambiguous": [f"{c.engine}:{c.format}" for c in f.ambiguous],
                     "status": status})
    return rows


def _compress(rows: list[dict]) -> list[dict]:
    """Numbered series (meld.mdin.001..030) with the same role and status: one row."""
    groups: dict[tuple, list[dict]] = {}
    order = []
    for r in rows:
        key = (posixpath.dirname(r["file"]), _NUM.sub("#", posixpath.basename(r["file"])),
               r["format"], r["status"].split(":")[0])
        if key not in groups:
            order.append(key)
        groups.setdefault(key, []).append(r)
    out = []
    for key in order:
        g = groups[key]
        if len(g) < 3:
            out += g
            continue
        r = dict(g[0])
        r["file"] = f"{g[0]['file']} ... {posixpath.basename(g[-1]['file'])} ({len(g)} files)"
        r["size"] = sum(x["size"] for x in g)
        out.append(r)
    return out


def report_dict(ex: Extraction) -> dict:
    fields = {}
    for name in FIELDS:
        fields[name] = ex.results[name].to_dict()
        fields[name]["unit"] = UNITS.get(name)
    return {
        "tool": "mdsho provenance",
        "root": str(ex.inventory.root),
        "inputs": ex.inventory.inputs,
        "engine": {"name": ENGINES.get(ex.engine, ex.engine), "reason": ex.choice.reason,
                   "scores": ex.choice.scores},
        "production": {"mode": ex.selection.mode, "reason": ex.selection.reason,
                       "segments": [s.name for s in ex.selection.chosen]},
        "fields": fields,
        "details": {"text": ex.details, "parts": [e.to_dict() | {"topic": e.field.split(":")[1]}
                                                  for e in ex.detail_evidence]},
        "planned_length": [e.to_dict() for e in ex.facts.planned],
        "review": ex.review_items(),
        "flags": [f.to_dict() for f in ex.flags],
        "segments": [{"name": s.name, "stage": s.stage, "reason": s.stage_reason,
                      "begin_ps": s.begin_ps, "end_ps": s.end_ps, "ran": s.ran,
                      "replicas": s.replicas, "files": s.files, "notes": s.notes,
                      "chosen": s in ex.selection.chosen} for s in ex.facts.segments],
        "files": _file_rows(ex),
        "skipped": ex.inventory.skipped,
        "missing_files": [{"need": k, "role": r, "description": d}
                          for k, r, d in ex.missing_files],
        "not_read": ex.facts.not_read,
        "limits": LIMITS.get(ex.engine, []) + COMMON_LIMITS,
        "safety": "Scripts were parsed (Python with ast, Tcl/shell as text) and never executed; "
                  "pickles were never loaded; no file under the scanned folders was written.",
    }


# ---------------------------------------------------------------- Markdown

def _cell(v) -> str:
    s = "" if v is None else str(v)
    return s.replace("|", "\\|").replace("\n", " ")


def _fmt(v, name: str | None = None) -> str:
    if v is None:
        return "—"
    if name in QUANTITY and isinstance(v, (int, float)) and not isinstance(v, bool):
        return describe(v, QUANTITY[name])
    if isinstance(v, float):
        return f"{v:g}"
    return str(v)


def report_markdown(ex: Extraction, extra_sections=(), extra_review=(), sources="") -> str:
    """The report; ``extra_sections`` (Markdown lines) go before "For review", whose list
    gets ``extra_review`` (both from :mod:`mdsho.autoprov`)."""
    d = report_dict(ex)
    L = [f"# Provenance extraction report: {ex.inventory.root.name}", ""]
    if sources:
        L += [f"- **Sources:** {sources}"]
    L += [f"- **Scanned:** {', '.join(d['inputs'])}",
          f"- **Engine:** {d['engine']['name']} ({_cell(d['engine']['reason'])})",
          f"- **Production run:** {_cell(d['production']['reason'])}",
          f"- **Safety:** {d['safety']}", ""]
    L += ["## Values", "", "| field | value | unit | status | confidence | method | source | "
          "notes |", "|---|---|---|---|---|---|---|---|"]
    for name in FIELDS:
        r = ex.results[name]
        c = r.chosen
        L.append("| " + " | ".join(_cell(x) for x in [
            name, _fmt(r.value, name), UNITS.get(name, ""), r.status,
            c.confidence.value if c else "", c.method if c else "",
            c.where() if c else "", "; ".join(([c.raw] if c and c.raw else [])
                                              + ([c.note] if c and c.note else []) + r.notes)])
                 + " |")
    L += ["", f"**details:** {_cell(ex.details) or '—'}", ""]
    if ex.detail_evidence:
        L += ["| detail | text | confidence | source |", "|---|---|---|---|"]
        L += [f"| {e.field.split(':')[1]} | {_cell(e.value)} | {e.confidence.value} | "
              f"{_cell(e.where())} |" for e in ex.detail_evidence]
        L.append("")
    alts = [(name, e) for name in FIELDS for e in ex.results[name].alternatives]
    if alts:
        L += ["### All evidence considered", "",
              "| field | value | confidence | method | source | raw |", "|---|---|---|---|---|---|"]
        L += [f"| {n} | {_cell(_fmt(e.value))} | {e.confidence.value} | {e.method} | "
              f"{_cell(e.where())} | {_cell(e.raw)} |" for n, e in alts]
        L.append("")
    L += list(extra_sections)
    L += ["## For review", ""]
    L += [f"- {_cell(x)}" for x in d["review"] + list(extra_review)] or ["- nothing"]
    info = [f for f in ex.flags if f.level == "info"]
    if info:
        L += ["", "### Notes", ""] + [f"- {_cell(f.message)}" for f in info]
    L += ["", "## Not found", ""]
    missing = [n for n in FIELDS if ex.results[n].value is None]
    L += [f"- **{n}**" + (f": {'; '.join(ex.results[n].notes)}" if ex.results[n].notes else "")
          for n in missing] or ["- every field has a value"]
    if ex.missing_files:
        L += ["", "Files that would add information:", ""]
        L += [f"- {role} ({kind}): {desc}" for kind, role, desc in ex.missing_files]
    L += ["", "## Run segments", "", "| segment | stage | why | t (ps) | replicas | used | notes |",
          "|---|---|---|---|---|---|---|"]
    for s in d["segments"]:
        t = "" if s["begin_ps"] is None and s["end_ps"] is None else \
            f"{_fmt(s['begin_ps'])} → {_fmt(s['end_ps'])}"
        used = "yes" if s["chosen"] else ("no MD records" if s["ran"] is False else "no")
        L.append(f"| {_cell(s['name'])} | {s['stage']} | {_cell(s['reason'])} | {t} | "
                 f"{s['replicas']} | {used} | {_cell('; '.join(s['notes']))} |")
    if ex.facts.planned:
        L += ["", "Planned length (not written): " + "; ".join(
            f"{describe(e.value, 'time')} from {e.where()} ({e.raw})" for e in ex.facts.planned)]
    L += ["", "## Files", "", "| file | role | format | detected by | status |",
          "|---|---|---|---|---|"]
    for r in _compress(d["files"]):
        amb = f" (ambiguous: {', '.join(r['ambiguous'])})" if r["ambiguous"] else ""
        L.append(f"| {_cell(r['file'])} | {r['role']} | {r['format']} | {_cell(r['how'])}{amb} | "
                 f"{_cell(r['status'])} |")
    if d["skipped"]:
        L += ["", "Skipped: " + "; ".join(f"{k} ({v})" for k, v in d["skipped"].items())]
    L += ["", "## Limits", ""] + [f"- {x}" for x in d["limits"]] + [""]
    return "\n".join(L)


def write_report(ex: Extraction, path) -> None:
    path = Path(path)
    if path.suffix.lower() == ".json":
        path.write_text(json.dumps(report_dict(ex), indent=1, default=str) + "\n",
                        encoding="utf-8")
    else:
        path.write_text(report_markdown(ex), encoding="utf-8")


# ---------------------------------------------------------------- terminal

def _written(name: str, values: dict):
    """What the YAML holds for run-file field ``name`` (its dictionary value)."""
    if name == "force_field":
        rows = values.get("force_fields") or []
        return ", ".join(str(r.get("name")) for r in rows) or None
    if name == "water_model":
        kind = values.get("solvent_type")
        if kind == "implicit":
            return f"implicit: {values.get('implicit_solvent_model')}"
        return "vacuum" if kind == "vacuum" else values.get("water_model")
    return values.get(name)


def summary(ex: Extraction) -> str:
    """One line per field: the value written to the YAML, then (when the run files name it
    differently) their label in parentheses, the confidence and the source."""
    lines = [f"engine: {ENGINES.get(ex.engine, ex.engine)} ({ex.choice.reason})",
             f"production: {ex.selection.reason}", "simulation:"]
    values = ex.values()
    width = max(map(len, FIELDS))
    for name in FIELDS:
        r = ex.results[name]
        c = r.chosen
        val = _fmt(_written(name, values) if r.value is not None else None, name)
        label = _fmt(r.value, name)
        if r.value is not None and label.lower().startswith(val.lower()):
            val = label                     # 'implicit: GB-Neck2 (igb=8, ...)'
        elif r.value is not None:
            val = f"{val} ({label})"
        tag = {"conflict": "CONFLICT", "resolved": "review"}.get(r.status, "")
        src = f"{c.confidence.value:6s} {c.where()}" if c else ""
        lines.append(f"  {name:{width}s} {val:42.42s} {src} {tag}".rstrip())
    lines.append(f"  {'details':{width}s} {ex.details or '—'}")
    n_found = sum(ex.results[n].value is not None for n in FIELDS)
    review = ex.review_items()
    lines.append(f"{n_found}/{len(FIELDS)} fields filled, {len(FIELDS) - n_found} empty, "
                 f"{len(review)} item(s) to review")
    for item in review:
        lines.append(f"  review: {item}")
    return "\n".join(lines)
