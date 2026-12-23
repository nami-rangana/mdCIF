"""Inventory -> engine -> evidence -> one value per provenance field (:func:`extract`)."""

from __future__ import annotations

from dataclasses import dataclass, field

from .. import vocab
from ..provenance import from_labels
from ..units import describe
from .evidence import Confidence, Evidence, Facts, FieldResult, Flag, resolve
from .inventory import EngineChoice, Inventory, choose_engine, scan
from .names import ENGINES
from .requirements import REQUIREMENTS
from .stages import Segment, Selection, length_evidence, select_production

# what the run files are read for: labels as the files give them, numbers in Amber units
# (K, bar, ps, angstrom); Extraction.values() turns them into the 1.0 simulation keys
FIELDS = ["engine", "engine_version", "force_field", "water_model", "sampling_method",
          "ensemble", "temperature", "pressure", "timestep", "length", "frame_interval",
          "num_replicas", "thermostat", "barostat", "electrostatics", "nonbonded_cutoff",
          "constraints", "hydrogen_mass_repartitioning", "box_type"]
# details pieces that describe a structured item: they go to its *_details key, not to the
# free-text details, once that item has a value (topic -> item)
STRUCTURED = {"thermostat": "thermostat", "integrator": "thermostat", "barostat": "barostat",
              "constraints": "constraints", "electrostatics": "electrostatics",
              "box": "box_type", "hmr": "hydrogen_mass_repartitioning"}
WITH_DETAILS = ("thermostat", "barostat", "constraints", "electrostatics")
DETAIL_ORDER = ["integrator", "thermostat", "barostat", "constraints", "electrostatics", "box",
                "hmr", "exchange", "ladder", "adapt", "meld", "meld_version", "other"]


class ExtractionError(Exception):
    """No engine could be chosen (nothing recognised, or several engines): nothing written."""

    def __init__(self, message: str, inventory: Inventory | None = None,
                 choice: EngineChoice | None = None):
        super().__init__(message)
        self.inventory, self.choice = inventory, choice


@dataclass
class Extraction:
    inventory: Inventory
    choice: EngineChoice
    facts: Facts
    selection: Selection
    results: dict[str, FieldResult]
    details: str
    detail_evidence: list[Evidence]
    flags: list[Flag]
    setting_details: dict[str, str]             # item -> text for its *_details key
    missing_files: list[tuple[str, str, str]]   # (kind: minimum|complete, role, description)
    engine_files: set[str] = field(default_factory=set)
    other_engine_files: dict[str, str] = field(default_factory=dict)

    @property
    def engine(self) -> str:
        return self.choice.engine or ""

    def labels(self) -> dict:
        """The value found for each field, as the run files name it; None where unknown."""
        out = {f: self.results[f].value for f in FIELDS}
        out["details"] = self.details or None
        return out

    def values(self) -> dict:
        """The 1.0 simulation block (dictionary values); None where unknown.

        A label outside the dictionary's vocabulary is written as 'other' with the label as
        its details (:meth:`conversion_notes` lists them, and the report asks for a review).
        """
        out = from_labels({k: v for k, v in self.labels().items() if v is not None})[0]
        for name, text in self.setting_details.items():
            key = f"{name}_details"
            if out.get(name) == "other" and out.get(key):
                text = f"{out[key]}; {text}"
            elif out.get(name) is not None and vocab.details(
                    f"_mdsho_simulation.{name}", out[name], text) == vocab.NONE:
                continue                    # the text only names the value again
            out[key] = text
        return out

    def conversion_notes(self) -> list[str]:
        return from_labels({k: v for k, v in self.labels().items() if v is not None})[1]

    def review_items(self) -> list[str]:
        items = [f"{r.field}: {n}" for r in self.results.values()
                 if r.status in ("conflict", "resolved") for n in r.notes]
        items += [f.message for f in self.flags if f.level == "review"]
        items += self.conversion_notes()
        return items

    # writers live in output.py
    def write_yaml(self, path) -> None:
        from .output import write_yaml
        write_yaml(self, path)

    def write_report(self, path) -> None:
        from .output import write_report
        write_report(self, path)

    def summary(self) -> str:
        from .output import summary
        return summary(self)


def _collector(engine: str):
    if engine == "amber":
        from .amber import collect
    elif engine == "gromacs":
        from .gromacs import collect
    elif engine == "namd":
        from .namd import collect
    elif engine == "openmm":
        from .openmm import collect
    elif engine == "meld":
        from .meld import collect
    else:
        raise ValueError(f"unknown engine {engine!r} (choose from {', '.join(ENGINES)})")
    return collect


def extract(paths, *, engine: str | None = None, max_depth: int = 4,
            exclude=(), n_jobs=None) -> Extraction:
    """Read the run files under ``paths`` and resolve every ``simulation`` field.

    Raises :class:`ExtractionError` when no engine, or more than one, is recognised (pass
    ``engine=`` to choose). ``n_jobs``: 1 reads the file heads one after the other, anything
    else in threads (see :func:`~mdsho.runprov.inventory.scan`; same result either way).
    """
    if engine is not None:
        engine = engine.lower()
        if engine not in ENGINES:
            raise ValueError(f"unknown engine {engine!r} (choose from {', '.join(ENGINES)})")
    inv = scan(paths, max_depth=max_depth, exclude=exclude, n_jobs=n_jobs)
    choice = choose_engine(inv.files, engine)
    if choice.engine is None:
        raise ExtractionError(choice.reason, inv, choice)
    eng = choice.engine
    mine, others = [], {}
    for f in inv.files:
        own = [c for c in f.claims if c.engine == eng]
        other = [c for c in f.claims if c.engine not in (eng, "any") and not c.shared]
        if own or any(c.shared or c.engine == "any" for c in f.claims) or not f.claims:
            mine.append(f)
        elif other:
            others[f.rel] = f"{other[0].engine} file ({other[0].format}), not {eng}"
    facts = _collector(eng)(mine, inv)
    for rel, why in others.items():
        facts.ignored.setdefault(rel, why)
    selection = select_production(facts.segments, facts)

    evidence = list(facts.evidence)
    for seg in selection.chosen:
        evidence += seg.evidence
        for fl in seg.flags:
            facts.flag(fl.level, fl.message, fl.field)
        if seg.ladder and not facts.ladder:
            facts.ladder = seg.ladder
    lengths = length_evidence(selection)
    evidence += lengths
    # planned length: never written, but shown, and flagged when the run stopped early
    planned = [e for s in selection.chosen for e in s.planned]
    if selection.mode == "chain" and all(s.planned for s in selection.chosen):
        parts = [resolve("length", s.planned).value for s in selection.chosen]
        if None not in parts:
            planned = [Evidence("length", round(sum(parts), 6),
                                ", ".join(s.name for s in selection.chosen),
                                "sum of the segments' plans", "computed",
                                min((e.confidence for e in planned), key=lambda c: c.rank))]
    facts.planned = planned

    results: dict[str, FieldResult] = {}
    for name in FIELDS:
        ev = [e for e in evidence if e.field == name]
        tol = None
        if name == "length":
            ivs = [s.interval_ps for s in selection.chosen if s.interval_ps]
            tol = (max(ivs) + 1e-9) if ivs else None
        results[name] = resolve(name, ev, tol)

    # n_replicas from a single plain run, at low confidence
    r = results["num_replicas"]
    if r.value is None and selection.mode in ("single", "chain", "name") and \
            all(s.replicas == 1 for s in selection.chosen):
        e = Evidence("num_replicas", 1, ", ".join(s.name for s in selection.chosen),
                     "one run among the files given", "inferred", Confidence.LOW,
                     note="independent replicas in other folders would not be seen")
        results["num_replicas"] = resolve("num_replicas", [e])
    # REMD ladder: temperature is not a single value
    if facts.ladder and len({round(t, 4) for t in facts.ladder}) > 1:
        t = results["temperature"]
        results["temperature"] = FieldResult(
            "temperature", evidence=t.evidence, status="missing",
            notes=[f"replica exchange ladder {min(facts.ladder):.2f}-{max(facts.ladder):.2f} K: "
                   "left empty on purpose"])
    # planned vs achieved length
    lr = results["length"]
    if planned:
        p = resolve("length", planned)
        if p.value is not None:
            if lr.value is not None and lr.value < p.value * 0.999:
                lr.notes.append(f"the run reached {describe(lr.value, 'time')} of "
                                f"{describe(p.value, 'time')} planned "
                                f"({p.chosen.where()})")
            elif lr.value is None and lr.status != "conflict":
                lr.notes.append(f"planned {describe(p.value, 'time')} ({p.chosen.where()}, "
                                f"{p.chosen.raw}); not written: no log or trajectory shows "
                                "how far the run got")
            elif lr.value is None:
                lr.notes.append(f"planned {describe(p.value, 'time')} ({p.chosen.where()})")
    if selection.mode == "chain":
        facts.flag("info", selection.reason)

    details, detail_ev, settings = _details(facts, results, selection.chosen)
    missing = _missing_files(eng, facts, inv)
    return Extraction(inventory=inv, choice=choice, facts=facts, selection=selection,
                      results=results, details=details, detail_evidence=detail_ev,
                      flags=facts.flags, setting_details=settings, missing_files=missing,
                      engine_files={f.rel for f in mine}, other_engine_files=others)


def _details(facts: Facts, results: dict[str, FieldResult], segments: list[Segment]
             ) -> tuple[str, list[Evidence], dict[str, str]]:
    chosen: dict[str, Evidence] = {}
    for d in [x for s in segments for x in s.details] + facts.details:
        topic = d.field.split(":", 1)[1]
        if topic not in chosen:
            chosen[topic] = d
    radii = [e for e in facts.evidence if e.field == "details:radii"]
    wm = results["water_model"].value
    if radii and wm and str(wm).startswith("implicit") and "radii" not in str(wm):
        # the GB radii set in tleap (set default PBradii) belongs with the implicit solvent model
        r = sorted(radii, key=lambda e: -e.confidence.rank)[0]
        res = results["water_model"]
        new = str(wm)[:-1] + f", {r.value} radii)" if str(wm).endswith(")") else \
            f"{wm} ({r.value} radii)"
        res.value = new
        res.notes.append(f"radii {r.value} from {r.where()}")
    order = [t for t in DETAIL_ORDER if t in chosen] + sorted(t for t in chosen
                                                               if t not in DETAIL_ORDER)
    ev = [chosen[t] for t in order]
    text, settings = [], {}
    for t in order:
        name = STRUCTURED.get(t)
        if name is None or results[name].value is None:
            text.append(str(chosen[t].value))       # no structured value: keep the words
        elif name in WITH_DETAILS:
            settings[name] = "; ".join(x for x in (settings.get(name), str(chosen[t].value)) if x)
    return "; ".join(text), ev, settings


def _missing_files(engine: str, facts: Facts, inv: Inventory) -> list[tuple[str, str, str]]:
    roles = set()
    for f in inv.files:
        c = f.claim(engine)
        if c is not None:
            roles.add(c.role)
    if engine in ("amber", "namd", "openmm") and any(
            c.format in ("leap", "parmed") for f in inv.files for c in f.claims):
        roles.add("build")
    if engine == "namd" and any(e.field == "force_field" for e in facts.evidence):
        roles.add("build")
    if engine == "meld" and facts.not_read:
        roles.add("pickle")
    if engine == "openmm":
        roles |= {"serialized"} if any(c.format == "openmm_xml" for f in inv.files
                                       for c in f.claims) else set()
    req = REQUIREMENTS.get(engine, {})
    out = []
    minimum = req.get("minimum", [])
    if minimum and not any(role in roles for role, _ in minimum):
        out += [("minimum", role, desc) for role, desc in minimum]
    for role, desc in req.get("complete", []):
        if role == "replica_exchange" and not any(s.replicas > 1 for s in facts.segments):
            continue
        if role not in roles:
            out.append(("complete", role, desc))
    for role, desc in minimum:
        if role not in roles and not any(m[1] == role for m in out):
            out.append(("complete", role, desc))
    return out
