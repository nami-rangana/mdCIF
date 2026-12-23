"""Run segments (one engine invocation, or one replica-exchange group) and which of them are
the production run.

Each engine module turns its files into :class:`Segment` objects with a stage
(minimization / heating / equilibration / production / unknown), achieved and planned times and
the settings evidence of that segment. :func:`select_production` then picks the segments the
provenance describes:

1. segments with a log but no MD records are dropped (listed in the report);
2. the production candidates are the segments not classified as minimization, heating or
   equilibration;
3. several candidates that are contiguous in time are one run (combined);
4. otherwise a file-name hint (``prod``) picks them, at low confidence;
5. otherwise they stay ambiguous: every candidate's settings are used, so the values they agree
   on are filled and the others end up as unresolved conflicts.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field

from .evidence import Confidence, Evidence, Facts, Flag, resolve

STAGES = ("minimization", "heating", "equilibration", "production", "unknown")
_PROD_NAME = re.compile(r"prod|production", re.IGNORECASE)
_PRE_NAME = re.compile(r"(^|[^a-z])(min|mini|minim|minimi[sz]ation|heat|heating|eq|equil|"
                       r"equilibration|relax|nvt|npt\d*_?eq|pre)([^a-z]|$)", re.IGNORECASE)


@dataclass
class Segment:
    name: str                               # display name (main file)
    files: list[str]
    stage: str = "unknown"
    stage_reason: str = ""
    begin_ps: float | None = None
    end_ps: float | None = None
    ran: bool | None = None                 # False: a log exists but holds no MD records
    replicas: int = 1                       # rungs of a replica-exchange group
    interval_ps: float | None = None        # output interval, for time tolerances
    evidence: list[Evidence] = field(default_factory=list)   # settings of this segment
    length: list[Evidence] = field(default_factory=list)     # achieved length (ps)
    planned: list[Evidence] = field(default_factory=list)    # planned length (ps)
    notes: list[str] = field(default_factory=list)
    details: list[Evidence] = field(default_factory=list)    # pieces of simulation.details
    flags: list[Flag] = field(default_factory=list)          # raised only if the segment is used
    ladder: list[float] | None = None                        # REMD temperatures (K), by rung

    def detail(self, topic: str, text: str, source: str, locator: str = "",
               confidence: Confidence = Confidence.MEDIUM, method: str = "input") -> None:
        if not any(d.field == f"details:{topic}" for d in self.details):
            self.details.append(Evidence(f"details:{topic}", text, source, locator, method,
                                         confidence))

    def flag(self, level: str, message: str, field: str | None = None) -> None:
        if not any(f.message == message for f in self.flags):
            self.flags.append(Flag(level, message, field))

    def setting(self, field: str, value, source: str, locator: str = "",
                confidence: Confidence = Confidence.MEDIUM, method: str = "input",
                raw: str = "") -> None:
        """Evidence for a structured simulation item (thermostat, barostat, constraints,
        electrostatics, nonbonded_cutoff, box_type, hydrogen_mass_repartitioning): the
        engine's own label, turned into the dictionary value when the YAML is written."""
        if value is not None and value != "":
            self.evidence.append(Evidence(field, value, source, locator, method, confidence,
                                          raw=raw))

    def name_hint(self) -> str | None:
        text = " ".join([self.name] + self.files)
        if _PROD_NAME.search(text):
            return "production"
        if _PRE_NAME.search(self.name):
            return "pre-production"
        return None


def _tol_ps(segs: list[Segment]) -> float:
    vals = [s.interval_ps for s in segs if s.interval_ps]
    return max(vals) if vals else 1.0


def contiguous(segs: list[Segment]) -> bool:
    """True when the segments, ordered by begin time, each start where the previous ended."""
    if len(segs) < 2 or any(s.begin_ps is None or s.end_ps is None for s in segs):
        return False
    ordered = sorted(segs, key=lambda s: s.begin_ps)
    tol = _tol_ps(segs) + 1e-6
    pairs = zip(ordered, ordered[1:], strict=False)
    return all(abs(b.begin_ps - a.end_ps) <= tol for a, b in pairs)


@dataclass
class Selection:
    chosen: list[Segment]
    mode: str          # single | chain | name | ambiguous | none
    reason: str


def select_production(segments: list[Segment], facts: Facts) -> Selection:
    if not segments:
        return Selection([], "none", "no run segment found")
    live = []
    for s in segments:
        if s.ran is False:
            facts.flag("info", f"{s.name}: a log without MD records (the run stopped before its "
                               f"first output, or was never run); not counted")
        else:
            live.append(s)
    if not live:
        return Selection([], "none", "no segment has MD records")
    cands = [s for s in live if s.stage in ("production", "unknown")]
    if not cands:
        cands = [s for s in live if s.stage == "equilibration"]
        if cands:
            facts.flag("review", "no production segment found; using the equilibration "
                                 "segment(s): " + ", ".join(s.name for s in cands))
        else:
            return Selection([], "none", "only minimization / heating segments found")
    if len(cands) == 1:
        return Selection(cands, "single", f"one production candidate: {cands[0].name}")
    if contiguous(cands):
        return Selection(sorted(cands, key=lambda s: s.begin_ps), "chain",
                         f"{len(cands)} contiguous segments combined: "
                         + ", ".join(s.name for s in sorted(cands, key=lambda s: s.begin_ps)))
    prod = [s for s in cands if s.name_hint() == "production"]
    if prod and len(prod) < len(cands) and (len(prod) == 1 or contiguous(prod)):
        prod = sorted(prod, key=lambda s: s.begin_ps or 0.0)
        facts.flag("review", "production chosen by file name ('prod'): "
                   + ", ".join(s.name for s in prod) + "; others: "
                   + ", ".join(s.name for s in cands if s not in prod))
        return Selection(prod, "name", "chosen by file name")
    facts.flag("review", f"{len(cands)} production candidates that do not form one continuous "
                         "run: " + ", ".join(s.name for s in cands) + ". Values they agree on "
                         "are kept, the rest are left empty; pass only the production files or "
                         "use --exclude.")
    return Selection(cands, "ambiguous", "several unconnected production candidates")


def length_evidence(sel: Selection) -> list[Evidence]:
    """Achieved length per replica (ps) of the selected segments."""
    if not sel.chosen:
        return []
    if sel.mode in ("single", "ambiguous", "name") and (sel.mode != "name" or len(sel.chosen) == 1):
        out = []
        for s in sel.chosen:
            out += s.length
        return out
    # a chain (or several name-chosen contiguous segments): sum the best length of each
    total, parts, conf = 0.0, [], Confidence.HIGH
    for s in sel.chosen:
        tol = s.interval_ps or 1.0
        r = resolve("length", s.length, tol)
        if r.value is None:
            return []
        total += r.value
        parts.append(f"{s.name}: {r.value:g} ps")
        if r.chosen.confidence.rank < conf.rank:
            conf = r.chosen.confidence
    return [Evidence("length", round(total, 6), ", ".join(s.name for s in sel.chosen),
                     "sum of contiguous segments", "computed", conf, raw="; ".join(parts))]
