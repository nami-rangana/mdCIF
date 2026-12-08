"""Evidence for provenance fields, and how competing evidence is resolved.

Every value the extractors find is an :class:`Evidence`: the value in mdcif units, where it came
from (file + locator), how it was obtained (``method``) and how far it can be trusted
(``confidence``). :func:`resolve` turns all evidence for one field into a :class:`FieldResult`:

- the highest confidence wins; a lower-confidence disagreement is kept as a *resolved* conflict;
- equal top confidence with different values leaves the field empty (*unresolved* conflict);
- engine defaults are never evidence (extractors add a note instead), so an unstated value stays
  missing.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from dataclasses import field as dc_field
from enum import StrEnum
from typing import Any


class Confidence(StrEnum):
    HIGH = "high"       # stated by an engine-written output (log, serialized XML, trajectory
                        # header), or computed only from such values
    MEDIUM = "medium"   # stated in an input / control file or script: what was requested
    LOW = "low"         # heuristic: file names, residue names, post-processed copies

    @property
    def rank(self) -> int:
        return {"high": 2, "medium": 1, "low": 0}[self.value]


# how a value was obtained; among equally confident values the earlier method is preferred
METHODS = ("trajectory", "log", "computed", "input", "inferred")


@dataclass
class Evidence:
    field: str                  # SimulationInfo field name (or "details:<topic>")
    value: Any                  # in mdcif units (K, bar, fs, ns, ps) or a label
    source: str                 # file, relative to the scanned root
    locator: str = ""           # keyword / line / section inside the file
    method: str = "input"
    confidence: Confidence = Confidence.MEDIUM
    raw: str = ""               # as stated, with its own unit, e.g. "dt=0.004 (ps)"
    note: str = ""

    def where(self) -> str:
        return f"{self.source}" + (f" [{self.locator}]" if self.locator else "")

    def to_dict(self) -> dict:
        return {"value": self.value, "source": self.source, "locator": self.locator,
                "method": self.method, "confidence": self.confidence.value, "raw": self.raw,
                "note": self.note}


@dataclass
class Flag:
    """Something the user should look at (``review``) or know (``info``)."""

    level: str                  # "review" | "info"
    message: str
    field: str | None = None

    def to_dict(self) -> dict:
        return {"level": self.level, "field": self.field, "message": self.message}


@dataclass
class FieldResult:
    field: str
    value: Any = None
    chosen: Evidence | None = None
    evidence: list[Evidence] = dc_field(default_factory=list)
    status: str = "missing"     # found | missing | resolved (lower-confidence disagreement)
                                # | conflict (unresolved: left empty)
    notes: list[str] = dc_field(default_factory=list)

    @property
    def alternatives(self) -> list[Evidence]:
        return [e for e in self.evidence if e is not self.chosen]

    def to_dict(self) -> dict:
        return {"field": self.field, "value": self.value, "status": self.status,
                "chosen": self.chosen.to_dict() if self.chosen else None,
                "alternatives": [e.to_dict() for e in self.alternatives], "notes": self.notes}


def same_value(a: Any, b: Any, tol: float | None = None) -> bool:
    """Equal after unit conversion: numbers within ``tol`` (absolute) or 1e-6 relative,
    strings ignoring case and whitespace."""
    if isinstance(a, bool) or isinstance(b, bool):
        return a == b
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        if tol is not None and abs(a - b) <= tol:
            return True
        return math.isclose(a, b, rel_tol=1e-6, abs_tol=1e-9)
    norm = (lambda v: " ".join(str(v).lower().split()))  # noqa: E731
    return norm(a) == norm(b)


def _priority(e: Evidence) -> tuple[int, int]:
    method = METHODS.index(e.method) if e.method in METHODS else len(METHODS)
    return (-e.confidence.rank, method)


def resolve(name: str, evidence: list[Evidence], tol: float | None = None) -> FieldResult:
    """Pick the value of field ``name`` from ``evidence`` (see the module docstring)."""
    found = sorted((e for e in evidence if e.value is not None and e.value != ""), key=_priority)
    if not found:
        return FieldResult(name, evidence=list(evidence))
    best = found[0].confidence.rank
    top = [e for e in found if e.confidence.rank == best]
    groups: list[list[Evidence]] = []
    for e in top:
        for g in groups:
            if same_value(g[0].value, e.value, tol):
                g.append(e)
                break
        else:
            groups.append([e])
    if len(groups) > 1:
        values = "; ".join(f"{g[0].value} ({g[0].where()})" for g in groups)
        return FieldResult(name, evidence=found, status="conflict",
                           notes=[f"equally confident sources disagree: {values}"])
    chosen = top[0]
    others = [e for e in found if not same_value(e.value, chosen.value, tol)]
    status = "resolved" if others else "found"
    notes = [f"{e.value} from {e.where()} ({e.confidence.value}) overruled by "
             f"{chosen.confidence.value}-confidence {chosen.where()}" for e in others]
    return FieldResult(name, value=chosen.value, chosen=chosen, evidence=found, status=status,
                       notes=notes)


@dataclass
class Facts:
    """Evidence, flags and file bookkeeping collected by one engine extractor."""

    evidence: list[Evidence] = dc_field(default_factory=list)
    flags: list[Flag] = dc_field(default_factory=list)
    details: list[Evidence] = dc_field(default_factory=list)   # pieces of simulation.details
    planned: list[Evidence] = dc_field(default_factory=list)   # planned lengths (never written)
    used: set[str] = dc_field(default_factory=set)  # files actually read
    not_read: dict[str, str] = dc_field(default_factory=dict)  # file -> why it was not read
    ignored: dict[str, str] = dc_field(default_factory=dict)  # file -> why it was not used
    segments: list = dc_field(default_factory=list)            # stages.Segment
    ladder: list[float] | None = None                       # REMD temperatures (K), by rung

    def add(self, *args, **kwargs) -> Evidence:
        e = Evidence(*args, **kwargs)
        self.evidence.append(e)
        return e

    def detail(self, topic: str, text: str, source: str, locator: str = "",
               confidence: Confidence = Confidence.MEDIUM, method: str = "input") -> None:
        if any(d.field == f"details:{topic}" for d in self.details):
            return
        self.details.append(Evidence(f"details:{topic}", text, source, locator, method,
                                     confidence))

    def flag(self, level: str, message: str, field: str | None = None) -> None:
        if not any(f.message == message for f in self.flags):
            self.flags.append(Flag(level, message, field))
