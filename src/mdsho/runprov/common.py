"""Helpers shared by the engine modules: file references, numbers, tleap / ParmEd evidence for
force field and water model, and water residues in topologies."""

from __future__ import annotations

import posixpath
import re
from pathlib import Path

from .evidence import Confidence, Evidence, Facts
from .inventory import FileInfo
from .names import short_ff

WATER_BOXES = {"TIP3PBOX": "TIP3P", "TIP3PFBOX": "TIP3P-FB", "FB3BOX": "TIP3P-FB",
               "OPCBOX": "OPC", "OPC3BOX": "OPC3", "SPCBOX": "SPC/E", "SPCEBOX": "SPC/E",
               "TIP4PEWBOX": "TIP4P-Ew", "TIP4PBOX": "TIP4P", "TIP5PBOX": "TIP5P",
               "TIP4PFBOX": "TIP4P-FB", "FB4BOX": "TIP4P-FB"}
_SOLVATE = re.compile(r"^\s*(?:>\s*)?solvate(?:box|oct|cap|shell)\s+\S+\s+(\w+)", re.I | re.M)
_PBRADII = re.compile(r"^\s*(?:>\s*)?set\s+default\s+PBradii\s+(\w+)", re.I | re.M)
_PARMED_IN = re.compile(r"^\s*parm\s+(\S+)", re.M)
_PARMED_OUT = re.compile(r"^\s*outparm\s+(\S+)", re.M)
_ECHO_SOURCE = re.compile(r"^\s*>{1,2}\s*source\s+(\S*leaprc\S*)", re.M | re.I)
_LEAPRC_HEADER = re.compile(r"#\s*-+\s*leaprc for loading the (\S+) force field", re.I)


def clean(x: float, digits: int = 10) -> float:
    """Round away binary noise (0.004 * 1000 -> 4.0)."""
    return float(f"{x:.{digits}g}")


def num(v) -> float | None:
    if isinstance(v, bool) or v is None:
        return None
    if isinstance(v, (int, float)):
        return float(v)
    try:
        return float(str(v).replace("D", "E").replace("d", "e"))
    except ValueError:
        return None


class Files:
    """The scanned files, by relative path, with lookups for names written inside files."""

    def __init__(self, files: list[FileInfo]):
        self.files = files
        self.rel = {f.rel: f for f in files}
        self.by_name: dict[str, list[FileInfo]] = {}
        for f in files:
            self.by_name.setdefault(f.path.name, []).append(f)

    def of(self, *formats: str, engine: str | None = None) -> list[FileInfo]:
        out = []
        for f in self.files:
            c = f.claim(engine) if engine else f.best
            if c is not None and c.format in formats:
                out.append(f)
        return out

    def ref(self, base: FileInfo | str, name: str | None) -> FileInfo | None:
        """The scanned file ``name`` refers to, relative to ``base``'s directory."""
        if not name:
            return None
        name = name.strip().strip("'\"")
        base_dir = posixpath.dirname(base.rel if isinstance(base, FileInfo) else base)
        if Path(name).is_absolute():
            for f in self.by_name.get(Path(name).name, []):
                if f.path == Path(name):
                    return f
            return None
        rel = posixpath.normpath(posixpath.join(base_dir, name))
        return self.rel.get(rel)


def leap_evidence(files: Files, run_topologies: set[str], facts: Facts, *, implicit: bool,
                  confidence_linked: Confidence | None = None) -> None:
    """Force field and water model from tleap scripts / logs.

    A tleap file that saved one of the run's topologies (directly, or through a ParmEd
    ``parm A ... outparm B`` script) is *linked*: a leap log then counts as high confidence and
    a leap input as medium; an unlinked one is low. With implicit solvent, water models loaded
    in tleap are only noted.
    """
    from mddbmeta.engines.amber.leaplog import classify_leaprc, parse_leap_text

    # ParmEd chains: outparm name -> parm name (HMR.in: parm 3gb1.prmtop / outparm 3gb1_HMR.prmtop)
    derived_from: dict[str, tuple[str, str]] = {}
    for f in files.of("parmed"):
        text = f.path.read_text(errors="replace")
        ins, outs = _PARMED_IN.findall(text), _PARMED_OUT.findall(text)
        for out in outs:
            if ins:
                derived_from[Path(out).name] = (Path(ins[-1]).name, f.rel)
        if "hmassrepartition" in text.lower():
            for out in outs:
                if Path(out).name in run_topologies:
                    facts.detail("hmr", f"hydrogen mass repartitioning (ParmEd hmassrepartition, "
                                        f"{f.rel})", f.rel, "hmassrepartition")
                    facts.add("hydrogen_mass_repartitioning", True, f.rel, "hmassrepartition",
                              "input", Confidence.MEDIUM, raw="HMassRepartition")
        facts.used.add(f.rel)
    linked_names = set(run_topologies)
    chain_note: dict[str, str] = {}
    for top in list(run_topologies):
        name, seen = top, set()
        while name in derived_from and name not in seen:
            seen.add(name)
            parent, script = derived_from[name]
            linked_names.add(parent)
            chain_note[parent] = f"{parent} -> {top} via {script}"
            name = parent
    for f in files.of("leap"):
        text = f.path.read_text(errors="replace")
        ev = parse_leap_text(text, f.rel)
        # tleap -f logs echo commands as "> source ..." and the leaprc's own header comment
        extra = _ECHO_SOURCE.findall(text) + [f"leaprc.protein.{m}"
                                             for m in _LEAPRC_HEADER.findall(text)]
        for name in extra:
            kind = classify_leaprc(Path(name).name)
            if kind is None:
                continue
            target = ev.water_models if kind[0] == "water" else ev.force_fields
            if kind[1] not in target:
                target.append(kind[1])
        facts.used.add(f.rel)
        is_log = "Welcome to LEaP" in text or "log started" in text or "-----" in text
        saved = set(ev.saved_topologies)
        linked = bool(saved & linked_names)
        if linked:
            conf = confidence_linked or (Confidence.HIGH if is_log else Confidence.MEDIUM)
            via = [chain_note[s] for s in saved & linked_names if s in chain_note]
            note = "saved the run's topology" + (f" ({'; '.join(via)})" if via else "")
        else:
            conf = Confidence.LOW
            note = ("did not save the run's topology" if saved and run_topologies
                    else "not linked to the run's topology")
        method = "log" if is_log else "input"
        kind = "tleap log" if is_log else "tleap input"
        for ff in ev.force_fields:
            facts.add("force_field", short_ff(ff), f.rel, "source leaprc", method, conf,
                      raw=f"{kind}: {ff}", note=note)
        waters = list(ev.water_models)
        for box in _SOLVATE.findall(text):
            if box.upper() in WATER_BOXES and WATER_BOXES[box.upper()] not in waters:
                waters.append(WATER_BOXES[box.upper()])
        for w in waters:
            if implicit:
                facts.flag("info", f"{f.rel} loads water model {w}, but the run uses implicit "
                                   "solvent; not used", "water_model")
            else:
                facts.add("water_model", w, f.rel, "leaprc.water / solvate box", method, conf,
                          raw=f"{kind}: {w}", note=note)
        m = _PBRADII.findall(text)
        if m:
            facts.add("details:radii", m[-1], f.rel, "set default PBradii", method, conf)


def water_from_residues(counts: dict[str, int], sizes: dict[str, int], source: str,
                        facts: Facts) -> None:
    """Water model hints from residue names (low confidence) or only a note when the name is
    generic (WAT/HOH/SOL/TIP3 with 3 sites fits TIP3P, SPC/E, OPC3, TIP3P-FB...)."""
    from mddbmeta.mining.water import BY_SITES, NAME_HINTS, WATER_RESNAMES

    waters = {r: n for r, n in counts.items() if r.upper() in WATER_RESNAMES}
    if not waters:
        return
    for res, n in waters.items():
        hint = NAME_HINTS.get(res.upper())
        sites = sizes.get(res)
        if hint and res.upper() not in ("TIP3", "TP3", "T3P", "SPC"):
            facts.add("water_model", hint, source, f"residue name {res}", "inferred",
                      Confidence.LOW, raw=f"{n} {res} residues ({sites} sites)",
                      note="from the residue name only")
        else:
            cands = ", ".join(BY_SITES.get(sites, [])) or "unknown"
            facts.flag("info", f"{source}: {n} {res} residues with {sites} sites: the topology "
                               f"does not name the water model (fits {cands})", "water_model")


def evidence_dict(e: Evidence) -> dict:
    return e.to_dict()
