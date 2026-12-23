"""Provenance metadata read from a YAML file (see examples/provenance_template.yaml).

These dataclasses are what ``writer.py`` turns into IHM categories and the ``_mdsho_``
extension categories. Simulation quantities are in the Amber unit system
(:mod:`mdsho.units`): temperature in K, pressure in bar, timestep, length and frame interval
in ps, cutoff in angstroms. In the YAML a bare number is in those units; a number with a unit
("2 fs", "1 us", "1 atm", "1.2 nm") is converted.

Enumerated items take the values of the extension dictionary (:mod:`mdsho.vocab`); common
spellings are accepted (``amber99sb-ildn``, ``tip3p``, ``v-rescale``) and stored as the
dictionary value. A value outside the vocabulary raises :class:`ProvenanceError`, naming the
key, the nearest accepted value and the full list; ``other`` needs a description in the
matching ``*_details`` key.

YAML files written before MDShO 1.0 (``temperature_K``, ``timestep_fs``, ``length_ns``,
``save_interval_ps``, ``n_replicas``, ``enhanced_sampling``, a comma-separated
``force_field``, ``water_model: "implicit: GB-Neck2"``) are still read and converted.
"""

from __future__ import annotations

import dataclasses
import re
import warnings
from dataclasses import dataclass, field

from . import units, vocab


class ProvenanceError(vocab.VocabularyError):
    """Provenance values that the MDShO dictionary does not accept (one problem per line)."""

    def __init__(self, problems):
        self.problems = [problems] if isinstance(problems, str) else list(problems)
        super().__init__("\n".join(self.problems))


@dataclass
class ForceFieldInfo:
    name: str = ""
    details: str = vocab.NONE     # 'none' for a listed force field; required for 'other'


@dataclass
class SimulationInfo:
    engine: str = ""                       # MD engine (vocab.MD_ENGINES), or 'other'
    engine_details: str = ""               # the engine's name when engine is 'other'
    engine_version: str = ""
    sampling_method: str = "unbiased"      # _mdsho_simulation.sampling_method
    sampling_method_details: str = ""
    force_fields: list[ForceFieldInfo] = field(default_factory=list)
    solvent_type: str = ""                 # explicit | implicit | vacuum
    water_model: str = ""                  # explicit solvent
    water_model_details: str = ""
    implicit_solvent_model: str = ""       # implicit solvent
    implicit_solvent_model_details: str = ""
    ensemble: str = ""
    ensemble_details: str = ""
    temperature: float | None = None       # K: reference (target) temperature
    pressure: float | None = None          # bar
    timestep: float | None = None          # ps
    length: float | None = None            # ps, per replica
    frame_interval: float | None = None    # ps between the analysed frames
    num_replicas: int | None = None
    thermostat: str = ""
    thermostat_details: str = ""
    barostat: str = ""
    barostat_details: str = ""
    electrostatics: str = ""
    electrostatics_details: str = ""
    nonbonded_cutoff: float | None = None  # angstrom
    constraints: str = ""
    constraints_details: str = ""
    hydrogen_mass_repartitioning: bool | None = None
    box_type: str = ""
    details: str = ""                      # free text: the IHM step description


@dataclass
class ClusteringInfo:
    software: str = ""
    method: str = ""
    feature: str = ""
    selection: str = "name CA"
    n_clusters: int | None = None
    cutoff_angstrom: float | None = None
    n_models_deposited: int | None = None


@dataclass
class ModeAnalysisInfo:
    method: str = "PCA"
    selection: str = "name CA"
    mass_weighted: bool = False
    n_modes: int = 3
    per_cluster: bool = True


@dataclass
class Provenance:
    title: str = ""
    authors: list[str] = field(default_factory=list)
    trajectory_doi: str = ""
    trajectory_database: str = ""   # MD database (vocab.MD_DATABASES) when there is no DOI
    trajectory_accession: str = ""  # accession in that database, e.g. MD-A007ZX.1
    name: str = ""
    source_structure: str = ""      # PDB ID the simulation started from
    reference_PDB_id: str = ""      # experimental PDB entry used as reference (see reference.py)
    composition: str = ""
    frames_used: str = ""
    alignment_selection: str = "name CA"
    simulation: SimulationInfo = field(default_factory=SimulationInfo)
    clustering: ClusteringInfo = field(default_factory=ClusteringInfo)
    modes: ModeAnalysisInfo = field(default_factory=ModeAnalysisInfo)


# ------------------------------------------------------------------ simulation items

QUANTITIES = {"temperature": "temperature", "pressure": "pressure", "timestep": "time",
              "length": "time", "frame_interval": "time", "nonbonded_cutoff": "length"}
# SimulationInfo field -> dictionary item; each has a '<field>_details' sibling when it
# accepts 'other'
ENUMERATED = {k: f"_mdsho_simulation.{k}" for k in (
    "sampling_method", "solvent_type", "water_model", "implicit_solvent_model", "ensemble",
    "thermostat", "barostat", "electrostatics", "constraints", "box_type")}

# keys of YAML files written before MDShO 1.0: old key -> (new key, unit of the old value)
LEGACY_KEYS = {"temperature_K": ("temperature", "K"), "pressure_bar": ("pressure", "bar"),
               "timestep_fs": ("timestep", "fs"), "length_ns": ("length", "ns"),
               "save_interval_ps": ("frame_interval", "ps"), "n_replicas": ("num_replicas", None),
               "enhanced_sampling": ("sampling_method", None)}

_IMPLICIT = re.compile(r"^\s*implicit\s*:?\s*(?P<model>\S+?)?(?:\s+\((?P<extra>.*)\))?\s*$",
                       re.I)
_QUALIFIED = re.compile(r"^(?P<head>.*?)\s*\((?P<extra>[^()]*)\)\s*$")


def _blank(v) -> bool:
    return v is None or (isinstance(v, str) and v.strip() in ("", "?", "."))


def split_force_fields(text) -> list[str]:
    """'ff14SB, GAFF2 + OL3' -> ['ff14SB', 'GAFF2', 'OL3']."""
    if _blank(text):
        return []
    return [p.strip() for p in re.split(r"\s*(?:,|;|\+|\band\b)\s*", str(text)) if p.strip()]


def _force_fields(value, where) -> list[ForceFieldInfo]:
    if _blank(value):
        return []
    items = value if isinstance(value, (list, tuple)) else split_force_fields(value)
    out = []
    for i, it in enumerate(items):
        if isinstance(it, ForceFieldInfo):
            out.append(ForceFieldInfo(it.name, it.details))
        elif isinstance(it, dict):
            unknown = set(it) - {"name", "details"}
            if unknown:
                raise ProvenanceError(f"{where}[{i}]: unknown keys {sorted(unknown)} "
                                      "(a force field has name and details)")
            out.append(ForceFieldInfo(str(it.get("name") or ""),
                                      str(it.get("details") or vocab.NONE)))
        else:
            for name in split_force_fields(it):
                out.append(ForceFieldInfo(name))
    return out


def _lenient(item: str, value, notes: list[str]) -> tuple[str, str | None]:
    """(dictionary value, details): an unlisted label becomes 'other' with the label as details."""
    try:
        return vocab.normalize(item, value), None
    except vocab.VocabularyError:
        m = _QUALIFIED.match(str(value))   # 'H-REMD (lambda)': the value, then a qualifier
        if m:
            try:
                return vocab.normalize(item, m.group("head")), m.group("extra")
            except vocab.VocabularyError:
                pass
        notes.append(f"{item.split('.')[-1]} {str(value)!r} is not a dictionary value: "
                     f"written as '{vocab.OTHER}', with the text in its details")
        return vocab.OTHER, str(value)


def from_labels(data: dict) -> tuple[dict, list[str]]:
    """Simulation values given as free labels (``mdsho provenance`` evidence, pre-1.0 YAML) as
    1.0 keys: ``force_field`` text -> ``force_fields`` rows, ``water_model`` 'implicit: X (..)'
    or 'none (vacuum)' -> ``solvent_type`` + model, every enumerated label -> its dictionary
    value. Lenient: a label outside the vocabulary becomes 'other' with the label as details,
    and the returned notes say so (the YAML is then for the user to check).
    """
    data, notes = dict(data), []
    if "force_field" in data:
        text = data.pop("force_field")
        if _blank(data.get("force_fields")):
            ffs = []
            for name in split_force_fields(text):
                value, extra = _lenient("_mdsho_force_field.name", name, notes)
                ffs.append({"name": value, "details": (name if value == vocab.OTHER else extra)
                            or vocab.NONE})
            data["force_fields"] = ffs
    wm = data.get("water_model")
    if isinstance(wm, str) and not _blank(wm) and _blank(data.get("solvent_type")):
        m = _IMPLICIT.match(wm)
        if m:
            data["solvent_type"], data["water_model"] = "implicit", None
            model, extra = m.group("model"), m.group("extra")
            if model:
                value, _ = _lenient("_mdsho_simulation.implicit_solvent_model", model, notes)
                data["implicit_solvent_model"] = value
                data["implicit_solvent_model_details"] = (
                    wm.split(":", 1)[1].strip() if value == vocab.OTHER else extra)
        elif wm.strip().lower().split(" ")[0] in ("none", "vacuum", "gas"):
            data["solvent_type"], data["water_model"] = "vacuum", None
        else:
            data["solvent_type"] = "explicit"
    for key, item in ENUMERATED.items():
        value = data.get(key)
        if _blank(value) or not isinstance(value, str) or key == "solvent_type":
            continue
        if key == "sampling_method" and value.strip().lower() == "none":
            data[key] = "unbiased"
            continue
        data[key], extra = _lenient(item, value, notes)
        if data[key] == vocab.OTHER and vocab.item(item).details_item is None:
            data[key] = None                    # no 'other' (box_type): left empty
            notes[-1] = f"{key} {value!r} is not a dictionary value: left empty"
            continue
        if extra and _blank(data.get(f"{key}_details")):
            data[f"{key}_details"] = value if data[key] == vocab.OTHER else extra
    engine = data.get("engine")
    if not _blank(engine):
        try:
            data["engine"] = vocab.md_engine(engine)
        except vocab.VocabularyError:
            data.setdefault("engine_details", str(engine))
            data["engine"] = vocab.OTHER
            notes.append(f"engine {engine!r} is not a listed MD engine: written as "
                         f"'{vocab.OTHER}'")
    return data, notes


def _legacy_simulation(data: dict) -> dict:
    """Convert pre-1.0 simulation keys; lenient: unknown free text becomes 'other' + details."""
    data = dict(data)
    old = [k for k in LEGACY_KEYS if k in data] + \
        [k for k in ("force_field",) if k in data] + \
        (["water_model"] if isinstance(data.get("water_model"), str)
         and _IMPLICIT.match(data["water_model"]) and "solvent_type" not in data else [])
    if not old:
        return data
    warnings.warn(f"provenance keys from before MDShO 1.0 ({', '.join(old)}) were converted; "
                  "see examples/provenance_template.yaml for the current keys",
                  DeprecationWarning, stacklevel=4)
    for key, (new, unit) in LEGACY_KEYS.items():
        if key not in data:
            continue
        value = data.pop(key)
        if new in data and not _blank(data[new]):
            continue
        if unit and not _blank(value):
            value = units.to_amber(float(value), unit)
        data[new] = value
    return from_labels(data)[0]


def normalize_simulation(sim: SimulationInfo, where: str = "simulation") -> SimulationInfo:
    """A copy of ``sim`` with dictionary values, Amber units and ranges checked.

    Raises :class:`ProvenanceError` listing every problem.
    """
    s = dataclasses.replace(sim, force_fields=list(sim.force_fields))
    problems = []
    for key, quantity in QUANTITIES.items():
        value = getattr(s, key)
        try:
            value = units.parse(value, quantity)
        except units.UnitError as exc:
            problems.append(f"{where}.{key}: {exc}")
            continue
        if value is not None and not vocab.item(f"_mdsho_simulation.{key}").in_range(value):
            problems.append(f"{where}.{key}: {value:g} is out of range "
                            f"({vocab.item(f'_mdsho_simulation.{key}').units})")
        setattr(s, key, value)
    if not _blank(s.num_replicas):
        try:
            n = int(s.num_replicas)
            if n != float(s.num_replicas) or n < 1:
                raise ValueError
            s.num_replicas = n
        except (TypeError, ValueError):
            problems.append(f"{where}.num_replicas: {s.num_replicas!r} is not a positive integer")
    else:
        s.num_replicas = None
    for key, item in ENUMERATED.items():
        try:
            value = vocab.normalize(item, getattr(s, key), where=f"{where}.{key}")
        except vocab.VocabularyError as exc:
            problems.append(str(exc))
            continue
        setattr(s, key, value or "")
        dkey = f"{key}_details"
        if hasattr(s, dkey):
            try:
                d = vocab.details(item, value, getattr(s, dkey), where=f"{where}.{key}")
            except vocab.VocabularyError:
                problems.append(f"{where}.{key} is 'other': describe it in {where}.{dkey}")
                continue
            setattr(s, dkey, d or "")
    hmr = s.hydrogen_mass_repartitioning
    if isinstance(hmr, str):
        try:
            hmr = vocab.normalize("_mdsho_simulation.hydrogen_mass_repartitioning", hmr)
            s.hydrogen_mass_repartitioning = None if hmr is None else hmr == "YES"
        except vocab.VocabularyError as exc:
            problems.append(str(exc).replace("_mdsho_simulation.", f"{where}."))
    try:
        ffs = _force_fields(s.force_fields, f"{where}.force_fields")
    except ProvenanceError as exc:
        problems += exc.problems
        ffs = []
    out = []
    for i, ff in enumerate(ffs):
        w = f"{where}.force_fields[{i}]"
        if _blank(ff.name):
            if _blank(ff.details) or str(ff.details).strip().lower() == vocab.NONE:
                continue                    # an empty row (the template's)
            problems.append(f"{w}.name is empty: give a force field name, or 'other'")
            continue
        try:
            name = vocab.normalize("_mdsho_force_field.name", ff.name, where=f"{w}.name")
            out.append(ForceFieldInfo(name, vocab.details("_mdsho_force_field.name", name,
                                                          ff.details, where=f"{w}.name")))
        except vocab.VocabularyError as exc:
            msg = str(exc)
            if "describe it in" in msg:
                msg = f"{w}.name is 'other': describe the force field in {w}.details"
            problems.append(msg)
    s.force_fields = out
    if not _blank(s.engine):
        try:
            s.engine = vocab.md_engine(s.engine)
        except vocab.VocabularyError as exc:
            if str(s.engine).strip().lower() == vocab.OTHER:
                s.engine = vocab.OTHER
            else:
                problems.append(f"{where}.engine: {exc}".replace("MD engine: ", "") +
                                f" If it is genuinely not listed, give engine: other and its "
                                f"name in {where}.engine_details.")
        if s.engine == vocab.OTHER and _blank(s.engine_details):
            problems.append(f"{where}.engine is 'other': give its name in "
                            f"{where}.engine_details")
    # consistency the data rules also check
    if s.solvent_type == "implicit" and s.water_model:
        problems.append(f"{where}: solvent_type implicit with a water_model "
                        f"({s.water_model}); give implicit_solvent_model instead")
    if s.solvent_type == "explicit" and s.implicit_solvent_model:
        problems.append(f"{where}: solvent_type explicit with an implicit_solvent_model")
    if not s.solvent_type:
        if s.water_model:
            s.solvent_type = "explicit"
        elif s.implicit_solvent_model:
            s.solvent_type = "implicit"
    if problems:
        raise ProvenanceError(problems)
    return s


def normalize(prov: Provenance) -> Provenance:
    """A copy of ``prov`` whose values are those of the dictionary (see the module docstring)."""
    out = dataclasses.replace(prov, simulation=normalize_simulation(prov.simulation))
    if not _blank(prov.trajectory_database):
        out.trajectory_database = vocab.md_database(prov.trajectory_database)
    return out


# ------------------------------------------------------------------ YAML

def _fill(cls, data, where):
    """Instantiate dataclass ``cls`` from ``data``; nulls are skipped, unknown keys raise."""
    names = {f.name for f in dataclasses.fields(cls)}
    data = data or {}
    unknown = sorted(set(data) - names)
    if unknown:
        raise ProvenanceError(f"{where}: unknown keys {', '.join(unknown)} "
                              f"(accepted: {', '.join(sorted(names))})")
    return cls(**{k: v for k, v in data.items() if v is not None})


def provenance_from_dict(data) -> Provenance:
    """Build a ``Provenance`` from the nested dict layout of the YAML template.

    Values are normalized (:func:`normalize`): units converted, aliases resolved.
    """
    data = data or {}
    dataset = data.get("dataset") or {}
    system = data.get("system") or {}
    analysis = data.get("analysis") or {}
    top = {**dataset, **system, **analysis}
    top.pop("authors", None)
    prov = _fill(Provenance, {k: v for k, v in top.items()
                              if k in {f.name for f in dataclasses.fields(Provenance)}},
                 "dataset/system/analysis")
    prov.authors = list(dataset.get("authors") or [])
    sim = _legacy_simulation(data.get("simulation") or {})
    prov.simulation = _fill(SimulationInfo, sim, "simulation")
    prov.clustering = _fill(ClusteringInfo, data.get("clustering"), "clustering")
    prov.modes = _fill(ModeAnalysisInfo, data.get("modes"), "modes")
    return normalize(prov)


def _simulation_dict(sim: SimulationInfo) -> dict:
    d = dataclasses.asdict(sim)
    d["force_fields"] = [{"name": f.name, "details": f.details} for f in sim.force_fields]
    return d


def provenance_to_dict(prov: Provenance) -> dict:
    """Inverse of :func:`provenance_from_dict` (the YAML template layout)."""
    return {
        "dataset": {"title": prov.title, "authors": list(prov.authors),
                    "trajectory_doi": prov.trajectory_doi,
                    "trajectory_database": prov.trajectory_database,
                    "trajectory_accession": prov.trajectory_accession},
        "system": {"name": prov.name, "source_structure": prov.source_structure,
                   "reference_PDB_id": prov.reference_PDB_id,
                   "composition": prov.composition},
        "simulation": _simulation_dict(prov.simulation),
        "analysis": {"frames_used": prov.frames_used,
                     "alignment_selection": prov.alignment_selection},
        "clustering": dataclasses.asdict(prov.clustering),
        "modes": dataclasses.asdict(prov.modes),
    }


def load_provenance(path) -> Provenance:
    """Read a provenance YAML file into a ``Provenance`` object."""
    import yaml

    with open(path, encoding="utf-8") as fh:
        return provenance_from_dict(yaml.safe_load(fh))


def save_provenance(prov: Provenance, path, header=""):
    """Write ``prov`` as a provenance YAML (the template's layout), after ``header`` comments."""
    import yaml

    text = yaml.safe_dump(provenance_to_dict(prov), sort_keys=False, allow_unicode=True,
                          width=100)
    lines = [f"# {line}".rstrip() for line in header.splitlines()]
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("".join(f"{line}\n" for line in lines) + text)
