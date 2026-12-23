"""Convert files written before MDShO 1.0 to 1.0: ``mdsho upgrade OLD -o NEW``.

Two kinds of old file have ``_mdcif_`` tables, the prefix before the rename of mdCIF to MDShO:

* **mdCIF 1.0**: the same items as MDShO 1.0 under the old prefix. Only the prefix changes
  (and the ``_audit_conform`` row, which names ``mdsho_ext.dic``).
* **draft 0.5**: rebuilt as 1.0 records, as described below.

Everything comes from the old file itself. The IHM part is read and written back by python-ihm,
unchanged apart from the MD-database reference, whose free-text details become the controlled
value (``MDDB (MDposit)`` -> ``MDDB``). The draft-0.5 ``_mdcif_`` tables are rebuilt as 1.0
records:

* atoms given as ``_atom_site.id`` (numbered in model order, as python-ihm writes them) become
  (asym, seq, atom) keys;
* ``model_id`` of mode sets and projections becomes the cluster's ``ensemble_id``;
* times go from fs / ns to ps; ``force_field`` text becomes ``_mdsho_force_field`` rows;
  ``water_model`` 'implicit: X' becomes ``solvent_type`` + ``implicit_solvent_model``;
* items that restated IHM (simulation details, software ids, reweighting engine, frame counts,
  mode-set frame counts) are dropped; ``remd_type`` and ``target_temperature`` move to
  ``_mdsho_simulation.sampling_method`` and ``.temperature``;
* ``_mdsho_clustering`` is written from the cluster step's own description ("HDBSCAN on PCA
  projection (global PCs 1-3), min_cluster_size 177, ...");
* the pieces of the old simulation details that the 1.0 dictionary has items for (thermostat,
  barostat, constraints, electrostatics, cutoff, box, hydrogen mass repartitioning) fill them.

A label outside the 1.0 vocabulary becomes 'other' with the label as its details; every such
choice is listed in :attr:`UpgradeReport.notes`.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

import ihm
import ihm.analysis
import ihm.location
import ihm.reader
import numpy as np

from . import clustering, ihm_ext, units, vocab
from .provenance import (
    SimulationInfo,
    _lenient,
    from_labels,
    normalize_simulation,
    split_force_fields,
)
from .writer import simulation_record, write_system

# draft 0.5 categories and their keywords (docs/spec/mdsho_ext.dic 0.0.5)
OLD = {
    "mdsho_simulation": ("id", "protocol_id", "software_id", "force_field", "water_model",
                         "ensemble", "temperature", "pressure", "timestep", "length",
                         "num_replicas", "frame_interval", "enhanced_sampling", "details"),
    "mdsho_mode_set": ("id", "model_id", "ensemble_id", "method", "atom_selection",
                       "num_frames", "total_variance"),
    "mdsho_mode": ("id", "mode_set_id", "eigenvalue"),
    "mdsho_mode_vector": ("mode_id", "atom_id", "dx", "dy", "dz"),
    "mdsho_mode_origin": ("mode_set_id", "atom_id", "x", "y", "z"),
    "mdsho_projection": ("frame", "time", "model_id", "proj_1", "proj_2", "proj_3", "weight"),
    "mdsho_reweighting": ("id", "post_process_id", "method", "software_id", "remd_type",
                          "engine", "energy_source", "target", "target_temperature",
                          "num_states", "num_sections", "num_frames_read", "num_frames_used",
                          "effective_sample_size", "details"),
    "mdsho_ensemble_population": ("ensemble_id", "population", "effective_frames"),
}


class UpgradeError(ValueError):
    """The file cannot be converted (no MDShO or mdCIF tables, or inconsistent)."""


@dataclass
class UpgradeReport:
    source: Path
    output: Path
    notes: list[str] = field(default_factory=list)
    already_current: bool = False
    renamed: bool = False        # mdCIF 1.0: only the _mdcif_ prefix changed

    def __str__(self):
        head = f"{self.source} -> {self.output}"
        if self.already_current:
            return f"{head}: already MDShO 1.0, copied unchanged"
        if self.renamed:
            return f"{head}: mdCIF 1.0, _mdcif_ tables renamed _mdsho_"
        return "\n".join([head] + [f"  {n}" for n in self.notes])


def _raw_handler(category, keys):
    class _Raw(ihm.reader.Handler):
        unknown = None

        def __call__(self, *args):
            store = self.sysr.system.__dict__.setdefault("_mdsho_old", {})
            store.setdefault(category, []).append(dict(zip(self._keys, args, strict=True)))

    # the rows are kept under the new names; the file has them under the old prefix
    _Raw.category = "_" + ihm_ext.OLD_PREFIX + category[len(ihm_ext.PREFIX):]
    _Raw._keys = list(keys)
    _Raw.__name__ = _Raw.__qualname__ = f"Old{category.title().replace('_', '')}Handler"
    return _Raw


RAW_HANDLERS = [_raw_handler(c, k) for c, k in OLD.items()]


def _read(path: Path, handlers):
    if path.suffix.lower() == ".bcif":
        with open(path, "rb") as fh:
            return ihm.reader.read(fh, format="BCIF", handlers=handlers)[0]
    with open(path, encoding="utf-8") as fh:
        return ihm.reader.read(fh, handlers=handlers)[0]


def _f(v):
    return None if v is None or v == "" else float(v)


def _i(v):
    return None if v is None or v == "" else int(float(v))


def _s(v):
    return None if v is None else str(v)


# keywords only draft 0.5 had: a 1.0 file read with the 0.5 handlers leaves them empty
_OLD_ONLY = {"mdsho_simulation": ("software_id", "force_field", "enhanced_sampling", "details"),
             "mdsho_mode_set": ("model_id", "num_frames", "atom_selection"),
             "mdsho_projection": ("model_id",),
             "mdsho_reweighting": ("software_id", "remd_type", "engine", "target",
                                   "target_temperature", "num_frames_read", "num_frames_used")}


def _legacy(old: dict) -> bool:
    if old.get("mdsho_ensemble_population"):
        return True
    return any(r.get(k) is not None for cat, keys in _OLD_ONLY.items()
               for r in old.get(cat, []) for k in keys)


def is_legacy(path) -> bool:
    """True for a file with draft-0.5 ``_mdcif_`` tables."""
    return _legacy(getattr(_read(Path(path), RAW_HANDLERS), "_mdsho_old", {}))


# ------------------------------------------------------------------ simulation details

# runprov pieces start with the setting's name: "Langevin thermostat (ntt=3, ...)",
# "Monte Carlo barostat"; prose is cut into clauses first (". ", "; ", ", " outside brackets)
_CLAUSES = re.compile(r";\s+|\.\s+(?=[A-Z])|,\s+(?![^()]*\))")
_PIECES = [
    ("thermostat", re.compile(r"^(?P<label>[\w-]+(?: [\w-]+)?)\s+(?:thermostat|integrator)\b",
                              re.I)),
    ("barostat", re.compile(r"^(?P<label>[\w-]+(?: [\w-]+)?)\s+barostat\b", re.I)),
]
_CONSTRAINTS = re.compile(r"\b(SHAKE|LINCS|SETTLE|RATTLE|constraints|rigidBonds)\b")
_HBONDS = re.compile(r"(bonds? to hydrogen|h-?bonds|hbonds|ntc=2|rigidBonds water)", re.I)
_ALLBONDS = re.compile(r"(all[- ]bonds|allbonds|ntc=3|rigidBonds all)", re.I)
_ELECTROSTATICS = re.compile(r"^(PME|particle mesh Ewald|generalized Born|reaction field)\b",
                             re.I)
_CUTOFF = re.compile(r"^cutoff\s+(?P<v>\d+(?:\.\d+)?)\s*(?P<u>A|Å|angstrom|nm)\b", re.I)
_BOX = re.compile(r"^(?:box\s+(?P<a>cubic|octahedral|triclinic|rectangular|dodecahedral)|"
                  r"(?P<b>rectangular|truncated octahedron|rhombic dodecahedron)(?: box)?)\b",
                  re.I)


def _details_items(text: str, notes: list[str]) -> dict:
    """Structured items from the clauses of old simulation details that name a setting."""
    out = {}
    for clause in [c.strip().rstrip(".") for c in _CLAUSES.split(text or "") if c.strip()]:
        for key, rx in _PIECES:
            m = rx.match(clause)
            if m and key not in out:
                out[key], _ = _lenient(f"_mdsho_simulation.{key}", m.group("label"), notes)
                out[f"{key}_details"] = clause
                break
        if "constraints" not in out and _CONSTRAINTS.search(clause) and len(clause) < 80:
            out["constraints"] = ("h-bonds" if _HBONDS.search(clause) else
                                  "all-bonds" if _ALLBONDS.search(clause) else vocab.OTHER)
            out["constraints_details"] = clause
        m = _ELECTROSTATICS.match(clause)
        if m and "electrostatics" not in out:
            word = m.group(1).lower()
            out["electrostatics"] = ("generalized-Born" if "born" in word else
                                     "reaction-field" if "reaction" in word else "PME")
            out["electrostatics_details"] = clause
        m = _CUTOFF.match(clause)
        if m and "nonbonded_cutoff" not in out:
            out["nonbonded_cutoff"] = units.to_amber(float(m.group("v")),
                                                     "nm" if m.group("u") == "nm" else "A")
        m = _BOX.match(clause)
        if m and "box_type" not in out:
            try:
                out["box_type"] = vocab.normalize("_mdsho_simulation.box_type",
                                                  m.group("a") or m.group("b"))
            except vocab.VocabularyError:
                pass
        if clause.lower().startswith("hydrogen mass repartitioning"):
            out["hydrogen_mass_repartitioning"] = True
    return out


def _md_step(system, protocol_id, software_id):
    protocols = {str(p._id): p for p in system._all_protocols()}
    p = protocols.get(str(protocol_id)) or next(iter(protocols.values()), None)
    if p is None or not p.steps:
        raise UpgradeError("the file has no modeling protocol step for the simulation")
    for s in p.steps:
        if software_id is not None and s.software is not None and \
                str(s.software._id) == str(software_id):
            return s
    return p.steps[0]


def _simulation(system, row, rw_row, notes) -> ihm_ext.Simulation:
    step = _md_step(system, row.get("protocol_id"), row.get("software_id"))
    labels = {
        "force_field": _s(row.get("force_field")), "water_model": _s(row.get("water_model")),
        "ensemble": _s(row.get("ensemble")), "temperature": _f(row.get("temperature")),
        "pressure": _f(row.get("pressure")),
        "timestep": None if _f(row.get("timestep")) is None
        else units.to_amber(_f(row["timestep"]), "fs"),
        "length": None if _f(row.get("length")) is None
        else units.to_amber(_f(row["length"]), "ns"),
        "frame_interval": _f(row.get("frame_interval")),
        "num_replicas": _i(row.get("num_replicas")),
        "sampling_method": _s(row.get("enhanced_sampling"))}
    if rw_row is not None:
        if labels["sampling_method"] in (None, "none") and rw_row.get("remd_type"):
            labels["sampling_method"] = _s(rw_row["remd_type"])
        if labels["temperature"] is None:
            labels["temperature"] = _f(rw_row.get("target_temperature"))
    values, conv = from_labels({k: v for k, v in labels.items() if v is not None})
    notes += [f"_mdsho_simulation: {n}" for n in conv]
    found = _details_items(_s(row.get("details")) or "", notes)
    for k, v in found.items():
        values.setdefault(k, v)
    if found:
        notes.append("_mdsho_simulation: " + ", ".join(
            sorted(k for k in found if not k.endswith("_details")))
            + " read from the old simulation details")
    values.pop("engine", None)
    sim = normalize_simulation(SimulationInfo(**{
        k: v for k, v in values.items() if v is not None and k != "force_fields"},
        force_fields=[_ff(f) for f in values.get("force_fields", [])]), "_mdsho_simulation")
    desc = step.description if step.description not in (None, ihm.unknown) else ""
    if row.get("details") and str(row["details"]).strip() != str(desc).strip():
        notes.append("_mdcif_simulation.details differed from the IHM step description: "
                     "the IHM description is kept (1.0 has no _mdsho_simulation.details)")
    return simulation_record(sim, step)


def _ff(d):
    from .provenance import ForceFieldInfo
    return ForceFieldInfo(d["name"], d.get("details") or vocab.NONE)


# ------------------------------------------------------------------ clustering

_CLUSTER = re.compile(r"^(?P<method>.+?) on (?P<feature>PCA projection \(global PCs 1-(?P<n>\d+)\)"
                      r"|aligned Cartesian coordinates)(?:, (?P<params>[^;]*))?")


def _param_value(v: str):
    for cast in (int, float):
        try:
            return cast(v)
        except ValueError:
            pass
    return v


_NOISE = re.compile(r"(?P<pct>\d+(?:\.\d+)?)% of (?P<of>the weight|frames) in no cluster \(noise\)")


def _noise(step, proj_rows) -> float | None:
    """The noise fraction of a 0.5 cluster step.

    The 0.5 writer stated it, from all frames, in the step details ("52.0% of the weight in no
    cluster (noise)"), and wrote nothing when there was none. Projection rows cannot replace
    it: they may be a subsample, '.' also marks clusters that were not deposited, and for
    weighted frames the fraction is one of weight. The row count is used only to give an
    unweighted fraction more digits when it agrees with the stated one.
    """
    text = step.details if step.details not in (None, ihm.unknown) else ""
    m = _NOISE.search(text or "")
    if m is None:
        return 0.0 if _CLUSTER.match(text or "") else None
    stated = float(m.group("pct")) / 100
    if m.group("of") == "frames" and proj_rows:
        rows = float(np.mean([r.get("model_id") in (None, "0", 0) for r in proj_rows]))
        if round(100 * rows, 1) == float(m.group("pct")):
            return rows
    return stated


def _clustering(step, mode_selection, noise, notes) -> ihm_ext.Clustering:
    text = step.details if step.details not in (None, ihm.unknown) else ""
    m = _CLUSTER.match(text or "")
    params, fitted, seed = {}, None, None
    if m:
        method, method_details = clustering.method_of(m.group("method"))
        if m.group("n"):
            feature, dims = "PCA-projection", int(m.group("n"))
        else:
            feature, dims = "Cartesian", None
        for part in (m.group("params") or "").split(", "):
            k, _, v = part.partition(" ")
            if k and v:
                params[k] = _param_value(v)
        fitted, seed = params.pop("subset", None), params.pop("seed", None)
    else:
        method, method_details = vocab.OTHER, "not stated in the file (upgraded from mdsho 0.5)"
        feature, dims = vocab.OTHER, None
        notes.append("_mdsho_clustering: the cluster step does not say which algorithm ran: "
                     "method 'other'")
    if method == vocab.OTHER and m:
        notes.append(f"_mdsho_clustering: method {m.group('method')!r} is not a dictionary "
                     "value: written as 'other'")
    return ihm_ext.Clustering(
        step, parameters=params, method=method, method_details=method_details,
        feature=feature, feature_details=vocab.NONE if feature != vocab.OTHER else
        "not stated in the file (upgraded from mdsho 0.5)",
        num_feature_dimensions=dims, distance_metric="euclidean",
        distance_metric_details=vocab.NONE, atom_selection=mode_selection,
        selection_syntax="MDAnalysis" if mode_selection else None,
        selection_syntax_details=vocab.NONE if mode_selection else None,
        first_frame=None, last_frame=None, frame_stride=None, fitted_frames=fitted,
        random_seed=seed, noise_fraction=noise)


def _ihm_classes(system, step, c, notes):
    """IHM's coarse clustering method / feature of the step's clusters, as the finer
    ``_mdsho_clustering`` values imply (a 0.5 file may say 'Other' for HELM)."""
    want = {"clustering_method": vocab.ihm_class("_mdsho_clustering.method", c.method)
            if c.method != vocab.OTHER else None,
            "clustering_feature": vocab.ihm_class("_mdsho_clustering.feature", c.feature)
            if c.feature != vocab.OTHER else None}
    for e in system.ensembles:
        if e.post_process is not step:
            continue
        for attr, value in want.items():
            if value and getattr(e, attr) != value:
                notes.append(f"_ihm_ensemble_info {e._id}: ensemble_{attr} "
                             f"{getattr(e, attr)!r} -> {value!r} (what {c.method} / "
                             f"{c.feature} is in IHM's classes)")
                setattr(e, attr, value)


# ------------------------------------------------------------------ the conversion

def upgrade(source, output) -> UpgradeReport:
    """Write the MDShO 1.0 form of ``source`` (mdCIF 1.0 or draft 0.5) to ``output`` (.cif or
    .bcif). A file that is already MDShO 1.0 is copied through python-ihm unchanged."""
    source, output = Path(source), Path(output)
    report = UpgradeReport(source, output)
    system = _read(source, RAW_HANDLERS)
    old = system.__dict__.pop("_mdsho_old", {})
    if not old:                                       # no _mdcif_ tables
        current = _read(source, ihm_ext.HANDLERS)     # checks that every key resolves
        if not ihm_ext.extension(current):
            raise UpgradeError(f"{source}: no MDShO (_mdsho_) or mdCIF (_mdcif_) tables found")
        write_system(output, current)
        report.already_current = True
        return report
    if not _legacy(old):                              # mdCIF 1.0: the prefix only
        write_system(output, _read(source, ihm_ext.RENAMED_HANDLERS))
        report.renamed = True
        return report
    notes = report.notes
    ext = ihm_ext.extension(system)

    models = [m for _, m in system._all_models()]
    model_by_id = {str(m._id): m for m in models}
    ensemble_of_model = {}
    for e in system.ensembles:
        if e.model_group:
            for m in e.model_group:
                ensemble_of_model[str(m._id)] = e
    ensembles = {str(e._id): e for e in system.ensembles}
    # _atom_site.id -> model atom: python-ihm numbers atoms 1.. in model order
    offsets, atoms_of = {}, {}
    n = 0
    for m in models:
        atoms = list(m.get_atoms())
        atoms_of[str(m._id)] = atoms
        offsets[str(m._id)] = n
        n += len(atoms)

    def ihm_atom(model_id, atom_site_id):
        atoms = atoms_of[str(model_id)]
        i = int(atom_site_id) - 1 - offsets[str(model_id)]
        if not 0 <= i < len(atoms):
            raise UpgradeError(f"_atom_site.id {atom_site_id} is not in model {model_id}")
        a = atoms[i]
        return a.asym_unit.residue(a.seq_id).atom(a.atom_id)

    # --- simulation (+ what the reweighting row said about the run)
    rw_rows = old.get("mdsho_reweighting", [])
    for row in old.get("mdsho_simulation", []):
        ext.simulations.append(_simulation(system, row, rw_rows[0] if rw_rows else None, notes))

    # --- mode sets
    set_rows = {str(r["id"]): r for r in old.get("mdsho_mode_set", [])}
    modes_by_set = {}
    for r in old.get("mdsho_mode", []):
        modes_by_set.setdefault(str(r["mode_set_id"]), []).append(r)
    vectors = {}
    for r in old.get("mdsho_mode_vector", []):
        vectors.setdefault(str(r["mode_id"]), []).append(r)
    origins = {}
    for r in old.get("mdsho_mode_origin", []):
        origins.setdefault(str(r["mode_set_id"]), []).append(r)
    selection = None
    for set_id, srow in set_rows.items():
        model_id = srow.get("model_id")
        if model_id is None or str(model_id) not in model_by_id:
            raise UpgradeError(f"mode set {set_id}: model {model_id} is not in the file")
        ens_id = srow.get("ensemble_id")
        ensemble = None if ens_id is None else ensembles.get(str(ens_id))
        if ens_id is not None and ensemble is None:
            raise UpgradeError(f"mode set {set_id}: ensemble {ens_id} is not in the file")
        rows = sorted(modes_by_set.get(set_id, []), key=lambda r: -float(r["eigenvalue"]))
        atom_ids, comps = None, []
        for mr in rows:
            vs = sorted(vectors.get(str(mr["id"]), []), key=lambda r: int(r["atom_id"]))
            ids = [int(v["atom_id"]) for v in vs]
            if atom_ids is None:
                atom_ids = ids
            elif ids != atom_ids:
                raise UpgradeError(f"mode set {set_id}: its modes use different atoms")
            comps.append([[float(v["dx"]), float(v["dy"]), float(v["dz"])] for v in vs])
        if not rows:
            continue
        atoms = [ihm_atom(model_id, a) for a in atom_ids]
        origin = None
        if set_id in origins:
            os_ = sorted(origins[set_id], key=lambda r: int(r["atom_id"]))
            if [int(o["atom_id"]) for o in os_] != atom_ids:
                raise UpgradeError(f"mode set {set_id}: origin and vectors use different atoms")
            origin = np.array([[float(o["x"]), float(o["y"]), float(o["z"])] for o in os_])
        method = srow.get("method")
        try:
            value = vocab.normalize("_mdsho_mode_set.method", method)
        except vocab.VocabularyError:
            value = vocab.OTHER
        ext.mode_sets.append(ihm_ext.ModeSetRecord(
            ensemble, atoms, np.array([float(r["eigenvalue"]) for r in rows]),
            np.array(comps), origin=origin, method=value,
            method_details=vocab.NONE if value != vocab.OTHER else str(method),
            total_variance=_f(srow.get("total_variance"))))
        if ensemble is None or selection is None:
            selection = _s(srow.get("atom_selection")) or selection
    if set_rows:
        notes.append("_mdcif_mode_set: model_id, num_frames and atom_selection dropped (the "
                     "cluster's ensemble_id, IHM frame counts and _mdsho_clustering."
                     "atom_selection say them once); vector atoms keyed by (asym, seq, atom)")

    # --- clustering, from the IHM cluster step
    proj_rows = old.get("mdsho_projection", [])
    for step in system._all_analysis_steps():
        if isinstance(step, ihm.analysis.ClusterStep):
            c = _clustering(step, selection, _noise(step, proj_rows), notes)
            ext.clusterings.append(c)
            _ihm_classes(system, step, c, notes)
            break

    # --- per-cluster populations
    for r in old.get("mdsho_ensemble_population", []):
        e = ensembles.get(str(r["ensemble_id"]))
        if e is None:
            raise UpgradeError(f"population of ensemble {r['ensemble_id']}: not in the file")
        ext.ensemble_info.append(ihm_ext.EnsembleInfo(
            e, weighted_population=_f(r.get("population")),
            effective_frames=_f(r.get("effective_frames"))))
    if old.get("mdsho_ensemble_population"):
        notes.append("_mdcif_ensemble_population -> _mdsho_ensemble (population -> "
                     "weighted_population)")

    # --- projection
    if proj_rows:
        proj_rows.sort(key=lambda r: int(r["frame"]))
        ens = []
        for r in proj_rows:
            mid = r.get("model_id")
            ens.append(None if mid in (None, "0", 0) else ensemble_of_model.get(str(mid)))
        weights = [r.get("weight") for r in proj_rows]
        ext.projection = ihm_ext.Projection(
            frames=np.array([int(r["frame"]) for r in proj_rows]),
            coords=np.array([[_f(r.get(f"proj_{k}")) for k in (1, 2, 3)] for r in proj_rows],
                            dtype=float),
            ensembles=ens,
            times=(np.array([_f(r.get("time")) for r in proj_rows], dtype=float)
                   if any(r.get("time") is not None for r in proj_rows) else None),
            weights=(np.array([_f(w) for w in weights], dtype=float)
                     if any(w is not None for w in weights) else None))
        notes.append("_mdcif_projection.model_id -> _mdsho_projection.ensemble_id")

    # --- reweighting
    steps = {str(s._id): s for s in system._all_analysis_steps()}
    for r in rw_rows:
        step = steps.get(str(r.get("post_process_id")))
        if step is None:
            raise UpgradeError(f"reweighting {r.get('id')}: post-process step "
                               f"{r.get('post_process_id')} is not in the file")
        method = _s(r.get("method")) or ""
        value, extra = _lenient("_mdsho_reweighting.method", method, notes)
        if method.lower().startswith("user-supplied"):
            value, extra = "user-supplied", None
        target = _s(r.get("target")) or ""
        target = re.sub(r"(^|,\s*)\d+(\.\d+)?\s*K\s*$", "", target).strip() or None
        ext.reweightings.append(ihm_ext.Reweighting(
            step, method=value,
            method_details=(method if value == vocab.OTHER else extra) or vocab.NONE,
            target_state=target, energy_source=_s(r.get("energy_source")),
            num_states=_i(r.get("num_states")), num_sections=_i(r.get("num_sections")),
            effective_sample_size=_f(r.get("effective_sample_size")),
            details=_s(r.get("details"))))
        notes.append("_mdcif_reweighting: remd_type and target_temperature moved to "
                     "_mdsho_simulation; engine, software_id and frame counts dropped "
                     "(IHM holds them); overlap_scalar and min_neighbour_overlap are not in "
                     "a 0.5 file: rerun `mdsho reweight` to add them")

    # --- MD-database reference: a controlled value in the IHM details
    for ds in system._all_datasets():
        loc = getattr(ds, "location", None)
        if isinstance(loc, ihm.location.DatabaseLocation) and loc.db_name == "Other" and \
                loc.details not in (None, ihm.unknown):
            value = vocab.md_database(loc.details)
            if value != vocab.OTHER and value != loc.details:
                notes.append(f"dataset {loc.access_code}: details {loc.details!r} -> {value!r}")
                loc.details = value
    write_system(output, system)
    return report


def upgrade_many(sources, out_dir=None, suffix="") -> list[UpgradeReport]:
    """Upgrade several files; each goes to ``out_dir`` (or beside it) with ``suffix``."""
    out = []
    for src in sources:
        src = Path(src)
        dst = (Path(out_dir) if out_dir else src.parent) / f"{src.stem}{suffix}{src.suffix}"
        out.append(upgrade(src, dst))
    return out


__all__ = ["OLD", "UpgradeError", "UpgradeReport", "is_legacy", "split_force_fields",
           "upgrade", "upgrade_many"]
