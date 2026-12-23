"""Read MDShO files back with python-ihm.

``ihm.reader.read`` with the handlers of :mod:`mdsho.ihm_ext`, which attach the ``_mdsho_``
records to the python-ihm objects they refer to (the protocol step, the cluster and rescore
steps, the ensembles, the atoms by chain, residue and atom name). :func:`read_mdsho` then
returns the ``ihm.System`` with the records (``ihm_ext.extension(system)``) and, for
convenience, numpy views: per-model and global :class:`~mdsho.modes.ModeSet` objects, the
frame projections, the weighted populations.

What the file leaves out because it follows from other items is filled in here: the scope of
a mode set (global = no ensemble), mass weighting (method quasi-harmonic), the mode order
(largest eigenvalue first), variance fractions (eigenvalue / total variance), the number of
frames of a set (its ensemble's num_ensemble_models, or the clustering step's
num_models_begin for the global set), and, for quasi-harmonic sets, the Cartesian variance
(from the standard masses of the mode atoms' elements, as in
:func:`mdsho.trajectory.element_masses`).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import ihm
import ihm.reader
import numpy as np

from . import ihm_ext, vocab
from .modes import ModeSet
from .trajectory import standard_masses

HANDLERS = ihm_ext.HANDLERS


@dataclass
class MdshoData:
    system: object                 # ihm.System
    simulation: dict               # _mdsho_simulation items, force_fields, engine, details
    mode_sets: dict                # model_id -> ModeSet of that model's cluster
    global_modes: ModeSet | None   # PCA of all frames (clustering axes), or None
    projection: dict | None        # frame, time, ensemble_id, model_id (0 = none), coords,
    #                                weight
    mode_set_info: dict = field(default_factory=dict)  # mode_set id -> _mdsho_mode_set items
    reweighting: dict | None = None  # _mdsho_reweighting items + the IHM rescore step's
    # model_id -> (weighted population, effective frames), from _mdsho_ensemble
    populations: dict = field(default_factory=dict)
    extension: ihm_ext.MdshoExtension | None = None
    clustering: dict | None = None   # _mdsho_clustering items + parameters
    reference_rmsd: dict = field(default_factory=dict)   # model_id -> angstrom


def read_system(path):
    """The ``ihm.System`` of ``path`` with its ``_mdsho_`` records attached."""
    path = Path(path)
    if path.suffix.lower() == ".bcif":
        with open(path, "rb") as fh:
            return ihm.reader.read(fh, format="BCIF", handlers=HANDLERS)[0]
    with open(path, encoding="utf-8") as fh:
        return ihm.reader.read(fh, handlers=HANDLERS)[0]


def _representative(ensemble):
    """The model of a cluster (mdsho deposits one model per ensemble)."""
    group = ensemble.model_group
    reps = getattr(group, "representatives", None)
    if reps:
        return reps[0].model
    return next(iter(group), None) if group is not None else None


def _atom_index(model):
    """(asym, seq_id, atom name) -> index in ``model``'s atom list."""
    return {(id(a.asym_unit), a.seq_id, a.atom_id): i for i, a in enumerate(model.get_atoms())}


def _model_id(model):
    return int(model._id)


def read_mdsho(path) -> MdshoData:
    """Read an MDShO file.

    Each ``ModeSet`` gets extra attributes ``atom_indices`` (index, within the atom list of
    model ``model_id``, of every atom the vector components refer to), ``model_id``,
    ``ensemble``, ``scope`` and ``record`` (the :class:`~mdsho.ihm_ext.ModeSetRecord`); the
    global set also has ``origin``.
    """
    system = read_system(path)
    ext = ihm_ext.extension(system)
    models = [m for _, m in system._all_models()]
    model_atoms = {_model_id(m): list(m.get_atoms()) for m in models}
    indices = {}

    def atom_indices(model, atoms, what):
        mid = _model_id(model)
        if mid not in indices:
            indices[mid] = _atom_index(model)
        table = indices[mid]
        out = []
        for a in atoms:
            i = table.get((id(a.asym), a.seq_id, a.id))
            if i is None:
                raise ValueError(f"{what}: atom {a.asym._id} {a.seq_id} {a.id} is not in "
                                 f"model {mid}")
            out.append(i)
        return np.array(out, dtype=int)

    cluster_step = ext.clusterings[0].post_process if ext.clusterings else None
    mode_sets, global_modes, infos = {}, None, {}
    for rec in ext.mode_sets:
        model = _representative(rec.ensemble) if rec.ensemble is not None else \
            (models[0] if models else None)
        if model is None:
            raise ValueError(f"mode set {rec._id}: no model to place its atoms on")
        idx = atom_indices(model, rec.atoms, f"mode set {rec._id}")
        mass_weighted = rec.method == "quasi-harmonic"
        if rec.ensemble is not None:
            n_frames = rec.ensemble.num_models
        else:
            n_frames = getattr(cluster_step, "num_models_begin", None)
        evals, vecs = rec.eigenvalues, rec.eigenvectors
        cart = None
        if mass_weighted:  # NaN if a mode atom's element has no standard mass
            masses = standard_masses([model_atoms[_model_id(model)][i].type_symbol
                                      for i in idx])
            cart = evals / ((vecs ** 2).sum(axis=2) @ masses)
        total = rec.total_variance
        selection = ext.clusterings[0].atom_selection if ext.clusterings else None
        ms = ModeSet(
            eigenvalues=evals, eigenvectors=vecs,
            variance_fraction=evals / total if total else np.full(len(evals), np.nan),
            method=rec.method, mass_weighted=mass_weighted, selection=selection,
            n_frames=n_frames, origin=rec.origin, total_variance=total,
            cartesian_variance=cart)
        ms.atom_indices = idx
        ms.model_id = _model_id(model)
        ms.ensemble = rec.ensemble
        ms.record = rec
        ms.scope = "cluster" if rec.ensemble is not None else "global"
        infos[int(rec._id)] = {"scope": ms.scope, "model_id": ms.model_id,
                               "ensemble_id": None if rec.ensemble is None
                               else int(rec.ensemble._id), **rec.values()}
        if rec.ensemble is None:
            global_modes = ms
        else:
            mode_sets[ms.model_id] = ms

    projection = None
    p = ext.projection
    if p is not None:
        model_of = {}
        for e in p.ensembles:
            if e is not None and id(e) not in model_of:
                m = _representative(e)
                model_of[id(e)] = _model_id(m) if m is not None else 0
        projection = {
            "mode_set_id": next((i for i, s in infos.items() if s["scope"] == "global"), None),
            "frame": p.frames.copy(),
            "time": p.times.copy() if p.times is not None else np.full(len(p.frames), np.nan),
            "ensemble_id": np.array([0 if e is None else int(e._id) for e in p.ensembles]),
            "model_id": np.array([0 if e is None else model_of[id(e)] for e in p.ensembles]),
            "coords": p.coords.copy(),
        }
        if p.weights is not None:
            projection["weight"] = p.weights.copy()

    populations, ref_rmsd = {}, {}
    for info in ext.ensemble_info:
        m = _representative(info.ensemble)
        if m is None:
            continue
        if info.weighted_population is not None:
            populations[_model_id(m)] = (info.weighted_population, info.effective_frames)
        if info.reference_rmsd is not None:
            ref_rmsd[_model_id(m)] = info.reference_rmsd

    simulation = {}
    if ext.simulations:
        s = ext.simulations[0]
        simulation = {k: v for k, v in s.values().items() if v is not None}
        simulation["force_fields"] = [(f.name, f.details) for f in s.force_fields]
        if s.step is not None:
            sw = s.step.software
            if sw is not None:
                simulation["engine"] = sw.name
                if sw.version not in (None, ihm.unknown):
                    simulation["engine_version"] = sw.version
            if s.step.description not in (None, ihm.unknown):
                simulation["details"] = s.step.description

    reweighting = None
    if ext.reweightings:
        r = ext.reweightings[0]
        reweighting = {k: v for k, v in r.values().items() if v is not None}
        step = r.post_process
        if step is not None:
            reweighting["num_frames_read"] = step.num_models_begin
            reweighting["num_frames_used"] = step.num_models_end
            if step.software is not None:
                reweighting["software"] = step.software.name
        for k in ("sampling_method", "temperature"):
            if k in simulation:
                reweighting[k] = simulation[k]

    clustering = None
    if ext.clusterings:
        c = ext.clusterings[0]
        clustering = {k: v for k, v in c.values().items() if v is not None}
        clustering["parameters"] = dict(c.parameters)
        if c.method in vocab.values("_mdsho_clustering.method"):
            clustering["ihm_method"] = vocab.ihm_class("_mdsho_clustering.method", c.method)

    return MdshoData(system=system, simulation=simulation, mode_sets=mode_sets,
                     global_modes=global_modes, projection=projection, mode_set_info=infos,
                     reweighting=reweighting, populations=populations, extension=ext,
                     clustering=clustering, reference_rmsd=ref_rmsd)
