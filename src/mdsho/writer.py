"""Write MDShO files with python-ihm.

Builds an ``ihm.System`` (entities, assembly, models, model groups,
ensembles, protocol, software, datasets) and attaches the ``_mdsho_`` records
(:mod:`mdsho.ihm_ext`), which refer to those python-ihm objects; the extension
dumper writes their keys from the objects' IDs. With a reference PDB entry
(:mod:`mdsho.reference`) its entities, chains, source, sequence references and
citations are reused. Output format follows the file suffix: ``.cif`` ->
mmCIF, ``.bcif`` -> BinaryCIF.
"""

import re
from importlib import metadata
from pathlib import Path

import ihm
import ihm.analysis
import ihm.dataset
import ihm.dumper
import ihm.format_bcif
import ihm.location
import ihm.model
import ihm.protocol
import ihm.representation
import numpy as np

from . import __version__, ihm_ext, vocab
from .provenance import normalize as normalize_provenance
from .reference import match_chains

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E",
    "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F",
    "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}
# Force-field protonation/disulfide variants -> standard residue
RESNAME_ALIASES = {
    "HID": "HIS", "HIE": "HIS", "HIP": "HIS", "HSD": "HIS", "HSE": "HIS", "HSP": "HIS",
    "HISD": "HIS", "HISE": "HIS", "HISH": "HIS", "HIS1": "HIS", "HIS2": "HIS",
    "CYX": "CYS", "CYM": "CYS", "CYS2": "CYS", "ASH": "ASP", "GLH": "GLU",
    "LYN": "LYS", "LSN": "LYS", "ARN": "ARG", "TYM": "TYR",
}


def residue_code(resname):
    """One-letter code for an MD residue name (handles variants and Amber N/C termini)."""
    name = resname.upper()
    if name not in THREE_TO_ONE and name not in RESNAME_ALIASES and len(name) == 4 \
            and name[0] in "NC":
        name = name[1:]  # Amber terminal residues, e.g. NALA / CLYS
    name = RESNAME_ALIASES.get(name, name)
    return THREE_TO_ONE.get(name)


def _elements(atoms):
    try:
        elements = list(atoms.elements)
    except Exception:  # MDAnalysis NoDataError when the topology has no elements
        elements = [""] * len(atoms)
    out = []
    for el, name in zip(elements, atoms.names, strict=True):
        el = (el or "").strip()
        if not el:
            el = re.sub(r"[^A-Za-z]", "", name)[:1]
        out.append(el.upper())
    return out


def _chain_ids(atoms):
    for attr in ("chainIDs", "segids"):
        try:
            ids = [str(c).strip() for c in getattr(atoms, attr)]
        except Exception:
            continue
        if any(ids):
            return [c or "A" for c in ids]
    return ["A"] * len(atoms)


def chain_layout(atoms):
    """Residues of each chain of an AtomGroup, in order of appearance.

    Returns ``(chains, atom_res)``: ``{chain_id: {"resnames": [...], "resids": [...]}}``
    and, for every atom, ``(chain_id, 1-based residue index within its chain)``.
    """
    chains, atom_res, last = {}, [], {}
    for atom, cid in zip(atoms, _chain_ids(atoms), strict=True):
        res = chains.setdefault(cid, {"resnames": [], "resids": []})
        if last.get(cid) != atom.resindex:
            last[cid] = atom.resindex
            res["resnames"].append(atom.resname)
            res["resids"].append(int(atom.resid))
        atom_res.append((cid, len(res["resnames"])))
    return chains, atom_res


def chain_sequences(chains):
    """``{chain_id: one-letter sequence}``; raises for residues without a standard code."""
    out = {}
    for cid, res in chains.items():
        seq = []
        for rn in res["resnames"]:
            code = residue_code(rn)
            if code is None:
                raise ValueError(f"unsupported residue {rn!r} in chain {cid}; "
                                 "exclude it with the deposit selection")
            seq.append(code)
        out[cid] = "".join(seq)
    return out


class MDTrajectoryDataset(ihm.dataset.Dataset):
    """The full MD trajectory the deposited models were extracted from."""

    data_type = "Other"


def _software(name, classification, description, location=None, version=None):
    return ihm.Software(name=name, classification=classification, description=description,
                        location=location, version=version)


def _pkg_version(dist):
    try:
        return metadata.version(dist)
    except metadata.PackageNotFoundError:
        return None


def _entities_and_asyms(chains, provenance, reference):
    """``(entities, asyms, seq_offsets)`` keyed by MD chain ID."""
    seqs = chain_sequences(chains)
    if reference is not None:
        cmap = reference.chain_map or match_chains(reference, seqs)
        asyms = {cid: cmap[cid][0] for cid in chains}
        offsets = {cid: cmap[cid][1] for cid in chains}
        entities = list(dict.fromkeys(a.entity for a in asyms.values()))
        return entities, asyms, offsets
    entities, asyms = {}, {}
    for cid, seq in seqs.items():
        if seq not in entities:
            entities[seq] = ihm.Entity(list(seq), description=provenance.name or None)
        resids = chains[cid]["resids"]
        asyms[cid] = ihm.AsymUnit(
            entities[seq], details=f"Chain {cid}", strand_id=cid,
            auth_seq_id_map={i + 1: r for i, r in enumerate(resids)})
    return list(entities.values()), asyms, dict.fromkeys(chains, 0)


def _mode_atoms(atoms, atom_res, asyms, offsets, mode_atoms):
    """``ihm.Atom`` (chain, residue, atom name) of every mode atom."""
    out = []
    for a in np.asarray(mode_atoms, dtype=int):
        cid, res_idx = atom_res[a]
        out.append(asyms[cid].residue(offsets[cid] + res_idx).atom(atoms[int(a)].name))
    return out


def _frame_range(frames):
    """first, last and stride of the analysed frames (stride None when irregular)."""
    if frames is None or not len(frames):
        return None, None, None
    f = np.asarray(frames, dtype=int)
    if len(f) == 1:
        return int(f[0]), int(f[0]), None
    steps = np.unique(np.diff(f))
    return int(f[0]), int(f[-1]), int(steps[0]) if len(steps) == 1 and steps[0] > 0 else None


def build_system(atoms, model_coords, clusters, mode_sets, provenance, mode_atoms,
                 n_frames_analysed=None, frame_labels=None, global_modes=None,
                 projection=None, reference=None, reference_rmsd=None, reweighting=None,
                 frames=None):
    """Build the ``ihm.System`` for one MDShO file, with its ``_mdsho_`` records
    (:func:`mdsho.ihm_ext.extension`).

    :param atoms: MDAnalysis AtomGroup of the deposited atoms (topology only).
    :param model_coords: ``(n_models, n_atoms, 3)`` coordinates of each representative;
        model ``c`` is cluster ``c`` (``n_models`` may be below the number of clusters).
    :param clusters: :class:`~mdsho.clustering.ClusterResult`.
    :param mode_sets: one :class:`~mdsho.modes.ModeSet` (or None) per model.
    :param provenance: :class:`~mdsho.provenance.Provenance` (normalized here: a value the
        dictionary does not accept raises :class:`~mdsho.provenance.ProvenanceError`).
    :param mode_atoms: indices into ``atoms`` of the atoms the modes are defined on,
        in the same order as the mode eigenvectors.
    :param frame_labels: optional text per model saying where its medoid came from
        (default ``"frame <index>"``).
    :param global_modes: optional ModeSet of all frames (the clustering axes), with origin.
    :param projection: optional dict ``frames``, ``times``, ``labels``, ``coords`` (and
        ``weights``): frame coordinates along the global modes and the cluster of each frame
        (-1 = noise).
    :param reference: optional :class:`~mdsho.reference.Reference` PDB entry.
    :param reference_rmsd: CA RMSD of each model to the reference's first model.
    :param reweighting: optional dict describing how frame weights were obtained
        (``pipeline._reweighting_record``: ``_mdsho_reweighting`` and an IHM rescore step
        before the clustering); the clusters must then be weighted.
    :param frames: 0-based trajectory index of every analysed frame (first, last, stride).
    """
    prov = normalize_provenance(provenance)
    sim = prov.simulation
    chains, atom_res = chain_layout(atoms)
    elements = _elements(atoms)
    n_models = len(model_coords)
    entities, asyms, offsets = _entities_and_asyms(chains, prov, reference)

    title = prov.title or prov.name
    if not title and reference is not None:
        title = f"MD ensemble of {reference.system.title or reference.label}"
    system = ihm.System(title=title or "mdsho",
                        id=re.sub(r"[^0-9A-Za-z_-]", "_", prov.name or "mdsho"))
    system.authors.extend(prov.authors)
    system.entities.extend(entities)
    system.asym_units.extend(dict.fromkeys(asyms.values()))
    if reference is not None:
        # Fresh copies: they describe the experimental entry, not this file, so none is
        # primary (python-ihm would keep the 'primary' ID read from the entry).
        for c in reference.system.citations:
            system.citations.append(ihm.Citation(
                pmid=c.pmid, title=c.title, journal=c.journal, volume=c.volume,
                page_range=c.page_range, year=c.year, authors=c.authors, doi=c.doi,
                is_primary=False, journal_astm=c.journal_astm, journal_csd=c.journal_csd,
                journal_issn=c.journal_issn))

    engine = sim.engine_details if sim.engine == vocab.OTHER else sim.engine
    engine_sw = _software(engine or "unknown", "molecular dynamics",
                          "MD engine used for the simulation", version=sim.engine_version or None)
    mdsho_sw = _software("mdsho", "data processing",
                         "PCA, clustering, essential-mode analysis and mmCIF output",
                         version=__version__)
    system.software.extend([engine_sw, mdsho_sw])
    cluster_sw = None
    if clusters.software:  # (name, version, url); None for labels from an unnamed tool
        name, version, url = clusters.software
        cluster_sw = _software(name, "data processing", f"{clusters.method} clustering",
                               url, version)
        system.software.append(cluster_sw)
    system.software.append(_software("MDAnalysis", "data processing", "Trajectory reading",
                                     "https://www.mdanalysis.org", _pkg_version("MDAnalysis")))

    assembly = ihm.Assembly(list(dict.fromkeys(asyms.values())), name="Simulated system")
    rep = ihm.representation.Representation(
        [ihm.representation.AtomicSegment(a, rigid=False) for a in dict.fromkeys(asyms.values())],
        name="All-atom")

    # --- datasets: starting structure + full trajectory
    datasets = []
    if re.fullmatch(r"[0-9][A-Za-z0-9]{3}", prov.source_structure or ""):
        datasets.append(ihm.dataset.PDBDataset(
            ihm.location.PDBLocation(prov.source_structure.upper()),
            details="Starting structure of the simulation"))
    if prov.trajectory_doi:
        repo = ihm.location.Repository(doi=prov.trajectory_doi)
        datasets.append(MDTrajectoryDataset(
            ihm.location.InputFileLocation(None, repo=repo, details="Full MD trajectory"),
            details="Full MD trajectory"))
    elif prov.trajectory_accession:
        # IHM has no db_name for MD databases: 'Other', with the database as a controlled
        # value in the details (vocab.MD_DATABASES; data rule mdsho-md-database)
        loc = ihm.location.DatabaseLocation(prov.trajectory_accession,
                                            details=prov.trajectory_database or vocab.OTHER)
        datasets.append(MDTrajectoryDataset(loc, details="Full MD trajectory"))
    dgroup = ihm.dataset.DatasetGroup(datasets, name="Simulation inputs")

    # --- protocol: MD step + clustering post-process (+ comparison with the reference)
    n_frames = int(n_frames_analysed or len(clusters.labels))
    protocol = ihm.protocol.Protocol(name="Molecular dynamics")
    md_step = ihm.protocol.Step(
        assembly=assembly, dataset_group=dgroup, method="Molecular dynamics",
        name="Production MD", num_models_begin=0, num_models_end=n_frames,
        software=engine_sw, ensemble=True, description=sim.details or None)
    protocol.steps.append(md_step)
    analysis = ihm.analysis.Analysis()
    rescore, mbar_sw, target = None, None, ""
    if reweighting is not None:
        if reweighting.get("software"):
            name, version, url = reweighting["software"]
            mbar_sw = _software(name, "data processing", "MBAR reweighting of replica "
                                "exchange frames", url, version)
            system.software.append(mbar_sw)
        target = reweighting.get("target") or "the target state"
        n_read = reweighting.get("num_frames_read") or n_frames
        what = ("MBAR reweighting of {n} frames from {k} states to {t}".format(
            n=reweighting["num_frames_used"], k=reweighting["num_states"], t=target)
            if reweighting["method"] == "MBAR" else "frames weighted by user-supplied weights")
        rescore = ihm.analysis.RescoreStep(
            feature="energy/score", num_models_begin=n_read,
            num_models_end=reweighting["num_frames_used"], assembly=assembly,
            software=mbar_sw, details=what)
        analysis.steps.append(rescore)
    noise = (f"{100 * clusters.noise_fraction:.1f}% of "
             f"{'the weight' if clusters.weighted else 'frames'} in no cluster (noise)"
             if clusters.noise_fraction > 0 else "")
    kept = (f"{n_models} most populated of {clusters.n_clusters} clusters deposited"
            if n_models < clusters.n_clusters else "")
    ihm_feature = clusters.ihm_feature
    cstep = ihm.analysis.ClusterStep(
        feature=ihm_feature, num_models_begin=n_frames, num_models_end=clusters.n_clusters,
        assembly=assembly, software=cluster_sw,
        details="; ".join(x for x in (clusters.details, prov.frames_used, noise, kept) if x))
    analysis.steps.append(cstep)
    ref_label = ""
    if reference is not None and reference_rmsd is not None:
        ref_label = f"{reference.label} model 1"
        method = f" ({reference.method})" if reference.method else ""
        ref_group = None
        if reference.pdb_id:
            ref_group = ihm.dataset.DatasetGroup([ihm.dataset.PDBDataset(
                ihm.location.PDBLocation(reference.pdb_id),
                details=f"Experimental reference structure{method}")],
                name="Reference structure")
        analysis.steps.append(ihm.analysis.ValidationStep(
            feature="RMSD", num_models_begin=n_models, num_models_end=n_models,
            assembly=assembly, dataset_group=ref_group, software=mdsho_sw,
            details=f"CA RMSD of each deposited model to {ref_label}{method}, after "
                    "superposition: " + ", ".join(f"model {i + 1} {r:.2f} A"
                                                  for i, r in enumerate(reference_rmsd))))
    protocol.analyses.append(analysis)

    # --- one model / model group / ensemble per deposited cluster, ordered by population
    state = ihm.model.State(name="MD conformational ensemble")
    models, ensembles = [], []
    total = len(clusters.labels)
    for c in range(n_models):
        frame = (frame_labels[c] if frame_labels
                 else f"frame {clusters.representatives[c]}")
        model = ihm.model.Model(assembly, protocol, rep, name=f"Cluster {c + 1} medoid ({frame})")
        xyz = model_coords[c]
        for i, (cid, res_idx) in enumerate(atom_res):
            model.add_atom(ihm.model.Atom(
                asym_unit=asyms[cid], seq_id=offsets[cid] + res_idx, atom_id=atoms[i].name,
                type_symbol=elements[i], x=float(xyz[i, 0]), y=float(xyz[i, 1]),
                z=float(xyz[i, 2])))
        pop = int(clusters.populations[c])
        if clusters.weighted:
            how = "MBAR" if reweighting and reweighting["method"] == "MBAR" else "weighted"
            details = (f"{clusters.weighted_population[c]:.1%} at {target or 'the target'} "
                       f"({how}), {pop} of {total} frames")
        else:
            details = f"{pop} of {total} frames ({pop / total:.1%})"
        if ref_label:
            details += f"; medoid CA RMSD to {ref_label} {reference_rmsd[c]:.2f} A"
        group = ihm.model.ModelGroup([model], name=f"Cluster {c + 1}", details=details)
        group.representatives.append(ihm.model.ModelRepresentative(model, "medoid"))
        state.append(group)
        ensemble = ihm.model.Ensemble(
            group, num_models=pop, post_process=cstep,
            clustering_method=clusters.ihm_method,
            clustering_feature=ihm_feature, name=f"Cluster {c + 1}",
            precision=float(clusters.precision[c]), superimposed=True,
            details="precision = mean RMSD of cluster frames to the medoid (angstrom)")
        system.ensembles.append(ensemble)
        models.append(model)
        ensembles.append(ensemble)
    system.state_groups.append(ihm.model.StateGroup([state]))

    # --- _mdsho_ records: each refers to the python-ihm objects above
    ext = ihm_ext.extension(system)
    ext.simulations.append(simulation_record(sim, md_step))
    selection = (global_modes.selection if global_modes is not None
                 else prov.alignment_selection or None)
    first, last, stride = _frame_range(frames)
    params = dict(clusters.params)
    fitted, seed = params.pop("subset", None), params.pop("seed", None)
    ext.clusterings.append(ihm_ext.Clustering(
        cstep, parameters=params, method=clusters.method,
        method_details=clusters.method_details or None, feature=clusters.feature,
        feature_details=clusters.feature_details or None,
        num_feature_dimensions=clusters.num_feature_dimensions,
        distance_metric=clusters.distance_metric,
        distance_metric_details=(vocab.NONE if clusters.distance_metric else None),
        atom_selection=selection, selection_syntax="MDAnalysis" if selection else None,
        selection_syntax_details=vocab.NONE if selection else None,
        first_frame=first, last_frame=last, frame_stride=stride, fitted_frames=fitted,
        random_seed=seed, noise_fraction=float(clusters.noise_fraction)))
    for c, ens in enumerate(ensembles):
        values = {}
        if reference_rmsd is not None:
            values["reference_rmsd"] = float(reference_rmsd[c])
        if clusters.weighted:
            values["weighted_population"] = float(clusters.weighted_population[c])
            values["effective_frames"] = float(clusters.effective_frames[c])
        if values:
            ext.ensemble_info.append(ihm_ext.EnsembleInfo(ens, **values))
    mode_ihm_atoms = _mode_atoms(atoms, atom_res, asyms, offsets, mode_atoms)
    if global_modes is not None:
        ext.mode_sets.append(_mode_set_record(None, global_modes, mode_ihm_atoms, origin=True))
    for c in range(n_models):
        if c < len(mode_sets) and mode_sets[c] is not None:
            ext.mode_sets.append(_mode_set_record(ensembles[c], mode_sets[c], mode_ihm_atoms))
    if projection is not None and global_modes is not None:
        labels = np.asarray(projection["labels"], dtype=int)
        ext.projection = ihm_ext.Projection(
            frames=projection["frames"], coords=np.asarray(projection["coords"])[:, :3],
            ensembles=[ensembles[k] if 0 <= k < n_models else None for k in labels],
            times=projection.get("times"), weights=projection.get("weights"))
    if reweighting is not None:
        ext.reweightings.append(ihm_ext.Reweighting(
            rescore, method=reweighting["method"],
            method_details=reweighting.get("method_details"),
            target_state=reweighting.get("target_state"),
            energy_source=reweighting.get("energy_source"),
            num_states=reweighting.get("num_states"),
            num_sections=reweighting.get("num_sections"),
            effective_sample_size=reweighting.get("effective_sample_size"),
            overlap_scalar=reweighting.get("overlap_scalar"),
            min_neighbour_overlap=reweighting.get("min_neighbour_overlap"),
            details=reweighting.get("details")))
    return system


def simulation_record(sim, step) -> ihm_ext.Simulation:
    """The ``_mdsho_simulation`` record of a normalized :class:`SimulationInfo`."""
    values = {k: (getattr(sim, k) or None) for k in ihm_ext.Simulation.value_items()
              if k != "hydrogen_mass_repartitioning"}
    for k in ("temperature", "pressure", "timestep", "length", "frame_interval",
              "nonbonded_cutoff", "num_replicas"):
        values[k] = getattr(sim, k)
    hmr = sim.hydrogen_mass_repartitioning
    values["hydrogen_mass_repartitioning"] = None if hmr is None else ("YES" if hmr else "NO")
    ffs = [ihm_ext.ForceField(f.name, f.details) for f in sim.force_fields]
    return ihm_ext.Simulation(step, force_fields=ffs, **values)


def _mode_set_record(ensemble, ms, atoms, origin=False):
    method = vocab.normalize("_mdsho_mode_set.method", ms.method)
    return ihm_ext.ModeSetRecord(
        ensemble, atoms, ms.eigenvalues, ms.eigenvectors,
        origin=ms.origin if origin else None, method=method,
        method_details=vocab.NONE if method != vocab.OTHER else ms.method,
        total_variance=ms.total_variance)


MDSHO_DUMPERS = ihm_ext.DUMPERS


def write_system(path, system):
    """Write an already built system; ``.bcif`` gives BinaryCIF, anything else mmCIF."""
    path = Path(path)
    if path.suffix.lower() == ".bcif":
        with open(path, "wb") as fh:
            ihm.dumper.write(fh, [system], format="BCIF", dumpers=MDSHO_DUMPERS,
                             variant=ihm_ext.MdshoVariant)
    else:
        with open(path, "w", encoding="utf-8") as fh:
            ihm.dumper.write(fh, [system], dumpers=MDSHO_DUMPERS, variant=ihm_ext.MdshoVariant)
    return path


def write_mdsho(path, atoms, model_coords, clusters, mode_sets, provenance, mode_atoms,
                **kwargs):
    """Write cluster representatives, provenance and modes to ``path``.

    ``kwargs`` are passed to :func:`build_system`.
    """
    system = build_system(atoms, model_coords, clusters, mode_sets, provenance, mode_atoms,
                          **kwargs)
    write_system(path, system)
    return system
