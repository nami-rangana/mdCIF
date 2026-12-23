"""Trajectory -> MDShO file, in three steps (``build_mdsho`` / ``mdsho build`` runs all three).

1. :func:`load_trajectory` reads the analysis atoms (default CA) of frames
   ``start:stop:step``, superposes them on their average and runs the global
   PCA; ``Trajectory.projections`` are the frames' coordinates on the PCs.
2. :func:`cluster` gives one label per frame: built-in HDBSCAN on PCs 1-3, any
   scikit-learn-style estimator, or labels computed with any other tool. The
   medoid of each cluster is its representative.
3. :func:`save_mdsho` puts each medoid's deposited atoms in the common frame,
   computes each cluster's own modes (frames superposed on the medoid),
   optionally superposes everything on a reference PDB entry, and writes the
   file with python-ihm.

Steps 2 and 3 work on the in-memory ``Trajectory``, so a notebook can try
several clusterings and write each without re-reading the trajectory.
"""

import dataclasses
import time
from dataclasses import dataclass, field
from importlib import metadata
from pathlib import Path

import numpy as np

from . import vocab
from .clustering import ClusterResult, clusters_from_labels, hdbscan_labels, hdbscan_subset
from .modes import ModeSet, anm_modes, cluster_modes, cumulative_overlap, project, weighted_modes
from .provenance import Provenance
from .reference import load_reference, match_chains, reference_coordinates
from .trajectory import apply_transform, element_masses, load_universe, read_frames, superpose
from .writer import chain_layout, chain_sequences, write_mdsho

DEFAULT_DEPOSIT_SELECTION = "protein and not name H* and not resname ACE NME NHE NH2"


@dataclass
class Trajectory:
    """Analysed frames of a trajectory, superposed on their average, with the global PCA."""

    universe: object              # MDAnalysis Universe (re-read for the medoids' atoms)
    analysis: object              # AtomGroup of the analysis atoms
    deposit: object               # AtomGroup of the atoms written for each model
    mode_atoms: np.ndarray        # index in ``deposit`` of every analysis atom
    selection: str
    frames: np.ndarray            # (n,) 0-based index of each analysed frame in the trajectory
    times: np.ndarray             # (n,) time in ps (NaN if unknown)
    raw: np.ndarray               # (n, n_atoms, 3) analysis-atom coordinates as read
    aligned: np.ndarray           # (n, n_atoms, 3) superposed on the average structure
    rotations: np.ndarray         # per-frame transform raw -> aligned (see trajectory.superpose)
    centres: np.ndarray
    ref_centre: np.ndarray
    global_modes: ModeSet         # PCA of all analysed frames (with origin)
    projections: np.ndarray       # (n, n_global_modes) coordinates on the global modes, angstrom
    weights: np.ndarray | None = None       # (n,) MBAR weights (sum 1) of reweighted frames
    frame_labels: np.ndarray | None = None  # (n,) where each frame came from (replica, step)
    reweighting: object | None = None       # mdsho.remd.ReweightResult behind ``weights``

    @property
    def n_frames(self):
        return len(self.frames)

    @property
    def weighted(self):
        return self.weights is not None

    def deposit_coordinates(self, i):
        """Coordinates of the deposited atoms in analysed frame ``i``, in the common frame."""
        self.universe.trajectory[int(self.frames[i])]
        return apply_transform(self.deposit.positions.astype(np.float64), self.rotations[i],
                               self.centres[i], self.ref_centre)

    def frame_label(self, i):
        """'frame N' or 'replica R frame N' (1-based R, 0-based N), plus the time if known."""
        frame, time_ps = int(self.frames[i]), self.times[i]
        if self.frame_labels is not None and self.frame_labels[i]:
            return str(self.frame_labels[i])
        label = f"frame {frame}"
        readers = getattr(self.universe.trajectory, "readers", None)
        if readers and len(readers) > 1:
            start = 0
            for r, reader in enumerate(readers):
                if frame < start + reader.n_frames:
                    label = f"replica {r + 1} frame {frame - start}"
                    break
                start += reader.n_frames
        if np.isfinite(time_ps):
            label += f", t = {time_ps / 1000:.3f} ns"
        return label


def load_trajectory(topology, trajectories, *, selection="name CA",
                    deposit_selection=DEFAULT_DEPOSIT_SELECTION, start=0, stop=None, step=1,
                    n_global_modes=3, traj_format=None, frames=None, weights=None,
                    frame_labels=None, universe=None, n_jobs=None) -> Trajectory:
    """Read, superpose and run the global PCA (``n_global_modes`` kept, at least 3).

    ``frames``: explicit 0-based frame indices instead of ``start:stop:step``. ``weights``: one
    per frame (e.g. MBAR weights from :mod:`mdsho.remd`): the superposition reference, the
    global PCA and everything downstream are then weighted. ``universe``: an MDAnalysis
    Universe to use instead of reading ``topology`` / ``trajectories``. ``n_jobs``: worker
    processes for readers that can use them (MELD data stores; see :mod:`mdsho._parallel`).
    """
    u = universe if universe is not None else load_universe(topology, trajectories,
                                                             format=traj_format)
    analysis = u.select_atoms(selection)
    deposit = u.select_atoms(deposit_selection)
    if len(deposit) == 0:
        raise ValueError(f"deposit selection {deposit_selection!r} matched no atoms")
    position = {ix: k for k, ix in enumerate(deposit.ix)}
    missing = [ix for ix in analysis.ix if ix not in position]
    if missing:
        raise ValueError(f"{len(missing)} analysis atoms are not in the deposit selection")
    raw, frames, times = read_frames(u, selection, start, stop, step, frames=frames,
                                     n_jobs=n_jobs)
    if weights is not None:
        w = np.asarray(weights, dtype=np.float64)
        if w.shape != (len(frames),) or np.any(w < 0) or not w.sum() > 0:
            raise ValueError(f"need one non-negative weight per frame ({len(frames)})")
        w = w / w.sum()
        # weighted mean as the reference: from the heaviest frame, then twice the mean
        aligned = superpose(raw, raw[int(np.argmax(w))])[0]
        for _ in range(2):
            aligned, rot, centres, ref_centre = superpose(raw, np.tensordot(w, aligned, 1))
        global_modes = weighted_modes(aligned, w, n_modes=max(3, n_global_modes),
                                      selection=selection)
    else:
        w = None
        # Global alignment on the average structure (frame 0 first, then the mean).
        aligned = superpose(raw, raw[0])[0]
        aligned, rot, centres, ref_centre = superpose(raw, aligned.mean(axis=0))
        # Plain Cartesian PCA, never mass-weighted, so that projections are well defined.
        global_modes = cluster_modes(aligned, n_modes=max(3, n_global_modes),
                                     selection=selection)
    return Trajectory(universe=u, analysis=analysis, deposit=deposit,
                      mode_atoms=np.array([position[ix] for ix in analysis.ix]),
                      selection=selection, frames=frames, times=times, raw=raw,
                      aligned=aligned, rotations=rot, centres=centres, ref_centre=ref_centre,
                      global_modes=global_modes, projections=project(aligned, global_modes),
                      weights=w, frame_labels=(None if frame_labels is None
                                               else np.asarray(frame_labels, dtype=str)))


def _software_of(obj):
    root = type(obj).__module__.split(".")[0]
    try:
        version = metadata.version("scikit-learn" if root == "sklearn" else root)
    except metadata.PackageNotFoundError:
        version = None
    return (root, version, None)


def _changed_params(estimator):
    """The simple-valued parameters of a scikit-learn-style estimator that differ from defaults."""
    if not hasattr(estimator, "get_params"):
        return {}
    try:
        defaults = type(estimator)().get_params()
    except TypeError:  # constructor needs arguments
        defaults = {}
    return {k: v for k, v in estimator.get_params().items()
            if isinstance(v, (int, float, str, bool)) and v != defaults.get(k, object())
            and k not in ("copy", "n_jobs", "verbose")}  # how it runs, not what it does


def cluster(traj: Trajectory, clusterer=None, *, labels=None, n_pcs=3, features="pca",
            method=None, software=None, details="", min_cluster_size=None, min_samples=None,
            cluster_selection="eom", subset=25000, seed=0, hdbscan_max_frames=None,
            n_jobs=None) -> ClusterResult:
    """Cluster the frames of ``traj``; use any clustering you prefer.

    - default: HDBSCAN (scikit-learn) on PCs 1..``n_pcs`` (``min_cluster_size``,
      ``min_samples``, ``cluster_selection``);
    - ``clusterer``: any object with ``fit_predict(X)`` (scikit-learn API), run on
      the ``features``: ``"pca"`` (PCs 1..``n_pcs``) or ``"cartesian"`` (aligned
      coordinates);
    - ``labels``: one label per analysed frame (-1 = noise) from any other tool.

    ``method`` names the algorithm in the file (default: the estimator's class
    name); well-known names get the matching IHM clustering method. ``software``
    (a name, or ``(name, version, url)``) names the tool that made ``labels``.

    Weighted frames (``traj.weights``): the built-in HDBSCAN runs on as many frames as the
    Kish effective number of frames (at most ``subset``), drawn in proportion to their weight
    (``seed``), and every frame takes the label of its nearest drawn frame; populations are
    summed weights and clusters are ordered by them.

    ``hdbscan_max_frames`` (opt-in, default off): unweighted frames get the same treatment
    when there are more than this many: HDBSCAN on that many frames drawn at random
    (``seed``), every frame labelled by its nearest drawn frame (sklearn's HDBSCAN takes
    O(n^2) time: ~4 min for 200 000 frames). The file records the subset. ``n_jobs``:
    threads for the neighbour searches and medoid distances (results do not depend on it).
    """
    if features not in ("pca", "cartesian"):
        raise ValueError(f"features must be 'pca' or 'cartesian', not {features!r}")
    if features == "pca":
        if not 1 <= n_pcs <= traj.global_modes.n_modes:
            raise ValueError(f"n_pcs must be 1..{traj.global_modes.n_modes}")
        X, feature, dims = traj.projections[:, :n_pcs], "PCA-projection", n_pcs
        feature_text = f"PCA projection (global PCs 1-{n_pcs})"
    else:
        X, feature, dims = traj.aligned.reshape(traj.n_frames, -1), "Cartesian", None
        feature_text = "aligned Cartesian coordinates"
    params = {}
    if isinstance(software, str):
        software = (software, None, None)
    if labels is not None:
        if clusterer is not None:
            raise ValueError("give either clusterer or labels, not both")
    elif clusterer is None:
        if traj.weights is not None:
            labels, params = hdbscan_subset(X, traj.weights, subset, seed, min_cluster_size,
                                            min_samples, cluster_selection, n_jobs=n_jobs)
        elif hdbscan_max_frames and traj.n_frames > hdbscan_max_frames:
            labels, params = hdbscan_subset(X, np.ones(traj.n_frames), hdbscan_max_frames,
                                            seed, min_cluster_size, min_samples,
                                            cluster_selection, n_jobs=n_jobs)
        else:
            labels, params = hdbscan_labels(X, min_cluster_size, min_samples,
                                            cluster_selection, n_jobs=n_jobs)
        method = "HDBSCAN"
        software = ("scikit-learn", metadata.version("scikit-learn"), "https://scikit-learn.org")
    else:
        labels = clusterer.fit_predict(X)
        method = method or type(clusterer).__name__
        software = _software_of(clusterer)
        params = _changed_params(clusterer)
    text = ", ".join(f"{k} {v}" for k, v in params.items())
    if "subset" in params and traj.weights is None:
        text += (f" (HDBSCAN on {params['subset']} frames drawn at random, every frame "
                 "labelled by its nearest drawn frame)")
    name = method or "user-supplied labels"
    details = "; ".join(x for x in (f"{name} on {feature_text}" + (f", {text}" if text else ""),
                                    details) if x)
    return clusters_from_labels(traj.aligned, labels, method=method, feature=feature,
                                num_feature_dimensions=dims, software=software,
                                details=details, params=params, weights=traj.weights,
                                n_jobs=n_jobs)


@dataclass
class BuildSummary:
    output: Path
    n_frames: int
    n_analysis_atoms: int
    n_deposited_atoms: int
    clusters: ClusterResult
    mode_sets: list
    global_modes: ModeSet | None = None
    n_models: int = 0
    anm_overlap: list = field(default_factory=list)  # per model: cumulative ANM overlap/mode
    reference_label: str = ""
    reference_rmsd: list = field(default_factory=list)  # per model, CA RMSD to the reference
    frame_labels: list = field(default_factory=list)  # per model, where its medoid came from
    timings: dict = field(default_factory=dict)
    warnings: list = field(default_factory=list)  # clusters without modes / few frames

    def report(self):
        c = self.clusters
        lines = [f"{self.output}: {self.n_frames} frames, {self.n_analysis_atoms} analysis atoms, "
                 f"{self.n_deposited_atoms} deposited atoms"]
        if self.global_modes is not None:
            g = self.global_modes
            lines.append("  global PCA var% " + "/".join(f"{100 * v:.0f}"
                                                        for v in g.variance_fraction)
                         + f" (cum {100 * g.cumulative_variance_fraction[-1]:.0f}%)")
        noise = "of the weight" if c.weighted else ""
        lines.append(f"  clustering: {c.details}, {c.n_clusters} clusters"
                     + (f", noise {100 * c.noise_fraction:.1f}% {noise}".rstrip()
                        if c.noise_fraction else ""))
        if self.n_models < c.n_clusters:
            lines.append(f"  deposited the {self.n_models} most populated clusters")
        total = len(c.labels)
        for i in range(self.n_models):
            ms = self.mode_sets[i]
            modes = ("no modes" if ms is None else
                     "modes var% " + "/".join(f"{100 * v:.0f}" for v in ms.variance_fraction)
                     + f" (cum {100 * ms.cumulative_variance_fraction[-1]:.0f}%)")
            anm = (", ANM cumulative overlap " + "/".join(f"{v:.2f}" for v in self.anm_overlap[i])
                   if i < len(self.anm_overlap) and self.anm_overlap[i] is not None else "")
            ref = (f", RMSD to {self.reference_label} {self.reference_rmsd[i]:.2f} A"
                   if self.reference_rmsd else "")
            medoid = (self.frame_labels[i] if self.frame_labels
                      else f"frame {c.representatives[i]}")
            if c.weighted:
                pop = (f"{100 * c.weighted_population[i]:4.1f}% at the target (ESS "
                       f"{c.effective_frames[i]:.0f}, {c.populations[i]} frames)")
            else:
                pop = (f"{c.populations[i]:5d} frames "
                       f"({100 * c.populations[i] / total:4.1f}%)")
            lines.append(f"  model {i + 1}: {pop}, medoid {medoid}, "
                         f"precision {c.precision[i]:.2f} A{ref}, {modes}{anm}")
        lines += [f"  warning: {w}" for w in self.warnings]
        if self.timings:
            lines.append("  timings: " + ", ".join(f"{k} {v:.1f}s"
                                                   for k, v in self.timings.items()))
        return "\n".join(lines)


MIN_MODE_FRAMES = 50   # default minimum frames (Kish effective frames) for a cluster's modes


def _subsample(n, max_points, extra=()):
    """A regular grid of at most ``max_points`` of ``n`` frames, plus the ``extra`` frames
    (the medoids), sorted."""
    if max_points is None or n <= max_points:
        return np.arange(n)
    grid = np.linspace(0, n - 1, max_points).round().astype(int)
    return np.unique(np.concatenate([grid, np.asarray(extra, dtype=int)]))


def inclusion_probabilities(weights, n):
    """pi_i = min(1, c w_i) for weights ``w > 0``, with c such that sum(pi) = ``n`` (frames
    whose c w_i reaches 1 are taken for certain and c is solved again for the others)."""
    w = np.asarray(weights, dtype=np.float64)
    if n >= len(w):
        return np.ones(len(w))
    certain = np.zeros(len(w), dtype=bool)
    while True:
        c = (n - certain.sum()) / w[~certain].sum()
        new = ~certain & (c * w >= 1.0)
        if not new.any():
            break
        certain |= new
    return np.where(certain, 1.0, c * w)


def _weighted_rows(weights, max_points, certain=()):
    """Projection rows of weighted frames and the weight each row stores.

    All frames with weight if they fit in ``max_points``. Otherwise a systematic
    probability-proportional-to-size draw of ``max_points`` frames (frame order, fixed start
    0.5, so the same frames every time) with inclusion probabilities pi_i = min(1, c w_i);
    each drawn row stores w_i / pi_i (Horvitz-Thompson), so sums over the stored rows estimate
    sums over all frames. The ``certain`` frames (the medoids) are added with pi = 1.
    Returns ``(rows, stored weights normalized to 1)``, rows sorted.
    """
    w = np.asarray(weights, dtype=np.float64)
    certain = np.unique(np.asarray(certain, dtype=int))
    pool = np.setdiff1d(np.flatnonzero(w > 0), certain)
    if max_points is None or len(pool) <= max_points:
        rows = np.union1d(pool, certain)
        return rows, w[rows] / w[rows].sum()
    pi = inclusion_probabilities(w[pool], max_points)
    sure = pi >= 1.0
    cum = np.cumsum(pi[~sure])                 # systematic draw among the uncertain frames
    hit = np.floor(cum - 0.5) > np.floor(np.concatenate([[0.0], cum[:-1]]) - 0.5)
    drawn = np.concatenate([np.flatnonzero(sure), np.flatnonzero(~sure)[hit]])
    rows = np.concatenate([pool[drawn], certain])
    stored = np.concatenate([w[pool[drawn]] / pi[drawn], w[certain]])
    order = np.argsort(rows, kind="stable")
    return rows[order], stored[order] / stored.sum()


def _reweighting_record(rw, traj, clusters):
    """What the file says about the reweighting: ``_mdsho_reweighting`` items and the IHM
    rescore step (software, frames read and used). The sampling method and the target
    temperature go to ``_mdsho_simulation`` (see :func:`save_mdsho`)."""
    params = clusters.params
    sub = (f"; HDBSCAN on {params['subset']} frames drawn by weight (the Kish effective "
           f"number of frames, capped; seed {params['seed']}), every frame labelled by its "
           "nearest drawn frame" if "subset" in params else "")
    ess = float(traj.weights.sum() ** 2 / np.dot(traj.weights, traj.weights))
    if rw is None:
        return {"method": "user-supplied", "method_details": "none", "software": None,
                "target": None, "target_state": None, "energy_source": None,
                "num_states": None, "num_sections": None, "num_frames_read": None,
                "num_frames_used": traj.n_frames, "effective_sample_size": ess,
                "overlap_scalar": None, "min_neighbour_overlap": None,
                "details": sub.lstrip("; ") or None}
    try:
        version = metadata.version("pymbar")
    except metadata.PackageNotFoundError:
        version = None
    secs = "; ".join(
        f"section {r.index + 1}: steps {r.first_step}-{r.stop_step - 1}"
        + (f" (burn-in {r.burn_in})" if r.burn_in else "")
        + f", {len(r.states)} states, {r.n_samples} samples, ESS {r.ess:.0f}, g {r.g:.1f}"
        + (f", share {r.coefficient:.3f}" if len(rw.sections) > 1 else "")
        for r in rw.sections)
    ramp = (f"; restraint RAMP ends at step {rw.ramp_end}, earlier steps not used"
            if rw.kind == "MELD" and rw.ramp_end is not None else "")
    mix = ("; sections combined with shares proportional to ESS/g"
           if len(rw.sections) > 1 else "")
    states = {k for r in rw.sections for g in r.groups for k in g}
    # the worst value over the sections: the weakest fit decides how far the weights hold
    gaps = [r.overlap_scalar for r in rw.sections if r.overlap_scalar is not None]
    links = [min(r.neighbour_overlap) for r in rw.sections if r.neighbour_overlap]
    return {"method": "MBAR", "method_details": "none",
            "software": ("pymbar", version, "https://github.com/choderalab/pymbar"),
            "target": rw.target["label"], "target_state": _target_state(rw),
            "energy_source": rw.energy_source, "num_states": len(states),
            "num_sections": len(rw.sections),
            "num_frames_read": int(sum(r.n_samples for r in rw.sections)),
            "num_frames_used": traj.n_frames, "effective_sample_size": ess,
            "overlap_scalar": float(min(gaps)) if gaps else None,
            "min_neighbour_overlap": float(min(links)) if links else None,
            "details": f"{secs}{ramp}{mix}{sub}"}


def _target_state(rw):
    """The target state besides its temperature (None for a temperature alone)."""
    t = rw.target
    if rw.kind == "MELD":
        return "alpha 0 (restrained ensemble)" if t.get("alpha") == 0 else t["label"]
    if rw.kind == "T-REMD":
        return None
    return t["label"]


def _rigid(ms, r, centre, ref_centre):
    """Copy of a ModeSet moved by a rigid transform (the input is left untouched)."""
    if ms is None:
        return None
    origin = None if ms.origin is None else apply_transform(ms.origin, r, centre, ref_centre)
    return dataclasses.replace(ms, eigenvectors=ms.eigenvectors @ r, origin=origin)


def save_mdsho(output, traj: Trajectory, clusters: ClusterResult, provenance: Provenance, *,
               n_modes=None, mass_weighted=None, max_models=None, min_cluster_frames=None,
               reference=None, max_projection_points=5000, anm=False, min_population=None,
               reweighting=None) -> BuildSummary:
    """Write ``traj`` + ``clusters`` to ``output`` (.cif or .bcif).

    ``reference`` is a PDB ID or PDBx/mmCIF file of an experimental structure of
    the same molecule (see :mod:`mdsho.reference`); ``max_projection_points``
    caps the frames stored in ``_mdsho_projection`` (``0`` stores none); ``anm``
    reports the cumulative overlap of each cluster's modes with the 10 lowest
    ANM modes of its medoid. Each medoid frame is always among the stored rows.

    A cluster gets its own modes only with at least ``min_cluster_frames`` frames (default
    ``MIN_MODE_FRAMES`` = 50; Kish effective frames when weighted): fewer frames give
    eigenvalues and variance fractions inflated by 20-70%. The report warns when a cluster
    has fewer frames than 3N - 6 (N analysis atoms): its covariance is rank-deficient.

    Weighted frames (``traj.weights``, from :mod:`mdsho.remd`): clusters holding less than
    ``min_population`` of the weight (default 0.01) are not deposited, cluster modes are
    weighted, the stored projection rows are a weighted draw that stores Horvitz-Thompson
    weights (see :func:`_weighted_rows`), and the file records the reweighting
    (``reweighting``, default ``traj.reweighting``) and the target temperature.
    """
    t = {}
    t0 = time.perf_counter()
    n_modes = n_modes or provenance.modes.n_modes or 3
    if mass_weighted is None:
        mass_weighted = provenance.modes.mass_weighted
    weighted = traj.weights is not None
    n_models = clusters.n_clusters if not max_models else min(max_models, clusters.n_clusters)
    rw_record = None
    if weighted:
        if not clusters.weighted:
            raise ValueError("weighted frames need weighted clusters (pipeline.cluster on the "
                             "same Trajectory)")
        min_pop = 0.01 if min_population is None else min_population
        n_dep = int(np.sum(clusters.weighted_population >= min_pop))
        if n_dep == 0:
            raise ValueError(f"no cluster holds {min_pop:.0%} of the weight")
        n_models = min(n_models, n_dep)
        rw = reweighting if reweighting is not None else traj.reweighting
        rw_record = _reweighting_record(rw, traj, clusters)
        if rw is not None:
            # the reference temperature of the file is the target the frames were weighted
            # to; the sampling method is the replica-exchange kind
            sim = dataclasses.replace(provenance.simulation)
            if rw.target_temperature is not None:
                sim.temperature = float(rw.target_temperature)
            if (sim.sampling_method or "unbiased") == "unbiased":
                sim.sampling_method = rw.kind
            if (sim.num_replicas or 1) <= 1:
                sim.num_replicas = len(rw.sections[-1].states)
            if not sim.engine and rw.engine in ("amber", "gromacs", "meld"):
                sim.engine = vocab.md_engine(rw.engine)
            provenance = dataclasses.replace(provenance, simulation=sim)
    reps = clusters.representatives[:n_models]
    model_coords = np.array([traj.deposit_coordinates(f) for f in reps])
    masses = element_masses(traj.analysis) if mass_weighted else None  # not HMR masses
    min_frames = min_cluster_frames or max(MIN_MODE_FRAMES, n_modes + 1)
    full_rank = 3 * len(traj.analysis) - 6             # frames for a full-rank covariance
    mode_sets, overlaps, notes = [], [], []
    for c, f in enumerate(reps):
        members = clusters.members(c)
        if weighted:
            wc = traj.weights[members]
            n_eff = float(wc.sum() ** 2 / np.dot(wc, wc)) if wc.sum() > 0 else 0.0
            what = f"Kish effective frames {n_eff:.0f}"
        else:
            n_eff = len(members)
            what = f"{n_eff} frames"
        if n_eff < min_frames:
            mode_sets.append(None)
            overlaps.append(None)
            notes.append(f"model {c + 1}: no modes ({what}, fewer than {min_frames})")
            continue
        if n_eff < full_rank:
            notes.append(f"model {c + 1}: modes from {what}, fewer than 3N - 6 = {full_rank} "
                         "(rank-deficient covariance: the top eigenvalues and variance "
                         "fractions are overestimated)")
        if weighted:
            ms = weighted_modes(traj.raw[members], wc, n_modes=n_modes, masses=masses,
                                reference=traj.aligned[f], selection=traj.selection)
        else:
            ms = cluster_modes(traj.raw[members], n_modes=n_modes, masses=masses,
                               reference=traj.aligned[f], selection=traj.selection)
        mode_sets.append(ms)
        overlaps.append(cumulative_overlap(ms, anm_modes(traj.aligned[f], max(n_modes, 10)))
                        if anm else None)
    global_modes = traj.global_modes
    t["modes"] = time.perf_counter() - t0

    # Reference entry: same chains/numbering, superpose everything on its first model.
    ref, ref_rmsd = None, None
    if reference is not None:
        t0 = time.perf_counter()
        ref = load_reference(reference)
        chains, atom_res = chain_layout(traj.deposit)
        cmap = match_chains(ref, chain_sequences(chains))
        is_ca = np.array([a.name == "CA" for a in traj.deposit])
        keys = [(cmap[cid][0], cmap[cid][1] + idx)
                for (cid, idx), ca in zip(atom_res, is_ca, strict=True) if ca]
        found, ref_xyz = reference_coordinates(ref, keys)
        ca_idx = np.flatnonzero(is_ca)[found]
        if len(ca_idx) < 3:
            raise ValueError(f"fewer than 3 CA atoms in common with {ref.label}")
        _, r, cen, rc = superpose(model_coords[:1, ca_idx], ref_xyz)
        model_coords = apply_transform(model_coords, r[0], cen[0], rc)
        global_modes = _rigid(global_modes, r[0], cen[0], rc)
        mode_sets = [_rigid(ms, r[0], cen[0], rc) for ms in mode_sets]
        ref_rmsd = [float(np.sqrt(((superpose(m[None, ca_idx], ref_xyz)[0][0] - ref_xyz) ** 2)
                                  .sum(axis=1).mean())) for m in model_coords]
        t["reference"] = time.perf_counter() - t0

    t0 = time.perf_counter()
    provenance.clustering.n_clusters = clusters.n_clusters
    provenance.clustering.n_models_deposited = n_models
    labels = [traj.frame_label(f) for f in reps]
    projection = None
    if max_projection_points != 0:                       # the medoids are always stored
        if weighted:
            keep, stored = _weighted_rows(traj.weights, max_projection_points, reps)
        else:
            keep = _subsample(traj.n_frames, max_projection_points, reps)
        projection = {"frames": traj.frames[keep], "times": traj.times[keep],
                      "labels": clusters.labels[keep], "coords": traj.projections[keep, :3]}
        if weighted:
            projection["weights"] = stored
    write_mdsho(output, traj.deposit, model_coords, clusters, mode_sets, provenance,
                traj.mode_atoms, n_frames_analysed=traj.n_frames, frame_labels=labels,
                global_modes=global_modes, projection=projection, reference=ref,
                reference_rmsd=ref_rmsd, reweighting=rw_record, frames=traj.frames)
    t["write"] = time.perf_counter() - t0
    return BuildSummary(output=Path(output), n_frames=traj.n_frames,
                        n_analysis_atoms=len(traj.analysis), n_deposited_atoms=len(traj.deposit),
                        clusters=clusters, mode_sets=mode_sets, global_modes=global_modes,
                        n_models=n_models, anm_overlap=overlaps,
                        reference_label=f"{ref.label} model 1" if ref else "",
                        reference_rmsd=ref_rmsd or [], frame_labels=labels, timings=t,
                        warnings=notes)


def build_mdsho(topology, trajectories, provenance: Provenance, output, *, clusterer=None,
                labels=None, selection=None, deposit_selection=DEFAULT_DEPOSIT_SELECTION,
                start=0, stop=None, step=1, traj_format=None, n_pcs=3, features="pca",
                method=None, min_cluster_size=None, min_samples=None, cluster_selection="eom",
                reweighting=None, cluster_subset=25000, hdbscan_max_frames=None, n_jobs=None,
                **save_kwargs) -> BuildSummary:
    """All three steps: :func:`load_trajectory`, :func:`cluster`, :func:`save_mdsho`.

    ``labels`` (one per analysed frame, after ``start:stop:step``) or
    ``clusterer`` replace the built-in HDBSCAN; ``save_kwargs`` go to
    :func:`save_mdsho`. ``reweighting``: a :class:`mdsho.remd.ReweightResult` (or its saved
    .npz): the frames it weighted are read (``topology`` / ``trajectories`` default to the
    run's) and the build is weighted; HDBSCAN then sees as many frames as the Kish effective
    number, at most ``cluster_subset``.
    ``hdbscan_max_frames``: the same cap for unweighted frames (opt-in, see :func:`cluster`).
    ``n_jobs``: CPU cores to use (default: all this process may use; results do not depend
    on it).
    """
    t = {}
    t0 = time.perf_counter()
    sel = selection or provenance.modes.selection or "name CA"
    if reweighting is not None:
        from . import remd
        rw = (reweighting if isinstance(reweighting, remd.ReweightResult)
              else remd.load(reweighting))
        traj = remd.load_trajectory(rw, topology=topology, trajectories=trajectories,
                                    selection=sel, deposit_selection=deposit_selection,
                                    n_global_modes=max(3, n_pcs), traj_format=traj_format,
                                    n_jobs=n_jobs)
    else:
        traj = load_trajectory(topology, trajectories, selection=sel,
                               deposit_selection=deposit_selection, start=start, stop=stop,
                               step=step, n_global_modes=max(3, n_pcs),
                               traj_format=traj_format, n_jobs=n_jobs)
    t["read+pca"] = time.perf_counter() - t0
    t0 = time.perf_counter()
    software = None
    if labels is not None:  # name the tool that made them, from the provenance YAML
        method = method or provenance.clustering.method or None
        software = provenance.clustering.software or None
    clusters = cluster(traj, clusterer, labels=labels, n_pcs=n_pcs, features=features,
                       method=method, software=software, min_cluster_size=min_cluster_size,
                       min_samples=min_samples, cluster_selection=cluster_selection,
                       subset=cluster_subset, hdbscan_max_frames=hdbscan_max_frames,
                       n_jobs=n_jobs)
    t["cluster"] = time.perf_counter() - t0
    summary = save_mdsho(output, traj, clusters, provenance, **save_kwargs)
    summary.timings = {**t, **summary.timings}
    return summary
