"""Clusters from per-frame labels, with one representative (medoid) per cluster.

mdsho is not tied to one algorithm: any clustering that gives one label per
analysed frame (-1 = noise) can be written, from a scikit-learn-style estimator
(``fit_predict``) or from labels computed with any other tool. Built in is
HDBSCAN on the projections onto the top global PCA modes (the default of
``mdsho build``); since those modes are stored in the file, anyone can redraw
the clusters from it.

Clusters are sorted by population (cluster 0 = most populated). The
representative is the medoid (frame with the lowest mean RMSD to the rest of
its cluster), which maps onto ``ihm_model_representative``.
"""

from dataclasses import dataclass, field

import numpy as np

from . import vocab
from .trajectory import rmsd_to

METHOD_ITEM = "_mdsho_clustering.method"
FEATURE_ITEM = "_mdsho_clustering.feature"

# scikit-learn (and scikit-learn-extra) estimator class -> _mdsho_clustering.method;
# AgglomerativeClustering depends on its linkage
ESTIMATORS = {
    "HDBSCAN": "HDBSCAN", "DBSCAN": "DBSCAN", "OPTICS": "OPTICS", "MeanShift": "mean-shift",
    "KMeans": "k-means", "MiniBatchKMeans": "mini-batch-k-means",
    "BisectingKMeans": "bisecting-k-means", "KMedoids": "k-medoids", "CLARA": "CLARA",
    "Birch": "BIRCH", "SpectralClustering": "spectral",
    "AffinityPropagation": "affinity-propagation", "GaussianMixture": "GMM",
    "BayesianGaussianMixture": "Bayesian-GMM",
}
LINKAGES = {"ward": "Ward", "complete": "complete-linkage", "average": "average-linkage",
            "single": "single-linkage"}


def method_of(name, params=None):
    """``(method, method_details)`` for an algorithm name or estimator class name.

    A name outside the dictionary becomes ``('other', name)``, so the file still says what
    was run.
    """
    params = params or {}
    if not name:
        return vocab.OTHER, "labels computed outside mdsho; algorithm not stated"
    if name == "AgglomerativeClustering":
        return LINKAGES.get(str(params.get("linkage", "ward")), vocab.OTHER), vocab.NONE
    if name in ESTIMATORS:
        return ESTIMATORS[name], vocab.NONE
    try:
        return vocab.normalize(METHOD_ITEM, name), vocab.NONE
    except vocab.VocabularyError:
        return vocab.OTHER, str(name)


def feature_of(name):
    """``(feature, feature_details)``; a name outside the dictionary becomes 'other'."""
    try:
        value = vocab.normalize(FEATURE_ITEM, name)
    except vocab.VocabularyError:
        return vocab.OTHER, str(name)
    return (value, vocab.NONE) if value else (vocab.OTHER, "not stated")


@dataclass
class ClusterResult:
    labels: np.ndarray            # (n_frames,) cluster index per frame, -1 = noise
    representatives: np.ndarray   # (n_clusters,) frame index of each medoid
    populations: np.ndarray       # (n_clusters,) number of frames per cluster
    precision: np.ndarray         # (n_clusters,) mean RMSD of members to the medoid (angstrom)
    method: str                   # _mdsho_clustering.method, e.g. "HDBSCAN"
    feature: str                  # _mdsho_clustering.feature, e.g. "PCA-projection"
    method_details: str = vocab.NONE    # what 'other' is
    feature_details: str = vocab.NONE
    num_feature_dimensions: int | None = None   # e.g. 3 PCs
    distance_metric: str | None = "euclidean"   # _mdsho_clustering.distance_metric
    software: tuple | None = None  # (name, version, url) of the clustering software
    details: str = ""
    params: dict = field(default_factory=dict)  # algorithm parameters actually used
    # reweighted frames (mdsho.remd): summed weight and Kish effective frames per cluster;
    # clusters are then ordered by weighted population
    weighted_population: np.ndarray | None = None
    effective_frames: np.ndarray | None = None
    noise_weight: float | None = None

    @property
    def ihm_method(self):
        """ihm_ensemble_info.ensemble_clustering_method: the IHM class of ``method``."""
        return vocab.ihm_class(METHOD_ITEM, self.method)

    @property
    def ihm_feature(self):
        """ihm_ensemble_info.ensemble_clustering_feature: the IHM class of ``feature``."""
        return vocab.ihm_class(FEATURE_ITEM, self.feature)

    @property
    def method_label(self):
        """The algorithm for people: the method, or its description when it is 'other'."""
        return self.method_details if self.method == vocab.OTHER else self.method

    @property
    def n_clusters(self):
        return len(self.representatives)

    @property
    def weighted(self):
        return self.weighted_population is not None

    @property
    def noise_fraction(self):
        """Fraction of frames (of the weight, if weighted) in no cluster."""
        if self.noise_weight is not None:
            return float(self.noise_weight)
        return float(np.mean(self.labels < 0))

    def members(self, cluster):
        return np.flatnonzero(self.labels == cluster)


def default_min_cluster_size(n_frames):
    """HDBSCAN default used by mdsho: 1% of the frames, at least 25."""
    return max(25, int(round(0.01 * n_frames)))


def hdbscan_labels(features, min_cluster_size=None, min_samples=None, cluster_selection="eom",
                   n_jobs=None):
    """Built-in clustering: scikit-learn HDBSCAN on ``features`` (PCs 1-3).

    Returns ``(labels, params)``. ``cluster_selection`` "eom" gives few, large
    clusters; "leaf" splits them into substates and leaves more frames as noise.
    ``n_jobs``: threads for HDBSCAN's nearest-neighbour search (the labels do not depend on
    it; its minimum spanning tree runs on one core).
    """
    from sklearn.cluster import HDBSCAN

    from ._parallel import resolve_jobs

    features = np.asarray(features, dtype=np.float64)
    min_cluster_size = min_cluster_size or default_min_cluster_size(len(features))
    labels = HDBSCAN(min_cluster_size=min_cluster_size, min_samples=min_samples,
                     cluster_selection_method=cluster_selection, copy=True,
                     n_jobs=resolve_jobs(n_jobs)).fit_predict(features)
    if np.all(labels < 0):
        raise ValueError("HDBSCAN put every frame in noise; lower min_cluster_size "
                         f"(was {min_cluster_size}) or min_samples")
    params = {"min_cluster_size": min_cluster_size,
              "min_samples": min_samples if min_samples is not None else min_cluster_size,
              "cluster_selection": cluster_selection}
    return labels, params


def hdbscan_subset(features, weights, max_points=25000, seed=0, min_cluster_size=None,
                   min_samples=None, cluster_selection="eom", n_jobs=None):
    """HDBSCAN for weighted frames: find the clusters on a subset, label every frame.

    As many frames as the Kish effective number of frames, round((sum w)^2 / sum w^2), at most
    ``max_points``, are drawn without replacement with probability proportional to their
    weight (seeded), HDBSCAN runs on them, and every frame takes the label of its nearest
    drawn frame in feature space (noise if that one is noise). Drawing about the effective
    number keeps the subset close to the target distribution: a larger draw runs out of heavy
    frames and fills up with nearly uniform picks from the pooled states. sklearn's HDBSCAN
    needs O(n^2) work, so it could not run on the hundreds of thousands of frames of a pooled
    replica-exchange run anyway; populations are then summed over all frames, which is
    consistent for a fixed partition. Returns ``(labels, params)``. Equal weights (effective
    number = all frames) draw ``max_points`` frames uniformly: the opt-in cap for unweighted
    builds, ``pipeline.cluster(hdbscan_max_frames=)``. ``n_jobs``: threads for the neighbour
    searches (labels do not depend on it).
    """
    from scipy.spatial import cKDTree

    from ._parallel import resolve_jobs

    features = np.asarray(features, dtype=np.float64)
    w = np.asarray(weights, dtype=np.float64)
    pool = np.flatnonzero(w > 0)
    ess = w.sum() ** 2 / np.dot(w, w)                        # Kish effective frames
    size = max(1, min(int(max_points), int(round(ess)), len(pool)))
    if size == len(pool):
        drawn = pool
    else:
        rng = np.random.default_rng(seed)
        drawn = np.sort(rng.choice(pool, size=size, replace=False, p=w[pool] / w[pool].sum()))
    sub, params = hdbscan_labels(features[drawn], min_cluster_size, min_samples,
                                 cluster_selection, n_jobs=n_jobs)
    if size == len(features):
        labels = sub
    else:
        _, nearest = cKDTree(features[drawn]).query(features, k=1, workers=resolve_jobs(n_jobs))
        labels = sub[nearest]
    params = {**params, "subset": size, "seed": int(seed)} if size < len(features) else params
    return labels, params


ROWS = 8192  # rows per block in the row-wise helpers below (bounds their temporaries)


def _by_rows(fn, n, n_jobs=None):
    """``fn(a, b)`` for row blocks ``a:b`` of ``n`` rows (threads: numpy releases the GIL in
    its loops), joined in order. Every row is computed on its own, so the result is the same
    as one call on all rows, for any number of threads."""
    from ._parallel import resolve_jobs, thread_map

    edges = list(range(0, n, ROWS)) + [n]
    blocks = list(zip(edges[:-1], edges[1:], strict=True))
    k = min(resolve_jobs(n_jobs), len(blocks))
    parts = thread_map(lambda ab: fn(*ab), blocks, k, max_threads=k)
    return np.concatenate(parts) if parts else np.empty(0)


def _sq_norms(X, n_jobs=None):
    """``(X ** 2).sum(axis=1)``, by row blocks."""
    return _by_rows(lambda a, b: (X[a:b] ** 2).sum(axis=1), len(X), n_jobs)


def _distances(X, g, rows=None, n_jobs=None):
    """``np.linalg.norm(X[rows] - g, axis=1)`` (all rows if None), by row blocks."""
    if rows is None:
        return _by_rows(lambda a, b: np.linalg.norm(X[a:b] - g, axis=1), len(X), n_jobs)
    return _by_rows(lambda a, b: np.linalg.norm(X[rows[a:b]] - g, axis=1), len(rows), n_jobs)


def _summed_rmsd(X, cand, w, n_atoms, chunk=1000, block=20000, sq=None):
    """sum_j w_j RMSD(cand_i, j) for every candidate (rows of X are already superposed)."""
    sq = (X ** 2).sum(axis=1) if sq is None else sq
    total = np.zeros(len(cand))
    for a in range(0, len(cand), chunk):
        c = cand[a:a + chunk]
        for b in range(0, len(X), block):
            d2 = sq[c, None] + sq[None, b:b + block] - 2.0 * X[c] @ X[b:b + block].T
            total[a:a + chunk] += np.sqrt(np.maximum(d2, 0.0) / n_atoms) @ w[b:b + block]
    return total


def weighted_medoid(X, n_atoms, weights, exact_max=2000, n_candidates=256, min_share=1e-3,
                    n_jobs=None):
    """Index of the frame minimizing sum_j w_j RMSD(i, j), among frames that carry weight.

    Candidates are frames with at least ``min_share`` of the cluster's largest weight, so a
    frame from a state that barely contributes at the target (a 550 K replica, say) cannot
    represent the cluster. Up to ``exact_max`` candidates are all scored; beyond that, the
    ``n_candidates`` nearest the weighted mean. ``n_jobs``: threads for the distances.
    """
    X = np.asarray(X, dtype=np.float64)
    w = np.asarray(weights, dtype=np.float64)
    cand = np.flatnonzero(w >= min_share * w.max())
    if len(cand) > exact_max:
        g = w @ X / w.sum()
        dist = _distances(X, g, cand, n_jobs)
        cand = cand[np.argpartition(dist, n_candidates - 1)[:n_candidates]]
    return int(cand[np.argmin(_summed_rmsd(X, cand, w, n_atoms, sq=_sq_norms(X, n_jobs)))])


def medoid(X, n_atoms, exact_max=2000, n_candidates=256, n_jobs=None, block=20000):
    """Index of the row of ``X`` (frames x 3N) with the lowest summed RMSD to the others.

    Exact all-pairs for up to ``exact_max`` frames. Above that, the medoid is
    searched among the ``n_candidates`` frames closest to the geometric median,
    each scored exactly against all frames (``block`` frames at a time). ``n_jobs``: threads
    for the distances to the geometric median.
    """
    X = np.asarray(X, dtype=np.float64)
    n = len(X)
    sq = _sq_norms(X, n_jobs)
    if n <= exact_max:
        cand = np.arange(n)
    else:
        g = X.mean(axis=0)
        for _ in range(200):
            w = 1.0 / np.maximum(_distances(X, g, n_jobs=n_jobs), 1e-12)
            g_new = w @ X / w.sum()
            done = np.linalg.norm(g_new - g) <= 1e-7 * (1.0 + np.linalg.norm(g))
            g = g_new
            if done:
                break
        cand = np.argpartition(_distances(X, g, n_jobs=n_jobs), n_candidates - 1)[:n_candidates]
    total = np.zeros(len(cand))
    for start in range(0, len(cand), 1000):
        c = cand[start:start + 1000]
        for b in range(0, n, block):     # one block (the plain row sum) up to ``block`` frames
            d2 = sq[c, None] + sq[None, b:b + block] - 2.0 * X[c] @ X[b:b + block].T
            total[start:start + 1000] += np.sqrt(np.maximum(d2, 0.0) / n_atoms).sum(axis=1)
    return int(cand[np.argmin(total)])


def clusters_from_labels(coords, labels, *, method, feature, num_feature_dimensions=None,
                         distance_metric="euclidean", software=None, details="",
                         params=None, weights=None, n_jobs=None) -> ClusterResult:
    """Clusters, medoids and precision from per-frame ``labels`` (-1 = noise).

    ``coords`` are the aligned analysis-atom coordinates ``(n_frames, n_atoms, 3)``
    used for medoids and precision whatever was clustered. Clusters are
    renumbered by decreasing population. With frame ``weights`` (MBAR), see
    :func:`_weighted_clusters`. ``n_jobs``: threads for medoid distances.

    ``method`` and ``feature`` are names of the dictionary vocabularies
    (``_mdsho_clustering.method`` / ``.feature``), estimator class names, or any text, which
    is then recorded as 'other' with that text as its description.
    """
    m, md = method_of(method, params)
    f, fd = feature_of(feature)
    meta = dict(method=m, method_details=md, feature=f, feature_details=fd,
                num_feature_dimensions=num_feature_dimensions, distance_metric=distance_metric,
                software=software, details=details, params=dict(params or {}))
    if weights is not None:
        return _weighted_clusters(coords, labels, weights, meta, n_jobs=n_jobs)
    coords = np.asarray(coords, dtype=np.float64)
    labels = np.asarray(labels).astype(int)
    n_frames, n_atoms, _ = coords.shape
    if labels.shape != (n_frames,):
        raise ValueError(f"need one label per analysed frame ({n_frames}), got {labels.shape}")
    found, counts = np.unique(labels, return_counts=True)
    counts = counts[found >= 0]
    found = found[found >= 0]
    if not len(found):
        raise ValueError("no clusters: every frame is labelled as noise (-1)")
    order = found[np.argsort(-counts, kind="stable")]   # most populated first, ties by label
    labels = _renumber(labels, order)

    X = coords.reshape(n_frames, -1)
    reps, pops, prec = [], [], []
    for c in range(len(order)):
        idx = np.flatnonzero(labels == c)
        rep = idx[medoid(X[idx], n_atoms, n_jobs=n_jobs)]
        reps.append(rep)
        pops.append(len(idx))
        prec.append(float(rmsd_to(coords[idx], coords[rep]).mean()))
    return ClusterResult(labels=labels, representatives=np.array(reps),
                         populations=np.array(pops), precision=np.array(prec), **meta)


def _renumber(labels, order):
    """Cluster ``order[k]`` -> k; every other label (noise) -> -1."""
    lut = np.full(int(labels.max()) + 1 if len(labels) else 0, -1, dtype=np.int64)
    lut[np.asarray(order, dtype=np.int64)] = np.arange(len(order))
    out = np.full(len(labels), -1, dtype=np.int64)
    keep = labels >= 0
    out[keep] = lut[labels[keep]]
    return out


def _weighted_clusters(coords, labels, weights, meta, n_jobs=None) -> ClusterResult:
    """Clusters of weighted frames: ordered by summed weight (cluster 0 = most populated at the
    target), weighted medoid, precision = weighted mean RMSD to the medoid; ``populations``
    stays the number of frames."""
    coords = np.asarray(coords, dtype=np.float64)
    labels = np.asarray(labels).astype(int)
    w = np.asarray(weights, dtype=np.float64)
    n_frames, n_atoms, _ = coords.shape
    if labels.shape != (n_frames,) or w.shape != (n_frames,):
        raise ValueError(f"need one label and one weight per analysed frame ({n_frames})")
    w = w / w.sum()
    found = [c for c in np.unique(labels) if c >= 0]
    if not found:
        raise ValueError("no clusters: every frame is labelled as noise (-1)")
    order = sorted(found, key=lambda c: (-w[labels == c].sum(), -np.sum(labels == c)))
    labels = _renumber(labels, order)
    X = coords.reshape(n_frames, -1)
    reps, pops, prec, wpop, eff = [], [], [], [], []
    for c in range(len(order)):
        idx = np.flatnonzero(labels == c)
        wc = w[idx]
        rep = idx[weighted_medoid(X[idx], n_atoms, wc, n_jobs=n_jobs)] if wc.sum() > 0 \
            else idx[0]
        reps.append(rep)
        pops.append(len(idx))
        wpop.append(float(wc.sum()))
        eff.append(float(wc.sum() ** 2 / np.dot(wc, wc)) if wc.sum() > 0 else 0.0)
        r = rmsd_to(coords[idx], coords[rep])
        prec.append(float(np.dot(wc, r) / wc.sum()) if wc.sum() > 0 else float(r.mean()))
    return ClusterResult(labels=labels, representatives=np.array(reps),
                         populations=np.array(pops), precision=np.array(prec), **meta,
                         weighted_population=np.array(wpop),
                         effective_frames=np.array(eff),
                         noise_weight=float(w[labels < 0].sum()))
