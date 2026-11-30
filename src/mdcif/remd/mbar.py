"""MBAR through pymbar: the only module that imports it.

pymbar 4 reports progress through the ``logging`` module (loggers ``pymbar.mbar`` and
``pymbar.mbar_solvers``), not by printing, so ``MBAR(verbose=True)`` alone shows nothing:
``show_pymbar_log`` attaches a handler for the duration of a fit. Importing pymbar prints a
"JAX NOT FOUND" banner and a timeseries warning; ``import_pymbar`` keeps them out of the log.

Weights for a target state t, for a frame n with reduced energies u_kn in the K sampled states:

    log w_n = -u_t(x_n) - log sum_k N_k exp(f_k - u_k(x_n)),   normalized over the frames,

computed in log space. Frames need not be the samples MBAR was fitted on (a subset is fine).
"""

import contextlib
import io
import logging
from dataclasses import dataclass, field

import numpy as np
from scipy.special import logsumexp

_PYMBAR = None


def import_pymbar():
    """(pymbar, pymbar.timeseries), imported once with their banners captured."""
    global _PYMBAR
    if _PYMBAR is None:
        sink = io.StringIO()
        try:
            with contextlib.redirect_stdout(sink), contextlib.redirect_stderr(sink):
                import pymbar
                from pymbar import timeseries
        except ImportError as exc:
            raise ImportError("MBAR reweighting needs pymbar 4 (conda-forge pymbar-core, or "
                              "pip install 'mdcif[remd]')") from exc
        _PYMBAR = (pymbar, timeseries)
    return _PYMBAR


class _ToLog(logging.Handler):
    def __init__(self, write):
        super().__init__(logging.INFO)
        self.write = write

    def emit(self, record):
        for line in self.format(record).splitlines():
            self.write(f"    pymbar | {line}")


@contextlib.contextmanager
def show_pymbar_log(write):
    """Send pymbar's INFO/WARNING log lines to ``write`` while the block runs."""
    logger = logging.getLogger("pymbar")
    handler = _ToLog(write)
    old_level, old_propagate = logger.level, logger.propagate
    logger.addHandler(handler)
    logger.setLevel(logging.INFO)
    logger.propagate = False
    try:
        yield
    finally:
        logger.removeHandler(handler)
        logger.setLevel(old_level)
        logger.propagate = old_propagate


def merge_identical_states(u_kn, rtol=1e-9):
    """Groups of states whose reduced energies are equal on every sample.

    MELD ladders have them (e.g. alpha 0.3-0.4 at T_max with restraints still at full
    strength); pymbar warns about such pairs and their covariances are singular. Returns a list
    of index lists, one per distinct state, in first-seen order.
    """
    K = u_kn.shape[0]
    scale = rtol * max(1.0, float(np.nanmax(np.abs(u_kn))) if u_kn.size else 1.0)
    groups, seen = [], np.zeros(K, dtype=bool)
    for k in range(K):
        if seen[k]:
            continue
        same = [k]
        for j in range(k + 1, K):
            if not seen[j] and np.max(np.abs(u_kn[j] - u_kn[k])) <= scale:
                same.append(j)
                seen[j] = True
        seen[k] = True
        groups.append(same)
    return groups


@dataclass
class Fit:
    """One MBAR fit (one section)."""
    states: np.ndarray            # (K,) global state index of each fitted (merged) state
    groups: list                  # per fitted state, the global states merged into it
    N_k: np.ndarray               # (K,) samples per fitted state
    f_k: np.ndarray               # (K,) dimensionless free energies, f_0 = 0
    df_k: np.ndarray              # (K,) uncertainty of f_k - f_0
    overlap: np.ndarray           # (K, K) overlap matrix
    overlap_scalar: float         # 1 - second largest eigenvalue (spectral gap)
    residual: float               # largest change of f_k in one self-consistent update
    extra: dict = field(default_factory=dict)


def self_consistency_residual(u_kn, N_k, f_k):
    """Max |f_new - f| of one MBAR self-consistent update (0 at the solution)."""
    log_denom = logsumexp(np.log(N_k)[:, None] + f_k[:, None] - u_kn, axis=0)
    f_new = -logsumexp(-u_kn - log_denom[None, :], axis=1)
    f_new -= f_new[0]
    return float(np.max(np.abs(f_new - (f_k - f_k[0]))))


def fit(u_kn, N_k, *, write=print, verbose=True):
    """Run MBAR on (K, N) reduced energies with N_k samples per state (sorted by state)."""
    pymbar, _ = import_pymbar()
    u_kn = np.ascontiguousarray(u_kn, dtype=np.float64)
    N_k = np.asarray(N_k, dtype=np.int64)
    if verbose:
        with show_pymbar_log(write):
            mbar = pymbar.MBAR(u_kn, N_k, verbose=True, solver_protocol="robust")
            diffs = mbar.compute_free_energy_differences()
            ov = mbar.compute_overlap()
    else:
        mbar = pymbar.MBAR(u_kn, N_k, verbose=False, solver_protocol="robust")
        diffs = mbar.compute_free_energy_differences()
        ov = mbar.compute_overlap()
    f_k = np.asarray(diffs["Delta_f"][0], dtype=np.float64)
    df_k = np.asarray(diffs["dDelta_f"][0], dtype=np.float64)
    eig = np.sort(np.real(np.asarray(ov["eigenvalues"])))[::-1]
    return Fit(states=np.arange(len(N_k)), groups=[[k] for k in range(len(N_k))], N_k=N_k,
               f_k=f_k, df_k=df_k, overlap=np.asarray(ov["matrix"]),
               overlap_scalar=float(1.0 - eig[1]) if len(eig) > 1 else 1.0,
               residual=self_consistency_residual(u_kn, N_k, f_k))


def target_log_weights(u_kn_frames, u_t_frames, f_k, N_k):
    """Normalized log weights of frames for the target (reduced energies u_t)."""
    log_denom = logsumexp(np.log(N_k)[:, None] + f_k[:, None] - u_kn_frames, axis=0)
    log_w = -np.asarray(u_t_frames, dtype=np.float64) - log_denom
    return log_w - logsumexp(log_w)


def target_free_energy(u_kn, u_t, f_k, N_k):
    """f_t of the target (relative to state 0) from all fitted samples."""
    log_denom = logsumexp(np.log(N_k)[:, None] + f_k[:, None] - u_kn, axis=0)
    return float(-logsumexp(-np.asarray(u_t) - log_denom) + 0.0)


def statistical_inefficiency(series):
    """g of a list of time series (one per walker): each series' g about its own mean
    (pymbar's statistical_inefficiency), averaged with the series lengths as weights.

    pymbar's ``statistical_inefficiency_multiple`` subtracts one pooled mean, so walkers that
    sit at different temperatures for a while look strongly correlated; per-series means avoid
    that. Series shorter than 10 points are left out; 1.0 if none is long enough.
    """
    _, timeseries = import_pymbar()
    gs, ns = [], []
    sink = io.StringIO()
    for s in series:
        a = np.asarray(s, dtype=np.float64)
        if len(a) < 10 or np.ptp(a) == 0:
            continue
        try:
            with contextlib.redirect_stdout(sink), contextlib.redirect_stderr(sink):
                gs.append(max(1.0, float(timeseries.statistical_inefficiency(a, fast=True))))
        except Exception:  # pymbar ParameterError on degenerate series
            continue
        ns.append(len(a))
    return float(np.average(gs, weights=ns)) if gs else 1.0


# pymbar's detect_equilibration computes g of every suffix a[t:] one by one, O(T^2): 7 s for
# 20 000 steps, hours for the 10^6 exchanges of a microsecond T-REMD run. Longer series get the
# same numbers for all suffixes at once (suffix_inefficiencies), equal up to round-off.
EQUILIBRATION_PYMBAR_MAX = 20000


def suffix_inefficiencies(series, mintime=3):
    """g of every suffix ``series[s:]``, s = 0 .. T-2, as pymbar's
    ``statistical_inefficiency(series[s:], fast=True)`` computes it, with ``T - s + 1`` where
    pymbar raises (a constant suffix), as its ``detect_equilibration`` does.

    pymbar's fast mode evaluates the correlation function at the same lags 1, 2, 4, 7, 11, ...
    for every suffix, so each lag costs one pass over running sums of x_i x_{i+lag} for all
    suffixes together: O(T * lags) instead of O(T^2 * lags). Same terms in the same order per
    suffix; only the sums are formed differently (round-off).
    """
    _, timeseries = import_pymbar()
    a = np.asarray(series, dtype=np.float64)
    T = len(a)
    s = np.arange(T - 1)
    N = (T - s).astype(np.float64)
    x = a - a.mean()                               # shift-invariant; keeps the sums small

    def tail_sums(v):                              # out[i] = sum(v[i:]), out[len(v)] = 0
        return np.append(np.cumsum(v[::-1])[::-1], 0.0)

    R, R2 = tail_sums(x), tail_sums(x * x)
    mu = R[s] / N
    sigma2 = R2[s] / N - mu * mu                   # mean((x - mu)^2) of each suffix
    g = np.ones(T - 1)
    const = (np.maximum.accumulate(a[::-1])[::-1] == np.minimum.accumulate(a[::-1])[::-1])[s]
    for i in np.flatnonzero(const):                # pymbar's own result for these few
        try:
            g[i] = timeseries.statistical_inefficiency(a[i:], fast=True, mintime=mintime)
        except Exception:                          # ParameterError: zero variance
            g[i] = T - i + 1
    active = ~const & (N > 2)                      # pymbar: while t < N - 1
    t, increment = 1, 1
    while np.any(active):
        idx = np.flatnonzero(active)
        P = tail_sums(x[:T - t] * x[t:])           # P[i] = sum_{j >= i} x_j x_{j+t}
        n, m = N[idx], mu[idx]
        lead = R[idx] - R[T - t]                   # sum of x_j, j = s .. T-1-t
        lag = R[idx + t]                           # sum of x_j, j = s+t .. T-1
        C = (P[idx] - m * (lead + lag) + (n - t) * m * m) / ((n - t) * sigma2[idx])
        stop = (C <= 0.0) & (t > mintime)
        go = ~stop
        g[idx[go]] += 2.0 * C[go] * (1.0 - float(t) / n[go]) * float(increment)
        active[idx[stop]] = False
        t += increment
        increment += 1
        active &= t < N - 1
    return np.maximum(g, 1.0)


def _detect_equilibration_long(a):
    """pymbar's detect_equilibration(a, fast=True) result t0, from suffix_inefficiencies."""
    T = len(a)
    g32 = suffix_inefficiencies(a).astype(np.float32)      # pymbar keeps g_t, Neff_t float32
    neff = (T - np.arange(T - 1) + 1).astype(np.float32) / g32
    return int(np.argmax(neff))


def detect_equilibration(series):
    """Index t0 where ``series`` is equilibrated (pymbar's detect_equilibration; above
    ``EQUILIBRATION_PYMBAR_MAX`` points the same computation for all origins at once)."""
    _, timeseries = import_pymbar()
    a = np.asarray(series, dtype=np.float64)
    if len(a) < 10 or np.ptp(a) == 0:
        return 0
    if len(a) > EQUILIBRATION_PYMBAR_MAX:
        return _detect_equilibration_long(a)
    sink = io.StringIO()
    with contextlib.redirect_stdout(sink), contextlib.redirect_stderr(sink):
        t0, _, _ = timeseries.detect_equilibration(a, fast=True)
    return int(t0)
