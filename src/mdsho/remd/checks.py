"""Checks on a reweighting: each finding has a stable code, says what it means and what to do.

Severities: ``error`` stops the reweighting (``ReweightError``); ``warning`` is shown, and on
the command line needs a yes unless ``--yes``; ``info`` is only logged. Codes keep the meaning
they had in docs/notes/remd_sources.md's plan where they overlap.
"""

from dataclasses import asdict, dataclass

import numpy as np

# thresholds of the warnings, recorded with every result
THRESHOLDS = {
    "neighbour_overlap": 0.03,    # RW030: overlap matrix O[k, k+1] below this
    "ess_min": 100.0,             # RW032: effective frames (ESS/g) below this ...
    "ess_fraction": 0.01,         # ... or below this fraction of the frames
    "top1_share": 0.5,            # RW033: the heaviest 1% of frames hold more than this
    "mbar_residual": 1e-5,        # RW038: largest change of f_k in one self-consistent update
    "sections_sigma": 3.0,        # RW039: sections differ by more than this many sigma
}


@dataclass
class Finding:
    code: str
    severity: str                 # "error" | "warning" | "info"
    message: str
    advice: str = ""

    def __str__(self):
        text = f"{self.code} {self.severity}: {self.message}"
        return text + (f"\n    -> {self.advice}" if self.advice else "")

    def to_dict(self):
        return asdict(self)


class ReweightError(RuntimeError):
    """A check failed with severity ``error``; ``findings`` holds every finding so far."""

    def __init__(self, finding: Finding, findings=()):
        super().__init__(str(finding))
        self.finding = finding
        self.findings = list(findings) + [finding]


def error(code, message, advice="", findings=()):
    raise ReweightError(Finding(code, "error", message, advice), findings)


def kish(weights):
    """Kish effective sample size of (unnormalized) weights."""
    w = np.asarray(weights, dtype=np.float64)
    s = w.sum()
    return float(s * s / np.dot(w, w)) if s > 0 else 0.0


def top_share(weights, fraction=0.01):
    """Share of the total weight held by the heaviest ``fraction`` of the frames."""
    w = np.sort(np.asarray(weights, dtype=np.float64))[::-1]
    k = max(1, int(np.ceil(fraction * len(w))))
    return float(w[:k].sum() / w.sum())


def neighbour_overlaps(overlap, order):
    """O[i, j] for consecutive states in ``order`` (states sorted along the ladder)."""
    return np.array([overlap[a, b] for a, b in zip(order[:-1], order[1:], strict=True)])


def weight_findings(weights, n_eff, label="", thresholds=THRESHOLDS):
    """RW032 / RW033 for one set of weights (n_eff = ESS/g)."""
    out = []
    n = len(weights)
    where = f" ({label})" if label else ""
    ess = kish(weights)
    low_ess = ess < thresholds["ess_min"] or ess < thresholds["ess_fraction"] * n
    if low_ess:
        out.append(Finding(
            "RW032", "warning",
            f"Kish ESS {ess:.0f} of {n} frames{where}: few frames resemble the target state",
            "Populations and modes rest on few frames. Use a target inside the sampled range, "
            "more sections or a longer run; check the overlap."))
    elif n_eff < thresholds["ess_min"]:
        out.append(Finding(
            "RW032", "warning",
            f"about {n_eff:.0f} independent frames{where} (Kish ESS {ess:.0f}, divided by the "
            f"statistical inefficiency g = {ess / max(n_eff, 1e-12):.0f} saved frames along "
            "each replica)",
            "The target is well represented, but the frames are strongly correlated in time: "
            "cluster populations carry large statistical errors. A longer run (or more "
            "sections) narrows them."))
    share = top_share(weights)
    if share > thresholds["top1_share"]:
        out.append(Finding(
            "RW033", "warning",
            f"the heaviest 1% of the frames hold {share:.0%} of the weight{where}",
            "A few frames dominate the reweighted ensemble; treat the result as qualitative."))
    return out


def overlap_findings(neighbours, states_desc, thresholds=THRESHOLDS):
    """RW030 for neighbouring states (``states_desc``: descriptions in ladder order)."""
    out = []
    for i, o in enumerate(neighbours):
        if o < thresholds["neighbour_overlap"]:
            out.append(Finding(
                "RW030", "warning",
                f"low overlap {o:.3f} between {states_desc[i]} and {states_desc[i + 1]}",
                "MBAR free energies across this gap are unreliable; the ladder is too sparse "
                "here, or the replicas did not exchange."))
    return out
