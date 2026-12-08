"""The result of a reweighting: weights of the frames, the fits behind them, and the log.

Saved as one ``.npz`` (arrays, plus the metadata as a JSON string; no pickles), next to a
``.log`` holding the verbose output. ``mdcif build --weights`` reads the npz, checks that the
trajectory files are still the ones that were reweighted (size and modification time), and
builds a weighted mdCIF from the frames listed in it.
"""

import json
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .checks import THRESHOLDS, Finding, kish, top_share
from .run import FrameTable, ThermoState

FORMAT = 1  # bump when the npz layout changes


def fingerprint(paths):
    """{path: [size, mtime]} of the input files (directories: their files, one level)."""
    out = {}
    for p in paths or []:
        if p is None:
            continue
        p = Path(p)
        if p.is_dir():
            for q in sorted(p.iterdir()):
                if q.is_file():
                    st = q.stat()
                    out[str(q)] = [st.st_size, round(st.st_mtime, 3)]
        elif p.exists():
            st = p.stat()
            out[str(p)] = [st.st_size, round(st.st_mtime, 3)]
    return out


@dataclass
class SectionResult:
    index: int                    # section index (0-based; shown 1-based)
    first_step: int               # first step used (after the RAMP and burn-in)
    stop_step: int
    burn_in: int                  # steps dropped at the start for equilibration
    ramp_dropped: int             # steps dropped because they were inside the RAMP
    states: list                  # global state index of each fitted state
    groups: list                  # merged identical states (global indices)
    N_k: list
    f_k: list
    df_k: list
    overlap_scalar: float
    neighbour_overlap: list
    n_samples: int
    n_frames: int
    ess: float                    # Kish ESS of this section's frame weights
    g: float                      # statistical inefficiency of u_target (walker-ordered)
    coefficient: float            # c_s, share of the total weight given to this section
    target_mean: float            # weighted <u_target> (kT) and its error, for RW039
    target_mean_err: float
    residual: float
    overlap: np.ndarray | None = None

    def to_dict(self):
        d = dict(self.__dict__)
        d.pop("overlap")
        return d


@dataclass
class ReweightResult:
    kind: str
    engine: str
    target: dict                  # label, temperature_K, state (1-based), alpha
    states: list[ThermoState]
    frames: FrameTable            # frames that carry a weight, in reader order
    weights: np.ndarray           # (m,) normalized to 1
    sections: list[SectionResult]
    energy_source: str
    energy_unit: str
    kB: float | None
    topology: str | None = None
    trajectories: list = field(default_factory=list)
    reader: str | None = None
    run_path: str | None = None
    ramp_end: int | None = None
    findings: list = field(default_factory=list)
    log: str = ""
    meta: dict = field(default_factory=dict)
    # the state of every walker at every step of the run (remd.core.walker_history): for
    # round trips; walker_states[w, i] at walker_steps[i], -1 = no record; None if unknown
    walker_steps: np.ndarray | None = None
    walker_states: np.ndarray | None = None

    @property
    def n_frames(self):
        return len(self.weights)

    @property
    def ess(self):
        return kish(self.weights)

    @property
    def effective_frames(self):
        """Sum over sections of ESS/g: the number of independent frames the weights are worth."""
        return float(sum(s.ess / s.g for s in self.sections))

    @property
    def target_temperature(self):
        return self.target.get("temperature_K")

    @property
    def warnings(self):
        return [f for f in self.findings if f.severity == "warning"]

    def report(self):
        t = self.target
        lines = [f"MBAR reweighting ({self.kind}, {self.engine}) to {t['label']}",
                 f"  frames weighted : {self.n_frames}  (Kish ESS {self.ess:.0f}, "
                 f"effective frames ESS/g {self.effective_frames:.0f})",
                 f"  heaviest 1%     : {top_share(self.weights):.1%} of the weight"]
        if self.kind == "MELD" and self.ramp_end is not None:
            lines.append(f"  RAMP            : full restraint strength from step "
                         f"{self.ramp_end}; earlier steps not used")
        for s in self.sections:
            lines.append(f"  section {s.index + 1}: steps {s.first_step}-{s.stop_step - 1} "
                         f"(burn-in {s.burn_in}, RAMP {s.ramp_dropped} dropped), "
                         f"{len(s.states)} states, {s.n_samples} samples, {s.n_frames} frames, "
                         f"ESS {s.ess:.0f}, g {s.g:.1f}, share c = {s.coefficient:.3f}")
        if self.findings:
            lines.append("  checks:")
            lines.extend("    " + str(f).replace("\n", "\n    ") for f in self.findings)
        else:
            lines.append("  checks: all passed")
        return "\n".join(lines)

    def __repr__(self):
        return (f"<ReweightResult {self.kind} -> {self.target['label']}: {self.n_frames} frames, "
                f"ESS {self.ess:.0f}>")

    # -- save / load --------------------------------------------------------------------------
    def save(self, path):
        path = Path(path)
        meta = {
            "format": FORMAT, "kind": self.kind, "engine": self.engine, "target": self.target,
            "states": [s.__dict__ for s in self.states],
            "sections": [s.to_dict() for s in self.sections],
            "energy_source": self.energy_source, "energy_unit": self.energy_unit,
            "kB": self.kB, "topology": self.topology, "trajectories": self.trajectories,
            "reader": self.reader, "run_path": self.run_path, "ramp_end": self.ramp_end,
            "findings": [f.to_dict() for f in self.findings], "thresholds": THRESHOLDS,
            **self.meta,
        }
        arrays = {f"frame_{k}": getattr(self.frames, k)
                  for k in self.frames.__dataclass_fields__}
        for s in self.sections:
            if s.overlap is not None:
                arrays[f"overlap_{s.index}"] = s.overlap
        if self.walker_states is not None:
            arrays.update(walker_steps=self.walker_steps, walker_states=self.walker_states)
        np.savez_compressed(path, weights=self.weights, meta=np.array(json.dumps(meta)),
                            log=np.array(self.log), **arrays)
        if self.log:
            path.with_suffix(".log").write_text(self.log + "\n")
        return path

    @classmethod
    def load(cls, path):
        with np.load(path, allow_pickle=False) as z:
            meta = json.loads(str(z["meta"]))
            if meta.get("format", 0) > FORMAT:
                raise ValueError(f"{path} was written by a newer mdcif (format "
                                 f"{meta['format']})")
            frames = FrameTable(**{k: z[f"frame_{k}"] for k in FrameTable.__dataclass_fields__})
            overlaps = {int(k.split("_")[1]): z[k] for k in z.files if k.startswith("overlap_")}
            weights, log = z["weights"], str(z["log"])
            walkers = ((z["walker_steps"], z["walker_states"]) if "walker_states" in z.files
                       else (None, None))
        sections = [SectionResult(**{**s, "overlap": overlaps.get(s["index"])})
                    for s in meta.pop("sections")]
        known = {"format", "kind", "engine", "target", "states", "energy_source", "energy_unit",
                 "kB", "topology", "trajectories", "reader", "run_path", "ramp_end",
                 "findings", "thresholds"}
        return cls(kind=meta["kind"], engine=meta["engine"], target=meta["target"],
                   states=[ThermoState(**s) for s in meta["states"]], frames=frames,
                   weights=weights, sections=sections, energy_source=meta["energy_source"],
                   energy_unit=meta["energy_unit"], kB=meta["kB"], topology=meta["topology"],
                   trajectories=meta["trajectories"], reader=meta["reader"],
                   run_path=meta["run_path"], ramp_end=meta["ramp_end"],
                   findings=[Finding(**f) for f in meta["findings"]], log=log,
                   meta={k: v for k, v in meta.items() if k not in known},
                   walker_steps=walkers[0], walker_states=walkers[1])

    def changed_inputs(self):
        """Input files whose size or modification time differ from when they were reweighted."""
        then = self.meta.get("fingerprints", {})
        now = fingerprint([Path(p) for p in then])
        return sorted(p for p, v in then.items() if now.get(p) != v)
