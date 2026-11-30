"""Replica-exchange runs as mdcif sees them: thermodynamic states, energy samples, frames.

A run is read into three tables, whatever the engine:

- ``states``: the thermodynamic states (temperature, MELD alpha, or a Hamiltonian label);
- ``EnergyTable``: one row per energy sample (the state it was drawn from, its walker, the
  exchange or MELD step, and the energy: a potential for T-REMD, or the reduced energy in
  every state for H-REMD and MELD);
- ``FrameTable``: one row per trajectory frame with coordinates, pointing at its energy sample.

Energy samples and frames are kept apart because they differ in real runs: sander writes
mid-block frames that have no energy in ``rem.log``, GROMACS can write energies more often
than coordinates, and MELD writes both every step. MBAR is fitted on every energy sample;
only frames with an energy get a weight.

States are grouped in *sections*. T-REMD and H-REMD runs have one; a MELD run has one per
constant-alpha stretch of the run (the ladder adaptor changes the alphas, and MELD stores no
energies across sections), and each section is fitted on its own.
"""

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

KINDS = ("T-REMD", "H-REMD", "MELD")
# Boltzmann constant per energy unit (CODATA 2018; R in kJ/mol/K and kcal/mol/K)
KB = {"kJ/mol": 0.00831446261815324, "kcal/mol": 0.0019872042586408316}
# sander/pmemd's own constant (boltz2 = 1.380658e-23 * 6.0221367e23 / 4184), kcal/mol/K: the
# value the Amber thermostat samples with
AMBER_KB = 1.380658 * 6.0221367 / 4184.0
MELD_R = 8.314e-3  # kJ/mol/K: MELD stores reduced energies U / (MELD_R * T)


@dataclass
class ThermoState:
    index: int                    # position in RemdRun.states
    temperature_K: float | None = None
    alpha: float | None = None    # MELD ladder position (0 = coldest, full restraints)
    label: str = ""               # Hamiltonian name (H-REMD), e.g. "lambda 0.25"
    section: int = 0              # section the state belongs to

    def describe(self):
        parts = []
        if self.label:
            parts.append(self.label)
        if self.alpha is not None:
            parts.append(f"alpha {self.alpha:.4f}")
        if self.temperature_K is not None:
            parts.append(f"{self.temperature_K:.2f} K")
        return ", ".join(parts) or f"state {self.index + 1}"


@dataclass
class Section:
    index: int                    # 0-based; shown 1-based
    first_step: int               # first step (MELD step, exchange) of the section
    stop_step: int                # one past the last step
    states: list[int]             # indices into RemdRun.states
    label: str = ""

    @property
    def n_steps(self):
        return self.stop_step - self.first_step


def _arr(values, n, fill, dtype):
    if values is None:
        return np.full(n, fill, dtype=dtype)
    a = np.asarray(values, dtype=dtype)
    if a.shape != (n,):
        raise ValueError(f"expected {n} values, got shape {a.shape}")
    return a


@dataclass
class EnergyTable:
    state: np.ndarray                    # (n,) index into RemdRun.states
    section: np.ndarray                  # (n,) section index
    walker: np.ndarray                   # (n,) replica that carried the coordinates, -1 unknown
    step: np.ndarray                     # (n,) exchange / MELD step, -1 unknown
    time_ps: np.ndarray                  # (n,) NaN unknown
    potential: np.ndarray | None = None  # (n,) potential energy in RemdRun.energy_unit (T-REMD)
    pv: np.ndarray | None = None         # (n,) pressure * volume, same unit (NPT T-REMD)
    reduced: np.ndarray | None = None    # (n, K) u_k(x_n) in kT for every state k (NaN: not known)
    # state -> column of ``reduced`` when the columns are not the states themselves (MELD: one
    # column per slot, the states of each sample's own section); None = identity
    column_of: np.ndarray | None = None

    def columns(self, states):
        """Columns of ``reduced`` holding the given states."""
        states = np.asarray(states, dtype=np.int64)
        return states if self.column_of is None else self.column_of[states]

    @classmethod
    def build(cls, state, *, section=None, walker=None, step=None, time_ps=None,
              potential=None, pv=None, reduced=None):
        state = np.asarray(state, dtype=np.int64)
        n = len(state)
        if potential is None and reduced is None:
            raise ValueError("an energy table needs potentials (T-REMD) or reduced energies")
        if potential is not None:
            potential = _arr(potential, n, np.nan, np.float64)
        if pv is not None:
            pv = _arr(pv, n, np.nan, np.float64)
        if reduced is not None:
            reduced = np.asarray(reduced, dtype=np.float64)
            if reduced.ndim != 2 or reduced.shape[0] != n:
                raise ValueError(f"reduced energies must be (n_samples, n_states), "
                                 f"got {reduced.shape}")
        return cls(state=state, section=_arr(section, n, 0, np.int64),
                   walker=_arr(walker, n, -1, np.int64), step=_arr(step, n, -1, np.int64),
                   time_ps=_arr(time_ps, n, np.nan, np.float64), potential=potential, pv=pv,
                   reduced=reduced)

    def __len__(self):
        return len(self.state)


@dataclass
class FrameTable:
    file: np.ndarray       # (m,) index into RemdRun.trajectories (0 for a single source)
    frame: np.ndarray      # (m,) 0-based frame within that file
    energy: np.ndarray     # (m,) row in the EnergyTable, -1 = no energy (cannot be weighted)
    state: np.ndarray      # (m,) state the frame was sampled in
    section: np.ndarray    # (m,)
    walker: np.ndarray     # (m,) -1 unknown
    step: np.ndarray       # (m,) -1 unknown
    time_ps: np.ndarray    # (m,)
    index: np.ndarray      # (m,) frame index in the chained (or custom) reader, -1 = not resolved
    label: np.ndarray      # (m,) str, e.g. "state 3 (310.00 K), exchange 41"

    @classmethod
    def build(cls, file, frame, energy, energies: EnergyTable, *, index=None, label=None,
              state=None, walker=None, step=None, time_ps=None, section=None):
        file = np.asarray(file, dtype=np.int64)
        m = len(file)
        energy = _arr(energy, m, -1, np.int64)
        has = energy >= 0
        e = np.where(has, energy, 0)

        def pick(given, column, fill, dtype):
            if given is not None:
                return _arr(given, m, fill, dtype)
            out = np.full(m, fill, dtype=dtype)
            if len(energies):
                out[has] = column[e[has]]
            return out
        return cls(file=file, frame=_arr(frame, m, -1, np.int64), energy=energy,
                   state=pick(state, energies.state, -1, np.int64),
                   section=pick(section, energies.section, 0, np.int64),
                   walker=pick(walker, energies.walker, -1, np.int64),
                   step=pick(step, energies.step, -1, np.int64),
                   time_ps=pick(time_ps, energies.time_ps, np.nan, np.float64),
                   index=_arr(index, m, -1, np.int64),
                   label=np.asarray(label if label is not None else [""] * m, dtype=str))

    def __len__(self):
        return len(self.file)

    def take(self, rows):
        rows = np.asarray(rows, dtype=np.int64)
        return FrameTable(**{k: getattr(self, k)[rows] for k in self.__dataclass_fields__})

    def resolve_index(self, n_frames_per_file):
        """Fill ``index`` = position in the chained reader of every frame."""
        offsets = np.concatenate([[0], np.cumsum(n_frames_per_file)[:-1]]).astype(np.int64)
        if np.any(self.file >= len(offsets)) or np.any(self.frame < 0):
            raise ValueError("frame table points at files or frames that do not exist")
        too_far = self.frame >= np.asarray(n_frames_per_file)[self.file]
        if np.any(too_far):
            i = int(np.flatnonzero(too_far)[0])
            raise ValueError(f"frame {self.frame[i]} of file {self.file[i] + 1} does not exist "
                             f"(the file has {n_frames_per_file[self.file[i]]} frames)")
        self.index = offsets[self.file] + self.frame


@dataclass
class RemdRun:
    kind: str                     # "T-REMD" | "H-REMD" | "MELD"
    engine: str                   # "amber", "meld", "gromacs", "generic", ...
    states: list[ThermoState]
    energies: EnergyTable
    frames: FrameTable
    energy_unit: str              # "kJ/mol" | "kcal/mol" | "kT" (already reduced)
    kB: float | None              # Boltzmann constant in energy_unit / K (None if reduced)
    energy_source: str            # where the energies came from, in words
    path: Path | None = None
    topology: Path | None = None
    trajectories: list[Path] = field(default_factory=list)
    reader: str | None = None     # None: MDAnalysis picks the reader; "meld": MELD Data/Blocks
    sections: list[Section] = field(default_factory=list)
    ramp_end: int | None = None   # MELD: first step at full restraint strength
    findings: list = field(default_factory=list)
    notes: list[str] = field(default_factory=list)
    details: dict = field(default_factory=dict)

    def __post_init__(self):
        if self.kind not in KINDS:
            raise ValueError(f"kind must be one of {KINDS}, not {self.kind!r}")
        if not self.sections:
            steps = self.energies.step[self.energies.step >= 0]
            first, stop = (int(steps.min()), int(steps.max()) + 1) if len(steps) else (0, 0)
            self.sections = [Section(0, first, stop, [s.index for s in self.states])]

    @property
    def temperatures(self):
        return np.array([np.nan if s.temperature_K is None else s.temperature_K
                         for s in self.states])

    def summary(self):
        """The "what I found" block."""
        n_with = int(np.sum(self.frames.energy >= 0))
        lines = [f"Run: {self.kind} ({self.engine})" + (f", {self.path}" if self.path else ""),
                 f"  energies : {len(self.energies)} samples, {self.energy_source} "
                 f"({self.energy_unit})",
                 f"  frames   : {len(self.frames)} with coordinates, {n_with} of them with an "
                 f"energy"]
        if self.topology:
            lines.append(f"  topology : {self.topology}")
        if self.trajectories:
            names = [Path(t).name for t in self.trajectories]
            shown = ", ".join(names[:4]) + (f", ... ({len(names)} files)" if len(names) > 4
                                            else "")
            lines.append(f"  coords   : {shown}")
        segments = self.details.get("segments") or []
        if len(segments) > 1:
            lines.append(f"  segments : {len(segments)}, one run continued in pieces (walker R = "
                         "line R of every groupfile)")
            for i, s in enumerate(segments):
                exch = ("exchanges {}-{}".format(*s["exchanges"]) if s["exchanges"]
                        else "no exchanges")
                span = f"{s['start_ps']:g}-{s['end_ps']:g} ps"
                lines.append(f"    {i + 1:3d}  {s['name']:8s} {span:18s} {s['groupfile']}, "
                             f"{s['remlog']} {exch} ({s['samples_used']} used), "
                             f"{s['frames']} frames" + (f", {s['program']}" if s["program"]
                                                        else ""))
        if self.kind != "MELD":
            lines.append(f"  states   : {len(self.states)}")
            for s in self.states:
                n = int(np.sum(self.energies.state == s.index))
                lines.append(f"    {s.index + 1:3d}  {s.describe():30s} {n:8d} samples")
        for note in self.notes:
            lines.append(f"  note: {note}")
        return "\n".join(lines)
