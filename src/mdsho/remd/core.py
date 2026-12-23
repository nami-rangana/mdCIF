"""``reweight``: from a replica-exchange run to MBAR weights of its frames at one target state.

Steps (each printed when ``verbose``):

1. the run: what was found (engine, states, samples, frames);
2. the target: a reference temperature (T-REMD; asked for if not given), a sampled
   Hamiltonian (H-REMD; asked for), or MELD's alpha = 0 state at T(0);
3. the sections fitted: one for T-REMD / H-REMD; for MELD, the constant-alpha sections chosen
   (default: the last 2), never using steps inside the restraint RAMP (asked when a chosen
   section overlaps it);
4. per section: burn-in, MBAR (pymbar's own log shown), free energies, overlap, the frames'
   weights at the target, Kish ESS and statistical inefficiency g;
5. sections combined as a mixture, c_s proportional to ESS_s / g_s (variance-minimizing:
   each section's normalized weights estimate the same target distribution);
6. checks (see checks.py).
"""

import io
import sys
from importlib import metadata

import numpy as np

from . import checks, prompt
from . import mbar as mb
from .checks import THRESHOLDS, Finding, ReweightError
from .result import ReweightResult, SectionResult, fingerprint
from .run import RemdRun


class Log:
    """Prints (when verbose) and keeps every line for the saved log."""

    def __init__(self, verbose=True, out=None):
        self.verbose = verbose
        self.out = out
        self.lines = []

    def __call__(self, text=""):
        for line in str(text).splitlines() or [""]:
            self.lines.append(line)
            if self.verbose:
                print(line, file=self.out or sys.stdout, flush=True)

    @property
    def text(self):
        return "\n".join(self.lines)


# -- targets ----------------------------------------------------------------------------------
def _ladder_text(run):
    return "\n".join(f"  {s.index + 1:3d}  {s.describe()}" for s in run.states)


def _parse_temperature(text):
    try:
        t = float(str(text).lower().removesuffix("k").strip())
    except ValueError:
        raise ValueError("give a temperature in kelvin, e.g. 300") from None
    if not t > 0:
        raise ValueError("the temperature must be positive")
    return t


# reference temperature offered for T-REMD (_mdsho_simulation.temperature, MDShO 1.0)
DEFAULT_TEMPERATURE = 300.0


def choose_target(run, *, temperature=None, target_state=None, mode=None, assume_yes=False,
                  log=print):
    """The target as a dict: label, temperature_K, state (1-based or None), alpha."""
    if run.kind == "T-REMD":
        temps = run.temperatures
        if temperature is None:
            ladder = ", ".join(f"{t:.2f}" for t in temps)
            temperature = prompt.ask(
                "Reference temperature for the reweighted ensemble (K)",
                parse=_parse_temperature, default=f"{DEFAULT_TEMPERATURE:g}",
                flag="--temperature / temperature=", mode=mode, out=log, required=True,
                choices=f"Temperature ladder ({len(temps)} states, K): {ladder}")
        temperature = float(temperature)
        lo, hi = float(np.nanmin(temps)), float(np.nanmax(temps))
        finding = None
        if not lo - 1e-6 <= temperature <= hi + 1e-6:
            finding = Finding("RW009", "warning",
                              f"target {temperature:g} K is outside the sampled range "
                              f"{lo:g}-{hi:g} K",
                              "Reweighting outside the ladder extrapolates; expect few "
                              "effective frames.")
            log(str(finding))
            if not prompt.ask_yes("Reweight to it anyway?", mode=mode, assume_yes=assume_yes,
                                  out=log):
                checks.error("RW009", finding.message, "choose a temperature in the ladder")
        on_ladder = np.flatnonzero(np.isclose(temps, temperature, atol=1e-6))
        return {"label": f"{temperature:g} K", "temperature_K": temperature,
                "state": int(on_ladder[0]) + 1 if len(on_ladder) else None, "alpha": None,
                "finding": finding.to_dict() if finding else None}
    if run.kind == "H-REMD":
        if target_state is None:
            target_state = prompt.ask(
                "Target state (the Hamiltonian to reweight to)", parse=int, default="1",
                flag="--target-state / target_state=", mode=mode, out=log, required=True,
                choices=f"Sampled states:\n{_ladder_text(run)}")
        k = int(target_state)
        if not 1 <= k <= len(run.states):
            checks.error("RW009", f"target state {k} does not exist (1-{len(run.states)})")
        s = run.states[k - 1]
        return {"label": f"state {k} ({s.describe()})", "temperature_K": s.temperature_K,
                "state": k, "alpha": s.alpha, "finding": None}
    # MELD: the alpha = 0 state (coldest, full restraints) at T(0), the same in every section
    t0 = next((s.temperature_K for s in run.states if s.alpha is not None and s.alpha == 0.0),
              None)
    label = "alpha 0 (restrained ensemble)" + (f", {t0:g} K" if t0 is not None else "")
    return {"label": label, "temperature_K": t0, "state": None, "alpha": 0.0, "finding": None}


# -- sections and the RAMP --------------------------------------------------------------------
def _section_table(run, ramp_end):
    lines = ["  sec  steps            alpha range        states  RAMP"]
    for sec in run.sections:
        alphas = [run.states[k].alpha for k in sec.states if run.states[k].alpha is not None]
        arange = f"{min(alphas):.4f}-{max(alphas):.4f}" if alphas else "-"
        inside = max(0, min(sec.stop_step, ramp_end or 0) - sec.first_step)
        ramp = ("all" if inside >= sec.n_steps else f"{inside} steps" if inside else "")
        lines.append(f"  {sec.index + 1:3d}  {sec.first_step:7d}-{sec.stop_step - 1:<7d}  "
                     f"{arange:17s}  {len(sec.states):6d}  {ramp}")
    return "\n".join(lines)


def _parse_sections(text, n):
    t = str(text).strip().lower().replace(" ", "")
    if t.startswith("last"):
        k = int(t[4:] or 1)
        return list(range(max(0, n - k), n))
    try:
        picked = sorted({int(x) - 1 for x in t.split(",") if x})
    except ValueError:
        raise ValueError("give section numbers, e.g. 8,9 or last2") from None
    if not picked or picked[0] < 0 or picked[-1] >= n:
        raise ValueError(f"sections run from 1 to {n}")
    return picked


def _parse_dp(text):
    t = text.strip().lower()[:1]
    if t not in ("d", "p"):
        raise ValueError("answer d (drop the RAMP steps) or p (pick other sections)")
    return t


def choose_sections(run, *, sections=None, ramp_end=None, mode=None, assume_yes=False,
                    log=print):
    """[(section, first step used, steps dropped for the RAMP)] for the sections to fit."""
    n = len(run.sections)
    if run.kind != "MELD":
        return [(run.sections[0], run.sections[0].first_step, 0)]
    if ramp_end is None:
        ramp_end = run.ramp_end
    if ramp_end is None:
        ramp_end = prompt.ask(
            "First step at full restraint strength (end of the RAMP)", parse=int,
            flag="--ramp-end / ramp_end=", mode=mode, out=log,
            choices="The setup script's restraint ramp could not be read.")
    run.ramp_end = int(ramp_end)
    log(f"Sections (constant alpha ladder); the RAMP ends at step {run.ramp_end}:")
    log(_section_table(run, run.ramp_end))
    while True:
        if sections is None:
            picked = list(range(max(0, n - 2), n))
            log(f"Using the last {len(picked)} section(s): "
                f"{', '.join(str(i + 1) for i in picked)} (default; sections= / --sections "
                "to change)")
        elif isinstance(sections, str):
            picked = _parse_sections(sections, n)
        else:
            picked = _parse_sections(",".join(str(int(s)) for s in sections), n)
        chosen, retry = [], False
        for i in picked:
            sec = run.sections[i]
            inside = max(0, min(sec.stop_step, run.ramp_end) - sec.first_step)
            if not inside:
                chosen.append((sec, sec.first_step, 0))
                continue
            whole = inside >= sec.n_steps
            what = (f"Section {i + 1} (steps {sec.first_step}-{sec.stop_step - 1}) "
                    + ("lies entirely inside" if whole else
                       f"overlaps the RAMP for {inside} steps; the potential changes "
                       "during"))
            log(f"RW026: {what} the RAMP (restraints reach full strength at step "
                f"{run.ramp_end}). RAMP steps are never used.")
            if whole:
                if assume_yes or mode is False:
                    log(f"  section {i + 1} skipped")
                    continue
                answer = "p"
            elif assume_yes or mode is False:
                answer = "d"
            else:
                answer = prompt.ask(
                    f"Drop the RAMP steps of section {i + 1} and keep steps "
                    f"{run.ramp_end}-{sec.stop_step - 1} [d], or pick other sections [p]?",
                    parse=_parse_dp,
                    default="d", flag="--sections / sections=", mode=mode, out=log)
            if answer == "d":
                log(f"  section {i + 1}: steps before {run.ramp_end} dropped")
                chosen.append((sec, run.ramp_end, inside))
            else:
                retry = True
                break
        if retry:
            def valid(text):                    # re-asked until it names real sections
                _parse_sections(text, n)
                return text
            sections = prompt.ask("Sections to use (e.g. 8,9 or last2)", parse=valid,
                                  flag="--sections / sections=", mode=mode, out=log)
            continue
        if not chosen:
            checks.error("RW026", "no section is left outside the RAMP",
                         "pick sections after the RAMP (--sections), or check --ramp-end")
        return chosen


# -- energies ---------------------------------------------------------------------------------
def reduced_energies(run, rows, states):
    """(K, n) reduced energies of the samples ``rows`` in the global ``states``."""
    e = run.energies
    states = np.asarray(states, dtype=np.int64)
    if run.kind == "T-REMD":
        U = e.potential[rows] + (e.pv[rows] if e.pv is not None else 0.0)
        beta = 1.0 / (run.kB * run.temperatures[states])
        return beta[:, None] * U[None, :]
    u = e.reduced[np.ix_(rows, e.columns(states))].T
    if not np.all(np.isfinite(u)):
        bad = np.argwhere(~np.isfinite(u))[0]
        checks.error("RW001", f"sample {int(rows[bad[1]])} has no energy in state "
                     f"{int(states[bad[0]]) + 1}",
                     "every sample needs its reduced energy in every state of its section")
    return np.ascontiguousarray(u)


def target_energies(run, rows, target, section):
    """Reduced target energies u_t of the samples ``rows``."""
    e = run.energies
    if run.kind == "T-REMD":
        U = e.potential[rows] + (e.pv[rows] if e.pv is not None else 0.0)
        return U / (run.kB * target["temperature_K"])
    if run.kind == "H-REMD":
        return e.reduced[rows, e.columns([target["state"] - 1])[0]]
    zero = [k for k in section.states if run.states[k].alpha == 0.0]
    if not zero:
        checks.error("RW025", f"section {section.index + 1} has no state at alpha = 0, so the "
                     "target is not shared between sections",
                     "this is not a MELD ladder mdsho can reweight")
    return e.reduced[rows, e.columns([zero[0]])[0]]


def _own_reduced(run, rows):
    """Reduced energy of each sample in the state it was drawn from."""
    e = run.energies
    if run.kind == "T-REMD":
        U = e.potential[rows] + (e.pv[rows] if e.pv is not None else 0.0)
        return U / (run.kB * run.temperatures[e.state[rows]])
    return e.reduced[rows, e.columns(e.state[rows])]


def _burn_in(run, rows, first_step, burn_in, log):
    """Steps to drop at the start of a section (``burn_in``: int or "auto")."""
    if burn_in in (None, 0, "0"):
        return 0
    steps = run.energies.step[rows]
    if burn_in != "auto":
        return int(burn_in)
    if np.any(steps < 0):
        log("  burn-in 'auto' needs the step of every sample; none dropped")
        return 0
    uniq, inv = np.unique(steps, return_inverse=True)
    own = _own_reduced(run, rows)
    mean = np.bincount(inv, weights=own) / np.bincount(inv)
    t0 = mb.detect_equilibration(mean)
    return int(uniq[t0] - first_step) if t0 else 0


def _walker_series(run, rows, u_t):
    """u_t along each walker (time-ordered); along each state if walkers are unknown."""
    e = run.energies
    key = e.walker[rows]
    by = "walker"
    if np.any(key < 0):
        key, by = e.state[rows], "state"
    order = np.lexsort((e.step[rows], key))
    k, u = key[order], u_t[order]
    cuts = np.flatnonzero(np.diff(k)) + 1
    return np.split(u, cuts), by


# -- the reweighting --------------------------------------------------------------------------
def _fit_section(run, sec, first_step, ramp_dropped, target, burn_in, stride, log,
                 equilibration=None):
    e, f = run.energies, run.frames
    rows = np.flatnonzero((e.section == sec.index)
                          & ((e.step < 0) | (e.step >= first_step)))
    # pymbar's detect_equilibration, computed once: suggested, or applied with burn_in="auto"
    hint = (_burn_in(run, rows, first_step, "auto", log)
            if len(rows) and np.all(e.step[rows] >= 0) else None)
    burn = (hint if burn_in == "auto" and hint is not None
            else _burn_in(run, rows, first_step, burn_in, log))
    if burn_in in (None, 0, "0") and hint:
        log(f"  equilibration check (pymbar detect_equilibration): it would drop the first "
            f"{hint} steps of section {sec.index + 1}; burn_in='auto' / --burn-in auto "
            "applies that (not done by default: MBAR is consistent on correlated data)")
    if equilibration is not None:
        equilibration.append({"section": sec.index + 1, "first_step": int(first_step),
                              "suggested_burn_in": hint, "burn_in": int(burn)})
    if burn:
        rows = rows[e.step[rows] >= first_step + burn]
    if stride and stride > 1:
        steps = e.step[rows]
        keep = ((steps - first_step) % stride == 0) if np.all(steps >= 0) else \
            (np.arange(len(rows)) % stride == 0)
        rows = rows[keep]
    if len(rows) == 0:
        checks.error("RW001", f"section {sec.index + 1} has no energy samples left",
                     "check the burn-in, stride and RAMP settings")
    stop = int(e.step[rows].max()) + 1 if np.all(e.step[rows] >= 0) else sec.stop_step
    unit = run.details.get("step_name", "steps")
    log(f"Section {sec.index + 1}: {unit} {first_step + burn}-{stop - 1}"
        + (f" (burn-in {burn} steps)" if burn else "") + f", {len(rows)} energy samples")

    # states of the section with samples, identical states merged
    states = np.asarray(sec.states, dtype=np.int64)
    u_all = reduced_energies(run, rows, states)
    groups = mb.merge_identical_states(u_all)
    keep_states = np.array([g[0] for g in groups])
    local_of = np.empty(len(states), dtype=np.int64)
    for gi, g in enumerate(groups):
        local_of[g] = gi
    pos = {int(s): i for i, s in enumerate(states)}
    try:
        sampled = local_of[[pos[int(s)] for s in e.state[rows]]]
    except KeyError as exc:
        checks.error("RW003", f"a sample of section {sec.index + 1} comes from state "
                     f"{int(exc.args[0]) + 1}, which is not in that section")
    merged = [[int(states[j]) for j in g] for g in groups if len(g) > 1]
    if merged:
        log("  identical states merged (same energies on every sample): "
            + "; ".join("+".join(str(k + 1) for k in g) for g in merged))
    order = np.argsort(sampled, kind="stable")
    rows, sampled = rows[order], sampled[order]
    u_kn = np.ascontiguousarray(u_all[keep_states][:, order])
    N_k = np.bincount(sampled, minlength=len(groups))
    fit = mb.fit(u_kn, N_k, write=log, verbose=log.verbose)
    fit.states = states[keep_states]
    fit.groups = [[int(states[j]) for j in g] for g in groups]

    # weights of the frames of this section that have an energy among the fitted samples
    col = np.full(len(e), -1, dtype=np.int64)
    col[rows] = np.arange(len(rows))
    fr = np.flatnonzero((f.energy >= 0) & (f.section == sec.index))
    fr = fr[col[f.energy[fr]] >= 0]
    if len(fr) == 0:
        checks.error("RW001", f"no frame of section {sec.index + 1} has an energy",
                     "frames get weights only through their energy samples")
    cols = col[f.energy[fr]]
    u_t_rows = target_energies(run, rows, target, sec)
    log_w = mb.target_log_weights(u_kn[:, cols], u_t_rows[cols], fit.f_k, N_k)
    w = np.exp(log_w)
    ess = checks.kish(w)
    # g at the frames' own spacing: frames can be sparser than the energy samples (sander
    # writes energies every exchange, coordinates maybe every 20th)
    fseries, by = _walker_series(run, f.energy[fr], u_t_rows[cols])
    if any(len(x) >= 10 for x in fseries):
        g = mb.statistical_inefficiency(fseries)
    else:
        series, by = _walker_series(run, rows, u_t_rows)
        g = max(1.0, mb.statistical_inefficiency(series) * len(fr) / len(rows))
    mean = float(np.dot(w, u_t_rows[cols]))
    var = float(np.dot(w, (u_t_rows[cols] - mean) ** 2))
    err = float(np.sqrt(var / max(1.0, ess / g)))

    # report
    desc = [run.states[k].describe() for k in fit.states]
    temps = np.array([run.states[k].temperature_K or 0.0 for k in fit.states])
    alphas = np.array([run.states[k].alpha if run.states[k].alpha is not None else 0.0
                       for k in fit.states])
    ladder = np.lexsort((temps, alphas))
    neigh = checks.neighbour_overlaps(fit.overlap, ladder)
    log("  state                                  N_k        f_k (kT)")
    for i, k in enumerate(fit.states):
        log(f"  {k + 1:3d} {desc[i]:32s} {fit.N_k[i]:8d}  {fit.f_k[i]:12.4f} "
            f"+- {fit.df_k[i]:.4f}")
    log(f"  overlap: spectral gap {fit.overlap_scalar:.4f}, smallest neighbour overlap "
        f"{neigh.min() if len(neigh) else 1.0:.4f}")
    log(f"  frames weighted: {len(fr)}, Kish ESS {ess:.1f}, g {g:.2f} (along each {by}), "
        f"effective frames {ess / g:.1f}")
    found = checks.overlap_findings(neigh, [desc[i] for i in ladder])
    found += checks.weight_findings(w, ess / g, f"section {sec.index + 1}")
    if fit.residual > THRESHOLDS["mbar_residual"]:
        found.append(Finding("RW038", "error",
                             f"MBAR is not self-consistent in section {sec.index + 1} "
                             f"(residual {fit.residual:.2e})",
                             "the solver did not converge; check the energies and units"))
    res = SectionResult(index=sec.index, first_step=first_step + burn, stop_step=stop,
                        burn_in=burn, ramp_dropped=ramp_dropped,
                        states=[int(k) for k in fit.states], groups=fit.groups,
                        N_k=[int(x) for x in fit.N_k], f_k=[float(x) for x in fit.f_k],
                        df_k=[float(x) for x in fit.df_k],
                        overlap_scalar=fit.overlap_scalar,
                        neighbour_overlap=[float(x) for x in neigh], n_samples=len(rows),
                        n_frames=len(fr), ess=ess, g=g, coefficient=1.0, target_mean=mean,
                        target_mean_err=err, residual=fit.residual, overlap=fit.overlap)
    return res, fr, w, found


def _versions():
    out = {}
    for dist in ("mdsho", "pymbar", "numpy", "scipy"):
        try:
            out[dist] = metadata.version(dist)
        except metadata.PackageNotFoundError:
            pass
    return out


def reweight(run, *, temperature=None, target_state=None, sections=None, ramp_end=None,
             burn_in=None, stride=1, assume_yes=False, prompt_mode=None, verbose=True,
             out=None, n_jobs=None, **open_kw) -> ReweightResult:
    """MBAR weights of the frames of ``run`` (a ``RemdRun`` or a run directory/file).

    - ``temperature``: T-REMD reference temperature in K (asked for if None);
    - ``target_state``: H-REMD target, 1-based (asked for if None);
    - ``sections``: MELD sections to fit, 1-based list or "last2" (default: the last 2);
      ``ramp_end``: first step at full restraint strength (default: from the setup script);
    - ``burn_in``: steps dropped at the start of each section, or "auto" (pymbar's
      detect_equilibration, whose suggestion is printed either way; default 0);
      ``stride``: use every n-th step;
    - ``assume_yes``: accept defaults and warnings without asking; ``prompt_mode``: None asks
      when there is a terminal or a notebook, True always, False never;
    - ``verbose``: print every step, including pymbar's solver log (kept in ``result.log``);
    - ``n_jobs``: worker processes reading the run when ``run`` is a path (see
      :func:`mdsho.remd.open_run`).
    """
    log = Log(verbose, out)
    if not isinstance(run, RemdRun):
        from . import open_run
        run = open_run(run, log=log, n_jobs=n_jobs, **open_kw)
    mode = False if assume_yes else prompt_mode
    log(run.summary())
    findings = list(run.findings)
    try:
        target = choose_target(run, temperature=temperature, target_state=target_state,
                               mode=mode, assume_yes=assume_yes, log=log)
        accepted = target.pop("finding", None)
        if accepted:
            findings.append(Finding(**{**accepted, "advice": "accepted when asked"}))
        log(f"Target: {target['label']}")
        chosen = choose_sections(run, sections=sections, ramp_end=ramp_end, mode=mode,
                                 assume_yes=assume_yes, log=log)
        if burn_in is None:
            burn_in = 0
        fits, equilibration = [], []
        for sec, first, dropped in chosen:
            fits.append(_fit_section(run, sec, first, dropped, target, burn_in, stride, log,
                                     equilibration))
    except ReweightError as exc:
        exc.findings = findings + exc.findings[-1:]
        raise
    for _, _, _, found in fits:
        findings.extend(found)
    errors = [f for f in findings if f.severity == "error"]
    if errors:
        raise ReweightError(errors[0], [f for f in findings if f is not errors[0]])

    # combine the sections: c_s proportional to ESS_s / g_s
    eff = np.array([r.ess / r.g for r, _, _, _ in fits])
    coeff = eff / eff.sum()
    frames, weights = [], []
    for c, (r, fr, w, _) in zip(coeff, fits, strict=True):
        r.coefficient = float(c)
        frames.append(fr)
        weights.append(c * w)
    frames = np.concatenate(frames)
    weights = np.concatenate(weights)
    order = np.argsort(frames, kind="stable")
    frames, weights = frames[order], weights[order]
    weights /= weights.sum()
    if len(fits) > 1:
        log("Sections combined, share of the weight c_s = (ESS/g)_s / sum (ESS/g): "
            + ", ".join(f"section {r.index + 1}: {r.coefficient:.3f}" for r, *_ in fits))
        means = np.array([r.target_mean for r, *_ in fits])
        errs = np.array([r.target_mean_err for r, *_ in fits])
        for i in range(len(fits)):
            for j in range(i + 1, len(fits)):
                sig = np.hypot(errs[i], errs[j])
                if sig > 0 and abs(means[i] - means[j]) > THRESHOLDS["sections_sigma"] * sig:
                    findings.append(Finding(
                        "RW039", "warning",
                        f"sections {fits[i][0].index + 1} and {fits[j][0].index + 1} disagree "
                        f"on the target's mean reduced energy ({means[i]:.2f} vs "
                        f"{means[j]:.2f} kT, > {THRESHOLDS['sections_sigma']:g} sigma)",
                        "the run may not be converged across the adaptation; compare the "
                        "sections' cluster populations, or use only the last section"))
        findings += checks.weight_findings(weights, sum(eff), "all sections")
    table = run.frames.take(frames)
    if np.all(table.label == ""):
        table.label = np.array([_frame_label(run, table, i) for i in range(len(table))])
    walker_steps, walker_states = walker_history(run)
    result = ReweightResult(
        kind=run.kind, engine=run.engine, target=target, states=run.states, frames=table,
        weights=weights, sections=[r for r, *_ in fits], energy_source=run.energy_source,
        energy_unit=run.energy_unit, kB=run.kB,
        topology=str(run.topology) if run.topology else None,
        trajectories=[str(t) for t in run.trajectories], reader=run.reader,
        run_path=str(run.path) if run.path else None, ramp_end=run.ramp_end,
        findings=findings, log="", walker_steps=walker_steps, walker_states=walker_states,
        meta={"versions": _versions(),
              "fingerprints": fingerprint([run.topology, *run.trajectories]),
              "burn_in": burn_in, "stride": stride, "details": run.details,
              # every section of the run (fitted or not): [first step, stop step]
              "run_sections": [[int(s.first_step), int(s.stop_step)] for s in run.sections],
              # per fitted section: detect_equilibration's burn-in (steps) and the one applied
              "equilibration": equilibration})
    log("")
    log(result.report())
    result.log = log.text
    return result


def walker_history(run):
    """(steps, states): ``states[w, i]`` = the state (index into ``run.states``; for T-REMD
    the temperature rung, 0 = coldest) of walker w at ``steps[i]``, -1 = no record, over every
    energy sample of the run (fitted or not). (None, None) when walkers or steps are unknown."""
    e = run.energies
    ok = (e.walker >= 0) & (e.step >= 0)
    if not np.any(ok):
        return None, None
    steps, col = np.unique(e.step[ok], return_inverse=True)
    states = np.full((int(e.walker[ok].max()) + 1, len(steps)), -1, dtype=np.int16)
    states[e.walker[ok], col] = e.state[ok]
    return steps, states


def _frame_label(run, table, i):
    s = run.states[table.state[i]] if table.state[i] >= 0 else None
    text = f"state {table.state[i] + 1} ({s.describe()})" if s else "frame"
    if table.step[i] >= 0:
        text += f", {'step' if run.kind == 'MELD' else 'exchange'} {table.step[i]}"
    if table.walker[i] >= 0:
        text += f", replica {table.walker[i] + 1}"
    return text


def capture(fn, *args, **kw):
    """Run ``fn`` with stdout captured; returns (result, text). Handy in tests."""
    buf = io.StringIO()
    kw.setdefault("out", buf)
    return fn(*args, **kw), buf.getvalue()
