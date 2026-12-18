"""MELD (OpenMM) runs: the setup script (read with ``ast``, never executed), ``Logs/remd_*.log``
/ ``remd.log`` and the ``Data/Blocks/block_*.nc`` data store. ``Data/*.dat`` are pickles and are
never loaded, so settings stored only there stay unknown.

Read with mddbmeta (``read_setup``, ``read_remd_log``, ``read_alpha_history``). The pmemd MELD
port (``-rem 6``) is an AMBER run and handled in :mod:`.amber`.
"""

from __future__ import annotations

from ..units import to_amber
from .common import Files, clean, num
from .evidence import Confidence, Evidence, Facts
from .names import MELD_GB, MELD_SAMPLING, implicit, short_ff
from .stages import Segment

H, M, L = Confidence.HIGH, Confidence.MEDIUM, Confidence.LOW


def collect(file_infos, inv) -> Facts:
    from mddbmeta.engines.amber.leaplog import classify_leaprc
    from mddbmeta.engines.meld.files import (
        MELD_FORCEFIELDS,
        MELD_TIMESTEP_FS,
        read_remd_log,
        read_setup,
    )

    files = Files(file_infos)
    facts = Facts()
    for f in file_infos:
        if f.best and f.best.format == "pickle":
            facts.not_read[f.rel] = "Python pickle: never unpickled (loading can run code)"
    logs = []
    for f in files.of("remd_log", engine="meld"):
        try:
            logs.append((f, read_remd_log(f.path)))
            facts.used.add(f.rel)
        except Exception as exc:
            facts.ignored[f.rel] = f"MELD log not readable: {exc}"
    leader = next(((f, lg) for f, lg in logs if lg.role == "leader"), logs[0] if logs else None)
    blocks = [f for f in files.of("meld_block", engine="meld")]
    alpha = None
    if blocks:
        try:
            from mddbmeta.engines.meld.files import read_alpha_history
            alpha = read_alpha_history([b.path for b in blocks])
            facts.used |= {b.rel for b in blocks}
        except Exception as exc:  # netCDF4 missing, or an unreadable store
            for b in blocks:
                facts.ignored[b.rel] = f"data store not read: {exc}"
    segments = []
    for f in files.of("meld_setup", engine="meld"):
        try:
            s = read_setup(f.path)
            facts.used.add(f.rel)
        except Exception as exc:
            facts.ignored[f.rel] = f"setup script not readable (syntax?): {exc}"
            continue
        rel = f.rel
        seg = Segment(name=rel, files=[rel], stage="production",
                      stage_reason="MELD replica exchange run")
        ev = seg.evidence

        def add(field, value, loc, raw="", conf=M, method="input", note="", rel=rel, ev=ev):
            ev.append(Evidence(field, value, rel, loc, method, conf, raw=raw, note=note))

        add("engine", "MELD", "import meld")
        add("sampling_method", MELD_SAMPLING, "LeaderReplicaExchangeRunner / temperature scaler")
        if s.n_replicas:
            add("num_replicas", s.n_replicas, "N_REPLICAS / LeaderReplicaExchangeRunner",
                raw=str(s.n_replicas))
            seg.replicas = s.n_replicas
        o = s.options
        # force field
        if s.builder == "amber":
            ff, stated = s.forcefield
            if stated and ff:
                leaprc = MELD_FORCEFIELDS.get(str(ff).lower(), f"leaprc.{ff}")
                kind = classify_leaprc(leaprc)
                add("force_field", short_ff(kind[1]) if kind else str(ff),
                    "AmberOptions(forcefield=)", raw=f"forcefield={ff!r} ({leaprc})")
            else:
                seg.notes.append("forcefield not stated in AmberOptions: MELD's default "
                                 "(ff14sbside in MELD 0.6.1) is not assumed")
        elif s.builder == "grappa":
            add("force_field", "Grappa" + (f" ({o['grappa_model_tag']})"
                                           if o.get("grappa_model_tag") else ""),
                "GrappaOptions", raw=str(o))
        # solvent
        if s.explicit_solvent:
            w = o.get("solvent_forcefield")
            if w:
                add("water_model", str(w).upper().replace("TIP3PFB", "TIP3P-FB"),
                    "solvent_forcefield", raw=f"solvent_forcefield={w!r}")
            else:
                seg.notes.append("explicit solvent without solvent_forcefield: MELD's default "
                                 "(tip3p) not assumed")
        elif s.builder == "amber":
            model, stated = s.implicit_solvent_model
            if stated and model:
                add("water_model", implicit(MELD_GB.get(str(model).lower(), str(model)),
                                            f"implicit_solvent_model={model}"),
                    "implicit_solvent_model")
            elif stated and model is None:
                add("water_model", "none (vacuum)", "implicit_solvent_model")
            else:
                seg.notes.append("implicit_solvent_model not stated: MELD's default (gbNeck2) "
                                 "not assumed")
        # timestep: MELD's builder maps these flags to fixed timesteps
        dt_fs = None
        if o.get("use_big_timestep") is True:
            dt_fs, why = MELD_TIMESTEP_FS["big"], "use_big_timestep=True"
        elif o.get("use_bigger_timestep") is True:
            dt_fs, why = MELD_TIMESTEP_FS["bigger"], "use_bigger_timestep=True"
        elif "use_big_timestep" in o or "use_bigger_timestep" in o:
            dt_fs, why = MELD_TIMESTEP_FS["default"], "use_big(ger)_timestep=False"
        if dt_fs:
            add("timestep", to_amber(dt_fs, "fs"), why, raw=why, method="computed",
                note="MELD's builders: 2.0 fs, 3.5 fs (use_big_timestep), 4.5 fs "
                     "(use_bigger_timestep)")
        else:
            seg.notes.append("use_big_timestep / use_bigger_timestep not stated: timestep left "
                             "empty (MELD's default would be 2 fs)")
        # temperature scaler -> ladder or one temperature
        sc = s.temperature_scaler
        if sc and sc.get("kind") == "constant" and sc.get("temperature"):
            add("temperature", clean(sc["temperature"]), "ConstantTemperatureScaler")
        elif sc and sc.get("t_min") and sc.get("t_max") and sc["t_min"] != sc["t_max"]:
            from mddbmeta.engines.meld.files import temperature_of
            n = s.n_replicas or (alpha.n_replicas if alpha else None)
            if alpha is not None:
                temps = [temperature_of(sc, a) for a in alpha.last]
                src = "alphas of the last stored frame"
            elif n:
                temps = [temperature_of(sc, i / (n - 1)) for i in range(n)] if n > 1 else []
                src = "initial alphas i/(N-1)"
            else:
                temps, src = [sc["t_min"], sc["t_max"]], "scaler range"
            seg.ladder = [t for t in temps if t is not None]
            seg.detail("ladder", f"temperature ladder {sc['t_min']:g}-{sc['t_max']:g} K "
                                 f"({sc['kind']} scaler, alpha {sc['alpha_min']:g}-"
                                 f"{sc['alpha_max']:g}; {src})", rel, "TemperatureScaler", M)
            seg.flag("review", f"MELD temperature ladder {sc['t_min']:g}-{sc['t_max']:g} K: "
                               "temperature is left empty; it depends on the replica you "
                               "analyse or on reweighting", "temperature")
        # pressure / ensemble (MELD integrates with a Langevin integrator)
        coupling = o.get("enable_pressure_coupling") is True
        if coupling:
            p = num(o.get("pressure"))
            if p is None and hasattr(o.get("pressure"), "value"):
                p = o["pressure"].value
            if p is not None:
                add("pressure", clean(p), "pressure", raw=str(o.get("pressure")))
            else:
                seg.notes.append("pressure coupling on, pressure not stated (default not "
                                 "assumed)")
        if s.builder:
            add("ensemble", "NPT" if coupling else "NVT", "enable_pressure_coupling",
                raw=f"enable_pressure_coupling={o.get('enable_pressure_coupling')}",
                method="computed", note="MELD integrates with a Langevin thermostat")
        steps_per = s.timesteps
        if steps_per and dt_fs:
            add("frame_interval", clean(steps_per * dt_fs / 1000.0),
                "RunOptions(timesteps=)", raw=f"{steps_per} steps x {dt_fs:g} fs",
                method="computed", note="one stored frame per exchange step")
            seg.interval_ps = steps_per * dt_fs / 1000.0
            if s.n_steps:
                seg.planned.append(Evidence("length", to_amber(s.n_steps * steps_per * dt_fs, "fs"),
                                            rel, "N_STEPS x timesteps x dt", "computed", M,
                                            raw=f"{s.n_steps} x {steps_per} x {dt_fs:g} fs"))
        if s.adaptor:
            seg.detail("adapt", f"ladder adaptor {s.adaptor}", rel, s.adaptor, M)
        seg.detail("integrator", "MELD on OpenMM, Langevin integrator", rel, "import meld", M)
        seg.setting("thermostat", "Langevin", rel, "import meld", M, "input",
                    "MELD runs a Langevin integrator")
        if s.block_size:
            seg.detail("other", f"data store blocks of {s.block_size} steps", rel, "BLOCK_SIZE",
                       M)
        segments.append(seg)
        # achieved: the leader log's last exchange step
        if leader is not None and steps_per and dt_fs:
            lf, lg = leader
            done = lg.finished_steps or lg.last_step
            if done:
                seg.length.append(Evidence(
                    "length", to_amber(done * steps_per * dt_fs, "fs"), lf.rel,
                    "Finished N steps" if lg.finished_steps else "Running replica exchange step",
                    "computed", M, raw=f"{done} steps x {steps_per} x {dt_fs:g} fs",
                    note="steps from the log (high); MD steps per exchange and dt from the "
                         "setup script (medium)"))
                seg.begin_ps, seg.end_ps = 0.0, done * steps_per * dt_fs / 1000.0
        if alpha is not None and s.n_replicas and alpha.n_replicas != s.n_replicas:
            seg.flag("review", f"setup says {s.n_replicas} replicas, the data store holds "
                               f"{alpha.n_replicas}", "num_replicas")
    for f, lg in logs:
        if lg.meld_version:
            facts.add("engine_version", str(lg.meld_version), f.rel, "Meld version is", "log", H)
        if lg.openmm_meld_version:
            facts.detail("meld_version", f"OpenMM_Meld plugin {lg.openmm_meld_version}", f.rel,
                         "OpenMM_Meld version is", H, "log")
        if lg.platform:
            facts.detail("other", f"OpenMM {lg.platform} platform", f.rel, "Using ... platform",
                         H, "log")
    if alpha is not None:
        facts.add("num_replicas", alpha.n_replicas, blocks[0].rel, "alphas dimension",
                  "trajectory", H, raw=f"{alpha.n_frames} stored frames in {alpha.blocks} "
                                       "block(s)")
    facts.segments = segments
    return facts
