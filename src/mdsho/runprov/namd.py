"""NAMD runs: the log (``Info:`` lines: what ran), the config (what was asked; Tcl ``set``
variables substituted, nothing evaluated), the psf (water residues), CHARMM parameter files
(force field), DCD headers, and ``amber on`` runs (force field from the tleap files).

Read with mddbmeta (``read_log``, ``read_config``, ``read_psf``, ``read_dcd``). Added here: the
target pressure (``TARGET PRESSURE IS x BAR`` / ``langevinPistonTarget``), constant-area NPAT,
accelerated MD and colvars markers.
"""

from __future__ import annotations

import posixpath
import re

from ..units import to_amber
from .common import Files, clean, leap_evidence, num, water_from_residues
from .evidence import Confidence, Evidence, Facts
from .names import implicit
from .stages import Segment

H, M, L = Confidence.HIGH, Confidence.MEDIUM, Confidence.LOW
ON = {"on", "yes", "true", "1"}
_PRESSURE = re.compile(r"TARGET PRESSURE IS\s+([-\d.eE+]+)\s*BAR", re.I)
_CONFIG = re.compile(r"Info: Configuration file is\s+(\S+)")
_THERMO = [("LANGEVIN DYNAMICS ACTIVE", "Langevin", "LANGEVIN TEMPERATURE"),
           ("STOCHASTIC RESCALING ACTIVE", "stochastic velocity rescaling",
            "STOCHASTIC RESCALING TEMPERATURE"),
           ("LOWE-ANDERSEN DYNAMICS ACTIVE", "Lowe-Andersen", "LOWE-ANDERSEN TEMPERATURE"),
           ("TEMPERATURE COUPLING ACTIVE", "Berendsen", "TEMPERATURE COUPLING TEMP")]
_BARO = [("LANGEVIN PISTON PRESSURE CONTROL ACTIVE", "Langevin piston"),
         ("BERENDSEN PRESSURE COUPLING ACTIVE", "Berendsen"),
         ("MONTE CARLO PRESSURE CONTROL ACTIVE", "Monte Carlo")]
TEMP_PARAMS = {"langevintemp", "tcoupletemp", "rescaletemp", "reassigntemp",
               "stochrescaletemp", "loweandersentemp"}


def _on(v) -> bool:
    return str(v).strip().lower() in ON


def charmm_ff(names: list[str]) -> list[str]:
    from mddbmeta.engines.namd import CHARMM_PARAMS

    out = []
    for n in names:
        base = n.replace("\\", "/").rsplit("/", 1)[-1].lower()
        for key, label, _cls in CHARMM_PARAMS:
            if base.startswith(key) and label not in out:
                out.append(label)
                break
    return out


def collect(file_infos, inv) -> Facts:
    from mddbmeta.engines.namd.config import read_config
    from mddbmeta.engines.namd.log import read_log

    files = Files(file_infos)
    facts = Facts()
    claimed: set[str] = set()
    configs = {}
    for f in files.of("namdconf", engine="namd"):
        try:
            configs[f.rel] = read_config(f.path)
            facts.used.add(f.rel)
        except Exception as exc:
            facts.ignored[f.rel] = f"not a readable NAMD config: {exc}"
    segments = []
    amber_tops: set[str] = set()
    for f in files.of("namdlog", engine="namd"):
        try:
            log = read_log(f.path)
            facts.used.add(f.rel)
        except Exception as exc:
            facts.ignored[f.rel] = f"not a readable NAMD log: {exc}"
            continue
        text = f.path.read_text(errors="replace")
        m = _CONFIG.search(text)
        cfg_f = files.ref(f, posixpath.basename(m.group(1))) if m else None
        if cfg_f is None:
            stem = f.path.name.rsplit(".", 1)[0]
            cfg_f = next((files.rel[r] for r in configs if posixpath.dirname(r) ==
                          posixpath.dirname(f.rel) and files.rel[r].path.name.rsplit(".", 1)[0]
                          == stem), None)
        seg = Segment(name=f.rel, files=[f.rel])
        claimed.add(f.rel)
        cfg = configs.get(cfg_f.rel) if cfg_f is not None else None
        if cfg is not None:
            claimed.add(cfg_f.rel)
            seg.files.append(cfg_f.rel)
        _from_log(seg, facts, f, log, text)
        if cfg is not None:
            _from_config(seg, facts, cfg_f, cfg, files)
        _dcd(seg, facts, files, f, log, cfg_f, cfg)
        segments.append(seg)
    for rel, cfg in configs.items():
        if rel in claimed:
            continue
        seg = Segment(name=rel, files=[rel])
        _from_config(seg, facts, files.rel[rel], cfg, files)
        segments.append(seg)
    facts.segments = segments
    # force field: CHARMM parameter files (log or config) / AMBER prmtop through tleap files
    for cfg in configs.values():
        if _on(cfg.get("amber")) and cfg.get("parmfile"):
            amber_tops.add(posixpath.basename(cfg.get("parmfile")))
    if amber_tops:
        implicit_run = any(_on(c.get("gbis")) for c in configs.values())
        leap_evidence(files, amber_tops, facts, implicit=implicit_run)
        for p in files.of("prmtop"):
            if p.path.name in amber_tops and not implicit_run:
                from mddbmeta.engines.amber.prmtop import read_prmtop
                try:
                    top = read_prmtop(p.path)
                    facts.used.add(p.rel)
                    sizes, _ = top.residue_templates()
                    water_from_residues(top.residue_counts(), sizes, p.rel, facts)
                except Exception as exc:
                    facts.ignored[p.rel] = f"prmtop not readable: {exc}"
    from mddbmeta.engines.namd.files import read_psf
    params_text = " ".join(e.raw for e in facts.evidence if e.field == "force_field")
    for f in files.of("psf"):
        try:
            psf = read_psf(f.path)
            facts.used.add(f.rel)
        except Exception as exc:
            facts.ignored[f.rel] = f"psf not readable: {exc}"
            continue
        n = psf.residue_counts.get("TIP3", 0)
        if n:
            stream = "water" in params_text.lower()
            facts.add("water_model", "TIP3P (CHARMM)", f.rel, "residue name TIP3",
                      "inferred", M if stream else L,
                      raw=f"{n} TIP3 residues" + (" + water stream file" if stream else ""),
                      note="CHARMM's TIP3P (with Lennard-Jones on H)")
        else:
            water_from_residues(psf.residue_counts, psf.residue_atoms, f.rel, facts)
    for f in files.of("xsc", "namdbin", "namdvel", engine="namd"):
        facts.ignored.setdefault(f.rel, "restart file: not needed for provenance")
    for f in file_infos:
        if f.best and f.best.format == "pickle":
            facts.not_read[f.rel] = "Python pickle: never unpickled (loading can run code)"
        if f.best and f.best.format == "job_script" and re.search(
                r"\+replicas|replicaBarrier", f.path.read_text(errors="replace")):
            facts.flag("review", f"{f.rel}: NAMD multi-copy / replica exchange: not modelled, "
                                 "n_replicas and enhanced_sampling not extracted")
    return facts


def _from_log(seg: Segment, facts: Facts, f, log, text: str):
    rel = f.rel
    ev = seg.evidence

    def add(field, value, loc, raw="", note=""):
        ev.append(Evidence(field, value, rel, loc, "log", H, raw=raw, note=note))

    add("engine", "NAMD", "Info: NAMD", raw=f"NAMD {log.version}")
    if log.version:
        extra = [x for x in (log.platform, "CUDA" if log.gpu else "") if x]
        add("engine_version", str(log.version) + (f" ({', '.join(extra)})" if extra else ""),
            "Info: NAMD <version> for <platform>")
    dt = num(log.one("TIMESTEP"))
    dyn, mini = log.dynamics_steps, log.minimization_steps
    if dt:
        add("timestep", to_amber(dt, "fs"), "Info: TIMESTEP", f"{dt:g} fs")
    if not dyn:
        seg.stage = "minimization" if mini else "unknown"
        seg.stage_reason = "minimize only" if mini else "no run command in the log"
        return
    thermo, temp_key = None, None
    for flag, name, key in _THERMO:
        if flag in log.flags:
            thermo, temp_key = name, key
            break
    if thermo is None and log.one("VELOCITY REASSIGNMENT FREQ"):
        thermo, temp_key = "velocity reassignment", "VELOCITY REASSIGNMENT TEMP"
    changes = [(k.lower(), v) for k, v in log.parameter_changes if k.lower() in TEMP_PARAMS]
    ramp = len({v for _, v in changes}) > 1 or bool(log.one("VELOCITY REASSIGNMENT INCR"))
    if thermo:
        t = num(changes[-1][1]) if changes else num(log.one(temp_key))
        if t is not None and not ramp:
            add("temperature", clean(t), "TCL: Setting parameter (last)" if changes
                else f"Info: {temp_key}", f"{t:g} K")
        seg.detail("thermostat", f"{thermo} thermostat" + (
            f" (damping {log.one('LANGEVIN DAMPING COEFFICIENT IS')})"
            if log.one("LANGEVIN DAMPING COEFFICIENT IS") else ""), rel, "Info flags", H, "log")
        seg.setting("thermostat", thermo, rel, "Info flags", H, "log", thermo)
    baro = next((name for flag, name in _BARO if flag in log.flags), None)
    if baro:
        m = _PRESSURE.search(text)
        if m:
            add("pressure", clean(float(m.group(1))), "TARGET PRESSURE IS", m.group(0))
        seg.detail("barostat", f"{baro} barostat", rel, "Info flags", H, "log")
        seg.setting("barostat", baro, rel, "Info flags", H, "log", baro)
    if thermo is not None or baro is not None or "Info: LANGEVIN" in text:
        ens = ("NPT" if baro else "NVT") if thermo else ("NPH" if baro else "NVE")
        if baro and re.search(r"CONSTANT AREA|USE CONSTANT AREA", text):
            ens = "NPAT"
        add("ensemble", ens, "Info flags", f"thermostat={thermo}, barostat={baro}")
    freq = num(log.one("DCD FREQUENCY"))
    if freq and dt:
        add("frame_interval", to_amber(freq * dt, "fs"), "Info: DCD FREQUENCY",
            f"{freq:g} steps x {dt:g} fs")
    for p in log.all("PARAMETERS"):
        for label in charmm_ff([p]):
            facts.add("force_field", label, rel, "Info: PARAMETERS", "log", H, raw=p)
    if re.search(r"GBIS|GENERALIZED BORN IMPLICIT SOLVENT ACTIVE", text):
        add("water_model", implicit("GBIS (NAMD)"), "Info: GBIS")
    if "PARTICLE MESH EWALD (PME) ACTIVE" in text or "PME" in " ".join(log.flags):
        seg.detail("electrostatics", "PME" + (f", cutoff {log.one('CUTOFF')} A"
                                              if log.one("CUTOFF") else ""), rel, "Info: PME",
                   H, "log")
        seg.setting("electrostatics", "PME", rel, "Info: PME", H, "log", "PME ACTIVE")
        if num(log.one("CUTOFF")):
            seg.setting("nonbonded_cutoff", to_amber(num(log.one("CUTOFF")), "angstrom"), rel,
                        "Info: CUTOFF", H, "log", f"CUTOFF {log.one('CUTOFF')}")
    if re.search(r"ACCELERATED MD ACTIVE", text):
        add("sampling_method", "GaMD" if "GAUSSIAN" in text.upper() else "aMD",
            "ACCELERATED MD ACTIVE")
    # stage
    restr = "HARMONIC CONSTRAINTS ACTIVE" in log.flags
    if ramp:
        seg.stage, seg.stage_reason = "heating", "temperature changed during the run"
    elif restr:
        seg.stage, seg.stage_reason = "equilibration", "harmonic constraints"
    else:
        seg.stage, seg.stage_reason = "production", "unrestrained dynamics"
        if seg.name_hint() == "pre-production":
            seg.stage, seg.stage_reason = "equilibration", "file name"
    # achieved time
    first_ts = num(log.one("FIRST TIMESTEP")) or 0.0
    if dt:
        begin_step = first_ts + mini
        seg.begin_ps = clean(begin_step * dt / 1000.0)
        seg.interval_ps = (freq or 1) * dt / 1000.0
        if log.completed:
            steps, how = dyn, "TCL: Running for N steps (run completed)"
        elif log.last is not None:
            steps, how = log.last.step - begin_step, "last ENERGY step (run did not finish)"
        else:
            steps, how = None, ""
            seg.ran = False
        if steps is not None and steps > 0:
            seg.end_ps = clean(seg.begin_ps + steps * dt / 1000.0)
            seg.length.append(Evidence("length", to_amber(steps * dt, "fs"), rel, how, "log", H,
                                       raw=f"{steps:g} steps x {dt:g} fs"))
    if "+replicas" in text or "REPLICA" in " ".join(log.flags):
        seg.flag("review", f"{rel}: multi-copy NAMD run: replicas not modelled")


def _from_config(seg: Segment, facts: Facts, f, cfg, files: Files):
    rel = f.rel
    ev = seg.evidence

    def add(field, value, loc, raw="", note=""):
        if loc.lower() in cfg.unresolved:
            seg.flag("review", f"{rel}: {loc} needs Tcl evaluation ({cfg.get(loc)}); not used",
                     field)
            return
        ev.append(Evidence(field, value, rel, loc, "input", M, raw=raw, note=note))

    add("engine", "NAMD", "config keywords")
    fields = {"timestep": "timestep", "langevintemp": "temperature",
              "tcoupletemp": "temperature", "langevinpistontarget": "pressure",
              "berendsenpressuretarget": "pressure", "dcdfreq": "frame_interval"}
    for key in sorted(cfg.unresolved):
        seg.flag("review", f"{rel}: '{key}' needs Tcl evaluation (variables / [expr ...]); "
                           "not used", fields.get(key))
    dt = num(cfg.get("timestep"))
    if dt:
        add("timestep", to_amber(dt, "fs"), "timestep", f"timestep {cfg.get('timestep')} fs")
    dyn = sum(n for k, n in cfg.runs if k == "run")
    mini = sum(n for k, n in cfg.runs if k == "minimize")
    langevin = _on(cfg.get("langevin"))
    tcouple = _on(cfg.get("tcouple"))
    piston = _on(cfg.get("langevinpiston"))
    beren = _on(cfg.get("berendsenpressure"))
    mc = _on(cfg.get("montecarlopressure") or "")
    thermo = langevin or tcouple or bool(cfg.get("reassignfreq"))
    for key in ("langevintemp", "tcoupletemp"):
        t = num(cfg.get(key))
        if t is not None and (langevin if key == "langevintemp" else tcouple):
            add("temperature", clean(t), key, f"{key} {cfg.get(key)} K")
            break
        if cfg.get(key) is not None and t is None:
            add("temperature", None, key)
    target = cfg.get("langevinpistontarget") if piston else (
        cfg.get("berendsenpressuretarget") if beren else (
            cfg.get("montecarlopressuretarget") if mc else None))
    if target is not None:
        p = num(target)
        if p is not None:
            add("pressure", clean(p), "pressure target", f"{target} bar")
        else:
            add("pressure", None, "langevinpistontarget" if piston else "pressure target")
    if dyn:
        if cfg.get("langevin") is not None or cfg.get("langevinpiston") is not None:
            baro = piston or beren or mc
            ens = ("NPT" if baro else "NVT") if thermo else ("NPH" if baro else "NVE")
            if baro and _on(cfg.get("useconstantarea")):
                ens = "NPAT"
            add("ensemble", ens, "langevin / langevinPiston", f"langevin={cfg.get('langevin')}, "
                f"langevinPiston={cfg.get('langevinpiston')}")
        freq = num(cfg.get("dcdfreq"))
        if freq and dt:
            add("frame_interval", to_amber(freq * dt, "fs"), "dcdfreq",
                f"dcdfreq {cfg.get('dcdfreq')} x {dt:g} fs")
        if dt:
            seg.planned.append(Evidence("length", to_amber(dyn * dt, "fs"), rel, "run N steps",
                                        "computed", M, raw=f"{dyn} steps x {dt:g} fs"))
    if _on(cfg.get("gbis")):
        add("water_model", implicit("GBIS (NAMD)"), "GBIS")
    for p in cfg.parameters:
        for label in charmm_ff([p]):
            facts.add("force_field", label, rel, "parameters", "input", M, raw=p)
    if _on(cfg.get("amber")):
        seg.notes.append("amber on: force field from the prmtop (see the tleap files)")
    if _on(cfg.get("accelmd")):
        add("sampling_method", "GaMD" if _on(cfg.get("accelmdg")) else "aMD", "accelMD")
    if _on(cfg.get("colvars")):
        cv = files.ref(f, cfg.get("colvarsconfig")) if cfg.get("colvarsconfig") else None
        text = cv.path.read_text(errors="replace") if cv is not None else ""
        if re.search(r"^\s*metadynamics\b", text, re.M | re.I):
            add("sampling_method", "metadynamics (colvars)", "colvars / colvarsConfig")
            facts.used.add(cv.rel)
        else:
            seg.flag("review", f"{rel}: colvars module on" + (f" ({cv.rel})" if cv else "")
                     + "; check enhanced_sampling", "sampling_method")
    elif dyn and not _on(cfg.get("accelmd")):
        add("sampling_method", "none", "no accelMD / colvars")
    rb = cfg.get("rigidbonds")
    if rb and str(rb).lower() != "none":
        seg.detail("constraints", f"rigidBonds {rb}", rel, "rigidBonds", M, "input")
    if rb:
        # NAMD rigidBonds: 'all' = bonds to hydrogen, 'water' = only water rigid
        seg.setting("constraints", {"all": "h-bonds", "none": "none"}.get(
            str(rb).lower(), f"rigidBonds {rb}"), rel, "rigidBonds", M, "input", f"rigidBonds {rb}")
    if cfg.has_tcl_blocks:
        seg.flag("info", f"{rel}: Tcl blocks (loops / procs) not evaluated; the log is the "
                         "authority for what ran")
    if not seg.stage or seg.stage == "unknown":
        if not dyn:
            seg.stage, seg.stage_reason = ("minimization", "minimize only") if mini else \
                ("unknown", "no run command")
        elif _on(cfg.get("constraints")):
            seg.stage, seg.stage_reason = "equilibration", "constraints on"
        else:
            seg.stage, seg.stage_reason = "production", "unrestrained dynamics (config)"
            if seg.name_hint() == "pre-production":
                seg.stage, seg.stage_reason = "equilibration", "file name"


def _dcd(seg: Segment, facts: Facts, files: Files, logf, log, cfg_f, cfg):
    from mddbmeta.engines.namd.files import read_dcd

    names = log.all("DCD FILENAME") if log is not None else []
    if not names and cfg is not None:
        out = cfg.get("dcdfile") or ((cfg.get("outputname") or "") + ".dcd")
        names = [out]
    for name in names:
        tf = files.ref(logf, name) or (files.ref(cfg_f, name) if cfg_f is not None else None)
        if tf is None:
            continue
        try:
            d = read_dcd(tf.path)
            facts.used.add(tf.rel)
        except Exception as exc:
            facts.ignored[tf.rel] = f"DCD not readable: {exc}"
            continue
        seg.files.append(tf.rel)
        if d.timestep_fs and d.step_interval:
            seg.evidence.append(Evidence("frame_interval",
                                         clean(to_amber(d.step_interval * d.timestep_fs, "fs"), 6),
                                         tf.rel, "DCD header NSAVC x DELTA", "trajectory", H,
                                         raw=f"NSAVC={d.step_interval}, "
                                             f"DELTA={d.timestep_fs:.4g} fs"))
