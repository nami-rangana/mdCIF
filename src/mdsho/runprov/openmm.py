"""OpenMM runs: the Python run script (read with ``ast``, never executed), StateDataReporter
CSV logs, serialized System / Integrator / State XML and DCD headers.

Read with mddbmeta (``read_script``, ``read_state_log``, ``read_xml_state``, ``read_dcd``).
Added here: barostat pressure (script value, or the serialized System's barostat), enhanced
sampling markers, and the mapping onto the mdsho fields. A script is what was asked (medium);
the CSV log and serialized XML are written by OpenMM (high).
"""

from __future__ import annotations

import ast
import posixpath
import re

from ..units import to_amber
from .common import Files, clean, leap_evidence, num
from .evidence import Confidence, Evidence, Facts
from .names import OPENMM_IMPLICIT, implicit, short_ff
from .stages import Segment

H, M, L = Confidence.HIGH, Confidence.MEDIUM, Confidence.LOW
THERMOSTATTED = ("Langevin", "Brownian", "NoseHoover", "DrudeLangevin", "DrudeNoseHoover")
_MARKERS = [("Metadynamics", "metadynamics (openmm.app.Metadynamics)"),
            ("AMDIntegrator", "aMD"), ("AMDForceGroupIntegrator", "aMD"),
            ("DualAMDIntegrator", "aMD")]
_FLAG_MARKERS = [("PlumedForce", "PLUMED force (openmmplumed): method in its script"),
                 ("CustomCVForce", "custom collective-variable force: check for biasing"),
                 ("ReplicaExchangeSampler", "openmmtools replica exchange: not modelled"),
                 ("ParallelTemperingSampler", "openmmtools parallel tempering: not modelled"),
                 ("SAMSSampler", "openmmtools SAMS: not modelled")]


def _q(v, dim: str) -> float | None:
    from mddbmeta.engines.openmm.script import Quantity
    if isinstance(v, Quantity):
        return v.value if v.dimension == dim else None
    return num(v)


def _call_lines(path) -> dict[str, list[tuple[int, str]]]:
    """Call name -> [(line, source text)], for the report's locators (ast only)."""
    out: dict[str, list[tuple[int, str]]] = {}
    try:
        tree = ast.parse(path.read_text(errors="replace"))
    except SyntaxError:
        return out
    for node in ast.walk(tree):
        if isinstance(node, ast.Call):
            f = node.func
            name = f.attr if isinstance(f, ast.Attribute) else getattr(f, "id", None)
            if name:
                out.setdefault(name, []).append((node.lineno, ast.unparse(node)[:120]))
    return out


def collect(file_infos, inv) -> Facts:
    from mddbmeta.engines.openmm.files import read_state_log, read_xml_state
    from mddbmeta.engines.openmm.script import read_script

    files = Files(file_infos)
    facts = Facts()
    claimed: set[str] = set()
    xml = {}
    for f in files.of("openmm_xml", engine="openmm"):
        try:
            xml[f.rel] = read_xml_state(f.path)
            facts.used.add(f.rel)
        except Exception as exc:
            facts.ignored[f.rel] = f"serialized XML not readable: {exc}"
    segments = []
    run_tops: set[str] = set()
    for f in files.of("openmm_script", engine="openmm"):
        try:
            info = read_script(f.path)
            facts.used.add(f.rel)
        except Exception as exc:
            facts.ignored[f.rel] = f"script not readable (syntax?): {exc}"
            continue
        lines = _call_lines(f.path)
        seg = _script_segment(files, facts, f, info, lines, claimed)
        for fmt, t in info.topology:
            if fmt == "prmtop":
                run_tops.add(posixpath.basename(t.text))
        # StateDataReporter logs written by this script
        for s in info.segments:
            if s.log is None:
                continue
            for lf in files.of("statelog"):
                rel_to = posixpath.relpath(lf.rel, posixpath.dirname(f.rel) or ".")
                if s.log.match(rel_to) is None and s.log.match(lf.path.name) is None:
                    continue
                try:
                    sl = read_state_log(lf.path)
                    facts.used.add(lf.rel)
                except Exception as exc:
                    facts.ignored[lf.rel] = f"CSV log not readable: {exc}"
                    continue
                claimed.add(lf.rel)
                seg.files.append(lf.rel)
                _state_log(seg, lf.rel, sl, s.report_interval)
        segments.append(seg)
    # CSV logs no script claimed: their own segments
    for lf in files.of("statelog"):
        if lf.rel in claimed:
            continue
        try:
            sl = read_state_log(lf.path)
            facts.used.add(lf.rel)
        except Exception as exc:
            facts.ignored[lf.rel] = f"CSV log not readable: {exc}"
            continue
        seg = Segment(name=lf.rel, files=[lf.rel], stage="unknown",
                      stage_reason="StateDataReporter log without its script")
        _state_log(seg, lf.rel, sl, sl.report_interval)
        segments.append(seg)
    facts.segments = segments
    # serialized objects: written by OpenMM, so high confidence (global: they are not linked
    # to a particular script)
    for rel, x in xml.items():
        if x.version:
            facts.add("engine_version", str(x.version), rel, f"<{x.kind} openmmVersion>", "log",
                      H)
            facts.add("engine", "OpenMM", rel, f"<{x.kind}>", "log", H)
        if x.kind == "Integrator":
            it = x.integrator
            dt = num(it.get("stepSize"))
            if dt:
                facts.add("timestep", to_amber(dt, "ps"), rel, "Integrator stepSize", "log", H,
                          raw=f"stepSize={it.get('stepSize')} ps")
            t = num(it.get("temperature"))
            if t is not None and str(it.get("type", "")).startswith(THERMOSTATTED):
                facts.add("temperature", clean(t), rel, "Integrator temperature", "log", H,
                          raw=f"{it.get('type')} temperature={it.get('temperature')} K")
        if x.kind == "System":
            for force in x.forces:
                ftype = force.get("type", "")
                if "Barostat" in ftype:
                    p = num(force.get("pressure") or force.get("defaultPressure"))
                    if p is not None and ftype == "MonteCarloBarostat":
                        facts.add("pressure", clean(p), rel, f"<Force {ftype}> pressure",
                                  "log", H, raw=f"pressure={p:g} bar")
                    if ftype == "MonteCarloBarostat":
                        facts.add("ensemble", "NPT", rel, f"<Force {ftype}>", "log", H)
                    elif ftype == "MonteCarloMembraneBarostat":
                        facts.flag("review", f"{rel}: membrane barostat (NPT, NPAT or NPgammaT "
                                             "depending on its modes): ensemble not set",
                                   "ensemble")
                if ftype == "AndersenThermostat":
                    t = num(force.get("temperature") or force.get("defaultTemperature"))
                    if t is not None:
                        facts.add("temperature", clean(t), rel, "<Force AndersenThermostat>",
                                  "log", H)
    if run_tops:
        leap_evidence(files, run_tops, facts, implicit=False)
    for f in files.of("dcd", "xtc"):
        if f.rel not in claimed:
            facts.ignored.setdefault(f.rel, "trajectory not written by a reporter of the "
                                            "scripts read")
    for f in files.of("openmm_chk", engine="openmm"):
        facts.not_read[f.rel] = "binary checkpoint: not read"
    for f in file_infos:
        if f.best and f.best.format == "pickle":
            facts.not_read[f.rel] = "Python pickle: never unpickled (loading can run code)"
    return facts


def _script_segment(files: Files, facts: Facts, f, info, lines, claimed) -> Segment:
    rel = f.rel
    seg = Segment(name=rel, files=[rel])
    ev = seg.evidence

    def loc(name):
        return f"{name} (line {lines[name][0][0]})" if name in lines else name

    def raw(name):
        return lines[name][0][1] if name in lines else ""

    def add(field, value, name, note=""):
        ev.append(Evidence(field, value, rel, loc(name), "input", M, raw=raw(name), note=note))

    claimed.add(rel)
    add("engine", "OpenMM", "Simulation" if "Simulation" in lines else "createSystem")
    # force field files
    from mddbmeta.engines.openmm import classify_forcefield_files
    ffs, waters = classify_forcefield_files(info.force_fields)
    for ff in ffs:
        add("force_field", short_ff(ff), "ForceField")
    imp = [n for n in info.force_fields if n.lower().startswith("implicit/")]
    for n in imp:
        stem = n.lower().removeprefix("implicit/").removesuffix(".xml")
        add("water_model", implicit(OPENMM_IMPLICIT.get(stem, stem), n), "ForceField")
    if not imp:
        for w in waters:
            add("water_model", w, "ForceField")
    if info.charmm_parameters:
        from .namd import charmm_ff
        for label in charmm_ff(info.charmm_parameters):
            add("force_field", label, "CharmmParameterSet")
    for g in info.template_generators:
        add("force_field", g, "TemplateGenerator", note="small-molecule parameters")
    opts = info.system_options
    if opts.get("implicitSolvent"):
        model = str(opts["implicitSolvent"]).lower()
        add("water_model", implicit(OPENMM_IMPLICIT.get(model, model),
                                    f"implicitSolvent={opts['implicitSolvent']}"), "createSystem")
    # integrator / barostat: the last ones created before the steps
    integ = next((e.data for e in reversed(info.events) if e.kind == "integrator"), None)
    baro = next((e.data for e in reversed(info.events) if e.kind == "barostat"), None)
    thermo = next((e.data for e in reversed(info.events) if e.kind == "thermostat"), None)
    dt = None
    if integ:
        itype = integ.get("type", "")
        dt = _q(integ.get("dt"), "time")
        if dt:
            add("timestep", to_amber(dt, "ps"), itype)
        t = _q(integ.get("temperature"), "temperature")
        if t is not None and itype.startswith(THERMOSTATTED):
            add("temperature", clean(t), itype)
        elif thermo and _q(thermo.get("temperature"), "temperature") is not None:
            add("temperature", clean(_q(thermo["temperature"], "temperature")),
                "AndersenThermostat")
        thermo_on = itype.startswith(THERMOSTATTED) or thermo is not None
        if baro and baro.get("type") == "MonteCarloMembraneBarostat":
            seg.flag("review", f"{rel}: membrane barostat: ensemble left empty", "ensemble")
        elif thermo_on or itype.startswith(("Verlet", "VariableVerlet")):
            ens = ("NPT" if baro else "NVT") if thermo_on else ("NPH" if baro else "NVE")
            add("ensemble", ens, itype)
        fr = integ.get("friction") or integ.get("collision")
        frv = getattr(fr, "value", None)
        seg.detail("integrator", f"{itype}" + (f" (friction {frv:g} ps^-1)" if frv else ""),
                   rel, loc(itype), M, "input")
        if itype.startswith(THERMOSTATTED):
            seg.setting("thermostat", itype, rel, loc(itype), M, "input", itype)
        elif thermo is not None:
            seg.setting("thermostat", thermo.get("type", "Andersen"), rel, "thermostat", M,
                        "input", str(thermo.get("type")))
    if baro:
        p = _q(baro.get("pressure"), "pressure")
        if p is not None and baro.get("type") == "MonteCarloBarostat":
            add("pressure", clean(p), baro["type"])
        seg.detail("barostat", f"{baro.get('type')}", rel, loc(baro.get("type")), M, "input")
        seg.setting("barostat", baro.get("type"), rel, loc(baro.get("type")), M, "input",
                    str(baro.get("type")))
    if opts.get("constraints"):
        seg.detail("constraints", f"constraints={opts['constraints']}", rel, "createSystem", M,
                   "input")
        seg.setting("constraints", str(opts["constraints"]).split(".")[-1], rel, "createSystem",
                    M, "input", f"constraints={opts['constraints']}")
    hm = _q(opts.get("hydrogenMass"), "mass")
    if hm:
        seg.detail("hmr", f"hydrogen mass {hm:g} amu (hydrogen mass repartitioning)", rel,
                   "createSystem hydrogenMass", M, "input")
        seg.setting("hydrogen_mass_repartitioning", True, rel, "createSystem hydrogenMass", M,
                    "input", f"hydrogenMass={hm:g} amu")
    if opts.get("nonbondedMethod"):
        cut = _q(opts.get("nonbondedCutoff"), "length")
        seg.detail("electrostatics", f"{opts['nonbondedMethod']}" + (
            f", cutoff {cut * 10:g} A" if cut else ""), rel, "createSystem", M, "input")
        method = str(opts["nonbondedMethod"]).split(".")[-1]
        seg.setting("electrostatics", "generalized-Born" if opts.get("implicitSolvent")
                    else method, rel, "createSystem", M, "input", f"nonbondedMethod={method}")
        if cut:
            seg.setting("nonbonded_cutoff", to_amber(cut, "nm"), rel, "createSystem", M,
                        "input", f"nonbondedCutoff={cut:g} nm")
    # trajectory reporters -> save interval; steps -> planned length
    steps = sum((e.data.get("n") or 0) * ((e.loop[1] or 1) if e.loop else 1)
                for e in info.events if e.kind == "step")
    traj = [e.data for e in info.events if e.kind == "trajectory" and e.data.get("interval")]
    if traj and dt:
        t0 = traj[0]
        add("frame_interval", clean(t0["interval"] * dt), f"{t0['fmt'].upper()}Reporter")
        for t in traj:
            tmpl = t.get("file")
            for tf in files.of("dcd", "xtc"):
                rel_to = posixpath.relpath(tf.rel, posixpath.dirname(rel) or ".")
                if tmpl is not None and (tmpl.match(rel_to) is not None
                                         or tmpl.match(tf.path.name) is not None):
                    claimed.add(tf.rel)
                    seg.files.append(tf.rel)
                    _dcd(seg, facts, tf)
    if steps and dt:
        seg.planned.append(Evidence("length", to_amber(steps * dt, "ps"), rel, "step(N)",
                                    "computed", M, raw=f"{steps} steps x {dt:g} ps"))
    # enhanced sampling markers (the script is the only source)
    found = None
    for name, label in _MARKERS:
        if name in lines:
            found = label
            add("sampling_method", label, name)
    for name, msg in _FLAG_MARKERS:
        if name in lines:
            found = found or "flag"
            seg.flag("review", f"{rel}: {msg}", "sampling_method")
    if found is None:
        add("sampling_method", "none", "script",
            note="no metadynamics, aMD, PLUMED or replica-exchange calls in the script")
    # stage
    s = info.segments[-1] if info.segments else None
    if steps == 0:
        seg.stage, seg.stage_reason = ("minimization", "minimizeEnergy only") if "minimizeEnergy" \
            in lines else ("unknown", "no step() call")
    elif any(sg.temperature_changes for sg in info.segments) or "setTemperature" in lines:
        seg.stage, seg.stage_reason = "heating", "setTemperature during the run"
    elif s is not None and s.restraints or "CustomExternalForce" in lines:
        seg.stage, seg.stage_reason = "equilibration", "restraint force"
    else:
        seg.stage, seg.stage_reason = "production", "unrestrained dynamics"
        if seg.name_hint() == "pre-production":
            seg.stage, seg.stage_reason = "equilibration", "file name"
    if re.search(r"load(State|Checkpoint)", " ".join(lines)):
        seg.notes.append("the script loads a state/checkpoint: a continuation")
    return seg


def _state_log(seg: Segment, rel: str, sl, interval):
    first, last = sl.first, sl.last
    if not sl.n_rows or "Time (ps)" not in first:
        seg.ran = False if not sl.n_rows else seg.ran
        return
    seg.ran = True
    t0, t1 = first["Time (ps)"], last["Time (ps)"]
    dt_eff = None
    if "Step" in first and last.get("Step", 0) > first.get("Step", 0):
        dt_eff = (t1 - t0) / (last["Step"] - first["Step"])
        seg.evidence.append(Evidence("timestep", clean(to_amber(dt_eff, "ps"), 6), rel,
                                     "dTime / dStep", "log", H,
                                     raw=f"({t1:g} - {t0:g}) ps / {last['Step'] - first['Step']:g}"
                                         " steps"))
    if interval and dt_eff:
        begin = t0 - interval * dt_eff
        how = "first row minus one report interval"
    else:
        begin, how = None, ""
    if begin is not None:
        begin = clean(begin, 9)
        seg.begin_ps, seg.end_ps = begin, t1
        seg.interval_ps = interval * dt_eff
        seg.length.append(Evidence("length", clean(to_amber(t1 - begin, "ps"), 9), rel,
                                   "last row Time (ps)", "log", H,
                                   raw=f"t {begin:g} -> {t1:g} ps ({sl.n_rows} rows)", note=how))


def _dcd(seg: Segment, facts: Facts, tf):
    if tf.fmt != "dcd" and tf.claim("openmm").format != "dcd":
        return
    from mddbmeta.engines.namd.files import read_dcd
    try:
        d = read_dcd(tf.path)
        facts.used.add(tf.rel)
    except Exception as exc:
        facts.ignored[tf.rel] = f"DCD not readable: {exc}"
        return
    if d.timestep_fs and d.step_interval:
        seg.evidence.append(Evidence("frame_interval",
                                     clean(d.step_interval * d.timestep_fs / 1000.0, 6), tf.rel,
                                     "DCD header NSAVC x DELTA", "trajectory", H,
                                     raw=f"{d.n_frames} frames, NSAVC={d.step_interval}"))
