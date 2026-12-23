"""GROMACS runs: md.log (the resolved "Input Parameters" that ran), .mdp (what was asked),
topol.top includes (force field, water), .xtc/.trr frame times and the .tpr header.

Read with mddbmeta (``read_log``, ``read_mdp``, ``read_top``, ``read_xtc``, ``read_trr``,
``read_tpr_header``). Added here: the reference pressure (the log prints ``ref-p`` as a 3x3
matrix that mddbmeta does not parse), replica exchange (``-replex`` / ``-multidir``), PLUMED and
AWH markers, and NPAT detection (semi-isotropic coupling with zero xy compressibility).
"""

from __future__ import annotations

import posixpath
import re
from pathlib import Path

from ..units import to_amber
from .common import Files, clean, num
from .evidence import Confidence, Evidence, Facts
from .names import short_ff
from .stages import Segment

H, M, L = Confidence.HIGH, Confidence.MEDIUM, Confidence.LOW
MINIMIZERS = {"steep", "cg", "l-bfgs", "nm"}
_MATRIX = r"{key}\[\s*(\d)\]\s*=\s*\{{\s*([-\d.eE+]+)\s*,\s*([-\d.eE+]+)\s*,\s*([-\d.eE+]+)\s*\}}"
_REPLEX = re.compile(r"Replica exchange in (\w+)", re.I)


def _matrix_diag(text: str, key: str) -> list[float] | None:
    rows = {}
    for m in re.finditer(_MATRIX.format(key=key), text):
        i = int(m.group(1))
        if i not in rows:
            rows[i] = float(m.group(2 + i))
    return [rows[i] for i in range(3)] if len(rows) == 3 else None


def _list(v) -> list:
    if v is None:
        return []
    return v if isinstance(v, list) else [v]


def _fmt(v) -> str:
    """'0.1' for [0.1, 0.1]; '0.1 0.5' for [0.1, 0.5]."""
    vals = _list(v)
    if not vals:
        return "?"
    vals = [f"{num(x):g}" if num(x) is not None else str(x) for x in vals]
    return vals[0] if len(set(vals)) == 1 else " ".join(vals)


def _on(v) -> bool:
    return str(v).strip().lower() in ("yes", "true", "on")


def _norm(params: dict) -> dict:
    return {k.lower().replace("_", "-"): v for k, v in params.items()}


def collect(file_infos, inv) -> Facts:
    from mddbmeta.engines.gromacs.log import read_log
    from mddbmeta.engines.gromacs.mdp import read_mdp

    files = Files(file_infos)
    facts = Facts()
    claimed: set[str] = set()
    logs = []
    for f in files.of("gmxlog", engine="gromacs"):
        try:
            log = read_log(f.path)
            facts.used.add(f.rel)
        except Exception as exc:
            facts.ignored[f.rel] = f"not a readable GROMACS log: {exc}"
            continue
        if not log.sessions:
            facts.ignored[f.rel] = "GROMACS log without an mdrun session"
            continue
        logs.append((f, log))
    mdps = {}
    for f in files.of("mdp", engine="gromacs"):
        head = f.head.decode("utf-8", errors="replace")
        if f.path.name == "mdout.mdp" or ("was generated" in head and "grompp" in head.lower()):
            facts.ignored[f.rel] = "written by grompp (-po): a copy of the last grompp's input"
            continue
        try:
            mdps[f.rel] = _norm(read_mdp(f.path))
            facts.used.add(f.rel)
        except Exception as exc:
            facts.ignored[f.rel] = f"not a readable .mdp: {exc}"

    # replica exchange through -multidir: one segment for the group
    groups: dict[tuple, list] = {}
    singles = []
    for f, log in logs:
        cmd = log.last.command
        if "-multidir" in cmd and "-replex" in cmd:
            i = cmd.index("-multidir")
            dirs = []
            for t in cmd[i + 1:]:
                if t.startswith("-"):
                    break
                dirs.append(t)
            groups.setdefault(tuple(dirs), []).append((f, log))
        else:
            singles.append((f, log))

    segments = []
    for dirs, members in groups.items():
        members.sort(key=lambda x: x[0].rel)
        f, log = members[0]
        seg = _segment(files, facts, f, log, mdps, claimed)
        seg.replicas = len(dirs)
        seg.name = f"{f.rel} (+{len(members) - 1} replica logs)"
        seg.evidence.append(Evidence("num_replicas", len(dirs), f.rel, "-multidir", "log", H,
                                     raw=f"-multidir {' '.join(dirs)}"))
        temps = []
        for mf, mlog in members:
            claimed.add(mf.rel)
            t = _list(_norm(mlog.params).get("ref-t"))
            if t:
                temps.append(num(t[0]))
        if len({round(t, 4) for t in temps if t is not None}) > 1:
            seg.ladder = [t for t in temps if t is not None]
            seg.evidence = [e for e in seg.evidence if e.field != "temperature"]
            seg.detail("ladder", f"temperature ladder {min(seg.ladder):g}-{max(seg.ladder):g} K "
                                 f"over {len(seg.ladder)} replicas", f.rel, "ref-t", H, "log")
            seg.flag("review", f"replica exchange temperature ladder {min(seg.ladder):g}-"
                               f"{max(seg.ladder):g} K: temperature is left empty",
                     "temperature")
        if len(members) < len(dirs):
            seg.flag("review", f"{len(dirs)} -multidir replicas but {len(members)} logs found")
        segments.append(seg)
    for f, log in singles:
        segments.append(_segment(files, facts, f, log, mdps, claimed))
    for rel, params in mdps.items():
        if rel in claimed:
            continue
        seg = Segment(name=rel, files=[rel])
        seg.evidence.append(Evidence("engine", "GROMACS", rel, "mdp keywords", "input", M))
        _settings(seg, params, rel, "input", M, "mdp")
        _stage(seg, params, params)
        _planned(seg, params, rel, M)
        segments.append(seg)
    facts.segments = segments

    # topology: force field and water from #include lines
    from mddbmeta.engines.gromacs.structure import evidence_from_includes, read_top
    for f in files.of("top"):
        try:
            top = read_top(f.path)
            facts.used.add(f.rel)
        except Exception as exc:
            facts.ignored[f.rel] = f"not a readable .top: {exc}"
            continue
        ffs, waters = evidence_from_includes(top.includes)
        for ff in ffs:
            facts.add("force_field", short_ff(ff), f.rel, "#include <ff>.ff/forcefield.itp",
                      "input", M, raw=ff)
        for w in waters:
            facts.add("water_model", w, f.rel, "#include water .itp", "input", M, raw=w)
        mols = dict(top.molecules)
        if "SOL" in mols and not waters:
            facts.flag("info", f"{f.rel}: {mols['SOL']} SOL molecules, water model not named",
                       "water_model")
    from mddbmeta.engines.gromacs.binary import read_tpr_header
    for f in files.of("tpr", engine="gromacs"):
        try:
            hdr = read_tpr_header(f.path)
            facts.used.add(f.rel)
        except Exception as exc:
            facts.ignored[f.rel] = f"tpr header not readable: {exc}"
            continue
        if hdr.version:
            facts.add("engine_version", str(hdr.version).removeprefix("VERSION ").strip(), f.rel,
                      "tpr header (written by grompp)", "input", L, raw=hdr.version)
        facts.add("engine", "GROMACS", f.rel, "tpr header", "input", M)
    for f in files.of("cpt", engine="gromacs"):
        facts.not_read[f.rel] = "binary checkpoint: marks a continuation, not parsed"
    for f in files.of("edr", engine="gromacs"):
        facts.not_read[f.rel] = "binary energy file: not read"
    for f in files.of("xtc", "trr"):
        if f.rel not in claimed:
            facts.ignored.setdefault(f.rel, "trajectory not linked to a log (-deffnm/-x) or "
                                            "an .mdp of the same name")
    for f in file_infos:
        if f.best and f.best.format == "pickle":
            facts.not_read[f.rel] = "Python pickle: never unpickled (loading can run code)"
    return facts


def _segment(files: Files, facts: Facts, f, log, mdps: dict, claimed: set) -> Segment:
    claimed.add(f.rel)
    s0, s1 = log.first, log.last
    params = _norm(log.params)
    seg = Segment(name=f.rel, files=[f.rel])
    base = posixpath.dirname(f.rel)
    deffnm = s1.option("-deffnm")
    stem = deffnm or f.path.name.rsplit(".", 1)[0]
    mdp_rel = posixpath.normpath(posixpath.join(base, stem + ".mdp"))
    mdp = mdps.get(mdp_rel)
    if mdp is not None:
        claimed.add(mdp_rel)
        seg.files.append(mdp_rel)
        seg.notes.append(f"{mdp_rel} matched to {f.rel} by name")
    _settings(seg, params, f.rel, "log", H, "Input Parameters")
    if mdp is not None:
        _settings(seg, mdp, mdp_rel, "input", M, "mdp")
    _stage(seg, params, mdp or {})
    _planned(seg, params, f.rel, H)
    text = f.path.read_text(errors="replace")
    ref_p = _matrix_diag(text, "ref[-_]p")
    pc = str(params.get("pcoupl", "no")).lower()
    if pc not in ("no", "false", "") and ref_p:
        if len({round(x, 6) for x in ref_p}) == 1 or str(params.get("pcoupltype", "")).lower() \
                .startswith("semi") and abs(ref_p[0] - ref_p[2]) < 1e-9:
            seg.evidence.append(Evidence("pressure", clean(ref_p[2]), f.rel, "ref-p (3x3)",
                                         "log", H, raw=f"ref-p diagonal {ref_p} bar"))
        else:
            seg.flag("review", f"{f.rel}: anisotropic reference pressure {ref_p} bar; "
                               "pressure_bar left empty", "pressure")
    comp = _matrix_diag(text, "compress(?:ibility)?")
    if pc not in ("no", "false", "") and comp and \
            str(params.get("pcoupltype", "")).lower().startswith("semi") and comp[0] == 0 \
            and comp[1] == 0 and comp[2] > 0:
        seg.evidence.append(Evidence("ensemble", "NPAT", f.rel, "pcoupltype + compressibility",
                                     "log", H, raw=f"semiisotropic, compressibility {comp}"))
        seg.evidence = [e for e in seg.evidence if not (e.field == "ensemble" and
                                                        e.value == "NPT")]
    # engine and version
    exe = Path(s1.executable).name if s1.executable else ""
    if s1.version:
        tool = s1.tool or "mdrun"
        seg.evidence.append(Evidence("engine_version", f"{s1.version}" + (
            f" ({exe} {tool})" if exe and exe != "gmx" else ""), f.rel, "GROMACS version",
            "log", H, raw=f"GROMACS {s1.version} {exe} {tool}"))
    seg.evidence.append(Evidence("engine", "GROMACS", f.rel, "banner", "log", H))
    # replica exchange, PLUMED, AWH
    cmd = s1.command
    if "-replex" in cmd:
        m = _REPLEX.search(text)
        kind = m.group(1).lower() if m else ""
        label = {"temperature": "T-REMD", "lambda": "H-REMD (lambda)"}.get(kind, "REMD")
        seg.evidence.append(Evidence("sampling_method", label, f.rel, "-replex", "log", H,
                                     raw=" ".join(cmd)))
    plumed = s1.option("-plumed")
    if plumed:
        pf = files.ref(f, plumed)
        label = "PLUMED"
        if pf is not None:
            ptext = pf.path.read_text(errors="replace")
            facts.used.add(pf.rel)
            if re.search(r"^\s*(METAD|PBMETAD)\b", ptext, re.M):
                label = "metadynamics (PLUMED)"
            elif re.search(r"^\s*OPES", ptext, re.M):
                label = "OPES (PLUMED)"
        else:
            seg.flag("review", f"{f.rel}: run with -plumed {plumed}, file not found")
        seg.evidence.append(Evidence("sampling_method", label, f.rel, "-plumed", "log", H))
    if _on(params.get("awh")):
        seg.evidence.append(Evidence("sampling_method", "AWH", f.rel, "awh", "log", H))
    if _on(params.get("pull")):
        seg.flag("review", f"{f.rel}: pull code active (umbrella sampling or steered MD?); "
                           "check enhanced_sampling", "sampling_method")
    if not any(e.field == "sampling_method" for e in seg.evidence) and not _on(
            params.get("pull")):
        seg.evidence.append(Evidence("sampling_method", "none", f.rel,
                                     "no -replex / -plumed / awh", "log", H))
    # achieved time
    dt = num(params.get("dt"))
    first, last = log.records()
    begin = None
    if s0.checkpoint_time_ps is not None:
        begin = (s0.checkpoint_time_ps, "checkpoint time")
    elif num(params.get("tinit")) is not None and dt:
        begin = (clean(num(params["tinit"]) + (num(params.get("init-step")) or 0) * dt),
                 "tinit + init-step x dt")
    elif first is not None:
        begin = (first.time_ps, "first energy record")
    seg.begin_ps = begin[0] if begin else None
    if last is None and seg.stage != "minimization":
        seg.ran = False
    if last is not None and begin is not None and seg.stage != "minimization":
        seg.end_ps = last.time_ps
        seg.length.append(Evidence("length", to_amber(last.time_ps - begin[0], "ps"), f.rel,
                                   "last energy record", "log", H,
                                   raw=f"t {begin[0]:g} -> {last.time_ps:g} ps"
                                   + ("" if s1.finished else " (run did not finish)")))
    nst = [num(params.get(k)) for k in ("nstxout-compressed", "nstxout", "nstlog")]
    if dt:
        iv = [n * dt for n in nst if n]
        seg.interval_ps = max(iv) if iv else None
    # trajectory
    xname = s1.option("-x") or (f"{deffnm}.xtc" if deffnm else None)
    oname = s1.option("-o") or (f"{deffnm}.trr" if deffnm else None)
    for name in [n for n in (xname, oname) if n] or [stem + ".xtc", stem + ".trr"]:
        tf = files.ref(f, name)
        if tf is None or seg.stage == "minimization":
            continue
        claimed.add(tf.rel)
        _traj(seg, facts, tf, begin)
        break
    return seg


def _settings(seg: Segment, p: dict, rel: str, method: str, conf, loc: str):
    ev = seg.evidence

    def add(field, value, raw, note=""):
        ev.append(Evidence(field, value, rel, loc, method, conf, raw=raw, note=note))

    integ = str(p.get("integrator", "")).lower()
    dt = num(p.get("dt"))
    if dt:
        add("timestep", to_amber(dt, "ps"), f"dt={p['dt']} ps")
    if integ in MINIMIZERS:
        return
    tc = str(p.get("tcoupl", "")).lower() if "tcoupl" in p else None
    thermo = True if integ in ("sd", "bd") else (None if tc is None or not integ else
                                                 tc not in ("no", "false", ""))
    if thermo and "ref-t" in p:
        temps = [num(t) for t in _list(p["ref-t"])]
        if temps and len({round(t, 4) for t in temps if t is not None}) == 1:
            add("temperature", clean(temps[0]), f"ref-t={p['ref-t']} K")
        elif temps:
            seg.flag("review", f"{rel}: coupling groups at different temperatures "
                               f"({p['ref-t']}); temperature left empty", "temperature")
    pc = str(p.get("pcoupl", "")).lower() if "pcoupl" in p else None
    cp = None if pc is None else pc not in ("no", "false", "")
    if method == "input" and cp and "ref-p" in p:
        vals = [num(x) for x in _list(p["ref-p"])]
        if vals and len({round(v, 6) for v in vals if v is not None}) == 1:
            add("pressure", clean(vals[0]), f"ref-p={p['ref-p']} bar")
    if thermo is not None and cp is not None:
        ens = ("NPT" if cp else "NVT") if thermo else ("NPH" if cp else "NVE")
        add("ensemble", ens, f"integrator={integ}, tcoupl={tc}, pcoupl={pc}")
    nx = num(p.get("nstxout-compressed")) or None
    nt = num(p.get("nstxout")) or None
    if dt and (nx or nt):
        add("frame_interval", clean((nx or nt) * dt),
            f"{'nstxout-compressed' if nx else 'nstxout'}={nx or nt:g} x dt={dt:g} ps")
    if str(p.get("implicit-solvent", "no")).lower() not in ("no", "false", ""):
        add("water_model", "implicit: " + str(p["implicit-solvent"]),
            f"implicit-solvent={p['implicit-solvent']}")
    # details (only if this segment ends up being used)
    if integ in ("sd", "bd"):
        seg.detail("thermostat", f"{integ} integrator (tau-t {_fmt(p.get('tau-t'))} ps)", rel,
                   "integrator", conf, method)
        seg.setting("thermostat", "Langevin" if integ == "sd" else "Brownian dynamics (bd)",
                    rel, "integrator", conf, method, f"integrator={integ}")
    elif thermo:
        seg.detail("thermostat", f"{p.get('tcoupl')} thermostat (tau-t {_fmt(p.get('tau-t'))} ps)",
                   rel, "tcoupl", conf, method)
        seg.setting("thermostat", p.get("tcoupl"), rel, "tcoupl", conf, method,
                    f"tcoupl={p.get('tcoupl')}")
    if cp:
        seg.detail("barostat", f"{p.get('pcoupl')} barostat, {p.get('pcoupltype', '')} "
                               f"(tau-p {_fmt(p.get('tau-p'))} ps)".replace(", ()", ""), rel,
                   "pcoupl", conf, method)
        seg.setting("barostat", p.get("pcoupl"), rel, "pcoupl", conf, method,
                    f"pcoupl={p.get('pcoupl')}")
    cons = str(p.get("constraints", "")).lower()
    if cons and cons != "none":
        alg = p.get("constraint-algorithm")
        seg.detail("constraints", f"{cons} constraints" + (f" ({alg})" if alg else ""), rel,
                   "constraints", conf, method)
    if cons:
        seg.setting("constraints", cons, rel, "constraints", conf, method,
                    f"constraints={p.get('constraints')}")
    ct = p.get("coulombtype")
    if ct:
        rc, rv = num(p.get("rcoulomb")), num(p.get("rvdw"))
        seg.detail("electrostatics", f"{ct}" + (f", rcoulomb {rc * 10:g} A" if rc else "")
                   + (f", rvdw {rv * 10:g} A" if rv else ""), rel, "coulombtype", conf, method)
        seg.setting("electrostatics", ct, rel, "coulombtype", conf, method, f"coulombtype={ct}")
        if rc:
            seg.setting("nonbonded_cutoff", to_amber(rc, "nm"), rel, "rcoulomb", conf, method,
                        f"rcoulomb={rc:g} nm")
    if _on(p.get("free-energy")):
        seg.detail("other", "alchemical free-energy run (free-energy = yes)", rel,
                   "free-energy", conf, method)


def _stage(seg: Segment, params: dict, mdp: dict):
    integ = str(params.get("integrator", "")).lower()
    if integ in MINIMIZERS:
        seg.stage, seg.stage_reason = "minimization", f"integrator = {integ}"
    elif any(str(v).lower() in ("single", "periodic") for v in _list(params.get("annealing"))):
        seg.stage, seg.stage_reason = "heating", "simulated annealing"
    elif "POSRES" in str(mdp.get("define", "")).upper():
        seg.stage, seg.stage_reason = "equilibration", "position restraints (define = -DPOSRES)"
    elif integ:
        seg.stage, seg.stage_reason = "production", "unrestrained MD"
        if seg.name_hint() == "pre-production":
            seg.stage, seg.stage_reason = "equilibration", "unrestrained MD, file name"


def _planned(seg: Segment, p: dict, rel: str, conf):
    dt, n = num(p.get("dt")), num(p.get("nsteps"))
    if dt and n and n > 0 and seg.stage != "minimization":
        seg.planned.append(Evidence("length", to_amber(n * dt, "ps"), rel, "nsteps x dt",
                                    "computed", conf, raw=f"{n:g} x {dt:g} ps"))


def _traj(seg: Segment, facts: Facts, tf, begin):
    from mddbmeta.engines.gromacs.binary import read_trr, read_xtc
    try:
        fr = (read_xtc if tf.fmt == "xtc" else read_trr)(tf.path)
        facts.used.add(tf.rel)
    except Exception as exc:
        facts.ignored[tf.rel] = f"trajectory not readable: {exc}"
        return
    seg.files.append(tf.rel)
    if fr.median_interval_ps:
        seg.evidence.append(Evidence("frame_interval", clean(fr.median_interval_ps, 6), tf.rel,
                                     "median time between frames", "trajectory", H,
                                     raw=f"{fr.n_frames} frames"))
    if fr.last_time_ps is None:
        return
    b = begin[0] if begin else fr.first_time_ps
    note = "" if begin else "start time taken from the first frame"
    seg.length.append(Evidence("length", to_amber(fr.last_time_ps - b, "ps"), tf.rel,
                               "last frame time", "trajectory", H,
                               raw=f"t {b:g} -> {fr.last_time_ps:g} ps"
                               + (" (file truncated)" if fr.truncated else ""), note=note))
    seg.end_ps = max(seg.end_ps or fr.last_time_ps, fr.last_time_ps)
