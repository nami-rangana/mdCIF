"""AMBER runs (sander / pmemd): plain runs, multi-stage pipelines, replica exchange through a
groupfile (``-rem 1/3/6``, including the lab's pmemd MELD port) and multisander groups.

Read with mddbmeta: ``read_mdin``, ``read_mdout``, ``read_prmtop``, ``read_netcdf`` and the tleap
parser. Added here: groupfiles, ``rem.log`` headers, ``mdinfo``, the MELD ``.indxf`` TSCALE
record, and a head + tail reader for very large mdouts (a 500 ns REMD rung's mdout is ~170 MB;
only the banner, CONTROL DATA and the last energy record are needed).

Values from the mdout CONTROL DATA (what ran) are high confidence; values from an mdin (what was
requested) medium. Missing keywords are never filled with Amber defaults.
"""

from __future__ import annotations

import posixpath
import re
import shlex
from dataclasses import dataclass
from pathlib import Path

from ..units import to_amber
from .common import Files, clean, leap_evidence, num, water_from_residues
from .evidence import Confidence, Evidence, Facts
from .names import AMBER_BAROSTATS, AMBER_GB, AMBER_REM, AMBER_THERMOSTATS, implicit
from .stages import Segment

H, M, L = Confidence.HIGH, Confidence.MEDIUM, Confidence.LOW
FULL_PARSE_MAX = 16 << 20      # mdouts up to 16 MB are parsed whole by mddbmeta
HEAD, TAIL = 1 << 20, 1 << 18  # larger ones: first 1 MB + last 256 KB

_RADII = re.compile(r"Implicit solvent radii are .*\((\w+)\)")
_MDINFO = re.compile(r"NSTEP\s*=\s*(\d+)\s+TIME\(PS\)\s*=\s*([-\d.Ee+]+)")
_TSCALE = re.compile(r"^\s*TSCALE\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+\"?(\w+)", re.M | re.I)
_LADDER = re.compile(r"^#\s*replica:\s*(\d+)\s+([-\d.]+)", re.M)
_NUMEXCHG = re.compile(r"^#\s*numexchg is\s+(\d+)", re.M)
_NG = re.compile(r"\s-ng\s+(\d+)")
_SEQ = re.compile(r"\d+")


# ---------------------------------------------------------------- readers

def read_mdout(path: Path, size: int):
    """mddbmeta's Mdout; for files above FULL_PARSE_MAX only the head and tail are scanned."""
    from mddbmeta.engines.amber import mdout as mo

    with open(path, "rb") as fh:
        head = fh.read(HEAD).decode("utf-8", errors="replace")
    if size <= FULL_PARSE_MAX:
        out = mo.read_mdout(path)
    else:
        out = _fast_mdout(path, size, head)
    m = _RADII.search(head)
    out.radii = m.group(1) if m else None  # type: ignore[attr-defined]
    out.meld = "MELD is enabled" in head or "MELD REMD" in head  # type: ignore[attr-defined]
    return out


def _fast_mdout(path: Path, size: int, head: str):
    from mddbmeta.engines.amber import mdout as mo

    out = mo.Mdout(path=str(path))
    lines = head.splitlines()[:-1]
    in_assign, section = False, None
    for line in lines:
        s = line.strip()
        if out.program is None and (m := mo._ENGINE_BANNER.search(line)):
            out.version, out.program = m.group(1), m.group(2).upper()
        if "Executable path:" in line and (m := mo._EXEC_PATH.search(line)):
            out.executable = m.group(1)
        if s.startswith("File Assignments"):
            in_assign = True
            continue
        if in_assign:
            if (m := mo._ASSIGN_RE.match(s)):
                out.assignments[m.group(1)] = m.group(2)
                continue
            in_assign = False
        if (sm := mo._SECTION.match(line)):
            section = int(sm.group(1))
            continue
        if section == 2:
            for key, value in mo._KV.findall(line):
                out.control.setdefault(key.lower(), mo._num(value))
            low = line.lower()  # pmemd prints the thermostat / MC barostat as headers
            if "temperature" in low and ("regulation" in low or "randomization" in low):
                for word, ntt in mo._THERMOSTAT_HEADERS:
                    if word in low:
                        out.control.setdefault("ntt", ntt)
                        break
            if "monte-carlo barostat" in low or "monte carlo barostat" in low:
                out.control.setdefault("barostat", 2)
        if out.natom is None and (m := mo._NATOM.search(line)):
            out.natom = int(m.group(1))
        if "begin time read from input coords" in line and (m := mo._BEGIN_TIME.search(line)):
            out.begin_time_ps = float(m.group(1))
        if out.first_record is None and (m := mo._NSTEP_TIME.search(line)):
            out.first_record = mo.EnergyRecord(int(m.group(1)), float(m.group(2)), None)
    with open(path, "rb") as fh:
        fh.seek(max(size - TAIL, 0))
        tail = fh.read().decode("utf-8", errors="replace").splitlines()[1:]
    skip = False
    for line in tail:
        if any(marker in line for marker in mo.AVERAGE_MARKERS):
            skip = True
            continue
        if (m := mo._NSTEP_TIME.search(line)):
            if skip:
                skip = False
                continue
            out.last_record = mo.EnergyRecord(int(m.group(1)), float(m.group(2)), None)
        if "wall time" in line.lower() or "Final Performance Info" in line:
            out.completed = True
    out.n_records = int(out.first_record is not None) + int(out.last_record is not None)
    if out.last_record is None:
        out.last_record = out.first_record
    return out


def read_groupfile(path: Path) -> list[dict[str, str]]:
    entries = []
    for line in path.read_text(errors="replace").splitlines():
        line = line.split("#", 1)[0].strip()
        if not line:
            continue
        toks = shlex.split(line)
        opts: dict[str, str] = {}
        i = 0
        while i < len(toks):
            t = toks[i]
            if t.startswith("-") and i + 1 < len(toks) and not toks[i + 1].startswith("-") \
                    or t in ("-rem",) and i + 1 < len(toks):
                opts[t] = toks[i + 1]
                i += 2
            else:
                opts[t] = ""
                i += 1
        entries.append(opts)
    return entries


@dataclass
class RemLog:
    kind: str | None = None         # T-REMD | H-REMD | MELD | multidimensional
    numexchg: int | None = None
    ladder: list[float] | None = None
    n_rows: int | None = None       # replicas in the first exchange block


def read_remlog(path: Path) -> RemLog:
    head: list[str] = []
    with open(path, errors="replace") as fh:
        for i, line in enumerate(fh):
            head.append(line)
            if i > 400:
                break
    text = "".join(head)
    r = RemLog()
    if "MELD" in text and "Hamiltonian" in text:
        r.kind = "MELD"
    elif "Velocity Scaling" in text:
        r.kind = "T-REMD"
    elif "Neibr#" in text and "PotE" in text:
        r.kind = "H-REMD"
    if re.search(r"dimension", text, re.I) and "remd_dimension" not in text:
        r.kind = r.kind or "multidimensional"
    if (m := _NUMEXCHG.search(text)):
        r.numexchg = int(m.group(1))
    lad = [(int(a), float(b)) for a, b in _LADDER.findall(text)]
    if lad:
        r.ladder = [t for _, t in sorted(lad)]
    rows, in_block = 0, False
    for line in head:
        if line.startswith("# exchange"):
            if in_block:
                break
            in_block = True
            continue
        if in_block and line.strip() and not line.startswith("#"):
            rows += 1
    r.n_rows = rows or None
    return r


def nc_conventions(path: Path) -> str | None:
    """The Conventions attribute of a NetCDF file (header only)."""
    try:
        import netCDF4
        with netCDF4.Dataset(str(path)) as ds:
            return getattr(ds, "Conventions", None)
    except ImportError:
        from scipy.io import netcdf_file
        with netcdf_file(str(path), "r", mmap=True) as ds:
            c = getattr(ds, "Conventions", None)
            return c.decode() if isinstance(c, bytes) else c
    except OSError:
        return None


def read_mdinfo(path: Path) -> tuple[int, float] | None:
    with open(path, errors="replace") as fh:
        m = _MDINFO.search(fh.read(4096))
    return (int(m.group(1)), float(m.group(2))) if m else None


def read_tscale(path: Path) -> tuple[float, float, float, float, str] | None:
    with open(path, errors="replace") as fh:
        m = _TSCALE.search(fh.read(1 << 20))
    if not m:
        return None
    a0, a1, t0, t1 = (num(m.group(i)) for i in range(1, 5))
    return (a0, a1, t0, t1, m.group(5).lower()) if None not in (a0, a1, t0, t1) else None


# ---------------------------------------------------------------- segments

@dataclass
class Rung:
    mdin: object | None = None      # FileInfo
    mdout: object | None = None
    traj: object | None = None
    info: object | None = None
    prmtop: object | None = None


class _Collector:
    def __init__(self, files: Files, facts: Facts):
        self.files, self.facts = files, facts
        self.info_refs: dict[str, int] = {}   # mdinfo file -> runs that name it
        self.mdin: dict[str, object] = {}
        self.mdout: dict[str, object] = {}
        self.nc: dict[str, object] = {}
        self.run_topologies: set[str] = set()
        self.groups: list[tuple[object, list[dict], list[Rung]]] = []

    # -- parsing (errors become "ignored" entries, never exceptions)
    def parse_mdin(self, f):
        if f is None:
            return None
        if f.rel not in self.mdin:
            from mddbmeta.engines.amber.mdin import read_mdin
            try:
                self.mdin[f.rel] = read_mdin(f.path)
                self.facts.used.add(f.rel)
            except Exception as exc:
                self.facts.ignored[f.rel] = f"not a readable mdin: {exc}"
                self.mdin[f.rel] = None
        return self.mdin[f.rel]

    def parse_mdout(self, f):
        if f is None:
            return None
        if f.rel not in self.mdout:
            try:
                self.mdout[f.rel] = read_mdout(f.path, f.size)
                self.facts.used.add(f.rel)
            except Exception as exc:
                self.facts.ignored[f.rel] = f"not a readable mdout: {exc}"
                self.mdout[f.rel] = None
        return self.mdout[f.rel]

    def parse_nc(self, f):
        if f is None:
            return None
        if f.rel not in self.nc:
            from mddbmeta.engines.amber.netcdf import read_netcdf
            try:
                info = read_netcdf(f.path, max_time_values=20_000_000)
            except Exception as exc:
                self.facts.ignored[f.rel] = f"NetCDF not readable: {exc}"
                info = None
            if info is not None and not (info.conventions or "").upper().startswith("AMBER"):
                self.facts.ignored[f.rel] = (f"NetCDF without AMBER conventions "
                                             f"(Conventions={info.conventions!r})")
                info = None
            elif info is not None:
                self.facts.used.add(f.rel)
            self.nc[f.rel] = info
        return self.nc[f.rel]


def _cntrl(mdin) -> dict:
    return {k.lower(): v for k, v in (mdin.cntrl if mdin is not None else {}).items()}


def _wt_ramp(mdin) -> bool:
    for w in (mdin.all("wt") if mdin is not None else []):
        if str(w.get("type", "")).strip().strip("'\"").upper() == "TEMP0":
            v1, v2 = num(w.get("value1")), num(w.get("value2"))
            if v1 is not None and v2 is not None and v1 != v2:
                return True
    return False


def collect(file_infos, inv) -> Facts:
    files = Files(file_infos)
    facts = Facts()
    c = _Collector(files, facts)
    claimed: set[str] = set()

    # an mdinfo is overwritten by every run that names it (sander/pmemd default: "mdinfo"),
    # so it can only date a run when exactly one run names it
    for f in files.of("mdout", engine="amber"):
        out = c.parse_mdout(f)
        info = files.ref(f, out.assignments.get("MDINFO")) if out is not None else None
        if info is not None:
            c.info_refs[info.rel] = c.info_refs.get(info.rel, 0) + 1

    # 1. groupfiles: one replica group each
    for g in files.of("groupfile", engine="amber"):
        entries = read_groupfile(g.path)
        facts.used.add(g.rel)
        rungs = []
        for e in entries:
            r = Rung(mdin=files.ref(g, e.get("-i")), mdout=files.ref(g, e.get("-o")),
                     traj=files.ref(g, e.get("-x")), info=files.ref(g, e.get("-inf")),
                     prmtop=files.ref(g, e.get("-p")))
            rungs.append(r)
            for x in (r.mdin, r.mdout, r.traj, r.info):
                if x is not None:
                    claimed.add(x.rel)
            if e.get("-p"):
                c.run_topologies.add(Path(e["-p"]).name)
        c.groups.append((g, entries, rungs))

    # 2. numbered REMD files without a groupfile (meld.mdin.001...): group by name pattern
    loose: dict[tuple[str, str], list] = {}
    for f in files.of("mdin", "mdout", engine="amber"):
        if f.rel in claimed:
            continue
        key = (posixpath.dirname(f.rel), _SEQ.sub("#", f.path.name))
        if "#" in key[1]:
            loose.setdefault(key, []).append(f)
    remd_numbered = []
    for (_d, _pat), group in loose.items():
        if len(group) < 2:
            continue
        mdouts = [f for f in group if f.claim("amber").format == "mdout"]
        mdins = [f for f in group if f.claim("amber").format == "mdin"]
        rem = any(num((c.parse_mdout(f).control if c.parse_mdout(f) else {}).get("rem"))
                  for f in mdouts[:1])
        exch = any((num(_cntrl(c.parse_mdin(f)).get("numexchg")) or 0) > 0 for f in mdins[:1])
        if rem or exch:
            remd_numbered.append(group)
            claimed |= {f.rel for f in group}

    segments: list[Segment] = []
    for g, entries, rungs in c.groups:
        seg = _group_segment(c, g, entries, rungs)
        if seg:
            segments.append(seg)
    for group in remd_numbered:
        by_idx: dict[str, Rung] = {}
        for f in sorted(group, key=lambda x: x.rel):
            idx = _SEQ.findall(f.path.name)[-1]
            r = by_idx.setdefault(idx, Rung())
            if f.claim("amber").format == "mdout":
                r.mdout = f
            else:
                r.mdin = f
        rungs = [by_idx[k] for k in sorted(by_idx)]
        seg = _group_segment(c, None, [], rungs)
        if seg:
            segments.append(seg)

    # 3. single mdouts, then mdins nobody ran (or whose mdout is missing)
    for f in files.of("mdout", engine="amber"):
        if f.rel in claimed:
            continue
        out = c.parse_mdout(f)
        if out is None:
            continue
        a = out.assignments
        r = Rung(mdin=files.ref(f, a.get("MDIN")), mdout=f, traj=files.ref(f, a.get("MDCRD")),
                 info=files.ref(f, a.get("MDINFO")), prmtop=files.ref(f, a.get("PARM")))
        claimed |= {x.rel for x in (r.mdin, r.mdout, r.traj, r.info) if x is not None}
        if a.get("PARM"):
            c.run_topologies.add(Path(a["PARM"]).name)
        segments.append(_segment(c, f.rel, [r]))
    for f in files.of("mdin", engine="amber"):
        if f.rel in claimed:
            continue
        stem = f.path.name.rsplit(".", 1)[0]
        traj = next((t for t in files.of("netcdf_traj", "mdcrd", engine="amber")
                     if posixpath.dirname(t.rel) == posixpath.dirname(f.rel)
                     and t.path.name.rsplit(".", 1)[0] == stem and t.rel not in claimed), None)
        r = Rung(mdin=f, traj=traj)
        if traj is not None:
            claimed.add(traj.rel)
        seg = _segment(c, f.rel, [r])
        if traj is not None:
            seg.notes.append(f"trajectory {traj.rel} matched to {f.rel} by file name")
        segments.append(seg)
    facts.segments = segments

    # trajectories nobody references (NetCDF of other conventions are said to be so)
    restarts = {x.rel for _g, entries, _r in c.groups for e in entries
                for x in [files.ref(_g, e.get("-r"))] if x is not None}
    for t in files.of("netcdf_traj", "mdcrd", engine="amber"):
        if t.rel in claimed or t.rel in facts.ignored:
            continue
        conv = nc_conventions(t.path) if t.claim("amber").format.startswith("netcdf") else "AMBER"
        if conv is not None and not str(conv).upper().startswith("AMBER"):
            facts.ignored[t.rel] = f"NetCDF without AMBER conventions (Conventions={conv!r})"
        elif conv is None:
            facts.ignored[t.rel] = "NetCDF without AMBER conventions (no Conventions attribute)"
        elif t.rel in restarts:
            facts.ignored[t.rel] = "restart file (groupfile -r): not needed"
        else:
            facts.ignored[t.rel] = "trajectory not referenced by any mdout or groupfile"
    for t in files.of("dcd", "xtc", "trr", "pdb"):
        facts.ignored.setdefault(t.rel, "not an AMBER run file (converted copy or input "
                                        "structure)")

    # topology: water residues when nothing better names the water
    implicit_run = any(e.field == "water_model" and str(e.value).startswith(("implicit", "none"))
                       for s in segments for e in s.evidence)
    leap_evidence(files, c.run_topologies, facts, implicit=implicit_run)
    for p in files.of("prmtop", engine="amber"):
        if p.path.name not in c.run_topologies and c.run_topologies:
            continue
        try:
            from mddbmeta.engines.amber.prmtop import read_prmtop
            top = read_prmtop(p.path)
            facts.used.add(p.rel)
        except Exception as exc:
            facts.ignored[p.rel] = f"prmtop not readable: {exc}"
            continue
        if top.is_chamber:
            facts.add("force_field", "CHARMM (CHAMBER topology)", p.rel, "%FLAG FORCE_FIELD_TYPE",
                      "inferred", L, raw=top.force_field_type or "")
        if not implicit_run:
            sizes, _ = top.residue_templates()
            water_from_residues(top.residue_counts(), sizes, p.rel, facts)
        if top.ifbox:
            facts.detail("box", {1: "rectangular box", 2: "truncated octahedron"}.get(
                top.ifbox, f"IFBOX={top.ifbox}"), p.rel, "%FLAG POINTERS IFBOX", H, "log")
            box = {1: "rectangular", 2: "truncated-octahedron"}.get(top.ifbox)
            if box:
                facts.add("box_type", box, p.rel, "%FLAG POINTERS IFBOX", "log", H,
                          raw=f"IFBOX={top.ifbox}")
    for f in files.of("meld_adapt"):
        facts.used.add(f.rel)
        facts.detail("adapt", f"adaptive ladder ({f.rel})", f.rel, "# MELD ADAPT history",
                     H, "log")
    for f in file_infos:
        if f.best and f.best.format == "pickle":
            facts.not_read[f.rel] = "Python pickle: never unpickled (loading can run code)"
    return facts


def _group_segment(c: _Collector, g, entries: list[dict], rungs: list[Rung]) -> Segment | None:
    facts, files = c.facts, c.files
    rem = None
    for e in entries:
        if e.get("-rem"):
            rem = int(num(e["-rem"]) or 0)
            break
    present = [r for r in rungs if r.mdout is not None or r.mdin is not None]
    if not present:
        if g is not None:
            facts.ignored[g.rel] = "groupfile whose mdin/mdout files are not among the inputs"
        return None
    first = present[0].mdin or present[0].mdout
    name = g.rel if g is not None else f"{first.rel} (+{len(rungs) - 1})"
    seg = _segment(c, name, rungs, group=g)
    seg.replicas = len(rungs)
    src = g.rel if g is not None else name
    # replica count and exchange type
    if g is not None:
        seg.evidence.append(Evidence("num_replicas", len(rungs), g.rel, "groupfile lines", "input",
                                     M, raw=f"{len(rungs)} lines"))
    remlog = None
    for e in entries[:1]:
        remlog = files.ref(g, e.get("-remlog")) if g is not None else None
    if remlog is None:
        base_dir = posixpath.dirname(src)
        remlog = next((f for f in files.of("remlog")
                       if posixpath.dirname(f.rel) == base_dir), None)
    rl = None
    if remlog is not None:
        rl = read_remlog(remlog.path)
        facts.used.add(remlog.rel)
        n = len(rl.ladder) if rl.ladder else rl.n_rows
        if n:
            seg.evidence.append(Evidence("num_replicas", n, remlog.rel,
                                         "ladder rows" if rl.ladder else "first exchange block",
                                         "log", H))
        if rl.kind:
            label = AMBER_REM[6] if rl.kind == "MELD" else rl.kind
            seg.evidence.append(Evidence("sampling_method", label, remlog.rel, "header", "log",
                                         H, raw=rl.kind))
    for f in files.of("job_script", engine="amber"):
        if g is None or posixpath.dirname(f.rel) != posixpath.dirname(g.rel):
            continue
        text = f.path.read_text(errors="replace")
        m = _NG.search(text)
        if m and g.path.name in text:
            seg.evidence.append(Evidence("num_replicas", int(m.group(1)), f.rel, "-ng", "input",
                                         M, raw=f"-ng {m.group(1)}"))
            facts.used.add(f.rel)
    if rem is not None and rem != 0:
        label = AMBER_REM.get(rem, f"replica exchange (-rem {rem})")
        seg.evidence.append(Evidence("sampling_method", label, src, "-rem", "input", M,
                                     raw=f"-rem {rem}"))
        rep_mdin = _cntrl(c.parse_mdin(present[0].mdin))
        if (num(rep_mdin.get("numexchg")) or 0) > 0:
            nstlim, dt = num(rep_mdin.get("nstlim")), num(rep_mdin.get("dt"))
            if nstlim and dt:
                seg.detail("exchange", f"exchange attempts every {clean(nstlim * dt):g} ps",
                           present[0].mdin.rel, "nstlim x dt")
    elif g is not None and rem is None:
        seg.notes.append("groupfile without -rem: independent runs started together "
                         "(multisander / multipmemd)")
    # temperature ladder: rem.log header, else each rung's temp0
    temps: list[tuple[float, str, str]] = []
    if rl is not None and rl.ladder:
        temps = [(t, remlog.rel, "MELD setup ladder") for t in rl.ladder]
    else:
        for r in rungs:
            out = c.parse_mdout(r.mdout) if r.mdout is not None and r is rungs[0] else None
            t = num((out.control if out else {}).get("temp0")) if out else None
            if t is None:
                t = num(_cntrl(c.parse_mdin(r.mdin)).get("temp0"))
            if t is not None:
                temps.append((t, (r.mdout or r.mdin).rel, "temp0"))
    values = sorted({round(t, 4) for t, _, _ in temps})
    if len(values) > 1:
        seg.ladder = [t for t, _, _ in temps]
        seg.evidence = [e for e in seg.evidence if e.field != "temperature"]
        seg.notes.append(f"temperature ladder {min(values):.2f}-{max(values):.2f} K over "
                         f"{len(temps)} rungs ({temps[0][1]})")
        scale = None
        for x in files.of("meld_indxf"):
            ts = read_tscale(x.path)
            if ts:
                scale = (ts, x.rel)
                facts.used.add(x.rel)
                break
        text = f"temperature ladder {min(values):.2f}-{max(values):.2f} K over {len(temps)} rungs"
        if scale:
            (a0, a1, t0, t1, kind), rel = scale
            text += f" ({kind}, TSCALE alpha {a0:g}-{a1:g}, {rel})"
        seg.detail("ladder", text, temps[0][1], temps[0][2], H if rl and rl.ladder else M,
                   "log" if rl and rl.ladder else "input")
        seg.flag("review", f"replica exchange temperature ladder {min(values):.2f}-"
                             f"{max(values):.2f} K ({len(temps)} rungs): temperature is left "
                             "empty; it depends on the replica you analyse or on reweighting to "
                             "a reference temperature", "temperature")
    # other rungs must agree with rung 1 on everything except temp0
    ref = _cntrl(c.parse_mdin(present[0].mdin))
    diffs = set()
    for r in rungs[1:]:
        cn = _cntrl(c.parse_mdin(r.mdin)) if r.mdin is not None else {}
        for k in ("dt", "nstlim", "ntwx", "ntt", "igb", "ntb", "ntp", "numexchg"):
            if cn and k in ref and k in cn and num(cn[k]) != num(ref[k]):
                diffs.add(k)
    if diffs:
        seg.flag("review", f"{src}: replicas differ in {', '.join(sorted(diffs))}; values "
                             "are taken from replica 1")
    return seg


def _sources(c: _Collector, rung: Rung):
    """[(control dict, file rel, method, confidence)], mdout CONTROL DATA first."""
    out = []
    mo = c.parse_mdout(rung.mdout)
    if mo is not None and mo.control:
        out.append(({k.lower(): v for k, v in mo.control.items()}, rung.mdout.rel, "log", H,
                    "CONTROL DATA"))
    mi = c.parse_mdin(rung.mdin)
    if mi is not None:
        out.append((_cntrl(mi), rung.mdin.rel, "input", M, "&cntrl"))
    return out


def _segment(c: _Collector, name: str, rungs: list[Rung], group=None) -> Segment:
    facts = c.facts
    # representative rung: the first with an mdout, else the first with an mdin
    rep = next((r for r in rungs if r.mdout is not None), None) or \
        next((r for r in rungs if r.mdin is not None), rungs[0])
    seg = Segment(name=name, files=[x.rel for r in rungs for x in (r.mdin, r.mdout)
                                    if x is not None])
    srcs = _sources(c, rep)
    mdout = c.parse_mdout(rep.mdout)
    mdin = c.parse_mdin(rep.mdin)
    ev = seg.evidence

    def first(key):
        for d, rel, meth, conf, loc in srcs:
            if key in d and d[key] is not None:
                return num(d[key]), rel, meth, conf, loc
        return None

    for d, rel, meth, conf, loc in srcs:
        def add(fieldname, value, raw, d=d, rel=rel, meth=meth, conf=conf, loc=loc, note=""):
            ev.append(Evidence(fieldname, value, rel, loc, meth, conf, raw=raw, note=note))

        dt = num(d.get("dt"))
        if dt:
            add("timestep", to_amber(dt, "ps"), f"dt={d['dt']} ps")
        imin = num(d.get("imin"))
        ntt, ntp, ntb, igb = (num(d.get(k)) for k in ("ntt", "ntp", "ntb", "igb"))
        if imin == 1:
            continue
        if ntt is not None and ntt > 0 and num(d.get("temp0")) is not None:
            add("temperature", clean(num(d["temp0"])), f"temp0={d['temp0']} K (ntt={ntt:g})")
        cp = True if (ntp or 0) > 0 or ntb == 2 else (
            False if ntp == 0 or ntb in (0, 1) or (igb or 0) > 0 else None)
        if cp and num(d.get("pres0")) is not None:
            add("pressure", clean(num(d["pres0"])), f"pres0={d['pres0']} bar")
        if ntt is not None and cp is not None:
            ens = ("NPT" if cp else "NVT") if ntt > 0 else ("NPH" if cp else "NVE")
            add("ensemble", ens, f"ntt={ntt:g}, ntb={ntb if ntb is None else f'{ntb:g}'}, "
                                 f"ntp={ntp if ntp is None else f'{ntp:g}'}")
        ntwx = num(d.get("ntwx"))
        if dt and ntwx is not None:
            if ntwx > 0:
                add("frame_interval", clean(ntwx * dt), f"ntwx={ntwx:g} x dt={dt:g} ps")
            else:
                seg.notes.append(f"ntwx=0 in {rel}: no trajectory written")
        if igb is not None and igb > 0:
            radii = getattr(mdout, "radii", None) if meth == "log" else None
            if igb == 6:
                add("water_model", "none (vacuum, igb=6)", "igb=6")
            else:
                model = AMBER_GB.get(int(igb), f"GB igb={igb:g}")
                add("water_model", implicit(model, f"igb={igb:g}"), f"igb={igb:g}")
                if radii:
                    c.facts.add("details:radii", radii, rel, "Implicit solvent radii are ...",
                                "log", H)
        for key, label in (("igamd", "GaMD"), ("iamd", "aMD")):
            v = num(d.get(key))
            if v:
                add("sampling_method", label, f"{key}={v:g}")
        if num(d.get("plumed")) == 1:
            add("sampling_method", "PLUMED", "plumed=1",
                note="method in the PLUMED input (plumedfile)")
        rem = num(d.get("rem"))
        if meth == "log" and rem:
            add("sampling_method", AMBER_REM.get(int(rem), f"replica exchange (rem={rem:g})"),
                f"rem={rem:g}")
        if meth == "log" and not rem and not d.get("igamd") and not d.get("iamd") and \
                num(d.get("plumed")) != 1 and group is None:
            add("sampling_method", "none", "no rem/igamd/iamd/plumed in CONTROL DATA")

    # stage
    d0 = srcs[0][0] if srcs else {}
    dd = dict(srcs[-1][0]) if srcs else {}
    dd.update(d0)  # mdout over mdin
    imin, ntr, irest = num(dd.get("imin")), num(dd.get("ntr")), num(dd.get("irest"))
    temp0 = num(dd.get("temp0"))
    tempi = num(_cntrl(mdin).get("tempi"))  # stated only: mdout reports the default 0
    if imin == 1 or (mdout is not None and mdout.minimization):
        seg.stage, seg.stage_reason = "minimization", "imin=1"
    elif _wt_ramp(mdin) and (num(dd.get("nmropt")) or 0) > 0:
        seg.stage, seg.stage_reason = "heating", "&wt TEMP0 ramp"
    elif irest == 0 and tempi is not None and temp0 and tempi < 0.5 * temp0:
        seg.stage, seg.stage_reason = "heating", f"irest=0, tempi={tempi:g} -> temp0={temp0:g}"
    elif ntr == 1:
        seg.stage, seg.stage_reason = "equilibration", "positional restraints (ntr=1)"
    elif srcs:
        seg.stage = "production"
        seg.stage_reason = "unrestrained MD"
        if seg.name_hint() == "pre-production":
            seg.stage, seg.stage_reason = "equilibration", "unrestrained MD, file name"
    # details from the best source
    _details(c, seg, dd, srcs[0][1] if srcs else name, srcs[0][3] if srcs else M)
    # planned and achieved times
    dt = first("dt")
    nstlim, numexchg = first("nstlim"), first("numexchg")
    ntwx, ntpr = first("ntwx"), first("ntpr")
    dtv = dt[0] if dt else None
    if dtv:
        iv = [x[0] * dtv for x in (ntwx, ntpr) if x and x[0]]
        seg.interval_ps = max(iv) if iv else None
    if dtv and nstlim and seg.stage != "minimization":
        n_ex = numexchg[0] if numexchg and numexchg[0] else 1
        planned = nstlim[0] * dtv * n_ex
        seg.planned.append(Evidence(
            "length", to_amber(planned, "ps"), nstlim[1], "nstlim x dt" + (
                " x numexchg" if n_ex > 1 else ""), "computed", nstlim[3],
            raw=f"{nstlim[0]:g} x {dtv:g} ps" + (f" x {n_ex:g}" if n_ex > 1 else "")))
    begin = None
    if mdout is not None:
        if mdout.begin_time_ps is not None:
            begin = (mdout.begin_time_ps, "begin time read from input coords")
        elif mdout.first_record is not None and dtv:
            begin = (clean(mdout.first_record.time_ps - mdout.first_record.nstep * dtv),
                     "first record TIME - NSTEP x dt")
        if not mdout.minimization and mdout.last_record is None:
            seg.ran = False
    seg.begin_ps = begin[0] if begin else None
    if mdout is not None and mdout.last_record is not None and begin is not None \
            and seg.stage != "minimization":
        seg.end_ps = mdout.last_record.time_ps
        seg.length.append(Evidence(
            "length", to_amber(mdout.last_record.time_ps - begin[0], "ps"), rep.mdout.rel,
            "last energy record", "log", H,
            raw=f"TIME(PS) {begin[0]:g} -> {mdout.last_record.time_ps:g}"
                + ("" if mdout.completed else " (run did not finish)")))
    if rep.info is not None and c.info_refs.get(rep.info.rel, 1) > 1:
        seg.notes.append(f"{rep.info.rel} is shared by {c.info_refs[rep.info.rel]} runs "
                         "(each overwrites it): not used")
    elif rep.info is not None and begin is not None and seg.stage != "minimization":
        rec = read_mdinfo(rep.info.path)
        if rec:
            facts.used.add(rep.info.rel)
            seg.ran = True if seg.ran is False else seg.ran
            seg.end_ps = max(seg.end_ps or rec[1], rec[1])
            # first: mdinfo is rewritten every ntpr steps, the mdout may lag behind its buffer
            seg.length.insert(0, Evidence("length", to_amber(rec[1] - begin[0], "ps"),
                                          rep.info.rel, "NSTEP/TIME(PS)", "log", H,
                                          raw=f"TIME(PS) {begin[0]:g} -> {rec[1]:g}",
                                          note="latest progress record (mdinfo)"))
    # trajectory: the representative rung's, else the first rung whose file is present
    traj_rung = rep if rep.traj is not None else next((r for r in rungs if r.traj is not None),
                                                      None)
    if traj_rung is not None and seg.stage != "minimization":
        info = c.parse_nc(traj_rung.traj) if traj_rung.traj.fmt.startswith("netcdf") or \
            traj_rung.traj.claim("amber").format.startswith("netcdf") else None
        if info is not None:
            _traj_evidence(seg, traj_rung, info, begin, dtv, rungs.index(traj_rung) + 1,
                           len(rungs) > 1)
    if mdout is not None and rep.mdout is not None:
        seg.evidence.append(Evidence("engine", "AMBER", rep.mdout.rel, "banner", "log", H,
                                     raw=f"Amber {mdout.version} {mdout.program}"))
        if mdout.version:
            variant = Path(mdout.executable).name if mdout.executable else (
                mdout.variant or (mdout.program or "").lower())
            extra = [variant] if variant else []
            if group is not None:
                extra.append("multisander" if "sander" in (variant or "sander") else "multipmemd")
            seg.evidence.append(Evidence(
                "engine_version", f"{mdout.version} ({', '.join(extra)})" if extra
                else str(mdout.version), rep.mdout.rel, "banner / Executable path", "log", H,
                raw=f"Amber {mdout.version} {mdout.program} {variant or ''}".strip()))
    elif srcs:
        seg.evidence.append(Evidence("engine", "AMBER", srcs[0][1], "&cntrl namelist", "input",
                                     M, raw="mdin"))
    if rep.prmtop is not None:
        c.run_topologies.add(rep.prmtop.path.name)
    return seg


def _traj_evidence(seg, rung, info, begin, dt, rung_no, multi):
    rel = rung.traj.rel
    prog = (info.program or "").lower()
    written_by_engine = prog.startswith(("sander", "pmemd"))
    conf = H if written_by_engine else L
    label = f" (rung {rung_no})" if multi else ""
    note = "" if written_by_engine else (f"written by {info.program} (a post-processed copy): "
                                         "frame times may not be the run's output")
    if info.median_dt_ps:
        seg.evidence.append(Evidence("frame_interval", clean(info.median_dt_ps, 6), rel,
                                     "median time step between frames", "trajectory", conf,
                                     raw=f"{info.n_frames} frames{label}", note=note))
    if not written_by_engine or info.last_time_ps is None:
        if info.last_time_ps is not None:
            seg.notes.append(f"{rel}: {note}; not used for the length")
        return
    b = begin[0] if begin else None
    how = begin[1] if begin else ""
    if b is None and info.first_time_ps is not None and info.median_dt_ps and \
            abs(info.first_time_ps - info.median_dt_ps) <= 1e-3 * info.median_dt_ps:
        b, how = 0.0, "first frame at one output interval: run assumed to start at t = 0"
    if b is None:
        seg.notes.append(f"{rel}: frames {info.first_time_ps:g}-{info.last_time_ps:g} ps, but "
                         "the start time is unknown (no mdout): not used for the length")
        return
    seg.end_ps = max(seg.end_ps or info.last_time_ps, info.last_time_ps)
    if seg.begin_ps is None:
        seg.begin_ps = b
    seg.length.append(Evidence("length", to_amber(info.last_time_ps - b, "ps"), rel,
                               "last frame time", "trajectory", H,
                               raw=f"t {b:g} -> {info.last_time_ps:g} ps{label}",
                               note=how if not begin else ""))


def _details(c: _Collector, seg: Segment, d: dict, rel: str, conf):
    if seg.stage not in ("production", "unknown"):
        return
    method = "log" if conf == H else "input"
    ntt = num(d.get("ntt"))
    if ntt:
        text = f"{AMBER_THERMOSTATS.get(int(ntt), f'ntt={ntt:g}')} thermostat (ntt={ntt:g}"
        g = num(d.get("gamma_ln"))
        text += f", gamma_ln={g:g} ps^-1)" if g and ntt == 3 else ")"
        seg.detail("thermostat", text, rel, "ntt", conf, method)
        seg.setting("thermostat", AMBER_THERMOSTATS.get(int(ntt)), rel, "ntt", conf, method,
                    f"ntt={ntt:g}")
    elif ntt == 0 and "ntt" in d:
        seg.setting("thermostat", "none", rel, "ntt", conf, method, "ntt=0")
    ntp, ntb = num(d.get("ntp")), num(d.get("ntb"))
    if (ntp or 0) > 0 or ntb == 2:
        b = num(d.get("barostat"))
        name = AMBER_BAROSTATS.get(int(b), f"barostat={b:g}") if b else "barostat not stated"
        aniso = {1: "isotropic", 2: "anisotropic", 3: "semi-isotropic"}.get(int(ntp or 0), "")
        seg.detail("barostat", f"{name} barostat" + (f", {aniso} (ntp={ntp:g})" if aniso
                                                        else ""), rel, "barostat/ntp", conf,
                     method)
        if b:
            seg.setting("barostat", AMBER_BAROSTATS.get(int(b)), rel, "barostat", conf, method,
                        f"barostat={b:g}")
    ntc = num(d.get("ntc"))
    if ntc in (2, 3):
        seg.detail("constraints", "SHAKE on bonds to hydrogen (ntc=2)" if ntc == 2
                     else "SHAKE on all bonds (ntc=3)", rel, "ntc", conf, method)
    if ntc is not None and "ntc" in d:
        seg.setting("constraints", {1: "none", 2: "h-bonds", 3: "all-bonds"}.get(int(ntc)), rel,
                    "ntc", conf, method, f"ntc={ntc:g}")
    igb, cut = num(d.get("igb")), num(d.get("cut"))
    if igb and igb > 0:
        seg.detail("electrostatics", "generalized Born, no cutoff" if cut and cut >= 999
                     else f"generalized Born, cutoff {cut:g} A" if cut else "generalized Born",
                     rel, "igb/cut", conf, method)
        seg.setting("electrostatics", "generalized-Born" if igb != 6 else "cutoff", rel, "igb",
                    conf, method, f"igb={igb:g}")
        if cut and cut < 999:
            seg.setting("nonbonded_cutoff", to_amber(cut, "angstrom"), rel, "cut", conf, method,
                        f"cut={cut:g}")
    elif ntb and ntb > 0:
        seg.detail("electrostatics", "PME, periodic box" + (f", cutoff {cut:g} A" if cut
                                                               else ""), rel, "ntb/cut", conf,
                     method)
        seg.setting("electrostatics", "PME", rel, "ntb", conf, method, f"ntb={ntb:g}")
        if cut:
            seg.setting("nonbonded_cutoff", to_amber(cut, "angstrom"), rel, "cut", conf, method,
                        f"cut={cut:g}")
    if num(d.get("meld")) == 1:
        mdin = c.parse_mdin(next((c.files.rel.get(f) for f in seg.files
                                  if c.files.rel.get(f) and c.files.rel[f].fmt == "mdin"), None))
        names = []
        if mdin is not None:
            indxf = _cntrl(mdin).get("indxf")
            if indxf:
                names.append(str(indxf).strip("'\""))
            m = re.search(r"DISANG\s*=\s*(\S+)", mdin.trailer or "")
            if m:
                names.append(m.group(1))
        seg.detail("meld", "MELD restraints" + (f" ({', '.join(names)})" if names else ""),
                     rel, "meld=1", conf, method)
