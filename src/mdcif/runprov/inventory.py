"""Find run files, recognise each one from its content and choose the engine.

Every file's first 4 KB go to **all** of mddbmeta's engine sniffers (content first: magic
numbers, banners, keywords; extension only as a tie-breaker); every claim is kept, not just the
best, so a file two engines both claim is reported as ambiguous. A few file types mddbmeta does
not know (Amber groupfiles, ``rem.log``, ``mdinfo``, MELD ``.indxf``, job scripts, pickles, ...)
have sniffers here. Nothing is opened beyond the head; nothing is executed or unpickled.

Shared formats (prmtop, pdb, psf, dcd, xtc, NetCDF, tleap files) do not choose the engine: the
engine is the one whose *control* and *log* files are present.
"""

from __future__ import annotations

import fnmatch
import os
import re
import stat
from dataclasses import dataclass, field
from pathlib import Path

HEAD_BYTES = 4096

# mddbmeta format tag -> role. Formats in SHARED can belong to several engines' runs.
FORMAT_ROLES = {
    "mdin": "control", "mdout": "log", "prmtop": "topology", "rst7": "restart",
    "netcdf_traj": "trajectory", "netcdf_restart": "restart", "mdcrd": "trajectory",
    "leap": "build",
    "mdp": "control", "gmxlog": "log", "tpr": "topology", "top": "topology", "gro": "structure",
    "xtc": "trajectory", "trr": "trajectory", "cpt": "checkpoint",
    "namdconf": "control", "namdlog": "log", "psf": "topology", "dcd": "trajectory",
    "pdb": "structure", "xsc": "restart", "namdbin": "restart", "namdvel": "restart",
    "openmm_script": "control", "statelog": "log", "openmm_xml": "serialized",
    "meld_setup": "control", "remd_log": "log", "meld_block": "data_store",
    "meld_extract": "build",
    # sniffed here
    "groupfile": "replica_exchange", "remlog": "replica_exchange", "meld_adapt": "replica_exchange",
    "mdinfo": "info", "meld_indxf": "restraints", "disang": "restraints", "parmed": "build",
    "job_script": "job_script", "pickle": "pickle", "edr": "energy", "openmm_chk": "checkpoint",
    "plumed": "enhanced_sampling",
}  # fmt: skip
SHARED = {"prmtop", "rst7", "netcdf_traj", "netcdf_restart", "mdcrd", "leap", "top", "gro",
          "xtc", "trr", "psf", "dcd", "pdb", "parmed", "plumed"}
# roles that show a run of that engine happened or was set up (engine choice, ambiguity)
RUN_ROLES = {"control", "log", "replica_exchange", "data_store", "info"}
ROLE_WEIGHT = {"log": 3.0, "control": 2.0, "replica_exchange": 2.0, "data_store": 2.0,
               "info": 1.0, "job_script": 0.5}

SKIP_DIRS = {"__pycache__", ".git", ".ipynb_checkpoints", ".snakemake"}


@dataclass
class Claim:
    engine: str        # amber | gromacs | namd | openmm | meld | any
    format: str
    role: str
    score: float
    reason: str

    @property
    def shared(self) -> bool:
        return self.format in SHARED


@dataclass
class FileInfo:
    path: Path
    rel: str
    size: int
    head: bytes = b""
    claims: list[Claim] = field(default_factory=list)
    error: str = ""

    @property
    def best(self) -> Claim | None:
        return max(self.claims, key=lambda c: c.score) if self.claims else None

    def claim(self, engine: str) -> Claim | None:
        """Best claim of ``engine`` (or of a shared format, which any engine may use)."""
        own = [c for c in self.claims if c.engine == engine]
        if own:
            return max(own, key=lambda c: c.score)
        shared = [c for c in self.claims if c.shared or c.engine == "any"]
        return max(shared, key=lambda c: c.score) if shared else None

    @property
    def ambiguous(self) -> list[Claim]:
        """Engine-specific claims from different engines scoring within 0.1 of the best."""
        specific = [c for c in self.claims if not c.shared and c.engine != "any"]
        if len({c.engine for c in specific}) < 2:
            return []
        top = max(c.score for c in specific)
        close = [c for c in specific if top - c.score <= 0.1]
        return close if len({c.engine for c in close}) > 1 else []

    @property
    def fmt(self) -> str:
        b = self.best
        return b.format if b else ""


@dataclass
class Inventory:
    root: Path
    inputs: list[str]
    files: list[FileInfo]
    skipped: dict[str, str] = field(default_factory=dict)   # path -> reason (excluded, unreadable)

    def by_rel(self) -> dict[str, FileInfo]:
        return {f.rel: f for f in self.files}


# ---------------------------------------------------------------- scanning

def _rel(path: Path, root: Path) -> str:
    try:
        return path.relative_to(root).as_posix()
    except ValueError:
        return path.as_posix()


def _excluded(rel: str, patterns) -> bool:
    name = rel.rsplit("/", 1)[-1]
    return any(fnmatch.fnmatch(rel, p) or fnmatch.fnmatch(name, p)
               or fnmatch.fnmatch(rel, p.rstrip("/") + "/*") for p in patterns)


def _head(path: Path):
    """(stat result, first HEAD_BYTES) of a file, or the OSError."""
    try:
        st = path.stat()
        with open(path, "rb") as fh:
            return st, fh.read(HEAD_BYTES)
    except OSError as exc:
        return exc


def scan(paths, max_depth: int = 4, exclude=(), n_jobs=None) -> Inventory:
    """Collect the files under ``paths`` (directories are walked ``max_depth`` levels deep,
    symlinked directories are not followed) and sniff each one.

    The stat + head read of the files run in threads (they wait on the file system: ~0.1 s
    per file on /orange); results are used in the files' order, so the inventory is the same
    as one file after the other (``n_jobs=1``)."""
    from .._parallel import thread_map

    paths = [Path(p).expanduser().absolute() for p in paths]
    missing = [str(p) for p in paths if not p.exists()]
    if missing:
        raise FileNotFoundError(f"not found: {', '.join(missing)}")
    if len(paths) == 1:
        root = paths[0] if paths[0].is_dir() else paths[0].parent
    else:
        root = Path(os.path.commonpath([p if p.is_dir() else p.parent for p in paths]))
    inv = Inventory(root=root, inputs=[str(p) for p in paths], files=[])
    seen: set[Path] = set()
    candidates: list[Path] = []
    for p in paths:
        if p.is_file():
            candidates.append(p)
            continue
        base_depth = len(p.parts)
        for dirpath, dirnames, filenames in os.walk(p, followlinks=False):
            d = Path(dirpath)
            depth = len(d.parts) - base_depth
            keep = []
            for name in sorted(dirnames):
                rel = _rel(d / name, root)
                if name in SKIP_DIRS or name.startswith("."):
                    continue
                if _excluded(rel, exclude):
                    inv.skipped[rel + "/"] = "excluded (--exclude)"
                    continue
                if depth + 1 > max_depth:
                    inv.skipped[rel + "/"] = f"deeper than --max-depth {max_depth}"
                    continue
                keep.append(name)
            dirnames[:] = keep
            candidates += [d / n for n in sorted(filenames) if not n.startswith(".")]
    todo = []                             # (path, rel, excluded), in the files' order
    for path in candidates:
        if path in seen:
            continue
        seen.add(path)
        rel = _rel(path, root)
        todo.append((path, rel, _excluded(rel, exclude)))
    heads = iter(thread_map(_head, [p for p, _, ex in todo if not ex], n_jobs))
    for path, rel, excluded in todo:
        if excluded:
            inv.skipped[rel] = "excluded (--exclude)"
            continue
        got = next(heads)
        if isinstance(got, OSError):
            inv.skipped[rel] = f"unreadable: {got.strerror or got}"
            continue
        st, head = got
        if not stat.S_ISREG(st.st_mode):
            continue
        info = FileInfo(path=path, rel=rel, size=st.st_size, head=head)
        sniff(info)
        inv.files.append(info)
    return inv


# ---------------------------------------------------------------- sniffing

_adapters = None


def _mddbmeta_adapters():
    global _adapters
    if _adapters is None:
        try:
            from mddbmeta.engines.registry import available_adapters
        except ImportError as exc:  # pragma: no cover - exercised only without the extra
            raise ImportError(
                "mdcif provenance needs mddbmeta's run-file parsers: pip install --no-deps "
                '"mddbmeta @ git+https://github.com/ImeCMR/mddbmeta@4991dfb18ed53707d4d95afd'
                '34a2ac4265cbf07b" (see environment.yml)') from exc
        _adapters = {name: cls() for name, cls in sorted(available_adapters().items())}
    return _adapters


_GROUP_LINE = re.compile(r"^\s*-\S")
_JOB_ENGINES = [
    ("amber", "pmemd/sander", re.compile(r"\b(pmemd|sander)(\.[\w.]+)?\b")),
    ("gromacs", "gmx mdrun", re.compile(r"\b(gmx\w*\s+mdrun|mdrun(_mpi)?)\b")),
    ("namd", "namd2/namd3", re.compile(r"\bnamd[23]\b")),
    ("meld", "launch_remd", re.compile(r"\blaunch_remd\w*\b")),
]
_PLUMED = re.compile(r"^\s*(METAD|OPES\w*|PBMETAD|RESTRAINT|UPPER_WALLS|LOWER_WALLS|PRINT)\b",
                     re.MULTILINE)
_PICKLE = re.compile(rb"^\x80[\x02-\x05]")


def _text(head: bytes) -> str | None:
    return None if b"\x00" in head[:1024] else head.decode("utf-8", errors="replace")


def _extra(info: FileInfo) -> list[Claim]:
    """Sniffers for files mddbmeta does not recognise."""
    name = info.path.name.lower()
    head = info.head
    out: list[Claim] = []
    if _PICKLE.match(head):
        eng = "meld" if info.path.parent.name == "Data" and name.endswith(".dat") else "any"
        return [Claim(eng, "pickle", "pickle", 0.99, "Python pickle (magic bytes 0x80 0x02-05)")]
    if name.endswith(".edr") and b"\x00" in head[:64]:
        out.append(Claim("gromacs", "edr", "energy", 0.6, "binary file with extension .edr"))
    if head.startswith(b"OpenMM Binary Checkpoint"):
        out.append(Claim("openmm", "openmm_chk", "checkpoint", 0.95,
                         "header 'OpenMM Binary Checkpoint'"))
    elif name.endswith(".chk") and b"\x00" in head[:1024]:
        out.append(Claim("openmm", "openmm_chk", "checkpoint", 0.5,
                         "binary file with extension .chk"))
    text = _text(head)
    if text is None:
        return out
    lines = [ln for ln in text.splitlines() if ln.strip() and not ln.lstrip().startswith("#")]
    complete = lines[:-1] if len(head) == HEAD_BYTES else lines
    if complete and all(_GROUP_LINE.match(ln) for ln in complete) and any(
            re.search(r"(^|\s)-i\s", ln) for ln in complete) and any(
            re.search(r"(^|\s)-(o|p)\s", ln) for ln in complete):
        out.append(Claim("amber", "groupfile", "replica_exchange", 0.9,
                         "every line holds sander/pmemd options (-i, -o, -p)"))
    if text.startswith("log started:") and ("leaprc" in text or "Loading parameters" in text):
        out.append(Claim("amber", "leap", "build", 0.8, "tleap log ('log started:', leaprc)"))
    if text.startswith("# Replica Exchange log file") or (
            "# exchange" in text and "Rep#" in text):
        out.append(Claim("amber", "remlog", "replica_exchange", 0.95,
                         "header '# Replica Exchange log file' / 'Rep#'"))
    if text.startswith("# MELD ADAPT history") or "# ADAPT step" in text:
        out.append(Claim("amber", "meld_adapt", "replica_exchange", 0.9,
                         "header '# MELD ADAPT history'"))
    if re.match(r"\s*NSTEP\s*=\s*\d+\s+TIME\(PS\)", text) and ("mdinfo" in name or "EPtot" in text):
        out.append(Claim("amber", "mdinfo", "info", 0.85,
                         "starts with an 'NSTEP = ... TIME(PS) =' energy record (mdinfo)"))
    if re.search(r"^\s*(TSCALE|UNITS\s+meld|COLL(ECTION)?\s+\S+\s+ACTIVE)\b", text,
                 re.MULTILINE | re.IGNORECASE) or name.endswith(".indxf"):
        out.append(Claim("amber", "meld_indxf", "restraints", 0.85,
                         "MELD restraint index (TSCALE / COLL records or .indxf)"))
    elif re.search(r"^\s*&rst\b", text, re.MULTILINE | re.IGNORECASE) or name.endswith(".disang"):
        out.append(Claim("amber", "disang", "restraints", 0.8, "Amber NMR restraints (&rst)"))
    if re.search(r"^\s*parm\s+\S+", text, re.MULTILINE) and re.search(
            r"^\s*(outparm|hmassrepartition)\b", text, re.MULTILINE):
        out.append(Claim("amber", "parmed", "build", 0.8, "ParmEd script (parm / outparm)"))
    if text.startswith("#!") or "#SBATCH" in text or "#PBS" in text:
        for eng, label, rx in _JOB_ENGINES:
            if rx.search(text):
                out.append(Claim(eng, "job_script", "job_script", 0.6,
                                 f"shell/batch script that runs {label}"))
    if _PLUMED.search(text) and ("ARG=" in text or "LABEL=" in text):
        out.append(Claim("any", "plumed", "enhanced_sampling", 0.8, "PLUMED input"))
    return out


def sniff(info: FileInfo) -> None:
    """Fill ``info.claims`` from every mddbmeta adapter and the extra sniffers."""
    for engine, adapter in _mddbmeta_adapters().items():
        try:
            res = adapter.sniff(info.path, info.head)
        except Exception as exc:  # a sniffer must never stop the scan
            info.error = f"{engine} sniffer failed: {exc}"
            continue
        if res is None:
            continue
        role = FORMAT_ROLES.get(res.format, str(res.kind.value))
        info.claims.append(Claim(engine, res.format, role, float(res.score),
                                 f"mddbmeta {engine} sniffer: {res.format}"))
    info.claims += _extra(info)
    # MELD setup scripts also look like OpenMM scripts: the MELD claim explains the file
    if any(c.format == "meld_setup" for c in info.claims):
        info.claims = [c for c in info.claims if c.format != "openmm_script"]
    # a NetCDF named block_NNNNNN.nc is MELD's data store, not an Amber trajectory
    if any(c.format == "meld_block" for c in info.claims):
        info.claims = [c for c in info.claims if not c.format.startswith("netcdf")]


# ---------------------------------------------------------------- engine choice

@dataclass
class EngineChoice:
    engine: str | None
    scores: dict[str, float]
    evidence: dict[str, list[str]]      # engine -> files that show a run of it
    reason: str
    ambiguous: bool = False


def choose_engine(files: list[FileInfo], requested: str | None = None) -> EngineChoice:
    scores: dict[str, float] = {}
    evidence: dict[str, list[str]] = {}
    for f in files:
        per_engine: dict[str, Claim] = {}
        for c in f.claims:
            if c.shared or c.engine == "any" or c.role not in RUN_ROLES | {"job_script"}:
                continue
            if c.engine not in per_engine or c.score > per_engine[c.engine].score:
                per_engine[c.engine] = c
        for eng, c in per_engine.items():
            scores[eng] = scores.get(eng, 0.0) + ROLE_WEIGHT.get(c.role, 0.5) * c.score
            if c.role in RUN_ROLES:
                evidence.setdefault(eng, []).append(f"{f.rel} ({c.format})")
    if requested:
        return EngineChoice(requested, scores, evidence, f"--engine {requested}")
    runs = {e: v for e, v in evidence.items() if v}
    if not runs:
        return EngineChoice(None, scores, evidence,
                            "no control or log file of a supported engine was recognised")
    if len(runs) > 1:
        return EngineChoice(None, scores, evidence,
                            "control/log files of more than one engine: "
                            + "; ".join(f"{e}: {', '.join(v[:4])}" + (" ..." if len(v) > 4
                                                                      else "")
                                        for e, v in sorted(runs.items())),
                            ambiguous=True)
    eng = next(iter(runs))
    return EngineChoice(eng, scores, evidence,
                        f"{len(runs[eng])} control/log file(s) of {eng}: "
                        + ", ".join(runs[eng][:4]) + (" ..." if len(runs[eng]) > 4 else ""))
