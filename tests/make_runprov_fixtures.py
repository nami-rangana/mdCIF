"""Rebuild tests/data/runprov/ (fixtures for tests/test_runprov.py) from real runs.

Sources (HiPerGator, see tests/data/runprov/README.md):
  - the GB1 MELD run (pmemd.cuda.MPI, -rem 6, 30 rungs): MELD_3GB1
  - tiny runs of a solvated ACE-ALA-GLY-ALA-NME made for this purpose in scratch/runprov/src/:
    sander (min -> heat -> equil -> prod1 -> prod2), GROMACS 2022.3 (em -> nvt -> md),
    NAMD 2.14b1 (amber on) and OpenMM 7.7.

Every text file is copied with host names, user paths and e-mail addresses replaced; large
files are trimmed (mdout: head + last record; XML: root element + box + barostat; DCD: header +
first frame; tpr: header). Run: python tests/make_runprov_fixtures.py
"""

import re
import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
OUT = REPO / "tests" / "data" / "runprov"
MELD_3GB1 = Path("/blue/alberto.perezant/t.desilva/meld-amber/3GB1")
TINY = REPO / "scratch" / "runprov" / "src"

SUBS = [
    (re.compile(r"/orange/\S*?/amber/install"), "/opt/amber"),
    (re.compile(r"/blue/\S*?/amber_L4"), "/opt/amber"),
    (re.compile(r"/(blue|orange|home)/[\w./-]+"), "/home/user/run"),
    (re.compile(r"(Hostname:\s*)\S+"), r"\1node01"),
    (re.compile(r"(By user:\s*).*"), r"\1user"),
    (re.compile(r"(On host:\s*).*"), r"\1node01"),
    (re.compile(r"[\w.+-]+@[\w-]+\.[\w.]+"), "user@example.org"),
    (re.compile(r"\bt\.desilva\b"), "user"),
    (re.compile(r"\balberto\.perezant\b"), "group"),
    (re.compile(r"\b(login\d+\.ufhpc|c\d{4}a-s\d+(\.ufhpc)?)\b"), "node01"),
]


def clean(text: str) -> str:
    for rx, rep in SUBS:
        text = rx.sub(rep, text)
    return text


def copy_text(src: Path, dst: Path, lines: slice | None = None, tail: int = 0) -> None:
    text = src.read_text(errors="replace").splitlines(keepends=True)
    if lines is not None:
        kept = text[lines] + (text[-tail:] if tail else [])
    else:
        kept = text
    dst.parent.mkdir(parents=True, exist_ok=True)
    dst.write_text(clean("".join(kept)))


def head_bytes(src: Path, dst: Path, n: int) -> None:
    dst.parent.mkdir(parents=True, exist_ok=True)
    with open(src, "rb") as fh:
        dst.write_bytes(fh.read(n))


def dcd_first_frame(src: Path, dst: Path) -> None:
    """DCD header + first frame (frame size from the header's atom count and cell flag)."""
    import struct
    data = src.read_bytes()
    # block 1 (84 bytes), title block, natom block
    pos = 4 + 84 + 4
    has_cell = struct.unpack("<i", data[4 + 4 * 11: 4 + 4 * 12])[0] == 1
    (tlen,) = struct.unpack("<i", data[pos:pos + 4])
    pos += 4 + tlen + 4
    pos += 4 + 4 + 4
    (natom,) = struct.unpack("<i", data[pos - 8:pos - 4])
    frame = (4 + 48 + 4 if has_cell else 0) + 3 * (4 + 4 * natom + 4)
    out = data[:pos + frame]
    for name in (b"t.desilva", b"alberto.perezant"):  # DCD title: "CREATED BY USER: ..."
        out = out.replace(name, b"user".ljust(len(name)))
    dst.write_bytes(out)


def openmm_xml_trim(src: Path, dst: Path, keep_force: str | None = None) -> None:
    text = src.read_text()
    root = re.search(r"<(System|State|Integrator) [^>]*>", text).group(0)
    tag = root[1:].split()[0]
    box = re.search(r"\t*<PeriodicBoxVectors>.*?</PeriodicBoxVectors>\n", text, re.S)
    parts = ['<?xml version="1.0" ?>\n', root + "\n", box.group(0) if box else ""]
    if keep_force:
        force = re.search(rf"\t*<Force [^>]*type=\"{keep_force}\"[^>]*/>\n", text)
        parts += ["\t<Forces>\n", force.group(0), "\t</Forces>\n"]
    parts.append(f"</{tag}>\n")
    dst.write_text("".join(parts))


def gb1():
    d = OUT / "amber_meld_3gb1"
    if d.exists():
        shutil.rmtree(d)
    for name in ["meld.groupfile", "leap.in", "leap.log", "HMR.in", "restraints.indxf",
                 "meld.mdinfo.001", "run.sh"] + [f"meld.mdin.{i:03d}" for i in range(1, 31)]:
        copy_text(MELD_3GB1 / name, d / name)
    copy_text(MELD_3GB1 / "meld.mdout.001", d / "meld.mdout.001", slice(0, 330), tail=14)
    copy_text(MELD_3GB1 / "rem.log", d / "rem.log", slice(0, 70))
    c = MELD_3GB1 / "100cont"
    for name in ["meld.groupfile", "meld.mdout.001"] + [f"meld.mdin.{i:03d}"
                                                        for i in range(1, 31)]:
        copy_text(c / name, d / "100cont" / name)


def amber():
    d = OUT / "amber_npt"
    if d.exists():
        shutil.rmtree(d)
    src = TINY / "amber"
    for name in ["leap.in", "leap.log", "min.in", "heat.in", "equil.in", "prod1.in", "prod2.in",
                 "min.out", "heat.out", "equil.out", "prod1.out", "prod2.out", "mdinfo"]:
        copy_text(src / name, d / name)


def gromacs():
    d = OUT / "gromacs_npt"
    if d.exists():
        shutil.rmtree(d)
    src = TINY / "gromacs"
    for name in ["em.mdp", "nvt.mdp", "md.mdp", "topol.top", "em.log", "nvt.log", "md.log"]:
        copy_text(src / name, d / name)
    shutil.copy(src / "md.xtc", d / "md.xtc")
    head_bytes(src / "md.tpr", d / "md.tpr", 2048)


def namd():
    d = OUT / "namd_amber"
    if d.exists():
        shutil.rmtree(d)
    src = TINY / "namd"
    for name in ["md.namd", "md.log"]:
        copy_text(src / name, d / name)
    dcd_first_frame(src / "md.dcd", d / "md.dcd")


def openmm():
    d = OUT / "openmm_npt"
    if d.exists():
        shutil.rmtree(d)
    src = TINY / "openmm"
    d.mkdir(parents=True)
    for name in ["run_md.py", "log.csv", "integrator.xml"]:
        copy_text(src / name, d / name)
    openmm_xml_trim(src / "system.xml", d / "system.xml", keep_force="MonteCarloBarostat")
    openmm_xml_trim(src / "state.xml", d / "state.xml")
    dcd_first_frame(src / "traj.dcd", d / "traj.dcd")
    head_bytes(src / "state.chk", d / "state.chk", 256)


if __name__ == "__main__":
    which = sys.argv[1:] or ["gb1", "amber", "gromacs", "namd", "openmm"]
    for w in which:
        globals()[w]()
        print("wrote", w)
