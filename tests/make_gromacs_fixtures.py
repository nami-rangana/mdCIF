"""Build tests/data/remd_gromacs_trem and remd_gromacs_lambda from tiny GROMACS -multidir runs.

Source: scratch/remd_src/gromacs/{trem,lambda}/rep0..3 (run.sh there, ``sbatch --wait
run.sh``: GROMACS 2026.0 Intel CPU build, a capped peptide in 1035 waters, NVT, 4 replicas,
exchange every 250 steps). Per replica directory the md.log, ener.edr, dhdl.xvg (lambda) and
topol.tpr are copied unchanged, and rep0 also keeps confout.gro: MDAnalysis 2.10 cannot parse
GROMACS 2026 run inputs (tpx 138), so mdcif.remd.gromacs takes the atoms from it. The
trajectory keeps every 4th frame (MDAnalysis XTCWriter, times kept), so a frame every 2 ps.
fixture.json records what the tests check, read straight from the files.
"""

import hashlib
import json
import re
import shutil
import sys
from pathlib import Path

import MDAnalysis as mda

from mdcif.remd.gromacs import find_topology

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "scratch" / "remd_src" / "gromacs"
KEEP = 4


def build(kind):
    src = SRC / kind
    dst = ROOT / "tests" / "data" / f"remd_gromacs_{kind}"
    if dst.exists():
        shutil.rmtree(dst)
    reps = sorted((d for d in src.iterdir() if d.is_dir() and d.name.startswith("rep")),
                  key=lambda d: int(d.name[3:]))
    info = {"kind": f"gromacs_{kind}", "source_run": str(src), "replicas": [], "frames_kept":
            f"every {KEEP}th frame of traj_comp.xtc (MDAnalysis XTCWriter, times kept)"}
    for d in reps:
        out = dst / d.name
        out.mkdir(parents=True)
        for name in ("md.log", "ener.edr", "topol.tpr", "md.mdp", "dhdl.xvg"):
            if (d / name).exists():
                shutil.copy(d / name, out / name)
        if d == reps[0]:
            shutil.copy(d / "confout.gro", out / "confout.gro")
        u = mda.Universe(str(find_topology(d, log=lambda *a: None)), str(d / "traj_comp.xtc"))
        times = []
        with mda.Writer(str(out / "traj_comp.xtc"), u.atoms.n_atoms) as w:
            for ts in u.trajectory[::KEEP]:
                w.write(u.atoms)
                times.append(round(float(ts.time), 4))
        log = (d / "md.log").read_text(errors="replace")
        ref_t = re.search(r"^\s*ref-t:\s+(\S+)", log, re.M)
        lam = re.search(r"^\s*init-lambda-state\s*=\s*(\S+)", log, re.M)
        info["replicas"].append({"dir": d.name, "ref_t": float(ref_t.group(1)) if ref_t else
                                 None, "init_lambda_state": int(lam.group(1)) if lam else None,
                                 "frame_times_ps": times})
        info["n_exchanges"] = len(re.findall(r"^Replica exchange at step", log, re.M))
    files = sorted(p for p in dst.rglob("*") if p.is_file())
    info["sha256"] = {str(p.relative_to(dst)): hashlib.sha256(p.read_bytes()).hexdigest()
                      for p in files}
    info["sizes"] = {str(p.relative_to(dst)): p.stat().st_size for p in files}
    (dst / "fixture.json").write_text(json.dumps(info, indent=1) + "\n")
    print(kind, sum(info["sizes"].values()), "bytes,", info["n_exchanges"], "exchanges")


if __name__ == "__main__":
    for k in sys.argv[1:] or ["trem", "lambda"]:
        build(k)
