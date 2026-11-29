"""Build tests/data/remd_openmm_meld from a tiny OpenMM-MELD run (see make_meld_fixture.sh).

Copies the run's Data/Blocks without velocities (recompressed), the first model of
Data/trajectory.pdb and the setup script; never the pickles (Data/*.dat). fixture.json records
what the tests check, computed here straight from the NetCDF variables, not with mdcif.remd.
"""

import hashlib
import json
import math
import shutil
import sys
from pathlib import Path

import netCDF4
import numpy as np

SKIP = {"velocities"}


def copy_block(src, dst):
    with netCDF4.Dataset(str(src)) as a, netCDF4.Dataset(str(dst), "w", format="NETCDF4") as b:
        for name, dim in a.dimensions.items():
            b.createDimension(name, None if dim.isunlimited() else dim.size)
        for name, var in a.variables.items():
            if name in SKIP:
                continue
            fill = getattr(var, "_FillValue", None)
            v = b.createVariable(name, var.dtype, var.dimensions, zlib=True, complevel=9,
                                 fill_value=fill)
            v.setncatts({k: var.getncattr(k) for k in var.ncattrs() if k != "_FillValue"})
            v[...] = var[...]
        b.setncatts({k: a.getncattr(k) for k in a.ncattrs()})


def main(src, dst):
    src, dst = Path(src), Path(dst)
    if dst.exists():
        shutil.rmtree(dst)
    (dst / "Data" / "Blocks").mkdir(parents=True)
    blocks = sorted((src / "Data" / "Blocks").glob("block_*.nc"))
    for b in blocks:
        copy_block(b, dst / "Data" / "Blocks" / b.name)
    lines = []
    with open(src / "Data" / "trajectory.pdb") as fh:
        for line in fh:
            lines.append(line)
            if line.startswith("END"):
                break
    (dst / "Data" / "trajectory.pdb").write_text("".join(lines))
    shutil.copy(src / "setup_meld.py", dst / "setup_meld.py")

    # facts, straight from the blocks (shared growing time axis)
    cols, prev = [], 0
    for b in blocks:
        with netCDF4.Dataset(str(b)) as ds:
            n = ds.dimensions["timesteps"].size
            start = prev if 0 < prev < n else 0
            al = np.ma.filled(ds.variables["alphas"][:, start:n], np.nan)
            em = np.ma.filled(ds.variables["energy_matrix"][:, :, start:n], np.nan)
            n_rep, n_atoms = ds.dimensions["n_replicas"].size, ds.dimensions["n_atoms"].size
        for k in range(n - start):
            s = start + k
            if s >= 1 and np.all(np.isfinite(al[:, k])) and np.all(np.isfinite(em[:, :, k])):
                cols.append((s, al[:, k]))
        prev = n
    sections, first = [], cols[0][0]
    for (s, a), (_, b) in zip(cols[1:], cols[:-1], strict=True):
        if np.any(np.abs(a - b) > 1e-9):
            sections.append([first, s])
            first = s
    sections.append([first, cols[-1][0] + 1])
    text = (src / "setup_meld.py").read_text()
    ramp_end = int(math.ceil(float(text.split("RAMP_END = ")[1].split()[0])))
    files = sorted(p for p in dst.rglob("*") if p.is_file())
    info = {
        "kind": "openmm_meld",
        "source_run": str(src),
        "made_by": "tests/make_meld_fixture.sh (MELD 0.6.1, OpenMM 7.7, Reference platform)",
        "n_replicas": n_rep, "n_atoms": n_atoms, "n_steps_stored": len(cols),
        "ramp_end": ramp_end, "sections": sections,
        "not_copied": "velocities; Data/*.dat (pickles); trajectory.pdb after its first model",
        "sha256": {str(p.relative_to(dst)): hashlib.sha256(p.read_bytes()).hexdigest()
                   for p in files},
        "sizes": {str(p.relative_to(dst)): p.stat().st_size for p in files},
    }
    (dst / "fixture.json").write_text(json.dumps(info, indent=1) + "\n")
    print(json.dumps({k: v for k, v in info.items() if k not in ("sha256", "sizes")}, indent=1))
    print("total", sum(info["sizes"].values()), "bytes")


if __name__ == "__main__":
    main(*sys.argv[1:3])
