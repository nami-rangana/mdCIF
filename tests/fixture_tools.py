"""Finish a replica-exchange fixture set after cpptraj wrote its strided copies (make_fixtures.sh).

Not a test module (no ``test_`` prefix). Run with the mdcif env's Python:

    python tests/fixture_tools.py meld|trem SOURCE_RUN SET_DIR --rungs ... --start S --stop E \
        --stride K --cpptraj PATH
    python tests/fixture_tools.py ext SOURCE_RUN SET_DIR --ext-src DIR --segments ext01 ext02 \
        --start S --stride K --cpptraj PATH            (a run continued in segments)

For every trajectory file of the set it:
- checks cpptraj's NetCDF copy against the source frames (coordinates, time, temp0: exact);
- checks the per-frame replica variables cpptraj carries through (``remd_values``, ``remd_crdidx``,
  ``remd_repidx``, ``remd_indices``, ``remd_dimtype``) and appends any it left out;
- writes ``formats/test_small.rNNN.xtc`` from the NetCDF with MDAnalysis at precision 4
  (converted, not cpptraj: cpptraj's XTC writer has no precision option);
then copies the run's inputs, trims ``rem.log`` to the exchanges that hold the energies of the
copied frames (frame f, the end of block f / frames_per_block, pairs with exchange block + 1),
and writes ``fixture.json`` (frame numbers, sources, sizes, sha256).
"""

import argparse
import hashlib
import json
import re
import shutil
import subprocess
from pathlib import Path

import numpy as np

REMD_VARS = ("remd_values", "remd_crdidx", "remd_repidx", "remd_indices", "remd_dimtype")


def _sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _groupfile_entries(path):
    """One dict of flag -> value per groupfile line (``-i``, ``-x``, ``-p``, ...)."""
    entries = []
    for line in Path(path).read_text().splitlines():
        tok = line.split()
        if not tok or tok[0].startswith("#"):
            continue
        entries.append({tok[i]: tok[i + 1] for i in range(len(tok) - 1) if tok[i].startswith("-")})
    return entries


def _mdin_int(path, key):
    m = re.search(rf"\b{key}\s*=\s*([0-9.]+)", Path(path).read_text(), re.IGNORECASE)
    return None if m is None else float(m.group(1))


def finish_netcdf(src, dst, frames):
    """Check cpptraj's copy ``dst`` against ``src`` frames (0-based) and add the REMD variables."""
    import netCDF4

    with netCDF4.Dataset(src) as s, netCDF4.Dataset(dst, "a") as d:
        n = len(d.dimensions["frame"])
        if n != len(frames):
            raise SystemExit(f"{dst}: {n} frames, expected {len(frames)}")
        if not np.array_equal(d["coordinates"][:], s["coordinates"][frames]):
            raise SystemExit(f"{dst}: coordinates differ from {src}")
        if not np.allclose(d["time"][:], s["time"][frames], rtol=0, atol=1e-3):
            raise SystemExit(f"{dst}: times differ from {src}")
        if "temp0" in s.variables and not np.allclose(d["temp0"][:], s["temp0"][frames]):
            raise SystemExit(f"{dst}: temp0 differs from {src}")
        origin = {}
        for name in REMD_VARS:
            if name not in s.variables:
                continue
            var = s[name]
            want = var[frames] if var.dimensions[0] == "frame" else var[:]
            if name in d.variables:  # cpptraj carried it through: values must equal the source
                if not np.array_equal(np.ravel(d[name][:]), np.ravel(want)):
                    raise SystemExit(f"{dst}: {name} differs from {src}")
                origin[name] = "cpptraj, equal to the source"
                if d[name].dimensions != var.dimensions:
                    origin[name] += (f"; dimensions {d[name].dimensions}, source "
                                     f"{var.dimensions}")
                continue
            for dim in var.dimensions:
                if dim not in d.dimensions:
                    d.createDimension(dim, len(s.dimensions[dim]))
            d.createVariable(name, var.dtype, var.dimensions)[:] = want
            origin[name] = "copied from the source by fixture_tools.py"
        meta = {"time_ps": d["time"][:].astype(float).round(4).tolist(), "remd_vars": origin}
        for name in ("temp0", "remd_values", "remd_crdidx", "remd_repidx"):
            if name in d.variables:
                meta[name] = np.ravel(d[name][:]).tolist()
        return meta


def write_xtc(prmtop, nc, xtc):
    import MDAnalysis as mda
    from MDAnalysis.coordinates.XTC import XTCWriter

    u = mda.Universe(str(prmtop), str(nc), format="NCDF")
    with XTCWriter(str(xtc), u.atoms.n_atoms, precision=4) as w:
        for _ in u.trajectory:
            w.write(u.atoms)


def trim_remlog(src, dst, first, last):
    """Copy the header and the exchange blocks ``first..last`` (inclusive) of a rem.log."""
    out, keep, header = [], False, True
    with open(src) as fh:
        for line in fh:
            m = re.match(r"# exchange\s+(\d+)", line)
            if m:
                header = False
                e = int(m.group(1))
                keep = first <= e <= last
                if e > last:
                    break
            if header or keep:
                out.append(line)
    Path(dst).write_text("".join(out))


def adapt_steps(path):
    """Adaptation steps G of a pmemd meld.adapt.log (new ladder holds from block G on)."""
    if not Path(path).exists():
        return []
    return [int(m.group(1)) for m in re.finditer(r"^# ADAPT step\s+(\d+)", Path(path).read_text(),
                                                 re.MULTILINE)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("kind", choices=["meld", "trem"])
    ap.add_argument("source", type=Path)
    ap.add_argument("set_dir", type=Path)
    ap.add_argument("--rungs", type=int, nargs="+", required=True)
    ap.add_argument("--start", type=int, required=True)  # cpptraj frame numbers, 1-based
    ap.add_argument("--stop", type=int, required=True)
    ap.add_argument("--stride", type=int, required=True)
    ap.add_argument("--cpptraj", default="cpptraj")
    a = ap.parse_args()
    src, out = a.source.resolve(), a.set_dir.resolve()

    groupfile = next(p for p in sorted(src.iterdir()) if p.name.endswith("groupfile")
                     and _groupfile_entries(p) and "-rem" in _groupfile_entries(p)[0])
    entries = _groupfile_entries(groupfile)
    first_mdin = src / entries[0]["-i"]
    nstlim, ntwx = _mdin_int(first_mdin, "nstlim"), _mdin_int(first_mdin, "ntwx")
    dt = _mdin_int(first_mdin, "dt")
    per_block = int(nstlim // ntwx)
    prmtop = src / entries[0]["-p"]
    numbers = list(range(a.start, a.stop + 1, a.stride))  # 1-based frame numbers in the source
    frames0 = [f - 1 for f in numbers]
    # frame f is the end of block f / per_block when it falls on a block end; its energy is
    # printed at the top of the next block, i.e. exchange (f / per_block) + 1
    exchanges = {f: (f // per_block) + 1 for f in numbers if f % per_block == 0}

    import netCDF4

    files = {}
    for r in a.rungs:
        e = entries[r - 1]
        nc_src = src / e["-x"]
        with netCDF4.Dataset(nc_src) as ds:
            n_src, natom = len(ds.dimensions["frame"]), len(ds.dimensions["atom"])
        meta = finish_netcdf(nc_src, out / e["-x"], frames0)
        write_xtc(prmtop, out / e["-x"], out / "formats" / f"test_small.r{r:03d}.xtc")
        files[e["-x"]] = {"source": str(nc_src), "source_frames": n_src, "atoms": natom, **meta}

    # inputs a reader needs (small text files and the topology)
    copied = [groupfile.name, prmtop.name]
    for e in entries:
        copied.append(e["-i"])
    for name in ("meld.adapt.log", "restraints.indxf", "restraints.disang"):
        if (src / name).exists():
            copied.append(name)
    for name in dict.fromkeys(copied):
        shutil.copy2(src / name, out / name)
    remlog = entries[0].get("-remlog", "rem.log")
    first, last = min(exchanges.values()), max(exchanges.values())
    if a.kind == "trem":
        first -= 1  # also exchange b of the first frame: sander's remd_values = Temp0 there
    trim_remlog(src / remlog, out / remlog, first, last)

    steps = adapt_steps(src / "meld.adapt.log")
    setting = {f: sum(1 for g in steps if g <= f) for f in numbers}
    version = subprocess.run([a.cpptraj, "--version"], capture_output=True, text=True).stdout
    sizes = {str(p.relative_to(out)): p.stat().st_size for p in sorted(out.rglob("*"))
             if p.is_file() and not p.name.endswith(".cpptraj.log")
             and not p.name.startswith(".")}  # e.g. MDAnalysis' .*.xtc_offsets.npz caches
    info = {
        "kind": a.kind,
        "source_run": str(src),
        "source_layout": {"replicas": len(entries), "frames_per_file": n_src, "atoms": natom,
                          "nstlim": int(nstlim), "ntwx": int(ntwx), "dt_ps": dt,
                          "frames_per_block": per_block, "ps_per_frame": ntwx * dt},
        "rungs": a.rungs,
        "cpptraj": {"version": version.strip(), "trajin": f"{a.start} {a.stop} {a.stride}",
                    "trajout": ["netcdf remdtraj", "dcd", "crd", "pdb model"]},
        "frame_numbers": numbers,
        "exchange_of_frame": {str(f): e for f, e in exchanges.items()},
        "remlog_exchanges": [first, last],
        "adapt_steps": steps,
        "ladder_setting_of_frame": {str(f): s for f, s in setting.items()},
        "energies": f"{remlog} of the source run, exchanges {first}-{last} (frame f pairs with "
                    "exchange f/frames_per_block + 1)"
                    + ("; MELD restraint energies are re-evaluated from the coordinates"
                       if a.kind == "meld" else ""),
        "converted": {f"formats/test_small.r{r:03d}.xtc": "MDAnalysis XTCWriter(precision=4) from "
                      "the NetCDF copy" for r in a.rungs},
        "remd_vars": f"cpptraj carries the source's {', '.join(REMD_VARS)} through to its NetCDF "
                     "copy (per file under files/*/remd_vars); fixture_tools.py checks each "
                     "against the source frames and would append any it left out",
        **({"temperatures": "sander T-REMD: each remd.nc.NNN follows one replica (walker; "
                            "remd_crdidx = file index - 1, constant) while its temperature "
                            "changes. Exchange 1 comes before any MD. Block b (frames 2b-1, 2b) "
                            "runs at rem.log Temp0 of exchange b+1 (= mdout TEMP0), the "
                            "temperature remd_indices / remd_repidx give, and frame 2b's energy "
                            "is Eptot of exchange b+1. sander's remd_values for those frames is "
                            "Temp0 of exchange b, one exchange late."} if a.kind == "trem"
           else {}),
        "files": files,
        "sizes": sizes,
        "sha256": {k: _sha256(out / k) for k in sizes},
    }
    (out / "fixture.json").write_text(json.dumps(info, indent=1) + "\n")
    total = sum(sizes.values())
    print(f"{out.name}: {len(sizes)} files, {total / 1e6:.2f} MB")


def _cntrl_int(path, key, default=0):
    value = _mdin_int(path, key)
    return default if value is None else int(value)


def main_ext(argv):
    """``fixture_tools.py ext``: a T-REMD run continued in segments (make_fixtures.sh trem_ext).

    The first segment is the original run (its cpptraj copy every ``--stride`` frames from
    ``--start`` is already in SET_DIR; checked here), the others are copied whole from
    ``--ext-src`` (groupfile, mdin files, rem.log, trajectories), plus the ``-c`` restart of
    every replica that continues one (irest = 1): its time is the segment's start time.
    """
    ap = argparse.ArgumentParser(prog="fixture_tools.py ext")
    ap.add_argument("source", type=Path)
    ap.add_argument("set_dir", type=Path)
    ap.add_argument("--ext-src", type=Path, required=True)
    ap.add_argument("--segments", nargs="+", required=True)
    ap.add_argument("--start", type=int, required=True)   # cpptraj frame numbers, 1-based
    ap.add_argument("--stride", type=int, required=True)
    ap.add_argument("--cpptraj", default="cpptraj")
    a = ap.parse_args(argv)
    src, ext, out = a.source.resolve(), a.ext_src.resolve(), a.set_dir.resolve()
    import netCDF4

    groupfile = src / "remd.groupfile"
    entries = _groupfile_entries(groupfile)
    first_mdin = src / entries[0]["-i"]
    per_block = int(_mdin_int(first_mdin, "nstlim") // _mdin_int(first_mdin, "ntwx"))
    files, numbers = {}, {}
    for e in entries:
        with netCDF4.Dataset(src / e["-x"]) as ds:
            n_src = len(ds.dimensions["frame"])
        frames0 = list(range(a.start - 1, n_src, a.stride))
        numbers[e["-x"]] = [f + 1 for f in frames0]
        files[e["-x"]] = {"source": str(src / e["-x"]), "source_frames": n_src,
                          **finish_netcdf(src / e["-x"], out / e["-x"], frames0)}
    copied = {name: src / name for name in
              [groupfile.name, entries[0]["-p"], *(e["-i"] for e in entries)]}
    remlog = entries[0].get("-remlog", "rem.log")
    first = a.start // per_block                   # exchange of the first frame, minus 1
    trim_remlog(src / remlog, out / remlog, first, 10**9)
    segments = [{"name": "remd", "source": str(src), "groupfile": groupfile.name,
                 "remlog": f"{remlog} exchanges {first}- (trimmed)",
                 "frames": f"cpptraj trajin {a.start} last {a.stride}"}]
    for name in a.segments:
        g = ext / f"{name}.groupfile"
        seg_entries = _groupfile_entries(g)
        names = [g.name, seg_entries[0]["-remlog"]]
        for e in seg_entries:
            names += [e["-i"], e["-x"]]
            if _cntrl_int(ext / e["-i"], "irest") == 1:   # continues a restart: keep it
                c = Path(e["-c"])
                copied[c.name] = c if c.is_absolute() else ext / c
        copied.update({n: ext / n for n in names})
        segments.append({"name": name, "source": str(ext), "groupfile": g.name,
                         "remlog": seg_entries[0]["-remlog"], "frames": "all"})
    for name, path in copied.items():
        if not (out / name).exists():
            shutil.copy2(path, out / name)
    version = subprocess.run([a.cpptraj, "--version"], capture_output=True, text=True).stdout
    sizes = {p.name: p.stat().st_size for p in sorted(out.iterdir()) if p.is_file()
             and not p.name.startswith((".", "cpptraj.")) and p.name != "fixture.json"}
    info = {
        "kind": "trem_ext",
        "segments": segments,
        "cpptraj": {"version": version.strip(), "trajin": f"{a.start} last {a.stride}",
                    "trajout": ["netcdf remdtraj"]},
        "frame_numbers": numbers,
        "remlog_exchanges": [first, None],
        "restarts": sorted(n for n in copied if ".rst" in n),
        "files": files,
        "sizes": sizes,
        "sha256": {k: _sha256(out / k) for k in sizes},
    }
    (out / "fixture.json").write_text(json.dumps(info, indent=1) + "\n")
    print(f"{out.name}: {len(sizes)} files, {sum(sizes.values()) / 1e6:.2f} MB")


if __name__ == "__main__":
    import sys

    if len(sys.argv) > 1 and sys.argv[1] == "ext":
        main_ext(sys.argv[2:])
    else:
        main()
