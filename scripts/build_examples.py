"""Build, read back and validate an mdcif file for every MD fetched by fetch_mdposit.py.

Each MD fetched into ``<data>/<entry>/`` (``md<N>.pdb``, ``md<N>.xtc``,
``md<N>_provenance.yaml``, see ``mdcif.mddb.fetch``) gives ``<data>/<entry>/<entry>.<N>.cif``;
a summary table goes to ``<data>/summary.md``.

Usage:
    python scripts/build_examples.py --data examples/data/mddb
"""

import argparse
import time
from pathlib import Path

from mdcif.pipeline import build_mdcif
from mdcif.provenance import load_provenance
from mdcif.reader import read_mdcif
from mdcif.validate import MdcifValidationError, validate_mdcif


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--data", type=Path, default=Path("examples/data/mddb"))
    ap.add_argument("--suffix", default=".cif", help=".cif or .bcif")
    args = ap.parse_args()

    rows = []
    for yaml in sorted(args.data.glob("*/md*_provenance.yaml")):
        d, md = yaml.parent, yaml.name.split("_")[0]          # md<N>
        top, traj = d / f"{md}.pdb", d / f"{md}.xtc"
        if not (top.exists() and traj.exists()):
            print(f"{d.name} {md}: incomplete download, skipped")
            continue
        prov = load_provenance(yaml)
        out = d / f"{d.name}.{md[2:]}{args.suffix}"
        t0 = time.perf_counter()
        summary = build_mdcif(top, traj, prov, out, anm=True)
        elapsed = time.perf_counter() - t0
        print(summary.report())
        mode_sets = read_mdcif(out).mode_sets
        try:
            validate_mdcif(out)
            status = "valid"
        except MdcifValidationError as exc:
            status = f"{len(exc.problems)} problem(s)"
            print("\n".join("  " + p for p in exc.problems))
        c = summary.clusters
        pops = "/".join(f"{100 * p / c.populations.sum():.0f}" for p in c.populations)
        pc1 = "/".join(f"{100 * ms.variance_fraction[0]:.0f}" if ms else "-"
                       for ms in summary.mode_sets)
        anm = "/".join(f"{ov[0]:.2f}" if ov is not None else "-" for ov in summary.anm_overlap)
        rows.append(f"| {d.name}.{md[2:]} | {prov.name} | {summary.n_frames} | "
                    f"{summary.n_analysis_atoms} | {c.n_clusters} | {pops} | "
                    f"{'/'.join(f'{p:.1f}' for p in c.precision)} | {pc1} | {anm} | "
                    f"{len(mode_sets)} | {out.stat().st_size / 1024:.0f} | {elapsed:.0f} | "
                    f"{status} |")
    header = ("| MD | system | frames | CA | k | population % | "
              "precision (Å) | PC1 var % | PC1 ANM cum. overlap | models with modes "
              "(read back) | file KB | build s | validation |\n"
              "|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    table = header + "\n" + "\n".join(rows) + "\n"
    (args.data / "summary.md").write_text(table, encoding="utf-8")
    print("\n" + table)


if __name__ == "__main__":
    main()
