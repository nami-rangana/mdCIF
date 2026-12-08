"""Download several MDDB (MDposit) entries with ``mdcif.mddb.fetch`` (= ``mdcif fetch``).

For each accession, one MD (``MD-A000GI``: the entry's reference MD; ``MD-A000GI.2``: its
second) goes to ``<out>/<entry>/``: ``md<N>.pdb``, ``md<N>.xtc`` (at most ``--max-frames``
frames, strided by the server), ``md<N>.json`` (request + MDDB record) and
``md<N>_provenance.yaml`` (drafted from the entry's metadata). ``build_examples.py`` builds
an mdcif file from each.

Usage:
    python scripts/fetch_mdposit.py MD-A000GI MD-A0006T --out examples/data/mddb
"""

import argparse
from pathlib import Path

from mdcif.mddb import DEFAULT_SELECTION, fetch


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("accessions", nargs="+", help="MDDB accessions, e.g. MD-A000GI")
    ap.add_argument("--out", type=Path, default=Path("examples/data/mddb"))
    ap.add_argument("--max-frames", type=int, default=10000, help="frames per MD, at most")
    ap.add_argument("--selection", default=DEFAULT_SELECTION,
                    help="NGL atom selection applied by the server")
    args = ap.parse_args()
    for acc in args.accessions:
        dl = fetch(acc, args.out, max_frames=args.max_frames, selection=args.selection,
                   verbose=True)
        print(dl.report())


if __name__ == "__main__":
    main()
