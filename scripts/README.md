# scripts

One-off utilities (data fetching, batch conversions, figure generation). Reusable logic belongs
in `src/mdsho/` instead.

| Script | What it does |
|---|---|
| `build_dictionary_docs.py` | Writes `docs/spec/dictionary.md` and the generated data rules from the dictionary (`--check` fails if they are out of date). |
| `rebuild_examples.sh` | Rebuilds every example file from its raw data on HiPerGator (SLURM header; `sbatch scripts/rebuild_examples.sh DATA` from the repository root). Part A re-runs the `examples/create` notebooks in place, part B runs `rebuild_viewer_examples.py`. |
| `rebuild_viewer_examples.py` | Rebuilds `viewers/examples` from the MDDB with the cluster labels stored in each file, compares old and new, validates; files that store only a subsample of frame labels are converted with `mdsho upgrade`. |
| `build_examples.py`, `fetch_mdposit.py` | Fetch MDDB entries and build a file for each (a survey table in `summary.md`). |
