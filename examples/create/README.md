# Creating mdCIF files: tutorials

Seven notebooks. Most use the same simulation: the protein G B1 domain (GB1, 56 residues) folded
with MELD × Amber, written as an edited copy of the PDB entry 3GB1. The fifth starts from a
published simulation of GB1 in the MDDB instead, the sixth drafts `provenance.yaml` from the
GB1 run's own files and the PDB entry, and the seventh pools every replica of two
replica-exchange runs by reweighting them. Start with `1_basic`; the others are short and
assume you have run it.

| Folder | What you learn | Runs in |
|---|---|---|
| [`1_basic/`](1_basic/1_basic.ipynb) | the whole method, step by step in plain language: the folding as a movie, PCA of the trajectory from 50 ns on, HDBSCAN states on PCs 1–3, one medoid per state, each state's three largest modes, a tour of the six new `_mdcif_` categories read back from the file, 3D views, and a glossary | < 1 min |
| [`2_custom_clustering/`](2_custom_clustering/2_custom_clustering.ipynb) | your own clustering instead of HDBSCAN: a scikit-learn-style estimator (a Gaussian mixture) or labels made anywhere (here an RMSD rule) | < 1 min |
| [`3_cli/`](3_cli/3_cli.ipynb) | the same from a terminal: `mdcif build`, `info`, `validate`, `landscape`, and the main options | ~1 min |
| [`4_massweighted_heavy_atoms/`](4_massweighted_heavy_atoms/4_massweighted_heavy_atoms.ipynb) | all C, N and O atoms instead of Cα, and mass-weighted (quasi-harmonic) modes for each state; what changes in the file; the same with `mdcif build --selection ... --mass-weighted` | < 1 min |
| [`5_mddb/`](5_mddb/5_mddb.ipynb) | a published simulation from the [MDDB](https://mddbr.eu) (MD-A000GI: GB1, 1 µs, explicit water): `mddb.fetch` / `mdcif fetch` downloads it (strided, heavy atoms) and **writes `provenance.yaml` from the entry's metadata**; which field comes from where; the file as an edited copy of 2GB1; the same with `mdcif fetch` + `mdcif build` | ~3 min the first time (download), then < 1 min |
| [`6_provenance/`](6_provenance/6_provenance.ipynb) | **`provenance.yaml` filled in for you**: `draft(RUN, pdb="3GB1")` / `mdcif provenance RUN --pdb 3GB1` on the GB1 run folder, shown as a table that fills in live: `simulation` from the run files, `system` from the PDB entry (sequence checked), related MDDB / PDB-IHM entries listed; what you still fill in; the YAML into `mdcif build`; AMBER, GROMACS, NAMD and OpenMM runs (Fig. 1) and the files to keep for each program | < 1 min (compute node; needs internet) |
| [`7_remd/`](7_remd/7_remd.ipynb) | **every replica of a replica-exchange run, reweighted to one target state** (MBAR, pymbar's log shown): `remd.reweight` / `mdcif reweight` on an Amber T-REMD run of villin (2F4K; the target temperature is asked for, here given), where the weight comes from, the weighted build (populations = shares of the weight), a check against the 300 K frames alone, what the file adds; a MELD × OpenMM run of 1POU (sections of constant α, the RAMP, the restrained ensemble at 300 K); the same with `mdcif reweight` + `mdcif build --weights` | ~3 min (compute node; 1POU read in place on `/orange`) |

Each folder holds its notebook, its `provenance.yaml` (the run conditions that go into the file)
and everything the notebook writes:

```
1_basic/               gb1_meld_300K.cif / .bcif, figures/ (Figs. 2-4: vector PDF + 600-dpi PNG)
2_custom_clustering/   gb1_gmm.cif, gb1_rmsd.cif, labels_rmsd.txt, figures/ (Fig. 1)
3_cli/                 gb1.cif, gb1_landscape.png, gb1_leaf.bcif, gb1_labels.cif
4_massweighted_heavy_atoms/   gb1_heavy_mw.cif
5_mddb/                provenance.yaml (written by mdcif fetch), gb1_mddb.cif, figures/ (Fig. 1)
6_provenance/          gb1_drafted.yaml + gb1_drafted_report.md (written by mdcif provenance),
                       provenance.yaml (the draft, completed), gb1_auto.cif, figures/ (Fig. 1)
7_remd/                provenance.yaml (villin), provenance_1pou.yaml, villin_300K_weights.npz/.log,
                       villin_300K.cif, 1pou_weights.npz/.log, 1pou_meld.cif,
                       villin_cli.npz/.log/.cif, figures/ (Figs. 1-2)
```

The `--labels` example in `3_cli` reads `../2_custom_clustering/labels_rmsd.txt`, so run 2
before 3.

## The simulation

GB1 folded from an extended chain with MELD (30-replica temperature + Hamiltonian exchange,
ff19SB, GB-Neck2 implicit solvent, Amber 24). The mdCIF files summarize the 300 K replica and
are written as an edited copy of 3GB1 (solution NMR): same entity, chain, numbering, source and
citations; the 32 NMR models are replaced by the MD cluster medoids, superposed on NMR model 1.
`provenance.yaml` records the run conditions (from the run's `leap.in`, `meld.mdin.001`,
`meld.groupfile`, `restraints.indxf`).

## Data (not committed)

```
examples/data/3gb1/meld/   3gb1_HMR.prmtop, meld.nc.001 (replica 1 = 300 K, 2 GB), run inputs;
                           for 6_provenance also the run's leap.log, meld.mdout.001 (169 MB),
                           meld.mdinfo.001, rem.log (20 MB), all 30 meld.mdin.NNN, restraints.disang
examples/data/mddb/        downloaded by 5_mddb (MD-A000GI/md1.pdb, md1.xtc, md1.json; 17 MB)
examples/data/2f4k/trem/   for 7_remd: villin T-REMD (sander, 6 replicas at 300-345 K, 292 ps):
                           2f4k.prmtop, remd.groupfile, remd.mdin.001-006, rem.log,
                           remd.nc.001-006 (4 MB each), remd.mdout.001-006 (27 MB in all)
```

`7_remd` also reads a MELD × OpenMM run of 1POU in place (another lab member's, read only):
`/orange/alberto.perezant/imesh.ranaweera/test_softwares/test_grappa/systems/1POU`.

`6_provenance` also reads the short GROMACS, NAMD, OpenMM and sander runs in
`tests/data/runprov/`, which are in the repository.

3GB1 itself is downloaded from RCSB on first use and cached in `~/.cache/mdcif/pdb`. In Amber
MELD runs each `meld.nc.NNN` holds one condition (constant `temp0` / `remd_indices`), so replica
1 needs no demultiplexing; `name.nc.001` is read as NetCDF.

## Running

On HiPerGator, run the notebooks on a compute node, not a login node:

```bash
srun --account=alberto.perezant --qos=alberto.perezant --cpus-per-task=8 --mem=32gb \
     --time=01:00:00 --pty bash
conda activate mdcif          # module load conda first
export PYTHONPATH=            # the Amber module's python3.12 site-packages leak in otherwise
cd examples/create/1_basic
jupyter nbconvert --to notebook --execute --inplace 1_basic.ipynb
```

`5_mddb` needs internet (the MDDB, and RCSB for 2GB1). It is light (10,000 frames of 56 Cα
atoms), so a login node is fine for it; most of its first run is the MDDB server cutting the
trajectory (about 3 min).

The whole of `1_basic` as one command (from `examples/create/1_basic/`):

```bash
mdcif build ../../data/3gb1/meld/3gb1_HMR.prmtop ../../data/3gb1/meld/meld.nc.001 \
    --provenance provenance.yaml --start 25000 --step 10 --output gb1_meld_300K.cif
```

`--start 25000 --step 10` = 50–403.65 ns every 20 ps (17,683 frames; ~6 s).

## Result (run stopped at 403.65 of 500 ns)

| | HDBSCAN `eom` (default) | HDBSCAN `leaf` | Gaussian mixture, 3 states |
|---|---|---|---|
| global PCA, % variance PC1/2/3 | 60 / 11 / 8 | same | same |
| clusters (noise) | 2 (0%) | 4 (51%) | 3 (none) |
| model 1 | 95.3% of frames, CA RMSD to 3GB1 2.61 Å, modes 26/20/8% | 26.2%, 2.97 Å | 53.0%, 2.54 Å |
| model 2 | 4.7%, 9.04 Å (misfolded) | 16.3%, 2.78 Å | 42.2%, 3.06 Å |
| models 3–4 | – | 4.7% (misfolded, 9.04 Å), 1.5% (2.63 Å) | 4.7% (misfolded, 9.04 Å) |
| file size | 280 KB (.cif), 148 KB (.bcif) | 180 KB (.bcif) | 315 KB (.cif) |

PC1 separates the misfolded state from the folded basin; PCs 2–3 separate substates inside the
folded basin, which `eom` keeps as one state whose own modes describe the motion between them.
The NMR models project at the edge of the folded basin.

## View

Python, no plugin: [`../view/python/view_mdcif.ipynb`](../view/python/view_mdcif.ipynb) reads
`1_basic/gb1_meld_300K.cif` with `mdcif.reader.read_mdcif` and, with `mdcif.view.MdcifViewer`,
shows the models, draws each state's three modes as porcupine plots and plays them as movies
(py3Dmol). ChimeraX: [`../view/chimerax/`](../view/chimerax/README.md).

PyMOL (`viewers/pymol-mdcif`, step by step in [`../view/pymol/tutorial.md`](../view/pymol/tutorial.md)),
from the repository root:

```
load examples/create/1_basic/gb1_meld_300K.cif, gb1
mdcif_morph gb1
mdcif_animate gb1_m1, mode=1, amplitude=3
mdcif_porcupine gb1_m1, mode=1, scale=3
mdcif_animate gb1_m2, mode=1, scope=global
```

ChimeraX (`viewers/chimerax`, after `devel install`):

```
mdcif open examples/create/1_basic/gb1_meld_300K.cif
mdcif morph #1
mdcif animate #1.1 mode 1 amplitude 3
mdcif porcupine #1.1 mode 1 scale 3
open 3gb1          # already superposed: the models sit on NMR model 1
```
