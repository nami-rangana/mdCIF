# Creating MDShO files: tutorials

**Never used Python or Jupyter?** Read [../START_HERE.md](../START_HERE.md) first: it shows how
to install everything, open a notebook and run it, and explains the terms used here.

Seven notebooks. Most use the same simulation: the protein G B1 domain (GB1, 56 amino acids)
folding in a MELD × Amber simulation. Start with `1_basic`, which explains the whole method;
the others are short and build on it.

| Tutorial | What you learn | Data | Internet | Time |
|---|---|---|---|---|
| [`1_basic`](1_basic/1_basic.ipynb) | the whole method, step by step: watch the protein fold, find its main shapes, pick one structure per shape, find how each shape moves, save it all in one mmCIF file and read it back | GB1 | for the download | < 1 min |
| [`2_custom_clustering`](2_custom_clustering/2_custom_clustering.ipynb) | group the frames your own way: another clustering method, or groups made with any other tool | GB1 | – | < 1 min |
| [`3_cli`](3_cli/3_cli.ipynb) | the same from the terminal, without writing Python (run 2 first) | GB1 | – | ~1 min |
| [`4_massweighted_heavy_atoms`](4_massweighted_heavy_atoms/4_massweighted_heavy_atoms.ipynb) | use all heavy atoms instead of one atom per amino acid, with mass-weighted motions | GB1 | – | < 1 min |
| [`5_mddb`](5_mddb/5_mddb.ipynb) | start from a published simulation in the [MDDB](https://mddbr.eu) archive; the run conditions are filled in from the archive's record | downloads its own (17 MB) | yes | ~3 min the first time |
| [`6_provenance`](6_provenance/6_provenance.ipynb) | let mdsho fill in how the simulation was run (program, force field, temperature…) from the run's own files and the PDB entry | GB1 | yes | < 1 min |
| [`7_remd`](7_remd/7_remd.ipynb) | combine every copy of a replica-exchange simulation into one ensemble at the temperature you choose (reweighting); part 2, a MELD run of 1POU, only on HiPerGator | villin | – | ~3 min |

**Data:** the first code cell of each tutorial checks for the files it needs in
`examples/data/` and downloads them if they are missing (once; the others reuse them). See
[Data](#data-not-committed) below.

Each folder holds its notebook, its `provenance.yaml` (the run conditions that go into the file)
and everything the notebook writes:

```
1_basic/               gb1_meld_300K.cif / .bcif, figures/ (Figs. 2-4: vector PDF + 600-dpi PNG)
2_custom_clustering/   gb1_gmm.cif, gb1_rmsd.cif, labels_rmsd.txt, figures/ (Fig. 1)
3_cli/                 gb1.cif, gb1_landscape.png, gb1_leaf.bcif, gb1_labels.cif
4_massweighted_heavy_atoms/   gb1_heavy_mw.cif
5_mddb/                provenance.yaml (written by mdsho fetch), gb1_mddb.cif, figures/ (Fig. 1)
6_provenance/          gb1_drafted.yaml + gb1_drafted_report.md (written by mdsho provenance),
                       provenance.yaml (the draft, completed), gb1_auto.cif, figures/ (Fig. 1)
7_remd/                provenance.yaml (villin), provenance_1pou.yaml, villin_300K_weights.npz/.log,
                       villin_300K.cif, 1pou_weights.npz/.log, 1pou_meld.cif,
                       villin_cli.npz/.log/.cif, figures/ (Figs. 1-2)
```

The `--labels` example in `3_cli` reads `../2_custom_clustering/labels_rmsd.txt`, so run 2
before 3.

### In more detail (for MD users)

- **1_basic:** the folding as a movie, PCA of the trajectory from 50 ns on, HDBSCAN states on
  PCs 1–3, one medoid per state, each state's three largest modes, a tour of the `_mdsho_`
  categories read back from the file (the saved outputs show draft 0.5; the committed `.cif`
  files are 1.0), 3D views.
- **2_custom_clustering:** `cluster(traj, GaussianMixture(...))` (any scikit-learn-style
  estimator) and `cluster(traj, labels=...)` from an RMSD-to-3GB1 rule.
- **3_cli:** `mdsho build`, `info`, `validate`, `landscape`, and the main options.
- **4_massweighted_heavy_atoms:** C, N and O atoms, quasi-harmonic modes per state; what
  changes in the file; the same with `mdsho build --selection ... --mass-weighted`.
- **5_mddb:** `mddb.fetch` / `mdsho fetch` on MD-A000GI (GB1, 1 µs, explicit water; strided,
  heavy atoms), `provenance.yaml` from the entry's metadata, the file as an edited copy of
  2GB1.
- **6_provenance:** `draft(RUN, pdb="3GB1")` / `mdsho provenance RUN --pdb 3GB1`: `simulation`
  from the run files, `system` from the PDB entry (sequence checked), related MDDB / PDB-IHM
  entries listed; AMBER, GROMACS, NAMD and OpenMM runs compared (Fig. 1).
- **7_remd:** `remd.reweight` / `mdsho reweight` (MBAR, pymbar's log shown) on an Amber T-REMD
  run of villin (2F4K), the weighted build (populations = shares of the weight), a consistency
  check against the 300 K frames alone; a MELD × OpenMM run of 1POU (sections of constant α, the
  RAMP); the same with `mdsho reweight` + `mdsho build --weights`.

## The simulation

GB1 folded from an extended chain with MELD (30-replica temperature + Hamiltonian exchange,
ff19SB, GB-Neck2 implicit solvent, Amber 24). The MDShO files summarize the 300 K replica and
are written as an edited copy of 3GB1 (solution NMR): same entity, chain, numbering, source and
citations; the 32 NMR models are replaced by the MD cluster medoids, superposed on NMR model 1.
`provenance.yaml` records the run conditions (from the run's `leap.in`, `meld.mdin.001`,
`meld.groupfile`, `restraints.indxf`).

## Data (not committed)

The tutorials call `mdsho.tutorial.ensure_data(...)` in their first code cell; it downloads the
tutorial data archive into `examples/data/` when the files are missing.

```
examples/data/3gb1/meld/   3gb1_HMR.prmtop, meld.nc.001 (replica 1 = 300 K, 2 GB), run inputs;
                           for 6_provenance also the run's leap.log, meld.mdout.001 (169 MB),
                           meld.mdinfo.001, rem.log (20 MB), all 30 meld.mdin.NNN, restraints.disang
examples/data/mddb/        downloaded by 5_mddb (MD-A000GI/md1.pdb, md1.xtc, md1.json; 17 MB)
examples/data/2f4k/trem/   for 7_remd: villin T-REMD (6 replicas at 300-345 K, 250 ns each, in two
                           pieces; 255 MB): 2f4k.prmtop; the first 292 ps from sander (remd.groupfile,
                           remd.mdin/.nc/.mdout.001-006, rem.log); the GPU continuation from pmemd
                           (ext01.groupfile, ext01.mdin.001-006, ext01.nc.001-006 = one frame every
                           100 ps, 17.5 MB each, ext01.rem.log 122 MB, start.rst*); README.txt
```

Part 2 of `7_remd` reads a MELD × OpenMM run of 1POU in place (another lab member's, read only,
HiPerGator only): `/orange/alberto.perezant/imesh.ranaweera/test_softwares/test_grappa/systems/1POU`.
Without it, the notebook skips part 2.

`6_provenance` also reads the short GROMACS, NAMD, OpenMM and sander runs in
`tests/data/runprov/`, which are in the repository.

3GB1 itself is downloaded from RCSB on first use and cached in `~/.cache/mdsho/pdb`. In Amber
MELD runs each `meld.nc.NNN` holds one condition (constant `temp0` / `remd_indices`), so replica
1 needs no demultiplexing; `name.nc.001` is read as NetCDF.

## Running

Interactively (see [../START_HERE.md](../START_HERE.md)):

```bash
conda activate mdsho
cd examples
jupyter lab                   # then open create/1_basic/1_basic.ipynb, Run > Run All Cells
```

Or run a whole notebook from the terminal, without opening it (the results are saved into the
notebook):

```bash
cd examples/create/1_basic
jupyter nbconvert --to notebook --execute --inplace 1_basic.ipynb
```

The whole of `1_basic` as one command (from `examples/create/1_basic/`):

```bash
mdsho build ../../data/3gb1/meld/3gb1_HMR.prmtop ../../data/3gb1/meld/meld.nc.001 \
    --provenance provenance.yaml --start 25000 --step 10 --output gb1_meld_300K.cif
```

`--start 25000 --step 10` = 50–403.65 ns every 20 ps (17,683 frames; ~6 s).

### Running on HiPerGator

Run the notebooks on a compute node, not a login node:

```bash
srun --account=alberto.perezant --qos=alberto.perezant --cpus-per-task=8 --mem=32gb \
     --time=01:00:00 --pty bash
module load conda
conda activate mdsho
export PYTHONPATH=            # the Amber module's python3.12 site-packages leak in otherwise
cd examples/create/1_basic
jupyter nbconvert --to notebook --execute --inplace 1_basic.ipynb
```

For an interactive notebook, use a Jupyter session from Open OnDemand with the `mdsho` kernel.
`5_mddb` is light (10,000 frames of 56 Cα atoms), so a login node is fine for it; most of its
first run is the MDDB server cutting the trajectory (about 3 min).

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
The NMR models project inside the folded basin, just off its densest part.

## View

Python, no plugin: [`../view/python/view_mdsho.ipynb`](../view/python/view_mdsho.ipynb) reads
`1_basic/gb1_meld_300K.cif` with `mdsho.reader.read_mdsho` and, with `mdsho.view.MdshoViewer`,
shows the models, draws each state's three modes as porcupine plots and plays them as movies
(py3Dmol). ChimeraX: [`../view/chimerax/`](../view/chimerax/README.md), step by step in
[`../view/chimerax/tutorial.md`](../view/chimerax/tutorial.md).

PyMOL (`viewers/pymol-mdsho`, step by step in [`../view/pymol/tutorial.md`](../view/pymol/tutorial.md)),
from the repository root:

```
load examples/create/1_basic/gb1_meld_300K.cif, gb1
mdsho_morph gb1
mdsho_animate gb1_m1, mode=1, amplitude=3
mdsho_porcupine gb1_m1, mode=1, scale=3
mdsho_animate gb1_m2, mode=1, scope=global
```

ChimeraX (`viewers/chimerax`, after `devel install`):

```
mdsho open examples/create/1_basic/gb1_meld_300K.cif
mdsho morph #1
mdsho animate #1.1 mode 1 amplitude 3
mdsho porcupine #1.1 mode 1 scale 3
open 3gb1          # already superposed: the models sit on NMR model 1
```
