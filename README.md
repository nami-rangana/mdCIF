# mdcif — a shareable mmCIF object for MD trajectories

> Status: **pre-alpha**. The core pipeline (`mdcif provenance | fetch | reweight | build | info |
> validate | landscape`) works end to end (format draft v0.5); the PyMOL plugin and the ChimeraX
> bundle work and are tested in their host applications (commands and windows).

**New to this, or not a programmer?** Start with [examples/START_HERE.md](examples/START_HERE.md):
installing step by step, opening and running the tutorials, and a glossary of the terms.

The PDB works because everyone shares one object (PDB / mmCIF) without needing to know how it
was produced. MD trajectories have no such object: they are large, engine-specific and hard to
use outside the MD community. Cluster centroids are easy to share but lose the dynamics.

**mdcif** packages an MD simulation into a single, PDB-IHM-compatible mmCIF file containing:

1. **Models** — the medoids of the main clusters (multi-model `atom_site`). By default the
   frames are clustered with HDBSCAN on their projections onto the top 3 global PCs; any other
   clustering can be used instead (a scikit-learn-style estimator, or labels from any tool).
2. **Provenance** — simulation engine, force field and conditions, plus how clustering and PCA
   were done (existing PDBx/IHM categories wherever possible, a small `_mdcif_` extension otherwise).
   Given a PDB entry of the same molecule (`--reference 3GB1`), the file reuses its entity,
   chains, numbering, source and citations, and the models are superposed on it.
3. **Essential modes** — the global top-3 PCs (the clustering axes, with their mean structure)
   and, per model, the top *k* (default 3) PCA / quasi-harmonic eigenvectors of its own cluster,
   with eigenvalues and % variance explained. This replaces the elastic-network approximation
   with modes taken from the actual simulated ensemble.
4. **The landscape** — every frame's (or a subsample's) coordinates on PCs 1–3 and its cluster,
   so anyone can redraw the clusters from the file alone (`mdcif landscape`).

…and viewer plugins for **ChimeraX** and **PyMOL** to morph between models, animate along each
model's own modes (or the global PCs), and draw porcupine plots; in a Jupyter notebook,
`mdcif.view.MdcifViewer` does the same with py3Dmol.

Worked example: GB1 folded with MELD × Amber, written as an edited copy of PDB 3GB1 —
[examples/create/](examples/create/README.md) (seven tutorials: the basics, your own
clustering, the command line, heavy atoms with mass-weighted modes, a published simulation
from the MDDB, provenance drafted from a run's own files, and replica-exchange runs reweighted
to one temperature), plus [viewing tutorials](examples/view/) for Python, ChimeraX and PyMOL.

See [docs/proposal.md](docs/proposal.md) for goals and milestones and
[docs/spec/mdcif_spec.md](docs/spec/mdcif_spec.md) for the draft format.

## Repository layout

| Path | Contents |
|------|----------|
| `src/mdcif/` | Core Python package: trajectory loading, clustering, modes, provenance, mmCIF writer/reader/validator, CLI |
| `viewers/chimerax/` | ChimeraX bundle `ChimeraX-MDCIF` (`mdcif ...` commands) |
| `viewers/pymol-mdcif/` | PyMOL plugin `mdcif_pymol` (`mdcif_*` commands and the MDCIF menu's windows) |
| `docs/spec/` | Format spec, IHM/PDBx category mapping, DDL2 extension dictionary |
| `examples/` | Provenance template; 3GB1 MELD example with a walkthrough notebook; `examples/data/` holds local data (git-ignored) |
| `tests/` | pytest suite; small fixtures in `tests/data/` |
| `scripts/` | One-off utilities |

## Setup

### 1. Install the tools (once)

- **Miniforge** (conda + mamba, conda-forge by default): <https://github.com/conda-forge/miniforge>
- **git** (optional; a ZIP download of the repository works too). Windows:
  [Git for Windows](https://git-scm.com/download/win); macOS: `xcode-select --install`; Linux:
  your package manager.
- **UCSF ChimeraX** ≥ 1.6 (only for the ChimeraX bundle): <https://www.cgl.ucsf.edu/chimerax/download.html>

Then get the code:

```bash
git clone https://github.com/nami-rangana/mdCIF.git mdcif
cd mdcif
```

### 2. Create the environment

From the repository root, in a terminal (Windows: Miniforge Prompt; macOS/Linux: any
terminal):

```bash
mamba env create -f environment.yml
```

```bash
conda activate mdcif
```

```bash
pip install -e . --no-deps
```

For `mdcif provenance` and `mdcif reweight` (tutorials 6 and 7), also install mddbmeta's
run-file parsers:

```bash
pip install --no-deps "mddbmeta @ git+https://github.com/ImeCMR/mddbmeta@4991dfb"
```

Developers can check the installation with `pytest` (~30 s).

`mdcif` is installed in editable mode, so code changes take effect without reinstalling. Always
use `--no-deps`: conda provides every dependency and pip must not replace them. After editing
`environment.yml`, run `mamba env update -f environment.yml --prune`.

On Windows with **Smart App Control** on, conda-forge's scipy and scikit-learn DLLs are blocked
("An Application Control policy has blocked this file"); replace them with the PyPI wheels of
the same versions:

```bash
conda remove -n mdcif --force scipy scikit-learn
pip install --no-deps scipy==1.17.1 scikit-learn==1.9.1
```

The env sets `MKL_THREADING_LAYER=TBB` because conda-forge MKL's default threading layer crashes
on win-64.

On Linux (e.g. HiPerGator) the same steps work; clear `PYTHONPATH` if a module (such as Amber's)
puts another Python's site-packages on it, and run trajectory analyses on a compute node
(`srun ...`), not a login node.

### Quick run

```bash
mdcif fetch MD-A000GI --out examples/data/mddb   # an MDDB simulation + its provenance YAML
D=examples/data/mddb/MD-A000GI
mdcif build $D/md1.pdb $D/md1.xtc --provenance $D/md1_provenance.yaml --reference 2GB1 --output gb1.cif
mdcif info gb1.cif
mdcif validate gb1.cif
mdcif landscape gb1.cif
```

**Provenance from your own run.** `mdcif provenance RUN_DIR -o provenance.yaml` drafts the
`simulation:` block from the files an AMBER, GROMACS, NAMD, OpenMM or MELD run wrote (engine and
version, force field, water model, ensemble, temperature, pressure, timestep, length, replicas,
enhanced sampling, frame interval), with a report giving each value's source and confidence.
Unknown values stay empty; nothing is guessed, executed or unpickled. It needs mddbmeta's
parsers (`pip install --no-deps "mddbmeta @ git+https://github.com/ImeCMR/mddbmeta@4991dfb"`).
Add `--pdb 3GB1` to fill `system:` from the PDB entry (after checking the simulated sequence)
and list MDDB simulations and PDB-IHM models of the same protein; `--mddb MD-...` fills
`dataset:` when the trajectory is in the MDDB. Values are printed as they are found.
See [docs/runprov.md](docs/runprov.md) for which files each engine needs.

Useful `mdcif build` options: `--start/--stop/--step` (frame range, e.g. skip equilibration),
`--min-cluster-size`, `--cluster-selection eom|leaf` (HDBSCAN), `--max-models`, `--reference
<PDB ID or mmCIF>`, `--max-projection-points`, `--anm` (compare each cluster's modes with ANM
modes of its medoid), `--format` (if the trajectory format can't be guessed; Amber
`name.nc.001` is recognised).

**Your own clustering.** Save one integer label per analysed frame (after `--start/--stop/
--step`, `-1` = noise) and pass `--labels labels.npy --labels-method "name"`; or, in Python:

```python
from mdcif.pipeline import cluster, load_trajectory, save_mdcif
traj = load_trajectory(top, traj_files, start=25000, step=10)   # read, superpose, global PCA
clusters = cluster(traj, AnyEstimator(...))      # fit_predict on PCs 1-3; or labels=..., or none
save_mdcif("out.cif", traj, clusters, provenance, reference="3GB1")
```

The walkthrough notebook [examples/create/1_basic/1_basic.ipynb](examples/create/1_basic/1_basic.ipynb) does
this step by step on the GB1 MELD run, in plain language: PCA, clusters and medoids, the
modes of each cluster, and a tour of the six new `_mdcif_` categories, with publication-style
figures.

### 3. Load the ChimeraX bundle (development mode)

In the ChimeraX command line (use forward slashes):

```
devel install C:/path/to/mdcif/viewers/chimerax
mdcif open gb1.cif
mdcif modes #1
mdcif morph #1
mdcif animate #1.1 mode 1 amplitude 3
mdcif animate #1.2 mode 1 scope global
mdcif porcupine #1.1 mode 1 scale 3 color orange
```

Re-run `devel install` after changing the bundle. `amplitude`/`scale` are in standard deviations
of the mode.

### 4. Install the PyMOL plugin

In PyMOL (incentive or open-source, 2.x or newer): *Plugin → Plugin Manager → Install New
Plugin → Choose file…*, pick `viewers/pymol-mdcif/__init__.py`, and restart PyMOL (the Plugin
Manager names a plugin after its folder, so it lists this one as `pymol-mdcif`). Then
`load` opens an mdCIF file as one object per model, in a group:

```
load gb1.cif, gb1                           # group gb1: gb1_m1, gb1_m2, ...
mdcif_modes gb1
mdcif_porcupine gb1_m1, mode=1, scale=3
mdcif_animate gb1_m1, mode=1, amplitude=3
mdcif_animate gb1_m2, mode=1, scope=global
mdcif_morph gb1
mdcif_plot distance, /gb1_m1//A/10/CA, /gb1_m1//A/40/CA
```

The **MDCIF** menu opens windows that do the same with sliders (Porcupine, Animate, Analyze);
the Analyze window draws its plots with matplotlib, which the plugin installs into PyMOL's own
Python (pip, in the background) when it loads and PyMOL lacks it; the output says how it went.
Step by step: [examples/view/pymol/tutorial.md](examples/view/pymol/tutorial.md).
Without installing (development): `cd` to your copy of this repository at PyMOL's command line,
then type this on one line; it loads `viewers/pymol-mdcif` as the package `mdcif_pymol` (the
folder's name isn't a Python name):

```
/import importlib.util as u, os, sys; s = u.spec_from_file_location("mdcif_pymol", os.path.abspath("viewers/pymol-mdcif/__init__.py")); m = sys.modules["mdcif_pymol"] = u.module_from_spec(s); s.loader.exec_module(m); m.__init_plugin__()
```

### 5. View in a Jupyter notebook (py3Dmol)

No plugin needed: `mdcif.view.MdcifViewer` draws a file with
[py3Dmol](https://pypi.org/project/py3Dmol/). Each method returns an ordinary py3Dmol view, so
`.show()`, `.rotate()` and `.zoom()` work on it:

```python
from mdcif.view import MdcifViewer, save_png

viewer = MdcifViewer("gb1.cif")
viewer.show()                                  # all models together, one colour each
viewer.show(2)                                 # only model 2 (or show(1, 3), ...)
viewer.porcupine(1).show()                     # model 1: one panel per mode, arrows at 3 sd
viewer.porcupine(2, mode=1, scope="global")    # global mode 1 drawn on model 2
viewer.movie(1).show()                         # model 1 moving along each of its modes
save_png(viewer.porcupine(1, mode=1), "porcupine.png", width_in=3.5)   # needs Chrome
```

Walkthrough: [examples/view/python/view_mdcif.ipynb](examples/view/python/view_mdcif.ipynb).

## Data

Trajectories are never committed (see `.gitignore`). Tests use the small public adenylate
kinase (AdK) trajectories shipped with `MDAnalysisTests`. The tutorials use the GB1 MELD
replica in `examples/data/3gb1/` and a villin T-REMD run in `examples/data/2f4k/`; the first
code cell of each tutorial downloads them there if they are missing (see
[examples/create/](examples/create/README.md#data-not-committed)). Put any other local data in
`examples/data/`.

## License

MIT — see [LICENSE](LICENSE).
