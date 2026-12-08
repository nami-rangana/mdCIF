# Project proposal: a minimal shareable unit for MD trajectories

*Summary of the proposal from the PI (2026-10). The original email lives with the PI; this file is the working summary.*

## Motivation

- The PDB succeeds because of one central, shareable object (PDB, now mmCIF). Users from any
  community can use it without knowing whether the structure came from crystallography, NMR or
  cryo-EM. Raw data (density maps, peak lists) is available but hidden unless wanted.
- MD trajectories are excellent for the MD community and for AI training, but poor for
  communication *across* communities: they are large, engine-specific and need expertise.
- Cluster centroids are easy to use but only capture states, not dynamics.
- Elastic network model (ENM) PDBs are widely used to approximate functional motions.
  Since MD gives us the ensemble of each cluster, **quasi-harmonic analysis / PCA of each cluster
  gives better motions than ENMs**.

## Proposal 1 — the MD object (an mmCIF file)

1. **Multi-model** file containing the top cluster centroids (multi-model mmCIF already exists).
2. **Provenance** in mmCIF metadata: simulation type and conditions, and how clustering and PCA
   were done.
3. For **each model**, its top ~3 eigenvectors, with eigenvalue and % variance explained.

## Proposal 2 — the MD object reader

A ChimeraX plugin (and PyMOL if possible) that can:

1. Read the mmCIF object and animate between models.
2. Animate along each model's own eigenvectors.
3. Show porcupine plots for a model and its eigenvectors.

## Clustering choice (2026-10-06)

Frames are clustered with HDBSCAN on their projections onto the top 3 global PCs, and those
3 PCs are stored in the file (with the frame projections), so anyone can see the clusters
from the file alone. k-means was dropped (2026-10-07); any other clustering can be plugged in
(a scikit-learn-style estimator, or per-frame labels from any tool) and is recorded in the file.

## Constraint

Compatible with **PDB-IHM** (<https://pdb-ihm.org/>), the integrative structural biology archive
started by Andrej Sali's group: reuse IHM/PDBx categories and python-ihm wherever possible.

## Deliverables

- `mdcif` Python package + CLI: trajectory → clustered, mode-annotated mmCIF (and BinaryCIF).
- Draft format spec + DDL2 extension dictionary, validated with python-ihm.
- ChimeraX bundle and PyMOL plugin with model switching, mode animation and porcupine plots.
- Worked examples: a public trajectory (AdK closed → open) and a MELD folding run of GB1
  written as an edited copy of PDB 3GB1 (`examples/create/`).

## Milestones

| | Milestone | Done when |
|-|-----------|-----------|
| M0 | Scaffold | Repo, environment, stubs, smoke test pass |
| M1 | Analysis | AdK → align → cluster → centroids → per-cluster PCA/QHA (top 3) → overlap with ANM |
| M2 | Format | Writer/reader with `_mdcif_` categories; round-trip + dictionary validation tests pass |
| M3 | ChimeraX | Model switching, per-model mode animation, porcupine plots |
| M4 | PyMOL | Same three features (states, mode animation, CGO porcupines) |
| M5 | Sharing | Spec write-up for the PI; possible proposal to the IHM working group |

## Open questions for the PI

- How many centroids by default (fixed *k*, or population threshold)?
- CA-only modes, or heavy atoms too?
- Mass-weighted (true quasi-harmonic) or plain Cartesian PCA as the default?
- Where should the full trajectory live (Zenodo, MDDB, institutional repository) for the DOI link?
