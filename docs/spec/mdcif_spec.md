# mdcif format specification — draft v0.5

*Status: draft for discussion. Category and item names may change.*

## 1. Scope

An **mdcif file** is a standard PDBx/mmCIF file following the IHM (integrative/hybrid methods)
extension, so it can be read by any mmCIF reader and is compatible with PDB-IHM. It describes an
MD simulation through:

1. a small number of **representative models** (cluster medoids),
2. **provenance** of the simulation, clustering and mode analysis,
3. **essential modes**: the global PCA of the trajectory (the axes the frames were clustered on)
   and, per model, the PCA / quasi-harmonic modes of its own cluster,
4. the **projection of the trajectory frames** onto the global modes, so anyone can redraw the
   conformational landscape and the clusters from the file alone,
5. for frames pooled from several thermodynamic states (the replicas of a T-REMD, H-REMD or
   MELD run), **how they were reweighted** to one target state and each cluster's weighted
   population there (§3.6).

Readers that do not understand the `_mdcif_` categories ignore them and still see a valid
multi-model structure.

## 2. Design rules

1. Use existing PDBx and IHM categories first (see [category_mapping.md](category_mapping.md)).
2. Add new categories only for information that has no home, under the `_mdcif_` prefix, defined
   in the DDL2 extension dictionary [mdcif_ext.dic](mdcif_ext.dic).
3. Write files with python-ihm so the IHM part is correct by construction; validate against
   PDBx + IHM + `mdcif_ext.dic` with `ihm.dictionary`.
4. Both text mmCIF (`.cif`) and BinaryCIF (`.bcif`) are allowed.
5. When an experimental entry of the same molecule exists, the mdcif file is an *edited copy of
   that entry's description*: same entities, chain IDs, numbering, source organism, sequence
   references and citations; experimental models replaced by MD models (§3.2).

## 3. File content

### 3.1 Analysis (what the numbers mean)

1. Frames `start:stop:step` of the trajectory (e.g. one replica of a replica-exchange run, after
   equilibration) are read on the analysis atoms (default CA).
2. All frames are superposed on their average (two passes). This is the **common frame**.
3. **Global PCA** of the superposed frames (plain Cartesian, never mass-weighted, so that
   projections are well defined). The top modes (at least 3) are kept.
4. **Clustering**: any algorithm that gives one label per frame (noise allowed). Default:
   HDBSCAN on the projections of the frames onto global modes 1–3 (the number of clusters
   follows from the data). The algorithm, what it clustered and its non-default parameters are
   recorded in the clustering step; well-known algorithms map to the IHM clustering methods
   (HDBSCAN/DBSCAN/OPTICS → `Density based threshold-clustering`, k-means → `Partitioning
   (k-means)`, agglomerative → `Hierarchical`, anything else → `Other`). Clusters are numbered
   by population.
5. The **representative** of each cluster is its medoid (lowest mean RMSD to the other members),
   deposited with all heavy atoms, in the common frame.
6. **Cluster modes**: the frames of each cluster are superposed on its medoid and the top
   modes (default 3) of their covariance kept — the dynamics *within* that state. Plain PCA
   by default; optionally mass-weighted (quasi-harmonic analysis, Karplus & Kushick 1981) with
   standard element masses, never the topology's masses (hydrogen mass repartitioning changes
   them without changing the sampled ensemble). With one atom type only (e.g. CA), mass
   weighting rescales the eigenvalues by that mass and leaves the vectors unchanged. A
   cluster gets modes only with at least 50 frames by default (the writer's
   `min_cluster_frames`, at least the number of modes + 1): fewer frames inflate the top
   eigenvalues and variance fractions (by ~20% at 50 frames, ~60% at 10). A model can
   therefore have no cluster mode set (§3.4). Sets from fewer frames than 3N − 6 (N analysis
   atoms) come from a rank-deficient covariance; the build report says so.
7. With a reference entry, everything (models, vectors, global origin) is moved rigidly by the
   transform that superposes model 1 on the entry's first model (CA atoms).
8. **Weighted frames** (§3.6). When the frames come from several thermodynamic states, each
   carries a weight at the target state (normalized to 1) and every step above is weighted:
   - step 2: the reference is the weighted mean (from the heaviest frame, then twice the
     weighted mean); the superposition itself is unweighted per atom;
   - step 3: weighted covariance, Σ w_f (x_f − m)(x_f − m)ᵀ / (1 − Σ w_f²), m the weighted mean;
   - step 4: the clustering is fitted on as many frames as the Kish effective number of
     frames, round((Σw)²/Σw²), at most N (default 25 000), drawn without replacement with
     probability ∝ weight (seed recorded), so that the fitted frames resemble the target
     distribution rather than the pooled states; every frame takes the label of its nearest
     drawn frame on the clustered features; clusters are numbered by **weighted population**
     (summed weight over all frames);
   - step 5: the medoid minimizes Σⱼ wⱼ RMSD(i, j), among frames holding at least 10⁻³ of the
     cluster's largest weight (so a frame that barely counts at the target cannot represent
     the cluster); precision = weighted mean RMSD to the medoid;
   - step 6: weighted covariance within the cluster; modes need a Kish effective number of
     frames (Σw)²/Σw² of at least 50 (step 6 above);
   - clusters holding less than a minimum share of the weight (default 1%) are not deposited.

### 3.2 Models and reference entry

- One model per deposited cluster representative, in `atom_site` (`pdbx_PDB_model_num`), listed
  in `ihm_model_list`. **Model 1 = most populated cluster** (by weighted population when the
  frames are weighted).
- Each cluster is an `ihm_model_group` with an `ihm_ensemble_info` row: clustering method and
  feature (HDBSCAN → `Density based threshold-clustering`, feature `other`), number of frames in
  the cluster (`num_ensemble_models`), number deposited (1), precision (mean RMSD of the
  frames to the medoid). The clustering feature is `other` for PC projections and `RMSD` for
  aligned Cartesian coordinates. The group details give the population and, with a reference, the
  medoid's CA RMSD to it.
- The representative is flagged in `ihm_model_representative` (`medoid`).
- With a reference entry (`mdcif build --reference 3GB1`), the entry's `entity`,
  `entity_poly(_seq)`, `entity_src_gen/nat`, `struct_ref(_seq)`, `struct_asym` and `citation`
  rows are reused (citations as non-primary), chains are matched by sequence, and the entry is
  cited as an `Experimental model` dataset of an `ihm_modeling_post_process` step of type
  `validation`, feature `RMSD`, whose details list each model's CA RMSD to the entry's model 1.
  Its experimental models are not copied.

### 3.3 Provenance

- The simulation is an `ihm_modeling_protocol` step with method "molecular dynamics"; clustering
  is an `ihm_modeling_post_process` step of type `cluster` (details: method, parameters, frames
  used, noise fraction).
- MD engine and analysis tools are listed in `software`.
- The starting structure, if it is a PDB entry, is a dataset in `ihm_dataset_list`.
- The full trajectory is referenced as an external file / repository with a DOI, or by
  database accession.
- Conditions with no IHM home (force field, water model, ensemble, temperature, pressure,
  timestep, length, replicas, enhanced sampling) go in `_mdcif_simulation`.

### 3.4 Essential modes

- `_mdcif_mode_set`: one row per covariance analysis — `model_id` (the model whose atoms the
  vectors refer to: the cluster's model, or model 1 for the global set, since all models share
  atoms and frame), `ensemble_id` (the cluster; `.` for the global set), `method` (`PCA` =
  unweighted, `quasi-harmonic` = mass-weighted), atom selection, number of frames, total
  variance (trace of the covariance). The global set is always present; a model whose cluster
  has too few frames (§3.1 step 6) has no set of its own, and readers and viewers must allow
  for that.
- `_mdcif_mode`: one row per mode — `mode_set_id`, eigenvalue λᵢ.
- `_mdcif_mode_vector`: one row per mode and atom — `(mode_id, atom_id, dx, dy, dz)`, `atom_id`
  pointing to `_atom_site.id` of the set's model.
- `_mdcif_mode_origin`: the mean structure the global set was computed about,
  `(mode_set_id, atom_id, x, y, z)`. Projection of a structure x (superposed on the origin):
  pᵢ = (x − origin) · vᵢ.

Conventions:

- **Frame:** all vectors are in the frame of the deposited models.
- **Normalization:** each 3N-component vector is a unit vector. If mass-weighted analysis was
  used, vectors are converted back to Cartesian displacements before normalization.
- **Units:** eigenvalues in Å² (`PCA`) or amu·Å² (`quasi-harmonic`).
- **Derived, not stored** (readers compute them):
  - the global set is the one without `ensemble_id`;
  - mode i of a set is its i-th largest eigenvalue;
  - variance fraction = λᵢ / `total_variance`, cumulative fraction = their running sum;
  - the Cartesian variance σᵢ² (Å²) along the stored unit vector vᵢ: σᵢ² = λᵢ for PCA,
    σᵢ² = λᵢ / Σⱼ mⱼ|vᵢⱼ|² for quasi-harmonic sets. Here mⱼ is the standard atomic mass (amu)
    of the element of atom j (`_atom_site.type_symbol`), the masses the modes were computed
    with. The mass-weighted mode moves the atoms by √λᵢ · M^-½uᵢ = σᵢ · vᵢ.
  Quasi-harmonic frequencies follow from the eigenvalues, ωᵢ = √(k_BT / λᵢ).
- **Amplitude for display:** displacement = k · σᵢ · vᵢ, k = number of standard deviations
  (= k · √λᵢ · vᵢ for PCA). Atoms without their own component (e.g. side chains when modes are
  on CA) move with the component of their residue's mode atom.
- **Sign:** eigenvector sign is arbitrary; viewers must not assume a direction.

### 3.5 Frame projections

`_mdcif_projection`: one row per stored frame, always on the global set — `frame` (0-based
index in the concatenated trajectory; the key), `time` (ps), `model_id` (the deposited model of
the frame's cluster; `.` for noise or an undeposited cluster) and `proj_1..proj_3` (Å). A
regular subsample may be stored (default at most 5000 frames); the frame of each deposited
model's medoid is always stored as well (one extra row per medoid not already on the grid).
Rows are in frame order.

For weighted frames, `weight` is each row's weight, renormalized to sum to 1 over the stored
rows, such that sums over the rows estimate sums over all frames. When all weighted frames
are stored, it is the frame's own weight. When they are subsampled, the rows are a systematic
draw in frame order with inclusion probability πᵢ = min(1, c·wᵢ) (c such that Σπᵢ = the number
of rows; frames with c·wᵢ ≥ 1 are always stored), each row storing wᵢ/πᵢ (Horvitz-Thompson);
the medoid rows have πᵢ = 1. The cluster populations themselves are in
`_mdcif_ensemble_population` (exact, from all frames).
For a MELD run read from its `Data/Blocks`, `frame` = (step − first stored step) × number of
replicas + slot.

### 3.6 Reweighted replica exchange

Frames from several thermodynamic states (T-REMD, H-REMD, MELD) are given weights at one target
state by MBAR before the analysis (`mdcif reweight`, module `mdcif.remd`):

- `_mdcif_reweighting` (one row): `method` (`MBAR`), `software_id` (pymbar), `remd_type`
  (`T-REMD` | `H-REMD` | `MELD`), `engine`, `energy_source`, `target` in words and
  `target_temperature`, `num_states`, `num_sections`, `num_frames_read` (energy samples fitted),
  `num_frames_used` (weighted frames analysed), `effective_sample_size` (Kish) and `details`
  (sections with their steps, burn-in and shares, the MELD restraint ramp, the clustering
  subset). It points to an `ihm_modeling_post_process` step of type `rescore` (feature
  `energy/score`, "MBAR reweighting of N frames from K states to …") that comes before the
  cluster step.
- `_mdcif_ensemble_population`: per cluster (`ensemble_id`), the weighted `population` (share
  of the total weight) and its Kish `effective_frames`. `ihm_ensemble_info.num_ensemble_models`
  stays the number of frames; the model group details give both.
- `_mdcif_simulation.temperature` is the target temperature.
- Targets: T-REMD, a reference temperature (on or between the ladder's); H-REMD, one of the
  sampled Hamiltonians; MELD, the α = 0 state at T(α = 0) — the *restrained* ensemble at the
  lowest temperature, the same state in every section of the run.
- MELD: steps inside the restraint ramp (time-dependent force constants) are never used. MELD
  stores energies only for the ladder in force at each step, so when the ladder adapts, each
  constant-alpha section is fitted on its own and the sections' normalized weights are combined
  with shares ∝ ESS/g (Kish effective size over statistical inefficiency).

### 3.7 Minimal example (illustrative)

```
loop_
_mdcif_mode_set.id
_mdcif_mode_set.model_id
_mdcif_mode_set.ensemble_id
_mdcif_mode_set.method
_mdcif_mode_set.atom_selection
_mdcif_mode_set.num_frames
_mdcif_mode_set.total_variance
1 1 . PCA 'name CA' 17683 335.956
2 1 1 PCA 'name CA' 16847 141.621
#
loop_
_mdcif_mode.id
_mdcif_mode.mode_set_id
_mdcif_mode.eigenvalue
1 1 203.127
2 1 35.4994
# ...
#
loop_
_mdcif_mode_vector.mode_id
_mdcif_mode_vector.atom_id
_mdcif_mode_vector.dx
_mdcif_mode_vector.dy
_mdcif_mode_vector.dz
1 2  0.0123 -0.0456 0.0012
1 10 0.0150 -0.0410 0.0030
# ...
#
loop_
_mdcif_projection.frame
_mdcif_projection.time
_mdcif_projection.model_id
_mdcif_projection.proj_1
_mdcif_projection.proj_2
_mdcif_projection.proj_3
25000 50002.000 1 7.073 -3.288 2.653
# ...
```

## 4. Open questions

- CA-only vs heavy-atom modes (file size vs. visual quality).
- Store quasi-harmonic frequencies / entropies as well as eigenvalues? (Frequencies follow
  from mass-weighted eigenvalues and `_mdcif_simulation.temperature`.)
- HDBSCAN parameters: `eom` gives few, large states (e.g. folded / misfolded); `leaf` splits
  them into substates but leaves more frames as noise. Which default serves other communities?
- Store all projected frames, a subsample, or a 2D/3D density instead?
- Which IHM working group process to follow to promote `_mdcif_` categories into IHMCIF.
- Minimum set of IHM categories PDB-IHM requires for deposition.
