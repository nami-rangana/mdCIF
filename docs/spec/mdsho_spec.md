# MDShO specification, version 1.0

An **MDShO file** (MD Shareable Object) is a PDBx/mmCIF file that follows IHMCIF (the
integrative/hybrid methods dictionary), so that any mmCIF reader can open it and PDB-IHM can
accept it. MDShO is not a new file format: it adds a small extension dictionary
(`mdsho_ext.dic`) to the mmCIF ones. Before 2026-12-22 it was called mdCIF, with `_mdcif_`
categories (§8). It describes a
molecular dynamics simulation through:

1. a small number of **representative models** (cluster medoids);
2. **provenance**: the simulation, the clustering, the mode analysis and any reweighting;
3. **essential modes**: the global PCA of the trajectory (the axes the frames were clustered
   on) and, per cluster, the PCA or quasi-harmonic modes of its own frames;
4. the **projection of the trajectory frames** onto the global modes, so that anyone can
   redraw the conformational landscape and the clusters from the file alone;
5. for frames pooled from several thermodynamic states (replica exchange, MELD, biased runs),
   **how they were reweighted** to one target state, and each cluster's weighted population
   there (§3.6).

Readers that do not know the `_mdsho_` categories skip them and still see a valid multi-model
structure.

The items are defined in the extension dictionary
[`src/mdsho/dictionary/mdsho_ext.dic`](../../src/mdsho/dictionary/mdsho_ext.dic), version 1.0.0,
used with PDBx v5 (`mmcif_pdbx_v50.dic`) and IHMCIF 1.29 (`mmcif_ihm.dic`). The dictionary is
the reference. [dictionary.md](dictionary.md) is generated from it, one table per category,
together with the full rule catalogue. This document explains the design and the meaning of
the numbers.

## 1. Design rules

1. **PDBx and IHM first.** Information that an existing category can hold goes there (see
   [category_mapping.md](category_mapping.md)). Only information with no home gets an `_mdsho_`
   category.
2. **IHM is written as IHM writes it.** The IHM categories, their free text included, are
   exactly what python-ihm writes, so that files stay compatible with PDB-IHM.
3. **One value, one place.** No `_mdsho_` item restates an IHM item or another `_mdsho_` item.
   For example, the MD engine is the IHM step's software, the setup description is the IHM
   step's description, and the number of frames in a cluster is
   `ihm_ensemble_info.num_ensemble_models`. Some IHM free text (model group details, the
   validation step details) also gives a number that an `_mdsho_` item holds, such as the
   weighted population. The `_mdsho_` item is the value for software; the IHM text is for
   people.
4. **One key per concept.** A cluster is an IHM model group, ensemble and representative
   model, 1:1:1. Every `_mdsho_` table names a cluster by `ensemble_id`.
5. **Keys are references to IHM objects.** They are written from python-ihm objects and
   resolved through python-ihm's ID mappers when read (§5).
6. **Controlled values.** Every categorical item has a closed enumeration. Where the list
   cannot be complete, it ends in `other`, and a sibling `*_details` item describes the value
   (§4).
7. **One unit system.** Coordinates are in Å, as in any mmCIF file. Simulation quantities are
   in the Amber units (§2). Every physical item declares its unit in the dictionary.
8. **Rules that run.** Every rule beyond types and enumerations is written in the form that
   python-ihm's `ihm.data_rules` reads, or names a procedure in `mdsho.validate` (§6).
9. **Text or binary.** Both text mmCIF (`.cif`) and BinaryCIF (`.bcif`) are allowed.
10. **The reference entry's description.** When an experimental entry of the same molecule
    exists, the MDShO file is an edited copy of that entry's description: the same entities,
    chain IDs, numbering, source organism, sequence references and citations, with the
    experimental models replaced by MD models (§3.2).
11. **The file names its dictionaries.** `_audit_conform` has one row for `mmcif_ihm.dic` and
    one for `mdsho_ext.dic` with its version.

## 2. Units

| quantity | unit | `_item_units.code` | items |
|---|---|---|---|
| length | Å | `angstroms` | coordinates, `nonbonded_cutoff`, `reference_rmsd`, mode origin, `proj_1..3` |
| time | ps | `picoseconds` | `timestep` (0.002 for 2 fs), `length`, `frame_interval`, `_mdsho_projection.time` |
| temperature | K | `kelvins` | `_mdsho_simulation.temperature` |
| pressure | bar | `bars` | `_mdsho_simulation.pressure` |
| energy | kcal/mol | `kilocalories_per_mole` | energies read for reweighting |
| mass | amu | `atomic_mass_units` | element masses of quasi-harmonic modes |
| eigenvalue | Å² (PCA) or amu·Å² (quasi-harmonic) | none (depends on `_mdsho_mode_set.method`) | `eigenvalue`, `total_variance` |

PDBx lacks some of these unit codes (`picoseconds`, `bars`, `kilocalories_per_mole`,
`atomic_mass_units`, `amu_angstroms_squared`, `reciprocal_picoseconds`). `mdsho_ext.dic` defines
them in `_item_units_list`, with their conversions in `_item_units_conversion`.

Values read from other engines are converted in one place, `mdsho.units`: nm → Å (× 10),
kJ/mol → kcal/mol (÷ 4.184), fs, ns, µs → ps, atm, Pa, kPa → bar, °C → K. In the provenance
YAML a bare number is taken to be in Amber units already, and a number with a unit is
converted (`timestep: 2 fs`, `length: 1 us`, `pressure: 1 atm`).

## 3. File content

### 3.1 Analysis (what the numbers mean)

1. Frames `start:stop:step` of the trajectory (e.g. one replica of a replica-exchange run, after
   equilibration) are read on the analysis atoms (default CA).
2. All frames are superposed on their average (two passes). This is the **common frame**.
3. **Global PCA** of the superposed frames (plain Cartesian, never mass-weighted, so that the
   projections are well defined). The top modes (at least 3) are kept.
4. **Clustering**: any algorithm that gives one label per frame (noise allowed). The default
   is HDBSCAN on the projections of the frames onto global modes 1–3, so that the number of
   clusters follows from the data. Clusters are numbered by population.
   - `_mdsho_clustering` records the algorithm (one of 34 named methods, or `other`), the
     feature clustered,
     its dimensions, the distance metric, the atom selection and its syntax, the frames
     analysed, the frames fitted, the seed and the noise fraction.
   - `_mdsho_clustering_parameter` records the algorithm's parameters by their own names.
   - `ihm_ensemble_info.ensemble_clustering_method` stays IHM's coarse class. The dictionary
     names the class of every method, and a data rule checks that the two agree:
     - density based (HDBSCAN, DBSCAN, OPTICS, density peaks, CNN, mean shift, gromos,
       Jarvis-Patrick, eQual) → `Density based threshold-clustering`;
     - partitioning (k-means and its variants, k-medoids, CLARA, k-centers, regular space,
       NANI) → `Partitioning (k-means)`;
     - hierarchical (the linkages, Ward, BIRCH, HELM, DIVINE) → `Hierarchical`;
     - anything else → `Other`.
5. The **representative** of each cluster is its medoid (lowest mean RMSD to the other
   members), deposited with all heavy atoms, in the common frame.
6. **Cluster modes**: the frames of each cluster are superposed on its medoid and the top modes
   (default 3) of their covariance are kept. They describe the dynamics *within* that state.
   - The analysis is plain PCA by default. Optionally it is mass-weighted (quasi-harmonic
     analysis, Karplus & Kushick 1981), with standard element masses and never the topology's
     masses: hydrogen mass repartitioning changes the topology's masses without changing the
     sampled ensemble. With one atom type only (e.g. CA), mass weighting rescales the
     eigenvalues by that mass and leaves the vectors unchanged.
   - A cluster gets modes only with at least 50 frames by default (the writer's
     `min_cluster_frames`, at least the number of modes + 1). Fewer frames inflate the top
     eigenvalues and variance fractions (by ~20% at 50 frames, ~60% at 10). A cluster can
     therefore have no mode set of its own (§3.4).
   - A set from fewer frames than 3N − 6 (N analysis atoms) comes from a rank-deficient
     covariance; the build report says so.
7. With a reference entry, everything (models, vectors, global origin) is moved rigidly by the
   transform that superposes model 1 on the entry's first model (CA atoms).
8. **Weighted frames** (§3.6). When the frames come from several thermodynamic states, each
   carries a weight at the target state (normalized to 1), and every step above is weighted:
   - step 2: the reference is the weighted mean (from the heaviest frame, then twice the
     weighted mean); the superposition itself is unweighted per atom;
   - step 3: weighted covariance, Σ w_f (x_f − m)(x_f − m)ᵀ / (1 − Σ w_f²), with m the weighted
     mean;
   - step 4: the clustering is fitted on as many frames as the Kish effective number of frames,
     round((Σw)²/Σw²), at most N (default 25 000). They are drawn without replacement with
     probability ∝ weight (`fitted_frames`, `random_seed`), so that the fitted frames resemble
     the target distribution rather than the pooled states. Every frame takes the label of its
     nearest drawn frame on the clustered features. Clusters are numbered by **weighted
     population** (summed weight over all frames);
   - step 5: the medoid minimizes Σⱼ wⱼ RMSD(i, j), among frames holding at least 10⁻³ of the
     cluster's largest weight, so that a frame that barely counts at the target cannot
     represent the cluster; precision = weighted mean RMSD to the medoid;
   - step 6: weighted covariance within the cluster; modes need a Kish effective number of
     frames of at least 50;
   - clusters holding less than a minimum share of the weight (default 1%) are not deposited.

### 3.2 Models and reference entry

- One model per deposited cluster representative, in `atom_site` (`pdbx_PDB_model_num`), listed
  in `ihm_model_list`. **Model 1 is the most populated cluster** (by weighted population when
  the frames are weighted).
- Each cluster is an `ihm_model_group` with an `ihm_ensemble_info` row: the coarse clustering
  method and feature (§3.1 step 4), the number of frames in the cluster
  (`num_ensemble_models`), the number deposited (1), and the precision (mean RMSD of the frames
  to the medoid).
- The representative is flagged in `ihm_model_representative` (`medoid`).
- `_mdsho_ensemble` holds what IHM has no item for, one row per cluster, each item only when it
  applies:
  - `reference_rmsd`: the medoid's CA RMSD to the reference entry, in Å;
  - `weighted_population`: the share of the total weight at the target state;
  - `effective_frames`: the Kish effective number of frames.
- With a reference entry (`mdsho build --reference 3GB1`):
  - the entry's `entity`, `entity_poly(_seq)`, `entity_src_gen/nat`, `struct_ref(_seq)`,
    `struct_asym` and `citation` rows are reused (citations as non-primary);
  - chains are matched by sequence;
  - the entry is cited as an `Experimental model` dataset of an `ihm_modeling_post_process`
    step of type `validation`, feature `RMSD`;
  - its experimental models are not copied.

### 3.3 Provenance

- **The simulation** is an `ihm_modeling_protocol_details` step with method
  `Molecular dynamics`.
  - The step's `software_id` is the MD engine. Its `_software.name` comes from the MDShO list
    (AMBER, GROMACS, NAMD, OpenMM, CHARMM, …; checked by the `mdsho-md-engine` rule).
  - The step's `description` holds the free-text setup.
- **`_mdsho_simulation`** holds, one row per MD step, the conditions IHM has no item for. Its
  key `(protocol_id, step_id)` points to the step, and it records:
  - the sampling method (unbiased, T-REMD, H-REMD, REST2, MELD, metadynamics, GaMD, …);
  - the reference temperature and pressure;
  - the timestep, the simulated length per replica, the frame interval and the number of
    replicas;
  - the thermodynamic ensemble;
  - the solvent: `solvent_type` (explicit, implicit, vacuum), then `water_model` or
    `implicit_solvent_model`;
  - the thermostat, barostat, electrostatics, nonbonded cutoff, constraints, hydrogen mass
    repartitioning and box type.
- **`_mdsho_force_field`** holds one row per force field (`simulation_id`, `ordinal`, `name`,
  `details`), for protein, nucleic acid, lipid, carbohydrate, small molecule, ion and
  coarse-grained parameter sets. The water model is `water_model`, not a force-field row.
- **Clustering** is an `ihm_modeling_post_process` step of type `cluster`, described by
  `_mdsho_clustering` (§3.1 step 4).
- **The starting structure**, if it is a PDB entry, is a dataset in `ihm_dataset_list`.
- **The full trajectory** is a dataset referenced by DOI (`ihm_external_reference_info`) or by
  database accession (`ihm_dataset_related_db_reference`; MDDB in §7).

### 3.4 Essential modes

- `_mdsho_mode_set`: one row per covariance analysis.
  - `ensemble_id` names the cluster, and is `.` for the global set.
  - `method`: `PCA` (unweighted) or `quasi-harmonic` (mass-weighted); ANM, GNM and NMA are
    also allowed.
  - `total_variance` is the trace of the covariance.
  - The global set is always present. A cluster with too few frames (§3.1 step 6) has no set
    of its own, and readers and viewers must allow for that.
  - The number of frames is not repeated: it is `ihm_ensemble_info.num_ensemble_models` for a
    cluster set, and the cluster step's `num_models_begin` for the global set. The atom
    selection is `_mdsho_clustering.atom_selection`.
- `_mdsho_mode`: one row per mode (`mode_set_id`, `eigenvalue`).
- `_mdsho_mode_vector`: one row per mode and atom, keyed by
  `(mode_id, asym_id, seq_id, atom_id)` → `(_struct_asym.id, _entity_poly_seq.num,
  _chem_comp_atom.atom_id)`, with `dx, dy, dz`. Every deposited model has the same atoms, so
  the key names the same atom in all of them, whatever the order of `atom_site`.
- `_mdsho_mode_origin`: the mean structure the global set was computed about,
  `(mode_set_id, asym_id, seq_id, atom_id, x, y, z)`. A structure x superposed on the origin
  projects as pᵢ = (x − origin) · vᵢ.

Conventions:

- **Frame:** all vectors are in the frame of the deposited models.
- **Normalization:** each 3N-component vector is a unit vector. When mass-weighted analysis was
  used, the vectors are converted back to Cartesian displacements before normalization.
- **Units:** eigenvalues in Å² (`PCA`) or amu·Å² (`quasi-harmonic`).
- **Derived, not stored** (readers compute them):
  - mode i of a set is its i-th largest eigenvalue;
  - variance fraction = λᵢ / `total_variance`, and the cumulative fraction is their running
    sum;
  - the Cartesian variance σᵢ² (Å²) along the stored unit vector vᵢ is λᵢ for PCA, and
    λᵢ / Σⱼ mⱼ|vᵢⱼ|² for quasi-harmonic sets, where mⱼ is the standard atomic mass (amu) of
    the element of atom j (`_atom_site.type_symbol`), the masses the modes were computed
    with. The mass-weighted mode moves the atoms by √λᵢ · M^-½uᵢ = σᵢ · vᵢ;
  - quasi-harmonic frequencies follow from the eigenvalues, ωᵢ = √(k_BT / λᵢ).
- **Amplitude for display:** displacement = k · σᵢ · vᵢ, where k is the number of standard
  deviations (= k · √λᵢ · vᵢ for PCA). Atoms without their own component (e.g. side chains
  when the modes are on CA) move with the component of their residue's mode atom.
- **Sign:** the sign of an eigenvector is arbitrary; viewers must not assume a direction.

### 3.5 Frame projections

`_mdsho_projection` has one row per stored frame, always on the global set:
- `frame`, the key: the 0-based index in the concatenated trajectory;
- `time`, in ps;
- `ensemble_id`: the frame's cluster, or `.` for noise and for clusters that were not
  deposited;
- `proj_1..proj_3`, in Å.

A regular subsample may be stored (default at most 5000 frames). The frame of each deposited
cluster's medoid is always stored as well, as one extra row per medoid not already on the
grid. Rows are in frame order.

For weighted frames, `weight` is each row's weight, renormalized to sum to 1 over the stored
rows, so that sums over the rows estimate sums over all frames.
- When all weighted frames are stored, it is the frame's own weight.
- When they are subsampled, the rows are a systematic draw in frame order with inclusion
  probability πᵢ = min(1, c·wᵢ). The constant c makes Σπᵢ equal the number of rows, so frames
  with c·wᵢ ≥ 1 are always stored. Each row stores wᵢ/πᵢ (Horvitz-Thompson), and the medoid
  rows have πᵢ = 1.
- The exact cluster populations, from all frames, are `_mdsho_ensemble.weighted_population`.

For a MELD run read from its `Data/Blocks`, `frame` = (step − first stored step) × number of
replicas + slot.

### 3.6 Reweighted replica exchange and biased runs

Frames from several thermodynamic states (T-REMD, H-REMD, MELD) are given weights at one target
state before the analysis (`mdsho reweight`, module `mdsho.remd`).

- The reweighting is an `ihm_modeling_post_process` step of type `rescore`, feature
  `energy/score`, that comes before the cluster step. The step holds the software (pymbar),
  `num_models_begin` (energy samples fitted) and `num_models_end` (weighted frames analysed).
- `_mdsho_reweighting`, keyed to that step, records:
  - `method`: MBAR, WHAM, binless WHAM, UWHAM, TRAM, dTRAM, Zwanzig, user-supplied, or other;
  - `target_state`: the target besides its temperature, e.g. `alpha 0 (restrained ensemble)`;
  - `energy_source`, `num_states` and `num_sections`;
  - how well the weights are determined, each the worst value over the sections:
    - `effective_sample_size`: Kish, (Σw)²/Σw²;
    - `overlap_scalar`: the spectral gap of the MBAR overlap matrix, 1 − λ₂; 0 means the
      states are disconnected;
    - `min_neighbour_overlap`: the smallest overlap O[k,k+1] between adjacent states, the
      weakest link of the ladder;
  - `details`: the sections, burn-in, restraint ramp and clustering subset.
- **The reference temperature** is `_mdsho_simulation.temperature`, one value for the whole
  run:
  - T-REMD: 300 K by default (on or between the ladder's temperatures);
  - H-REMD: the temperature of the chosen Hamiltonian;
  - MELD: T(α = 0), for the α = 0 state, the *restrained* ensemble at the lowest temperature,
    which is the same state in every section of the run.
  The ladder itself is not stored: the IHM step description and the reweighting details give
  it in words.
- **The sampling method** is `_mdsho_simulation.sampling_method`.
- Rules:
  - MBAR without the three quality numbers gives a warning;
  - a neighbour overlap below 0.03 or fewer than 100 effective frames is flagged (a WARNING
    for deposition, INFO in the archive context);
  - weighted rows without an `_mdsho_reweighting` row are an error.
- MELD details:
  - steps inside the restraint ramp (time-dependent force constants) are never used;
  - MELD stores energies only for the ladder in force at each step. When the ladder adapts,
    each constant-α section is fitted on its own, and the sections' normalized weights are
    combined with shares ∝ ESS/g (Kish effective size over statistical inefficiency).

### 3.7 Example

Rows from [`examples/create/7_remd/villin_300K.cif`](../../examples/create/7_remd/villin_300K.cif)
(villin headpiece, Amber T-REMD, 6 replicas, reweighted to 300 K), shortened:

```
loop_
_audit_conform.dict_name
_audit_conform.dict_version
_audit_conform.dict_location
mmcif_ihm.dic 1.29 https://raw.githubusercontent.com/ihmwg/IHMCIF/630553d/dist/mmcif_ihm.dic
mdsho_ext.dic 1.0.0 https://raw.githubusercontent.com/nami-rangana/mdCIF/main/src/mdsho/dictionary/mdsho_ext.dic
#
_mdsho_simulation.id                          1
_mdsho_simulation.protocol_id                 1
_mdsho_simulation.step_id                     1
_mdsho_simulation.sampling_method             T-REMD
_mdsho_simulation.sampling_method_details     none
_mdsho_simulation.temperature                 300
_mdsho_simulation.timestep                    0.002
_mdsho_simulation.length                      250292
_mdsho_simulation.frame_interval              10
_mdsho_simulation.num_replicas                6
_mdsho_simulation.ensemble                    NVT
_mdsho_simulation.solvent_type                implicit
_mdsho_simulation.implicit_solvent_model      GB-OBC(II)
_mdsho_simulation.implicit_solvent_model_details 'igb=5, mbondi2 radii'
_mdsho_simulation.thermostat                  Langevin
_mdsho_simulation.thermostat_details          'Langevin thermostat (ntt=3, gamma_ln=1 ps^-1)'
_mdsho_simulation.electrostatics              generalized-Born
_mdsho_simulation.electrostatics_details      none
_mdsho_simulation.constraints                 h-bonds
_mdsho_simulation.constraints_details         'SHAKE on bonds to hydrogen (ntc=2)'
#
_mdsho_clustering.id                    1
_mdsho_clustering.post_process_id       2
_mdsho_clustering.method                HDBSCAN
_mdsho_clustering.feature               PCA-projection
_mdsho_clustering.num_feature_dimensions 3
_mdsho_clustering.distance_metric       euclidean
_mdsho_clustering.atom_selection        'name CA'
_mdsho_clustering.selection_syntax      MDAnalysis
_mdsho_clustering.fitted_frames         4278
_mdsho_clustering.random_seed           0
_mdsho_clustering.noise_fraction        0.52
#
loop_
_mdsho_clustering_parameter.clustering_id
_mdsho_clustering_parameter.name
_mdsho_clustering_parameter.value
1 min_cluster_size 43
1 min_samples 43
1 cluster_selection eom
#
loop_
_mdsho_ensemble.ensemble_id
_mdsho_ensemble.weighted_population
_mdsho_ensemble.effective_frames
1 0.203634 683.587
2 0.0968732 367.207
# ...
loop_
_mdsho_mode_set.id
_mdsho_mode_set.ensemble_id
_mdsho_mode_set.method
_mdsho_mode_set.method_details
_mdsho_mode_set.total_variance
1 . PCA none 976.959
2 1 PCA none 286.491
# ...
loop_
_mdsho_mode_vector.mode_id
_mdsho_mode_vector.asym_id
_mdsho_mode_vector.seq_id
_mdsho_mode_vector.atom_id
_mdsho_mode_vector.dx
_mdsho_mode_vector.dy
_mdsho_mode_vector.dz
1 A 1 CA 0.0671462 0.234716 0.20114
1 A 2 CA 0.0819145 0.243339 0.184177
# ...
loop_
_mdsho_projection.frame
_mdsho_projection.time
_mdsho_projection.ensemble_id
_mdsho_projection.proj_1
_mdsho_projection.proj_2
_mdsho_projection.proj_3
_mdsho_projection.weight
836 25592 . -34.297 -6.986 -12.130 0.000209629
844 26392 3 1.808 -23.609 3.341 0.000109581
# ...
_mdsho_reweighting.id                    1
_mdsho_reweighting.post_process_id       1
_mdsho_reweighting.method                MBAR
_mdsho_reweighting.energy_source         'rem.log Eptot (potential energy at each exchange)'
_mdsho_reweighting.num_states            6
_mdsho_reweighting.num_sections          1
_mdsho_reweighting.effective_sample_size 4277.65
```

This file was converted from draft 0.5 (§8). A 0.5 file has no overlap matrix, so the two
overlap items are missing, and `mdsho validate` warns `mdsho-mbar-quality-reported` until
`mdsho reweight` is run again.

## 4. Controlled values

- **Enumerations.** Every categorical `_mdsho_` item has a closed `_item_enumeration`. Each
  value has a `.detail` that says what it means; for a force field it also names the family
  (e.g. "Amber protein"). The lists cover the mainstream values, for example 56 force
  fields, 34 clustering methods, 20 sampling methods, 15 water models and 11 implicit solvent
  models.
- **`other` and `*_details`.** Every enumeration that cannot be complete ends in `other`, and
  the item has a sibling `<item>_details`:
  - with `other`, the details must describe the value; `other` without a description is
    refused when the file is built, and is an error under the generated rules;
  - with a listed value, the details are `none` unless something needs adding, such as a
    version, a modification or a parameter (`Langevin thermostat (gamma 2/ps)`);
  - text that only names the value again is stored as `none`, so the file says it once.
- **Normalization when building.** Values from run files, MDDB and the provenance YAML pass
  through `mdsho.vocab`. It reads the enumerations from the dictionary at run time and adds
  only an alias table (`pmemd.cuda` → `AMBER`, `amber99sb-ildn` → `ff99SB-ILDN`, `V-rescale` →
  `Bussi`, `LangevinMiddleIntegrator` → `Langevin-BAOAB`). A test checks that every alias
  points into the dictionary.
- **Errors.** A value that matches nothing raises an error that lists the accepted values,
  suggests the nearest one, and points to `other` with its details item.
- **IHM free text with a controlled list.** Two IHM items are free text in IHMCIF. MDShO fills
  them from lists of its own, and data rules check them:
  - `_software.name` of the MD step: an MD engine;
  - `_ihm_dataset_related_db_reference.details` when `db_name` is `Other`: an MD database
    (§7).

## 5. Keys and python-ihm

python-ihm keeps IHM keys consistent by construction: objects hold references to other
objects, IDs are assigned only when the file is written, and the reader maps IDs back to
objects. The `_mdsho_` categories work the same way (`mdsho.ihm_ext`):

- **Records hold objects.** `Simulation` holds the `ihm.protocol.Step` (and its
  `ForceField` rows), `Clustering` and `Reweighting` hold the `ihm.analysis` steps,
  `EnsembleInfo` and `ModeSetRecord` hold the `ihm.model.Ensemble`, and the atoms of mode
  vectors and origins are `ihm.Atom` objects of the deposited asym units. The records hang
  off the `ihm.System` (`mdsho.ihm_ext.extension(system)`).
- **Writing.** The dumper takes every key from the object's own `_id` after python-ihm has
  assigned it, and it refuses an object that is not part of the system, since such an object
  would give a dangling key.
- **Reading.** The handlers resolve every key through python-ihm's reader maps (models,
  ensembles, analysis steps, protocols, asym units), so the `_mdsho_` data attach to the
  same objects as the IHM data. A key that resolves to nothing is an error that names the row.
- **Consequences**, each tested:
  - reordering `atom_site` rows or the vector rows changes nothing;
  - renumbering the ensembles changes nothing;
  - `.cif` → `.bcif` → `.cif` gives the same data;
  - `mdsho.reader.read_system` returns an `ihm.System` that can be edited and written again.

## 6. Rules

The rules live in two files of python-ihm's `ihm.data_rules` form (`_pdbx_data_rule`,
`_pdbx_data_rule_context`, `_condition`, `_join`, `_param`, `_row_selection`):

- `src/mdsho/dictionary/mdsho_data_rules.cif`: written by hand;
- `src/mdsho/dictionary/mdsho_data_rules_generated.cif`: generated from the dictionary by
  `scripts/build_dictionary_docs.py`. It holds 15 `other` ⇒ details rules, 26 ranges, the 7
  rules that tie `_mdsho_clustering.method` and `feature` to IHM's coarse clustering classes,
  and the 2 IHM controlled lists.

There are 77 rules in all, each with a `deposition` and an `archive` severity. The full list
is in [dictionary.md](dictionary.md#data-rules). The hand-written ones cover:
- solvent consistency (explicit ⇒ water model, implicit ⇒ implicit model, vacuum ⇒ neither);
- ensemble consistency (constant pressure ⇒ pressure; constant volume ⇒ no barostat);
- a reference temperature for enhanced sampling;
- weights and populations ⇒ a reweighting row;
- projections on the global set, which has an origin;
- sums: projection weights = 1, populations ≤ 1, eigenvalues ≤ total variance;
- clustering and reweighting rows that point at IHM steps of the right type;
- the MBAR quality numbers;
- the MDDB accession pattern.

Checks the rule grammar cannot express are **procedural rules**: rules of family `procedural`
whose `procedural_method` names a function in `mdsho.validate`.
- `keys_resolve`: every `_mdsho_` key names an existing IHM object;
- `unit_vectors`: each mode vector has unit length over its atoms;
- `orthonormal_global_modes`: the global modes are orthonormal;
- `mode_atoms`: vectors and origin name atoms of the deposited models, the same atoms for
  every mode of a set, each once;
- `quasi_harmonic_masses`: every atom of a quasi-harmonic set has a standard element mass.

`ihm.data_rules` skips procedural rules with `UnsupportedRuleWarning`, and `mdsho.validate`
runs them by name.

**`mdsho validate FILE [--context deposition|archive]`** runs three checks; a failure in any of
them fails the file:
1. the PDBx + IHM + MDShO dictionaries: types, enumerations, links and mandatory items;
2. the data rules, through `ihm.data_rules`;
3. the procedural rules.

`ihm.data_rules` is on python-ihm `main` and not yet in a release (the latest is 2.13). With
an older python-ihm, step 2 is skipped and the report says so; the procedural rules still run.
`environment.yml` and CI pin python-ihm `main` at a fixed commit until it is released.

## 7. Link to MDDB

- **The identifier.** The MDDB accession plus the MD number, e.g. `MD-A007ZX.1`. It is global
  across the MDDB nodes and resolves at
  `https://mdposit.mddbr.eu/api/rest/v1/projects/MD-A007ZX.1`.
- **Where it is written.** The trajectory is a dataset with an
  `ihm_dataset_related_db_reference` row:
  - `db_name` is `Other`, because IHMCIF 1.29 has no MDDB value;
  - `accession_code` is the accession;
  - `details` is the controlled value `MDDB`. The other accepted values are MoDEL, mdCATH,
    GPCRmd, ATLAS, BigNASim, NMRlipids, MemProtMD, SCoV2-MD and other.
- **Rules.** `mdsho-md-database` checks the details value; `mdsho-mddb-accession` checks the
  accession pattern (`MD-` + six characters, optionally `.n`).
- **The reverse link** (from an MDDB entry to its MDShO or PDB-IHM entry) does not exist yet.
  It can only be made after deposition, and MDDB would have to add it.

## 8. Versions and older files

- The dictionary version is `_dictionary.version` in `mdsho_ext.dic`. Its
  `_dictionary_history` lists every removal and rename since draft 0.5. A file names the
  version it follows in `_audit_conform`.
- Files written before MDShO 1.0 have `_mdcif_` tables, the prefix used before the rename of
  mdCIF to MDShO. The reader and the viewer plugins refuse them, with a message that names the
  command to convert them:

  ```bash
  mdsho upgrade OLD.cif -o NEW.cif          # or --out-dir DIR, or --in-place
  ```

  There are two kinds:
  - **mdCIF 1.0** has the same items as MDShO 1.0. `mdsho upgrade` changes only the prefix
    (`_mdcif_` → `_mdsho_`) and the `_audit_conform` row (`mdsho_ext.dic`).
  - **Draft 0.5** is rebuilt as 1.0 records, as described below.

  For a draft-0.5 file, `mdsho upgrade` works from the file's own content:
  - `atom_site` ids → `(asym, seq, atom)` keys;
  - `model_id` → `ensemble_id`;
  - fs and ns → ps;
  - the duplicate items are dropped;
  - the force-field text is split into rows;
  - the setup text is parsed into the structured simulation items where possible;
  - the IHM clustering class is made consistent with the method;
  - the MDDB details become the controlled value.
  It then validates the result. It cannot add what a 0.5 file never held, such as the MBAR
  overlap numbers.
- Provenance YAML files with the 0.5 keys (`timestep_fs`, `length_ns`, `save_interval_ps`,
  `temperature_K`, `enhanced_sampling`, a comma-separated `force_field`) still load, with a
  deprecation warning. [`examples/provenance_template.yaml`](../../examples/provenance_template.yaml)
  shows the 1.0 keys.

## 9. Proposals to IHMCIF

- Add `MDDB` to `_ihm_dataset_related_db_reference.db_name`, as was done for BMRbig in IHMCIF
  1.27. The `details` rule of §7 would then become unnecessary.
- Finer clustering methods in `_ihm_ensemble_info.ensemble_clustering_method`, or an item for
  the named algorithm, along the lines of `_mdsho_clustering.method`.
- A home for the essential modes and frame projections of an ensemble (`_mdsho_mode_set`,
  `_mdsho_mode`, `_mdsho_mode_vector`, `_mdsho_mode_origin`, `_mdsho_projection`).
- A home for reweighting to a target state (`_mdsho_reweighting`, and
  `_mdsho_ensemble.weighted_population`), which applies to any ensemble built from biased or
  multi-state sampling.

## 10. Open questions

- CA-only vs heavy-atom modes (file size vs visual quality).
- Should quasi-harmonic frequencies or entropies be stored as well as eigenvalues? The
  frequencies follow from the mass-weighted eigenvalues and `_mdsho_simulation.temperature`.
- HDBSCAN parameters: `eom` gives few, large states (e.g. folded / misfolded), while `leaf`
  splits them into substates but leaves more frames as noise. Which default serves other
  communities?
- Should the file store all projected frames, a subsample, or a 2D/3D density instead?
- Which IHM working group process should be followed to promote the `_mdsho_` categories into
  IHMCIF?
- Which IHM categories does PDB-IHM require as a minimum for deposition?
