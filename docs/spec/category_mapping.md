# Where each piece of information goes

Existing PDBx and IHM categories are used whenever they fit; only the last rows need the
`_mdsho_` extension. No `_mdsho_` item restates an IHM item. `mdsho validate` checks every row
against the PDBx, IHMCIF 1.29 (<https://github.com/ihmwg/IHMCIF>) and MDShO dictionaries, and
runs the MDShO data rules. The `_mdsho_` items are defined in [dictionary.md](dictionary.md).

| Information | Category | Status |
|-------------|----------|--------|
| Dictionaries the file follows (IHMCIF, mdsho and their versions) | `audit_conform` (one row each) | existing |
| Medoid coordinates | `atom_site` (multi-model), `ihm_model_list` | existing |
| Molecule description: entity, sequence, chains, numbering, source organism, UniProt reference | `entity`, `entity_poly(_seq)`, `struct_asym`, `entity_src_gen/nat`, `struct_ref(_seq)`, taken from the reference PDB entry when one is given | existing |
| Cluster membership, frame count and precision | `ihm_model_group`, `ihm_ensemble_info` (`num_ensemble_models`, `ensemble_precision_value`; `ensemble_clustering_method` and `ensemble_clustering_feature` are IHM's coarse classes of the mdsho method and feature) | existing |
| Representative choice (medoid) | `ihm_model_representative` | existing |
| Distinct biological states (optional) | `ihm_multi_state_modeling` | existing |
| Simulation as a modeling step: method, frames, MD engine (`software_id`), free-text setup (`description`) | `ihm_modeling_protocol`, `ihm_modeling_protocol_details` | existing |
| Clustering as a post-processing step: software, frames in and out, free-text summary | `ihm_modeling_post_process` (type `cluster`), `software` | existing |
| Reweighting to one target state as a post-processing step: software (pymbar), energy samples fitted, frames analysed | `ihm_modeling_post_process` (type `rescore`, feature `energy/score`), `software` | existing |
| Comparison with the experimental reference (CA RMSD per model) | `ihm_modeling_post_process` (type `validation`, feature `RMSD`) + its dataset group | existing |
| MD engine (name from the MDShO list), analysis software, mdsho version | `software` | existing |
| Starting structure (PDB ID) | `ihm_dataset_list`, `ihm_dataset_related_db_reference` | existing |
| Experimental reference entry | `ihm_dataset_list` (`Experimental model`), `ihm_dataset_related_db_reference` | existing |
| Full trajectory location: DOI, or database accession (MDDB: `db_name` `Other`, `details` `MDDB`, `accession_code` `MD-XXXXXX.n`) | `ihm_dataset_list` + `ihm_external_reference_info` / `ihm_dataset_related_db_reference` | existing |
| Citations of the reference entry (non-primary) | `citation`, `citation_author` | existing |
| Authors | `audit_author` | existing |
| Sampling method, reference temperature and pressure, timestep, length, frame interval, replicas, ensemble, solvent (explicit / implicit / vacuum and its model), thermostat, barostat, electrostatics, cutoff, constraints, HMR, box | `_mdsho_simulation`, keyed to the IHM step by `(protocol_id, step_id)` | **new** |
| Force fields, one row each, enumerated names | `_mdsho_force_field` | **new** (1.0) |
| Clustering algorithm (named), feature, dimensions, metric, atom selection, frames, fitted frames, seed, noise | `_mdsho_clustering`, keyed to the IHM cluster step | **new** (1.0) |
| Clustering algorithm parameters | `_mdsho_clustering_parameter` | **new** (1.0) |
| Per cluster: CA RMSD to the reference, weighted population, effective frames | `_mdsho_ensemble` (`ensemble_id`) | **new** (1.0; replaces `_mdsho_ensemble_population`) |
| Mode set (global or per cluster: method, total variance) | `_mdsho_mode_set` (`ensemble_id`, `.` = global) | **new** |
| Mode (eigenvalue; % variance and size in Å derived by readers) | `_mdsho_mode` | **new** |
| Eigenvector components per atom | `_mdsho_mode_vector`, keyed by `(mode_id, asym_id, seq_id, atom_id)` | **new** |
| Mean structure of the global PCA (to project any structure) | `_mdsho_mode_origin`, keyed by `(mode_set_id, asym_id, seq_id, atom_id)` | **new** |
| Frame coordinates on global PCs 1–3, their cluster and (reweighted runs) their weight: the landscape | `_mdsho_projection` (`ensemble_id`) | **new** |
| How frame weights were obtained: method, target state, energy source, states, sections, effective sample size, MBAR overlap | `_mdsho_reweighting`, keyed to the IHM rescore step | **new** |

Items of draft 0.5 that are gone in 1.0, and where the value is now:

| 0.5 item | 1.0 |
|---|---|
| `_mdsho_simulation.details` | `_ihm_modeling_protocol_details.description` |
| `_mdsho_simulation.software_id` | `_ihm_modeling_protocol_details.software_id` |
| `_mdsho_simulation.force_field` (comma-separated) | `_mdsho_force_field` rows |
| `_mdsho_simulation.enhanced_sampling`, `_mdsho_reweighting.remd_type` | `_mdsho_simulation.sampling_method` |
| `_mdsho_simulation.timestep` (fs), `length` (ns) | the same items in ps |
| `_mdsho_reweighting.target_temperature` | `_mdsho_simulation.temperature` |
| `_mdsho_reweighting.target` | `_mdsho_reweighting.target_state` (without the temperature) |
| `_mdsho_reweighting.engine` | the MD step's software |
| `_mdsho_reweighting.software_id`, `num_frames_read`, `num_frames_used` | the rescore step's `software_id`, `num_models_begin`, `num_models_end` |
| `_mdsho_mode_set.model_id` | `_mdsho_mode_set.ensemble_id` |
| `_mdsho_mode_set.num_frames` | `ihm_ensemble_info.num_ensemble_models` (cluster set), cluster step `num_models_begin` (global set) |
| `_mdsho_mode_set.atom_selection` | `_mdsho_clustering.atom_selection` |
| `_mdsho_mode_vector.atom_id`, `_mdsho_mode_origin.atom_id` (`_atom_site.id`) | `(asym_id, seq_id, atom_id)` |
| `_mdsho_projection.model_id` | `_mdsho_projection.ensemble_id` |
| `_mdsho_ensemble_population.population`, `effective_frames` | `_mdsho_ensemble.weighted_population`, `effective_frames` |

`mdsho upgrade` makes these changes in a 0.5 file.
