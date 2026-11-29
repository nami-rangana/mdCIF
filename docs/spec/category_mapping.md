# Where each piece of information goes

Existing PDBx / IHM categories are used whenever they fit; only the last rows need the
`_mdcif_` extension. Enumerations are checked against the IHMCIF dictionary
(<https://github.com/ihmwg/IHMCIF>) by `mdcif validate`.

| Information | Category | Status |
|-------------|----------|--------|
| Medoid coordinates | `atom_site` (multi-model), `ihm_model_list` | existing |
| Molecule description: entity, sequence, chains, numbering, source organism, UniProt reference | `entity`, `entity_poly(_seq)`, `struct_asym`, `entity_src_gen/nat`, `struct_ref(_seq)` — taken from the reference PDB entry when one is given | existing |
| Cluster membership and population | `ihm_model_group`, `ihm_ensemble_info` (`ensemble_clustering_method` from the algorithm: `Density based threshold-clustering` for HDBSCAN, `Partitioning (k-means)`, `Hierarchical` or `Other`; `ensemble_clustering_feature` = `other` (PC projections) or `RMSD`; `num_ensemble_models`, `ensemble_precision_value`) | existing |
| Representative choice (medoid) | `ihm_model_representative` | existing |
| Distinct biological states (optional) | `ihm_multi_state_modeling` | existing |
| Simulation as a modeling step | `ihm_modeling_protocol`, `ihm_modeling_protocol_details` (step method, models begin/end) | existing |
| Clustering as a post-processing step (algorithm, feature, non-default parameters, frames used, noise) and its software | `ihm_modeling_post_process` (type `cluster`), `software` | existing |
| Reweighting of replica-exchange frames to one target state (MBAR) as a post-processing step, and its software (pymbar) | `ihm_modeling_post_process` (type `rescore`, feature `energy/score`), `software` | existing |
| Comparison with the experimental reference (CA RMSD per model) | `ihm_modeling_post_process` (type `validation`, feature `RMSD`) + its dataset group | existing |
| MD engine, analysis software, mdcif version | `software` | existing |
| Starting structure (PDB ID) | `ihm_dataset_list`, `ihm_dataset_related_db_reference` | existing |
| Experimental reference entry | `ihm_dataset_list` (`Experimental model`), `ihm_dataset_related_db_reference` | existing |
| Full trajectory location (DOI / accession) | `ihm_dataset_list` + `ihm_external_reference_info` / `ihm_dataset_related_db_reference` | existing |
| Citations of the reference entry (non-primary) | `citation`, `citation_author` | existing |
| Authors | `audit_author` | existing |
| Force field, water model, ensemble, T, P, timestep, length, replicas, enhanced sampling | `_mdcif_simulation` | **new** |
| Mode set (global or per cluster: method, selection, frames, total variance) | `_mdcif_mode_set` | **new** |
| Mode (eigenvalue; % variance and size in Å derived by readers) | `_mdcif_mode` | **new** |
| Eigenvector components per atom | `_mdcif_mode_vector` | **new** |
| Mean structure of the global PCA (to project any structure) | `_mdcif_mode_origin` | **new** |
| Frame coordinates on global PCs 1–3, their cluster and (reweighted runs) their weight (the landscape) | `_mdcif_projection` | **new** |
| How frame weights were obtained: method, target state and temperature, states, sections, frames, effective sample size | `_mdcif_reweighting` | **new** (v0.5) |
| Weighted population and effective frames of each cluster at the target | `_mdcif_ensemble_population` (`ihm_ensemble_info.num_ensemble_models` stays the frame count) | **new** (v0.5) |
