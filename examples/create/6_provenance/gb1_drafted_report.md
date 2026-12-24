# Provenance extraction report: meld

- **Sources:** the AMBER run files in meld/, PDB 3GB1 (RCSB), MDDB search, PDB-IHM search (RCSB)
- **Scanned:** /blue/alberto.perezant/t.desilva/mdcif/examples/create/6_provenance/../../data/3gb1/meld
- **Engine:** AMBER (35 control/log file(s) of amber: meld.groupfile (groupfile), meld.mdin.001 (mdin), meld.mdin.002 (mdin), meld.mdin.003 (mdin) ...)
- **Production run:** one production candidate: meld.groupfile
- **Safety:** Scripts were parsed (Python with ast, Tcl/shell as text) and never executed; pickles were never loaded; no file under the scanned folders was written.

## Values

| field | value | unit | status | confidence | method | source | notes |
|---|---|---|---|---|---|---|---|
| engine | AMBER |  | found | high | log | meld.mdout.001 [banner] | Amber 24 PMEMD |
| engine_version | 24 (pmemd.cuda.MPI, multipmemd) |  | found | high | log | meld.mdout.001 [banner / Executable path] | Amber 24 PMEMD pmemd.cuda.MPI |
| force_field | ff19SB |  | found | high | log | leap.log [source leaprc] | tleap log: Amber ff19SB; saved the run's topology (3gb1.prmtop -> 3gb1_HMR.prmtop via HMR.in) |
| water_model | implicit: GB-Neck2 (igb=8, mbondi3 radii) |  | found | high | log | meld.mdout.001 [CONTROL DATA] | igb=8; radii mbondi3 from meld.mdout.001 [Implicit solvent radii are ...] |
| sampling_method | MELD: temperature + Hamiltonian replica exchange |  | found | high | log | meld.mdout.001 [CONTROL DATA] | rem=6 |
| ensemble | NVT |  | found | high | log | meld.mdout.001 [CONTROL DATA] | ntt=3, ntb=0, ntp=None |
| temperature | — | K | missing |  |  |  | replica exchange ladder 300.00-550.00 K: left empty on purpose |
| pressure | — | bar | missing |  |  |  |  |
| timestep | 0.004 ps (4 fs) | ps | found | high | log | meld.mdout.001 [CONTROL DATA] | dt=0.004 ps |
| length | 403650 ps (403.65 ns) | ps | found | high | trajectory | meld.nc.001 [last frame time] | t 0 -> 403650 ps (rung 1); the run reached 403650 ps (403.65 ns) of 500000 ps (500 ns) planned (meld.mdout.001 [nstlim x dt x numexchg]) |
| frame_interval | 2 ps | ps | found | high | trajectory | meld.nc.001 [median time step between frames] | 201825 frames (rung 1) |
| num_replicas | 30 |  | found | high | log | rem.log [ladder rows] |  |
| thermostat | Langevin |  | found | high | log | meld.mdout.001 [ntt] | ntt=3 |
| barostat | — |  | missing |  |  |  |  |
| electrostatics | generalized-Born |  | found | high | log | meld.mdout.001 [igb] | igb=8 |
| nonbonded_cutoff | — | Å | missing |  |  |  |  |
| constraints | h-bonds |  | found | high | log | meld.mdout.001 [ntc] | ntc=2 |
| hydrogen_mass_repartitioning | True |  | found | medium | input | HMR.in [hmassrepartition] | HMassRepartition |
| box_type | — |  | missing |  |  |  |  |

**details:** exchange attempts every 50 ps; temperature ladder 300.00-550.00 K over 30 rungs (geometric, TSCALE alpha 0-0.3, restraints.indxf); MELD restraints (restraints.indxf, restraints.disang)

| detail | text | confidence | source |
|---|---|---|---|
| thermostat | Langevin thermostat (ntt=3, gamma_ln=2 ps^-1) | high | meld.mdout.001 [ntt] |
| constraints | SHAKE on bonds to hydrogen (ntc=2) | high | meld.mdout.001 [ntc] |
| electrostatics | generalized Born, no cutoff | high | meld.mdout.001 [igb/cut] |
| hmr | hydrogen mass repartitioning (ParmEd hmassrepartition, HMR.in) | medium | HMR.in [hmassrepartition] |
| exchange | exchange attempts every 50 ps | medium | meld.mdin.001 [nstlim x dt] |
| ladder | temperature ladder 300.00-550.00 K over 30 rungs (geometric, TSCALE alpha 0-0.3, restraints.indxf) | high | rem.log [MELD setup ladder] |
| meld | MELD restraints (restraints.indxf, restraints.disang) | high | meld.mdout.001 [meld=1] |

### All evidence considered

| field | value | confidence | method | source | raw |
|---|---|---|---|---|---|
| force_field | ff19SB | medium | input | leap.in [source leaprc] | tleap input: Amber ff19SB |
| water_model | implicit: GB-Neck2 (igb=8) | medium | input | meld.mdin.001 [&cntrl] | igb=8 |
| sampling_method | MELD: temperature + Hamiltonian replica exchange | high | log | rem.log [header] | MELD |
| sampling_method | MELD: temperature + Hamiltonian replica exchange | medium | input | meld.groupfile [-rem] | -rem 6 |
| ensemble | NVT | medium | input | meld.mdin.001 [&cntrl] | ntt=3, ntb=0, ntp=None |
| timestep | 0.004 | medium | input | meld.mdin.001 [&cntrl] | dt=0.004 ps |
| length | 403650 | high | log | meld.mdinfo.001 [NSTEP/TIME(PS)] | TIME(PS) 0 -> 403650 |
| length | 403648 | high | log | meld.mdout.001 [last energy record] | TIME(PS) 0 -> 403648 (run did not finish) |
| frame_interval | 2 | high | log | meld.mdout.001 [CONTROL DATA] | ntwx=500 x dt=0.004 ps |
| frame_interval | 2 | medium | input | meld.mdin.001 [&cntrl] | ntwx=500 x dt=0.004 ps |
| num_replicas | 30 | medium | input | meld.groupfile [groupfile lines] | 30 lines |

## Dataset and system

PDB entry [3GB1](https://www.rcsb.org/structure/3GB1): STRUCTURES OF B1 DOMAIN OF STREPTOCOCCAL PROTEIN G (SOLUTION NMR). Citation: Improving the Packing and Accuracy of NMR Structures with a Pseudopotential for the Radius of Gyration (J Am Chem Soc 1999), doi:10.1021/ja9843730

Simulated system: 1 protein chain (56 residues), from 3gb1_HMR.prmtop

| field | value | confidence | source | notes |
|---|---|---|---|---|
| dataset.title | Immunoglobulin G-binding protein G, B1 domain (PDB 3GB1): AMBER ff19SB, MELD | low | composed from system and simulation |  |
| dataset.authors | — |  |  | who ran the simulation is in no database unless the trajectory was deposited (--mddb) |
| dataset.trajectory_doi | — |  |  | deposit the trajectory (e.g. Zenodo) and add its DOI |
| dataset.trajectory_database | — |  |  | only for a trajectory held by a database (--mddb) |
| dataset.trajectory_accession | — |  |  | only for a trajectory held by a database (--mddb) |
| system.name | Immunoglobulin G-binding protein G, B1 domain | medium | RCSB 3GB1 [entity 1] |  |
| system.source_structure | built from sequence by tleap (no starting structure) | medium | leap.in |  |
| system.reference_PDB_id | 3GB1 | high | --pdb |  |
| system.composition | Immunoglobulin G-binding protein G, B1 domain (56 residues, UniProt P06654); implicit solvent | medium | 3gb1_HMR.prmtop + RCSB 3GB1 |  |

### Checks

- simulated chain 1 (56 residues, 3gb1_HMR.prmtop) vs entity 1 of 3GB1: identical (56 residues)

## Related entries (listed, not copied)

Simulations and models of the same protein by others: useful to compare with, but they do not describe this run.

**MDDB:** 9 simulation(s) of UniProt P06654 or built from 3GB1

| entry | title | summary |
|---|---|---|
| [MD-A000CW](https://mdposit.mddbr.eu/#/id/MD-A000CW/overview) | MoDEL 1EM7 | Amber 8, Amber Parm99, TIP3P, 10 ns at 300 K, from PDB 1EM7 |
| [MD-A000GI](https://mdposit.mddbr.eu/#/id/MD-A000GI/overview) | MoDEL 2GB1 | Amber 8, Amber Parm99, TIP3P, 1000 ns at 300 K, from PDB 2GB1 |
| [MD-A000KJ](https://mdposit.mddbr.eu/#/id/MD-A000KJ/overview) | MoDEL 2IGD | Amber 8, Amber Parm99, TIP3P, 10 ns at 300 K, from PDB 2IGD |
| [MD-A000U5](https://mdposit.mddbr.eu/#/id/MD-A000U5/overview) | MoDEL 1PGX | Amber 8, Amber Parm99, TIP3P, 10 ns at 300 K, from PDB 1PGX |
| [MD-A000VK](https://mdposit.mddbr.eu/#/id/MD-A000VK/overview) | MoDEL 1PGB | Amber 8, Amber Parm99, TIP3P, 10 ns at 300 K, from PDB 1PGB |
| [MD-A008VZ](https://mdposit.mddbr.eu/#/id/MD-A008VZ/overview) | mdCATH 1em7A00 | ACEMD, CHARMM22*, TIP3P, 440 ns at 320 K, 25 MDs, from PDB 1EM7 |
| [MD-A00C8D](https://mdposit.mddbr.eu/#/id/MD-A00C8D/overview) | MELD simulation for protein G (3GB1) using Grappa force field. | MELD 0.6.1, Grappa, Amber ff14SB, 570.943 ns at 300 K, Replica Exchange Molecular Dynamics, 30 MDs, from PDB 3GB1 |
| [MD-A00C8E](https://mdposit.mddbr.eu/#/id/MD-A00C8E/overview) | MELD-Adapt simulation for protein 3GB1 using Grappa force field. | MELD 0.6.1, Grappa, Amber ff14SB, 570.943 ns at 300 K, Replica Exchange Molecular Dynamics, 30 MDs, from PDB 3GB1 |
| [MD-A00HD7](https://mdposit.mddbr.eu/#/id/MD-A00HD7/overview) | Deciphering the Folding Mechanism of Proteins G and L and Their Mutants | MELD 0.4.14, ff14sbside,  at 300 K, Replica exchange (MELD: temperature + Hamiltonian), 30 MDs, from PDB 3GB1 |

**PDB-IHM:** 2 integrative entries of UniProt P06654

| entry | title | summary |
|---|---|---|
| [9A1C](https://pdb-ihm.org/entry.html?9A1C) | CS-Rosetta structure of engineered IgG-binding domain of protein G (GB) - model B1 | 2023, doi:10.1038/s41467-023-36065-3, entity 'Immunoglobulin G-binding protein G', 56 residues, 80% identical to 3GB1 |
| [9A1D](https://pdb-ihm.org/entry.html?9A1D) | CS-Rosetta structure of engineered IgG-binding domain of protein G (GB) - model B4 | 2023, doi:10.1038/s41467-023-36065-3, entity 'Immunoglobulin G-binding protein G', 56 residues, 79% identical to 3GB1 |

## For review

- replica exchange temperature ladder 300.00-550.00 K (30 rungs): temperature is left empty; it depends on the replica you analyse or on reweighting to a reference temperature
- dataset.title was composed from the system and simulation values: rewrite it as you like

## Not found

- **temperature**: replica exchange ladder 300.00-550.00 K: left empty on purpose
- **pressure**
- **barostat**
- **nonbonded_cutoff**
- **box_type**

Files that would add information:

- restart (complete): restart rst7/ncrst: continuity between segments

## Run segments

| segment | stage | why | t (ps) | replicas | used | notes |
|---|---|---|---|---|---|---|
| meld.groupfile | production | unrestrained MD | 0 → 403650 | 30 | yes | temperature ladder 300.00-550.00 K over 30 rungs (rem.log) |

Planned length (not written): 500000 ps (500 ns) from meld.mdout.001 [nstlim x dt x numexchg] (12500 x 0.004 ps x 10000)

## Files

| file | role | format | detected by | status |
|---|---|---|---|---|
| 3gb1.fasta |  |  |  | unrecognised |
| 3gb1.prmtop | topology | prmtop | mddbmeta amber sniffer: prmtop | recognised, not needed |
| 3gb1_HMR.prmtop | topology | prmtop | mddbmeta amber sniffer: prmtop | read |
| HMR.in | build | parmed | ParmEd script (parm / outparm) | read |
| leap.in | build | leap | mddbmeta amber sniffer: leap | read |
| leap.log | build | leap | tleap log ('log started:', leaprc) | read |
| meld.groupfile | replica_exchange | groupfile | every line holds sander/pmemd options (-i, -o, -p) | read |
| meld.mdin.001 ... meld.mdin.030 (30 files) | control | mdin | mddbmeta amber sniffer: mdin | read |
| meld.mdinfo.001 | info | mdinfo | starts with an 'NSTEP = ... TIME(PS) =' energy record (mdinfo) | read |
| meld.mdout.001 | log | mdout | mddbmeta amber sniffer: mdout | read |
| meld.nc.001 | trajectory | netcdf_traj | mddbmeta amber sniffer: netcdf_traj | read |
| meld_params.in |  |  |  | unrecognised |
| rem.log | replica_exchange | remlog | header '# Replica Exchange log file' / 'Rep#' | read |
| rem_header.log | replica_exchange | remlog | header '# Replica Exchange log file' / 'Rep#' | recognised, not needed |
| restraints.disang | restraints | disang | Amber NMR restraints (&rst) | recognised, not needed |
| restraints.indxf | restraints | meld_indxf | MELD restraint index (TSCALE / COLL records or .indxf) | read |
| ss.dat |  |  |  | unrecognised |

## Limits

- The force field is known only from tleap input/log files (a prmtop does not record it).
- Amber engine defaults are never assumed: a keyword missing from the mdin (with no mdout) stays unknown.
- Replica-exchange rungs other than the first are checked through their mdins only; their mdouts are not read.
- ASCII mdcrd trajectories are not timed (they store no times).
- Not in the run files: dataset (title, authors, DOI/accession) and most of system (name, reference PDB entry). `mdsho provenance --pdb ID` fills what the PDB holds and `--mddb ACC` what the MDDB holds (mdsho.autoprov); the rest is yours, as are the analysis, clustering and modes choices.
- Replica exchange: temperature is left empty when the replicas run at different temperatures; it is the reference (target) temperature, which `mdsho build --reweight` sets (300 K by default for T-REMD).
- num_replicas counts the replicas of a replica-exchange run (1 for a plain run).
- Labels the dictionary does not list are written as 'other' with the label in the matching *_details key: check them before building.
- CHARMM (as an engine), LAMMPS, Desmond, GROMOS and ACEMD runs are not supported.
