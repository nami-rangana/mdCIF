# Test data: replica-exchange fixtures

Small copies of real replica-exchange runs, so the `mdcif.remd` readers and the MBAR
reweighting can be tested without the full runs. The three Amber sets below are built by
[`tests/make_fixtures.sh`](../make_fixtures.sh), which uses cpptraj V7.10.0 (AmberTools,
`/blue/alberto.perezant/t.desilva/amber_L4`) plus [`tests/fixture_tools.py`](../fixture_tools.py);
the OpenMM-MELD and GROMACS sets (end of this file) by their own scripts. The full runs stay on
HiPerGator, so CI cannot rebuild the sets; they are committed instead (total about 27 MB, no
file above 5 MB). Each set's `fixture.json` gives the exact source frames, the exchanges kept,
the ladder setting of each frame, file sizes and sha256 sums.

Each set looks like a run directory: the engine's own file names, groupfile, mdin files,
topology and a trimmed `rem.log`. `formats/` holds the same frames in the other formats:

| file | written by | command / note |
|---|---|---|
| `<run>.nc.NNN` (reference) | cpptraj | `trajout <file> netcdf remdtraj`. cpptraj carries the source's replica variables through (`temp0` or `remd_values`, `remd_crdidx`, `remd_repidx`, `remd_indices`, `remd_dimtype`). `fixture_tools.py` checks them, the coordinates and the times against the source frames: all equal. One layout change: cpptraj writes sander's `remd_values` as (frame, remd_dimension), where sander writes (frame,). |
| `formats/test_small.rNNN.dcd` | cpptraj | `trajout <file> dcd` |
| `formats/test_small.rNNN.mdcrd` | cpptraj | `trajout <file> crd` (Amber ASCII, 8.3) |
| `formats/test_small.rNNN.pdb` | cpptraj | `trajout <file> pdb model` (one file, MODEL records) |
| `formats/test_small.rNNN.xtc` | **converted** | MDAnalysis `XTCWriter(precision=4)` from the NetCDF copy. cpptraj writes XTC, but its writer has no precision option, and the default (0.001 nm) rounds by up to 0.005 Å, beyond the 1e-3 Å loader test. |

Every copy comes from one cpptraj run per trajectory:

```
cpptraj -p <prmtop> <<EOF
trajin <source trajectory> <start> <stop> <stride>
trajout <set>/<run>.nc.NNN netcdf remdtraj
trajout <set>/formats/test_small.rNNN.dcd dcd
trajout <set>/formats/test_small.rNNN.mdcrd crd
trajout <set>/formats/test_small.rNNN.pdb pdb model
run
EOF
```

Largest coordinate difference from the NetCDF reference over all frames: DCD 0 (both are
float32); crd and pdb 0.0005 Å; xtc 0.00051 Å.

**Energies.** cpptraj writes no energies. Each set therefore keeps the source run's own energy
output, `rem.log`, trimmed to the exchange blocks that hold the energies of the copied frames.
Frame f is the end of MD block f / frames_per_block, and its energy is printed at the top of the
next block, exchange f / frames_per_block + 1 (verified, see
[docs/notes/remd_sources.md](../../docs/notes/remd_sources.md)). The MELD restraint energies at
other alphas are re-evaluated from the coordinates by the code under test, never stored here.

## `remd_meld_2n2u/`: pmemd-MELD (`-rem 6`) with ladder adaptation

- **Source:** `/orange/alberto.perezant/t.desilva/amber_systems/2N2U/run1_500`.
  - 30 rungs × 10000 frames, 1101 atoms, topology `2N2U_HMR.prmtop`.
  - dt 3.5 fs, nstlim = ntwx = 14286, so one frame per 50 ps block, 500 ns per rung.
  - ADAPT `2.0 50 50 -1 0.02` adapts at steps 100, 200, 400, …, 6400. The restraint ramp
    covers exchanges 1–200.
- **Rungs kept:** 27–30 (`meld.nc.027` … `meld.nc.030`). They sit at 550 K with
  α = 0.66–1.0, where the `prot` scaler (collections SP, HY) is below 1. Between rungs, their
  Hamiltonians therefore differ by restraint scaling (in the lower rungs, α ≤ 0.4, the
  Hamiltonians are identical).
  - α of rungs 27/28/29/30: 0.66296 / 0.74082 / 0.82692 / 1 before step 400, and
    0.73225 / 0.81216 / 0.90482 / 1 from step 400 on (`meld.adapt.log`).
- **Frames:** `trajin meld.nc.NNN 384 414 2` gives 16 frames per rung, source frames 384, 386,
  …, 414.
  - Frames 384–398 are in ladder setting 2 (adaptation at step 200); frames 400–414 are in
    setting 3 (adaptation at step 400). This is the two-setting ladder history for the
    adaptation code and check RW020.
- **Energies:** `rem.log` exchanges 385–415 (every rung's line), so each frame f has its
  exchange f + 1. Also copied unchanged: `meld.adapt.log`, `restraints.indxf`,
  `restraints.disang`, `meld.groupfile`, `meld.mdin.001`–`030`.
- **Size:** 10.8 MB.

## `remd_trem_2f4k/`: Amber T-REMD (`-rem 1`, sander), one Hamiltonian

- **Source:** `scratch/fixture_src/trem_2f4k/` (git-ignored), a run made for this set because no
  clean T-REMD run existed locally (see
  [docs/notes/remd_sources.md](../../docs/notes/remd_sources.md)).
  - 2F4K, 582 atoms, GB (igb 5), no restraints, Langevin (γ = 1 ps⁻¹), SHAKE, dt 2 fs.
  - 6 replicas at 300, 308.5, 317.3, 326.3, 335.5 and 345 K.
  - nstlim 500, ntwx 250: an exchange every 1 ps and two frames per block (0.5 ps per frame).
  - sander.MPI from `amber_L4` (its pmemd.MPI aborts on `-rem 1`). The job reached its 6 h
    limit after 584 frames per replica (292 ps); `rem.log` was flushed through exchange 289.
- **Layout, unlike the MELD set:** each `remd.nc.NNN` follows one replica, so its coordinates
  stay and its temperature changes. Per frame:
  - `remd_indices` (1-based) and `remd_repidx` (0-based): the temperature the block ran at.
  - `remd_crdidx`: the replica, file index − 1, constant.
  - `remd_values`: **one exchange late** (see below). Readers must not label frames with it.
  - No `temp0` variable.
  - `rem.log` columns: `Rep#, Velocity Scaling, T, Eptot, Temp0, NewTemp0, Success rate
    (i,i+1), ResStruct#`.
- **Timing (verified on every frame of the source):**
  - Exchange 1 comes before any MD.
  - Block b (frames 2b − 1 and 2b) runs at `rem.log` Temp0 of exchange b + 1. That equals
    mdout `TEMP0` at every record and the temperature `remd_indices` gives.
  - Frame 2b's potential energy is `rem.log` Eptot of exchange b + 1. sander `imin=5`
    re-evaluation of all 84 fixture frames matches to 0.01 kcal/mol (the log's rounding).
  - `remd_values` at frame 2b equals Temp0 of exchange b, the temperature before the
    exchange that started the block (84/84 here; all 574–576 checked frames per replica in
    the source).
- **Frames:** `trajin remd.nc.NNN 40 560 40` gives 14 frames per replica: source frames 40, 80,
  …, 560 (20–280 ps). All are block ends, and each has its exchange in the log.
- **Energies:** `rem.log` exchanges 20–281. That is exchange b + 1 for each frame's energy, plus
  exchange 20, so frame 40's late `remd_values` can be checked too. Also copied unchanged:
  `remd.groupfile`, `remd.mdin.001`–`006`, `2f4k.prmtop`. No mdout: every frame here is a block
  end, so its energy is in `rem.log`.
- **Size:** 7.1 MB. Both sets together: 17.9 MB.

## `remd_trem_2f4k_ext/`: the same T-REMD run continued in segments (sander, then pmemd.cuda)

- **Built by** `tests/make_fixtures.sh trem_ext` (`fixture_tools.py ext`). Three segments, read
  as one run (`mdcif.remd` "continued runs"; tests in `tests/test_remd_segments.py`):
  - `remd.*`: the sander run of the set above, `trajin remd.nc.NNN 8 last 48`, so frames 8, 56,
    …, 584 (4–292 ps; replicas 4 and 5 end at 560, their source has 583 frames). All are block
    ends. `rem.log` from exchange 4 to its end (289; the job was killed at 292 ps).
    `remd.groupfile`, `remd.mdin.*`, `2f4k.prmtop` unchanged.
  - `ext01.*`, `ext02.*`: copied whole from `scratch/villin_ext/b_chain/` (git-ignored), two
    20-ps segments of the GPU continuation (`pmemd.cuda.MPI`, Amber 24; same Hamiltonian and
    protocol, nstlim 500, ntwx 5000: frames at 302, 312 and 322, 332 ps; 20 exchanges each).
    ext01's replicas 1, 2, 3 and 6 continue the sander restarts at 292.0 ps (irest = 1);
    replicas 4 and 5 start from their last intact frames (291.5 ps; their restarts were torn
    by the time-limit kill) with new velocities and `t=292.0` (irest = 0). ext02 continues
    every replica from `ext01.rst.00R`.
  - `start.rst.001/002/003/006`, `ext01.rst.001-006`: the restarts the irest = 1 replicas start
    from (the groupfiles name them by HiPerGator paths; the reader finds them by name here).
    Their times are the segments' start times, 292 and 312 ps.
- **What it exercises:** segment order and numbering (ext01's exchange j = exchange 292 + j of
  the run), each segment's exchange 1, the frames at 292.0 ps (sander, walkers 1, 2, 3, 6) and
  at 312 ps (ext01) that the next segment replaces, start times from restarts, mdin `t` and
  (restarts removed) the trajectories, and the refusals (gaps, nstlim, ladder). The test writes
  the same frames and records joined into one segment and checks that the weights agree.
- **Size:** 1.5 MB.

## `remd_openmm_meld/`: MELD on OpenMM, a run made for the tests

- **Made by** [`tests/make_meld_fixture.sh`](../make_meld_fixture.sh): it runs
  `setup_meld.py` + `launch_remd_multiplex --platform Reference` in the `meld` env (MELD 0.6.1,
  OpenMM 7.7; about 70 min on 4 CPU cores) in the git-ignored `scratch/remd_src/meld/`, then
  [`tests/make_meld_fixture.py`](../make_meld_fixture.py) trims it here. Not a copy of anyone's
  production data.
- **System:** a 10-residue alanine peptide (103 atoms) in GB-Neck2, 6 replicas, 200 exchange
  steps of 1 ps. Seven helical CA(i)–CA(i+3) distance restraints, 5 active, scaled by alpha
  and switched on by a ramp over steps 1–20. The ladder adapts at steps 20, 40, 80 and 160, so
  there are five sections of constant alphas: 1–19 (inside the ramp), 20–39, 40–79, 80–159,
  160–200.
- **Kept:** `Data/Blocks/block_*.nc` with every variable except `velocities` (recompressed,
  zlib 9), the first model of `Data/trajectory.pdb` (the topology), and `setup_meld.py` (the
  ramp and the temperature scaler are read from it). **Not kept:** `Data/*.dat` (pickles, never
  read).
- **Size:** 4.0 MB.

## `remd_gromacs_trem/`, `remd_gromacs_lambda/`: GROMACS `-multidir -replex`

- **Made by** `scratch/remd_src/gromacs/run.sh` (git-ignored; `sbatch --wait run.sh`), then
  [`tests/make_gromacs_fixtures.py`](../make_gromacs_fixtures.py). GROMACS 2026.0, the Intel CPU
  build of the HiPerGator module (`intel/2025.1.0 openmpi/5.0.7 gromacs/2026.0`): the CUDA
  builds of 2024.4 and 2025.2 link Mellanox HCOLL, which the nodes lack.
- **System:** the capped peptide of `runprov/gromacs_npt` (pdb2gmx, amber99sb-ildn, 1035 TIP3P
  waters, 3144 atoms), from its NVT-equilibrated structure. NVT (V-rescale), PME, dt 2 fs,
  25 000 steps (50 ps), 4 replicas, an exchange attempt every 250 steps (99 attempts).
  Energies every 50 steps; frames every 250 steps, of which every 4th is kept (26 per replica,
  one every 2 ps; MDAnalysis XTCWriter, times kept).
- **T-REMD:** `ref-t` 300 / 310 / 320 / 330 K. Acceptance 0.08–0.15 (12 exchanges): few, but
  enough to give each walker a history.
- **λ-REMD:** 300 K; the protein's charges scaled with `coul-lambdas` 0 / 0.07 / 0.14 / 0.21
  (`couple-moltype = Protein`, `couple-intramol = yes`, van der Waals unchanged),
  `calc-lambda-neighbors = -1`, so `dhdl.xvg` holds ΔH to every state. Acceptance 0.49–0.57.
  A first try with steps of 0.33 exchanged nothing (neighbours about 160 kT apart).
- **Per replica:** `md.log`, `ener.edr`, `dhdl.xvg` (λ), `md.mdp`, `topol.tpr`, the trimmed
  `traj_comp.xtc`; `rep0` also `confout.gro`. MDAnalysis 2.10 cannot parse GROMACS 2026 run
  inputs (tpx 138), so the reader takes the atoms from `confout.gro`, as it does for users.
- **Size:** 2.6 MB (T) and 2.8 MB (λ).
