# Test data: run files for `mdcif provenance`

Trimmed copies of real MD runs, used by `tests/test_runprov.py`. They are rebuilt by
[`tests/make_runprov_fixtures.py`](../../make_runprov_fixtures.py), which copies every text file
with host names, user paths and e-mail addresses replaced. Each folder is under 200 KB.

| folder | source | trimmed |
|---|---|---|
| `amber_meld_3gb1/` | The GB1 MELD run, `meld-amber/3GB1` on HiPerGator: Amber 24 `pmemd.cuda.MPI`, `-rem 6`, 30 rungs, 403.65 of 500 ns. Also its aborted continuation `100cont/` (irest=1, no MD records). | `meld.mdout.001`: first 330 lines (banner, CONTROL DATA, first records) and last 14 (last record). `rem.log`: first 70 lines (header, ladder, first exchange). Only the first rung's mdout and mdinfo are kept. No trajectories, no prmtop. `run.sh`'s e-mail is replaced with user@example.org. |
| `amber_npt/` | sander (AmberTools) on a solvated ACE-ALA-GLY-ALA-NME: min → heat (`&wt TEMP0` ramp, restrained) → equil (NPT, restrained) → prod1 → prod2 (NPT, Monte Carlo barostat, 2 fs) | The trajectories are left out: the test writes small AMBER-convention NetCDF files itself. |
| `gromacs_npt/` | GROMACS 2022.3 (NGC container) on the same peptide: em (steep) → nvt (`-DPOSRES`) → md (NPT, C-rescale, 2 fs) | `md.tpr`: first 2 KB (header only). `md.xtc` is complete (11 frames). |
| `namd_amber/` | NAMD 2.14b1, `amber on`, same peptide (minimize 100, run 500, Langevin piston 1.01325 bar) | `md.dcd`: header and first frame; the DCD title's user name is blanked. No prmtop, so no force field can be read: this case tests that. |
| `openmm_npt/` | OpenMM 7.7 `run_md.py` (amber14 + TIP3P-FB, HMR 1.5 amu, 4 fs, Monte Carlo barostat at 1 atm) | `system.xml`: root element, box and the barostat `<Force>`. `state.xml`: root element and box. `traj.dcd`: header and first frame. `state.chk`: first 256 bytes. |

The two replica-exchange sets in `tests/data/remd_*` (sander T-REMD and pmemd MELD, no mdouts)
are also used, read-only.
