#!/usr/bin/env python
"""Tiny OpenMM-MELD run made for the mdcif.remd test fixture (MELD 0.6.1).

A 10-residue alanine peptide in implicit solvent (ff14SBside, gbNeck2), 6 replicas, 200 exchange
steps of 500 MD steps (1 ps). Helical CA(i)-CA(i+3) distance restraints, 5 of 7 active, scaled
by alpha (nonlinear, 0.4-1.0) and switched on by a ramp over steps 1-20. The ladder adapts
(burn-in 10, every 10, growth 2), so it changes at steps 20, 40, 80 and 160: five sections
with constant alphas, the first inside the ramp.

    python setup_meld.py && launch_remd_multiplex --platform Reference
"""

import meld
from meld import unit as u

N_REPLICAS = 6
N_STEPS = 200
BLOCK_SIZE = 20
RAMP_END = 20


def setup_system():
    sequence = "NALA ALA ALA ALA ALA ALA ALA ALA ALA CALA"
    peptide = meld.AmberSubSystemFromSequence(sequence)
    options = meld.AmberOptions(forcefield="ff14sbside", implicit_solvent_model="gbNeck2")
    s = meld.AmberSystemBuilder(options).build_system([peptide]).finalize()
    s.temperature_scaler = meld.GeometricTemperatureScaler(
        0.0, 0.3, 300.0 * u.kelvin, 450.0 * u.kelvin)
    ramp = s.restraints.create_scaler("nonlinear_ramp", start_time=1, end_time=RAMP_END,
                                      start_weight=1e-3, end_weight=1.0, factor=4.0)
    scaler = s.restraints.create_scaler("nonlinear", alpha_min=0.4, alpha_max=1.0, factor=4.0)
    rests = [s.restraints.create_restraint(
        "distance", scaler, ramp, atom1=s.index.atom(i, "CA"), atom2=s.index.atom(i + 3, "CA"),
        r1=0.0 * u.nanometer, r2=0.0 * u.nanometer, r3=0.55 * u.nanometer,
        r4=0.65 * u.nanometer, k=250.0 * u.kilojoule_per_mole / u.nanometer ** 2)
        for i in range(7)]
    s.restraints.add_selectively_active_collection(rests, 5)
    run_options = meld.RunOptions(timesteps=500, minimize_steps=100)
    remd = meld.setup_replica_exchange(s, n_replicas=N_REPLICAS, n_steps=N_STEPS,
                                       adaptation_burn_in=10, adaptation_adapt_every=10)
    meld.setup_data_store(s, run_options, remd, block_size=BLOCK_SIZE)


if __name__ == "__main__":
    setup_system()
