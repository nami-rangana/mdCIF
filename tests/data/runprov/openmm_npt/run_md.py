"""Tiny explicit-solvent NPT run with OpenMM (amber14 + TIP3P-FB, HMR, 4 fs)."""
from openmm import LangevinMiddleIntegrator, MonteCarloBarostat, Platform, XmlSerializer
from openmm.app import (PME, DCDReporter, ForceField, HBonds, Modeller, PDBFile, Simulation,
                        StateDataReporter)
from openmm.unit import amu, atmosphere, kelvin, nanometer, picosecond, picoseconds

pdb = PDBFile("pep.pdb")
forcefield = ForceField("amber14-all.xml", "amber14/tip3pfb.xml")
modeller = Modeller(pdb.topology, pdb.positions)
modeller.addHydrogens(forcefield)
modeller.addSolvent(forcefield, padding=0.8 * nanometer)
system = forcefield.createSystem(modeller.topology, nonbondedMethod=PME,
                                 nonbondedCutoff=0.9 * nanometer, constraints=HBonds,
                                 hydrogenMass=1.5 * amu)
system.addForce(MonteCarloBarostat(1 * atmosphere, 300 * kelvin))
integrator = LangevinMiddleIntegrator(300 * kelvin, 1 / picosecond, 0.004 * picoseconds)
simulation = Simulation(modeller.topology, system, integrator, Platform.getPlatformByName("CPU"))
simulation.context.setPositions(modeller.positions)
simulation.minimizeEnergy()
simulation.reporters.append(DCDReporter("traj.dcd", 100))
simulation.reporters.append(StateDataReporter("log.csv", 100, step=True, time=True,
                                              potentialEnergy=True, temperature=True,
                                              volume=True))
simulation.step(1000)
with open("system.xml", "w") as fh:
    fh.write(XmlSerializer.serialize(system))
with open("integrator.xml", "w") as fh:
    fh.write(XmlSerializer.serialize(integrator))
state = simulation.context.getState(getPositions=True, getVelocities=True)
with open("state.xml", "w") as fh:
    fh.write(XmlSerializer.serialize(state))
simulation.saveCheckpoint("state.chk")
