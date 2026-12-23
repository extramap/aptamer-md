import openmm as mm
from openmm import app, unit

prmtop = app.AmberPrmtopFile("complex/complex_solvated.prmtop")
with open("complex/nvt_equilibrated.xml") as f:
    nvt_state = mm.XmlSerializer.deserialize(f.read())

system = prmtop.createSystem(
    nonbondedMethod=app.PME,
    nonbondedCutoff=1.0 * unit.nanometer,
    constraints=app.HBonds,
    rigidWater=True,
    ewaldErrorTolerance=0.0005
)
box = nvt_state.getPeriodicBoxVectors()
system.setDefaultPeriodicBoxVectors(*box)

restraint = mm.CustomExternalForce("0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
restraint.addGlobalParameter("k", 50.0)
for name in ("x0", "y0", "z0"):
    restraint.addPerParticleParameter(name)
for atom in prmtop.topology.atoms():
    if atom.residue.name not in ("WAT", "HOH", "Na+", "Cl-") and atom.element.symbol != "H":
        pos = nvt_state.getPositions()[atom.index]
        restraint.addParticle(atom.index, pos.value_in_unit(unit.nanometer))
system.addForce(restraint)
system.addForce(mm.MonteCarloBarostat(1 * unit.atmosphere, 300 * unit.kelvin, 25))

integrator = mm.LangevinMiddleIntegrator(300 * unit.kelvin, 1 / unit.picosecond, 0.002 * unit.picoseconds)
integrator.setRandomNumberSeed(20261223)
platform = mm.Platform.getPlatformByName("CUDA")
simulation = app.Simulation(prmtop.topology, system, integrator, platform, {"Precision": "mixed"})
simulation.context.setPeriodicBoxVectors(*box)
simulation.context.setPositions(nvt_state.getPositions())
simulation.context.setVelocities(nvt_state.getVelocities())

simulation.reporters.append(app.StateDataReporter("logs/npt.csv", 5000, step=True, time=True,
    temperature=True, potentialEnergy=True, kineticEnergy=True, totalEnergy=True,
    density=True, volume=True, separator=","))
simulation.reporters.append(app.DCDReporter("simulation/npt.dcd", 5000))
print("开始 NPT 平衡：500 ps（从 NVT State 恢复坐标、速度和周期盒子）")
simulation.step(250000)
state = simulation.context.getState(getPositions=True, getVelocities=True)
with open("complex/npt_equilibrated.pdb", "w") as f:
    app.PDBFile.writeFile(prmtop.topology, state.getPositions(), f, keepIds=True)
with open("complex/npt_equilibrated.xml", "w") as f:
    f.write(mm.XmlSerializer.serialize(state))
print("NPT 平衡完成")
