import openmm as mm
from openmm import app, unit
import numpy as np

prmtop = app.AmberPrmtopFile("complex/complex_solvated.prmtop")
pdb = app.PDBFile("complex/complex_minimized.pdb")

system = prmtop.createSystem(
    nonbondedMethod=app.PME,
    nonbondedCutoff=1.0 * unit.nanometer,
    constraints=app.HBonds,
    rigidWater=True,
    ewaldErrorTolerance=0.0005
)

# 对 DNA 和配体重原子施加温和的位置约束
restraint = mm.CustomExternalForce(
    "0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)"
)
restraint.addGlobalParameter("k", 100.0)
for name in ("x0", "y0", "z0"):
    restraint.addPerParticleParameter(name)

for atom in prmtop.topology.atoms():
    if atom.residue.name not in ("WAT", "HOH", "Na+", "Cl-"):
        if atom.element.symbol != "H":
            pos = pdb.positions[atom.index]
            restraint.addParticle(
                atom.index,
                pos.value_in_unit(unit.nanometer)
            )

system.addForce(restraint)

integrator = mm.LangevinMiddleIntegrator(
    300 * unit.kelvin,
    1 / unit.picosecond,
    0.002 * unit.picoseconds
)
integrator.setRandomNumberSeed(20261222)

platform = mm.Platform.getPlatformByName("CUDA")
simulation = app.Simulation(
    prmtop.topology, system, integrator,
    platform, {"Precision": "mixed"}
)

simulation.context.setPositions(pdb.positions)
simulation.context.setVelocitiesToTemperature(
    50 * unit.kelvin, 20261222
)

# 50 K -> 300 K，100 ps
steps = 50000
interval = 5000

simulation.reporters.append(
    app.StateDataReporter(
        "logs/nvt.csv", interval,
        step=True, time=True, temperature=True,
        potentialEnergy=True, kineticEnergy=True,
        totalEnergy=True, density=True,
        separator=","
    )
)

simulation.reporters.append(
    app.DCDReporter("simulation/nvt.dcd", interval)
)

print("开始 NVT 升温：50 K -> 300 K")
for i in range(1, 11):
    target = (50 + 25 * i) * unit.kelvin
    integrator.setTemperature(target)
    simulation.step(5000)

    state = simulation.context.getState(
        getEnergy=True, getVelocities=True
    )
    temp = state.getKineticEnergy() / (
        1.5 * simulation.system.getNumParticles() * unit.MOLAR_GAS_CONSTANT_R
    )
    print(f"完成 {i*10} ps，目标温度 {50+25*i} K")

state = simulation.context.getState(
    getPositions=True, getVelocities=True
)

with open("complex/nvt_equilibrated.pdb", "w") as f:
    app.PDBFile.writeFile(
        prmtop.topology, state.getPositions(), f
    )

with open("complex/nvt_equilibrated.xml", "w") as f:
    f.write(mm.XmlSerializer.serialize(state))

print("NVT 升温完成")
