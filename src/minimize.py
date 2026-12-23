import openmm as mm
from openmm import app, unit
import numpy as np

prmtop_file = "complex/complex_solvated.prmtop"
inpcrd_file = "complex/complex_solvated.inpcrd"

print("读取 Amber 体系...")
prmtop = app.AmberPrmtopFile(prmtop_file)
inpcrd = app.AmberInpcrdFile(inpcrd_file)

system = prmtop.createSystem(
    nonbondedMethod=app.PME,
    nonbondedCutoff=1.0 * unit.nanometer,
    constraints=app.HBonds,
    rigidWater=True,
    ewaldErrorTolerance=0.0005
)

# 对 DNA 和配体的重原子施加位置约束
restraint = mm.CustomExternalForce(
    "0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)"
)
restraint.addGlobalParameter("k", 1000.0)
restraint.addPerParticleParameter("x0")
restraint.addPerParticleParameter("y0")
restraint.addPerParticleParameter("z0")

for atom in prmtop.topology.atoms():
    if atom.residue.name not in ("WAT", "HOH", "Na+", "Cl-"):
        if atom.element.symbol != "H":
            pos = inpcrd.positions[atom.index]
            restraint.addParticle(atom.index, pos.value_in_unit(unit.nanometer))

system.addForce(restraint)

# 使用 CUDA
platform = mm.Platform.getPlatformByName("CUDA")
properties = {"Precision": "mixed"}

integrator = mm.VerletIntegrator(0.001 * unit.picoseconds)

simulation = app.Simulation(
    prmtop.topology,
    system,
    integrator,
    platform,
    properties
)
simulation.context.setPositions(inpcrd.positions)

def energy(label):
    state = simulation.context.getState(getEnergy=True)
    e = state.getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole)
    print(f"{label}: {e:.3f} kcal/mol")
    if not np.isfinite(e):
        raise RuntimeError("能量出现 NaN 或 Inf")
    return e

print("\n初始能量")
energy("Initial")

# 三阶段逐渐释放重原子约束
for k, iterations in [
    (1000.0, 2000),
    (200.0, 3000),
    (50.0, 5000),
]:
    simulation.context.setParameter("k", k)
    print(f"\n约束系数 k={k}")
    simulation.minimizeEnergy(maxIterations=iterations)
    energy("Minimized")

# 保存结果
state = simulation.context.getState(
    getPositions=True,
    getEnergy=True
)

with open("complex/complex_minimized.pdb", "w") as f:
    app.PDBFile.writeFile(
        prmtop.topology,
        state.getPositions(),
        f,
        keepIds=True
    )

with open("complex/complex_minimized.xml", "w") as f:
    f.write(mm.XmlSerializer.serialize(state))

print("\n最小化完成！")
print("输出: complex/complex_minimized.pdb")
print("输出: complex/complex_minimized.xml")
