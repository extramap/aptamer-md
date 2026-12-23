import argparse
import openmm as mm
from openmm import app, unit

parser = argparse.ArgumentParser()
parser.add_argument("--steps", type=int, default=2500000)
args = parser.parse_args()

print("读取 NPT 最终状态...")

prmtop = app.AmberPrmtopFile("complex/complex_solvated.prmtop")

# 从 NPT State XML 恢复完整状态
with open("complex/npt_equilibrated.xml") as f:
    state = mm.XmlSerializer.deserialize(f.read())

positions = state.getPositions()
velocities = state.getVelocities()
box_vectors = state.getPeriodicBoxVectors()

print("NPT 周期盒子：")
for vector in box_vectors:
    print(vector)

system = prmtop.createSystem(
    nonbondedMethod=app.PME,
    nonbondedCutoff=1.0 * unit.nanometer,
    constraints=app.HBonds,
    rigidWater=True,
    ewaldErrorTolerance=0.0005
)

# 关键：使用 NPT 最终盒子，而不是 prmtop 中的初始盒子
system.setDefaultPeriodicBoxVectors(*box_vectors)

barostat = mm.MonteCarloBarostat(
    1 * unit.atmosphere,
    300 * unit.kelvin,
    25
)
barostat.setRandomNumberSeed(20261224)
system.addForce(barostat)

integrator = mm.LangevinMiddleIntegrator(
    300 * unit.kelvin,
    1 / unit.picosecond,
    0.002 * unit.picoseconds
)
integrator.setRandomNumberSeed(20261224)

platform = mm.Platform.getPlatformByName("CUDA")
properties = {"Precision": "mixed"}

simulation = app.Simulation(
    prmtop.topology,
    system,
    integrator,
    platform,
    properties
)

# 再次明确设置 Context 周期盒子
simulation.context.setPeriodicBoxVectors(*box_vectors)

# 恢复 NPT 最终坐标和速度
simulation.context.setPositions(positions)
simulation.context.setVelocities(velocities)

print("NPT 状态恢复完成")
print("初始势能：",
      simulation.context.getState(getEnergy=True).getPotentialEnergy())

simulation.reporters.append(
    app.StateDataReporter(
        "logs/md.csv",
        5000,
        step=True,
        time=True,
        temperature=True,
        potentialEnergy=True,
        kineticEnergy=True,
        totalEnergy=True,
        density=True,
        volume=True,
        separator=","
    )
)

simulation.reporters.append(
    app.DCDReporter("simulation/md.dcd", 5000)
)

simulation.reporters.append(
    app.CheckpointReporter("simulation/md.chk", 250000)
)

print(f"开始正式 MD：{args.steps * 0.002 / 1000:.3f} ns")
simulation.step(args.steps)

final_state = simulation.context.getState(
    getPositions=True,
    getVelocities=True
)

with open("complex/md_final.pdb", "w") as f:
    app.PDBFile.writeFile(
        simulation.topology,
        final_state.getPositions(),
        f,
        keepIds=True
    )

with open("complex/md_final.xml", "w") as f:
    f.write(mm.XmlSerializer.serialize(final_state))

print("MD 完成！")
