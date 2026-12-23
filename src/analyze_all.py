import os
import csv
import numpy as np
import pandas as pd
import mdtraj as md

os.makedirs("analysis", exist_ok=True)

print("=" * 60)
print("       DNA适配体-阿奇霉素 MD 综合分析")
print("=" * 60)

# ==================================================
# 1. 读取模拟日志
# ==================================================
print("\n[1/5] 分析模拟日志...")

log = pd.read_csv("logs/md.csv")

def find_column(keyword):
    matches = [c for c in log.columns if keyword.lower() in c.lower()]
    return matches[0] if matches else None

log_metrics = {
    "Temperature": find_column("Temperature"),
    "Potential Energy": find_column("Potential Energy"),
    "Total Energy": find_column("Total Energy"),
    "Density": find_column("Density"),
    "Volume": find_column("Volume")
}

log_summary = {}

for name, col in log_metrics.items():
    if col is None:
        continue
    values = pd.to_numeric(log[col], errors="coerce").dropna()
    log_summary[name] = {
        "mean": values.mean(),
        "std": values.std(),
        "min": values.min(),
        "max": values.max(),
        "last": values.iloc[-1]
    }

# ==================================================
# 2. 读取轨迹
# ==================================================
print("\n[2/5] 读取轨迹...")

traj = md.load(
    "simulation/md.dcd",
    top="complex/md_final.pdb"
)

print("帧数:", traj.n_frames)
print("原子数:", traj.n_atoms)
print("模拟时间:", traj.n_frames * 5000 * 0.002 / 1000, "ns")

dna_idx = traj.topology.select(
    "(resname DA or resname DT or resname DC or resname DG) "
    "and not element H"
)

lig_idx = traj.topology.select(
    "resname MOL and not element H"
)

if len(dna_idx) == 0 or len(lig_idx) == 0:
    raise ValueError("DNA或配体原子选择失败，请检查PDB残基名称。")

print("DNA重原子:", len(dna_idx))
print("配体重原子:", len(lig_idx))

# ==================================================
# 3. DNA对齐及RMSD
# ==================================================
print("\n[3/5] 计算 RMSD 和 RMSF...")

# 按照DNA对齐全部帧
traj.superpose(
    traj,
    frame=0,
    atom_indices=dna_idx
)

dna_rmsd = md.rmsd(
    traj,
    traj,
    frame=0,
    atom_indices=dna_idx
)

# 配体相对于DNA对齐后的初始构象计算RMSD
lig_coords = traj.xyz[:, lig_idx, :]
lig_ref = lig_coords[0]

lig_rmsd = np.sqrt(
    np.mean(
        np.sum((lig_coords - lig_ref) ** 2, axis=2),
        axis=1
    )
)

# DNA每个原子的RMSF
dna_rmsf_atom = md.rmsf(
    traj,
    traj[0],
    atom_indices=dna_idx
)

# 按核苷酸残基汇总RMSF
residue_rmsf = {}

for idx, value in zip(dna_idx, dna_rmsf_atom):
    residue = traj.topology.atom(int(idx)).residue
    key = f"{residue.name}{residue.resSeq}"

    residue_rmsf.setdefault(key, []).append(value)

rmsf_rows = []

for residue, values in residue_rmsf.items():
    rmsf_rows.append({
        "residue": residue,
        "RMSF_nm": np.mean(values)
    })

rmsf_df = pd.DataFrame(rmsf_rows)
rmsf_df.to_csv("analysis/dna_rmsf.csv", index=False)

# ==================================================
# 4. 配体-DNA接触分析
# ==================================================
print("\n[4/5] 计算配体-DNA距离和接触...")

pairs = np.array([
    [int(lig), int(dna)]
    for lig in lig_idx
    for dna in dna_idx
], dtype=int)

min_distances = []
contact_counts = []

# 分批计算，避免一次占用过多内存
for start in range(0, traj.n_frames, 25):
    end = min(start + 25, traj.n_frames)

    distances = md.compute_distances(
        traj[start:end],
        pairs,
        periodic=True
    )

    min_distances.extend(np.min(distances, axis=1))
    contact_counts.extend(
        np.sum(distances < 0.4, axis=1)
    )

min_distances = np.asarray(min_distances)
contact_counts = np.asarray(contact_counts)

# ==================================================
# 5. 保存结果
# ==================================================
print("\n[5/5] 保存分析结果...")

# DCDReporter 在每个 report interval 完成后写帧；本项目 dt=2 fs、间隔=5000步，
# 因此第1帧是10 ps，而不是0 ps。不要依赖 DCD 内部可能不可靠的 time metadata。
time_ns = (np.arange(traj.n_frames, dtype=float) + 1) * 5000 * 0.002 / 1000

frame_df = pd.DataFrame({
    "time_ns": time_ns,
    "DNA_RMSD_nm": dna_rmsd,
    "Ligand_RMSD_nm": lig_rmsd,
    "Ligand_DNA_min_distance_nm": min_distances,
    "Ligand_DNA_contacts_0.4nm": contact_counts
})

frame_df.to_csv(
    "analysis/md_frame_metrics.csv",
    index=False
)

# 汇总报告
with open("analysis/md_summary.txt", "w") as f:

    f.write("DNA适配体-阿奇霉素 MD 综合分析\n")
    f.write("=" * 55 + "\n\n")

    f.write("一、模拟基本信息\n")
    f.write(f"轨迹帧数: {traj.n_frames}\n")
    f.write(f"原子数: {traj.n_atoms}\n")
    f.write(f"模拟时间: {traj.n_frames*5000*0.002/1000:.3f} ns\n\n")

    f.write("二、模拟日志统计\n")
    for name, stats in log_summary.items():
        f.write(f"\n{name}\n")
        for k, v in stats.items():
            f.write(f"  {k}: {v:.4f}\n")

    f.write("\n\n三、DNA RMSD（nm）\n")
    f.write(f"平均值: {np.mean(dna_rmsd):.4f}\n")
    f.write(f"标准差: {np.std(dna_rmsd):.4f}\n")
    f.write(f"最大值: {np.max(dna_rmsd):.4f}\n")

    f.write("\n四、配体 RMSD（DNA对齐后，nm）\n")
    f.write(f"平均值: {np.mean(lig_rmsd):.4f}\n")
    f.write(f"标准差: {np.std(lig_rmsd):.4f}\n")
    f.write(f"最大值: {np.max(lig_rmsd):.4f}\n")

    f.write("\n五、配体-DNA接触\n")
    f.write(f"最小距离平均值: {np.mean(min_distances):.4f} nm\n")
    f.write(f"最小距离范围: {np.min(min_distances):.4f} - "
            f"{np.max(min_distances):.4f} nm\n")
    f.write(f"接触数平均值（4 Å）: {np.mean(contact_counts):.2f}\n")
    f.write(f"接触数最小值: {np.min(contact_counts)}\n")
    f.write(f"接触数最大值: {np.max(contact_counts)}\n")

    f.write("\n六、DNA波动最大的核苷酸（Top 10）\n")

    top10 = rmsf_df.sort_values(
        "RMSF_nm", ascending=False
    ).head(10)

    for _, row in top10.iterrows():
        f.write(
            f"{row['residue']}: {row['RMSF_nm']:.4f} nm\n"
        )

print("\n分析完成！")
print("结果文件：")
print("analysis/md_summary.txt")
print("analysis/md_frame_metrics.csv")
print("analysis/dna_rmsf.csv")

print("\nDNA RMSD平均值:", round(np.mean(dna_rmsd), 4), "nm")
print("配体 RMSD平均值:", round(np.mean(lig_rmsd), 4), "nm")
print("配体-DNA平均接触数:", round(np.mean(contact_counts), 2))
print("平均最小距离:", round(np.mean(min_distances), 4), "nm")
