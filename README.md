# Aptamer–ligand MD Pipeline

该项目为针对适配体与小分子化合物在vina中dock后结果的md全流程

输入仅需三个文件：

1. 适配体三维结构 `aptamer.pdb`
2. 配体 Vina pose `ligand.pdbqt`
3. 配体化学结构 `ligand.sdf`

不需要用户额外提供小分子 PDB。配体 PDB/MOL2 等均为流程内部中间文件。

## 环境

建议在你已配置好的 WSL2 conda 环境 `(md)` 中运行，需有 AmberTools（`antechamber`、`parmchk2`、`tleap`）、OpenMM CUDA、RDKit、MDTraj、NumPy、Pandas。不要重复安装已有环境。

## 当前阿奇霉素测试案例

从项目根目录运行：

```bash
python run_pipeline.py \
  --aptamer /path/to/36-1-4.pdb \
  --ligand-pdbqt /path/to/azithromycin_1_out_ligand_1.pdbqt \
  --ligand-sdf /path/to/azithromycin_pubchem_2d.sdf \
  --polymer DNA \
  --charge 2 \
  --charge-sites 12,13 \
  --md-ns 5
```

`--charge-sites` 使用 SDF 去氢后、从 0 开始的原子索引。本案例的两个叔胺氮位点为 12 和 13，采用 +2 工作模型。其他配体不能照搬该设置，必须根据 pH/pKa 重新指定电荷和质子化位点。

RNA 可指定 `--polymer RNA`，使用 Amber `leaprc.RNA.OL3`。RNA 残基命名仍需符合 Amber/LEaP 识别要求；混合 DNA/RNA 链、修饰核苷酸和非标准末端目前不保证自动支持。

## 运行阶段

1. 从 PDBQT 坐标重建重原子邻接图，与 SDF 分子图做同构匹配。
2. 根据显式指定的位点进行质子化。
3. Antechamber GAFF2 / AM1-BCC，parmchk2。
4. tleap 构建复合物、TIP3P 溶剂化和 Na+/Cl- 中和。
5. 三阶段能量最小化。
6. NVT 升温 100 ps。
7. NPT 平衡 500 ps。
8. 默认正式 MD 5 ns。
9. RMSD、RMSF、配体–适配体接触及模拟日志汇总。

## 原子映射的重要限制

PDBQT 不含完整键级。脚本依据 PDBQT 重原子坐标和共价半径阈值推断键，再与 SDF 的分子图匹配；只有在唯一匹配或差异仅为图对称等价原子时才继续。若几何构象、金属配位、共价配体、异常键长或复杂对称性导致映射不确定，必须停止并人工提供 atom-map，不能盲目赋坐标。当前阿奇霉素样例实测：52 个重原子、推断 54 条键、SDF 54 条键、2 个拓扑映射；差异仅为等价的 C7A/C8A 标签互换。

## 结果位置

- `complex/`：参数化结构、拓扑和最终结构
- `simulation/md.dcd`：正式 MD 轨迹
- `logs/`：每阶段日志和模拟数据
- `analysis/md_summary.txt`：综合摘要
- `analysis/md_frame_metrics.csv`：逐帧指标
- `analysis/dna_rmsf.csv`：逐残基 RMSF

## 科学解释边界

默认设置是计算筛查/初步构象稳定性评估，不等同于结合自由能或实验亲和力。建议对质子化状态、初始 pose 和独立重复轨迹做敏感性分析。当前水相只使用 TIP3P 和中和离子，并未显式加入 20 mM Tris-HCl 缓冲组分。
MD 默认 dt=2 fs、轨迹每 5000 步写一帧，因此 5 ns 应有 500 帧，帧时间按 10–5000 ps 计算，不依赖 DCD 元数据时间字段。
