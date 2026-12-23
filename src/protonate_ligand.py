#!/usr/bin/env python3
import argparse
from rdkit import Chem
ap=argparse.ArgumentParser(description='Apply explicitly specified ligand protonation sites (SDF zero-based atom indices).')
ap.add_argument('--input',default='complex/ligand_pose.mol'); ap.add_argument('--output',default='complex/ligand_protonated.mol')
ap.add_argument('--charge-sites',default='12,13',help='comma-separated SDF zero-based N atom indices; use empty string for no added charges')
a=ap.parse_args()
m=Chem.MolFromMolFile(a.input,removeHs=False,sanitize=True)
if m is None: raise RuntimeError('配体 MOL 读取失败')
indices=[int(x) for x in a.charge_sites.split(',') if x.strip()]
for i in indices:
 atom=m.GetAtomWithIdx(i)
 if atom.GetSymbol()!='N': raise ValueError(f'指定位点 {i} 不是 N 原子')
 atom.SetFormalCharge(atom.GetFormalCharge()+1); atom.SetNoImplicit(False)
Chem.SanitizeMol(m)
m=Chem.AddHs(m,addCoords=True)
Chem.MolToMolFile(m,a.output)
print('输出:',a.output,'原子数:',m.GetNumAtoms(),'形式电荷:',Chem.GetFormalCharge(m),'质子化位点:',indices)
