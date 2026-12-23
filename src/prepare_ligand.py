#!/usr/bin/env python3
"""Map Vina PDBQT heavy atoms onto the chemical graph in an SDF, without ligand PDB."""
from pathlib import Path
import argparse, json
import numpy as np
from rdkit import Chem

RADII = {'C':0.76,'N':0.71,'O':0.66,'S':1.05,'P':1.07,'F':0.57,'CL':1.02,'BR':1.20,'I':1.39}

def read_pdbqt(path):
    atoms=[]
    for line in Path(path).read_text().splitlines():
        if line.startswith(('ATOM  ','HETATM')):
            el=line[76:78].strip().upper()
            if not el:
                typ=line[77:79].strip().upper(); el=''.join(c for c in typ if c.isalpha())[:1]
            xyz=np.array([float(line[30:38]),float(line[38:46]),float(line[46:54])])
            atoms.append({'name':line[12:16].strip(),'element':el,'xyz':xyz,'line':line})
    heavy=[a for a in atoms if a['element']!='H']
    if not heavy: raise ValueError('PDBQT 中没有识别到重原子')
    return atoms,heavy

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--sdf',default='input/ligand.sdf'); ap.add_argument('--pdbqt',default='input/ligand.pdbqt')
    ap.add_argument('--out',default='complex/ligand_pose.mol'); ap.add_argument('--report',default='logs/atom_mapping.json')
    args=ap.parse_args()
    suppl=Chem.SDMolSupplier(args.sdf,removeHs=True)
    mol=next((m for m in suppl if m is not None),None)
    if mol is None: raise RuntimeError('SDF 无法读取')
    _,atoms=read_pdbqt(args.pdbqt)
    if len(atoms)!=mol.GetNumAtoms(): raise RuntimeError(f'重原子数不一致：PDBQT={len(atoms)}, SDF={mol.GetNumAtoms()}')
    for a in atoms:
        if a['element'].title() not in {x.GetSymbol() for x in mol.GetAtoms()}:
            raise RuntimeError(f"PDBQT 元素 {a['element']} 与 SDF 元素集合不符")
    # Infer PDBQT connectivity from covalent geometry; then require an exact graph isomorphism.
    rw=Chem.RWMol()
    for a in atoms: rw.AddAtom(Chem.Atom(a['element'].title()))
    inferred=[]
    for i in range(len(atoms)):
        for j in range(i+1,len(atoms)):
            ai,aj=atoms[i],atoms[j]
            cutoff=RADII.get(ai['element'],0.77)+RADII.get(aj['element'],0.77)+0.25
            d=float(np.linalg.norm(ai['xyz']-aj['xyz']))
            if 0.40 < d < cutoff:
                rw.AddBond(i,j,Chem.BondType.SINGLE); inferred.append((i,j,d))
    pose=rw.GetMol()
    try: Chem.SanitizeMol(pose)
    except Exception as e: raise RuntimeError(f'PDBQT 坐标推断拓扑未通过化学价态检查：{e}')
    query_rw=Chem.RWMol(mol)
    for b in query_rw.GetBonds(): b.SetBondType(Chem.BondType.SINGLE)
    query=query_rw.GetMol()
    try: Chem.SanitizeMol(query)
    except Exception as e: raise RuntimeError(f'SDF 图处理失败：{e}')
    matches=pose.GetSubstructMatches(query,uniquify=False,useChirality=False,maxMatches=100000)
    if not matches: raise RuntimeError('PDBQT 重建分子图与 SDF 不匹配；停止，未生成错误配体。')
    # Multiple graph mappings are allowed only when differences are symmetry-equivalent atoms.
    pose_ranks=list(Chem.CanonicalRankAtoms(pose,breakTies=False,includeChirality=False))
    base=matches[0]
    for other in matches[1:]:
        for si,(x,y) in enumerate(zip(base,other)):
            if x!=y and pose_ranks[x] != pose_ranks[y]:
                raise RuntimeError('存在非对称原子映射歧义，需提供明确 atom-map；停止。')
    conf=Chem.Conformer(mol.GetNumAtoms())
    for sdf_i,pdbqt_i in enumerate(base): conf.SetAtomPosition(sdf_i,atoms[pdbqt_i]['xyz'].tolist())
    mol.RemoveAllConformers(); mol.AddConformer(conf)
    mol=Chem.AddHs(mol,addCoords=True)
    out=Path(args.out); out.parent.mkdir(parents=True,exist_ok=True)
    Chem.MolToMolFile(mol,str(out))
    symmetry_differences=[]
    for other in matches[1:]:
        changed=[{'sdf_atom_index':i,'selected_pdbqt_name':atoms[x]['name'],'alternative_pdbqt_name':atoms[y]['name']} for i,(x,y) in enumerate(zip(base,other)) if x!=y]
        if changed: symmetry_differences.append(changed)
    report={'sdf_heavy_atoms':mol.GetNumHeavyAtoms(),'pdbqt_heavy_atoms':len(atoms),'inferred_pdbqt_bonds':len(inferred),'sdf_bonds':query.GetNumBonds(),'topology_matches':len(matches),'selected_mapping':{str(i):atoms[p]['name'] for i,p in enumerate(base)},'symmetry_equivalent_alternatives':symmetry_differences,'note':'多重映射差异已按 PDBQT 重建分子图的 canonical symmetry class 检查。'}
    Path(args.report).parent.mkdir(parents=True,exist_ok=True); Path(args.report).write_text(json.dumps(report,indent=2,ensure_ascii=False))
    print(f"映射通过：{len(atoms)} 个重原子；推断键 {len(inferred)}；拓扑映射数 {len(matches)}")
    print('输出:',out)
if __name__=='__main__': main()
