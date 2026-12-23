#!/usr/bin/env python3
"""Aptamer-ligand MD pipeline. Run inside the prepared conda environment on WSL/Linux."""
from pathlib import Path
import argparse, shutil, subprocess, sys, re
ROOT=Path(__file__).resolve().parent

def run(cmd, logname):
    print('\n>>>', ' '.join(map(str,cmd)), flush=True)
    with open(ROOT/'logs'/logname,'w') as log:
        p=subprocess.Popen(list(map(str,cmd)),cwd=ROOT,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
        for line in p.stdout:
            print(line,end=''); log.write(line)
        code=p.wait()
    if code: raise RuntimeError(f'步骤失败：{logname}，退出码 {code}；查看 logs/{logname}')

def main():
    ap=argparse.ArgumentParser(description='DNA/RNA aptamer + ligand MD pipeline')
    ap.add_argument('--aptamer',required=True,help='aptamer 3D structure PDB')
    ap.add_argument('--ligand-pdbqt',required=True,help='Vina ligand pose PDBQT')
    ap.add_argument('--ligand-sdf',required=True,help='ligand chemical structure SDF')
    ap.add_argument('--polymer',choices=['DNA','RNA'],default='DNA')
    ap.add_argument('--charge',type=int,default=2,help='total ligand formal charge after protonation')
    ap.add_argument('--charge-sites',default='12,13',help='comma-separated zero-based SDF atom indices to protonate; empty means none')
    ap.add_argument('--md-ns',type=float,default=5.0)
    ap.add_argument('--water-padding',type=float,default=1.2,help='TIP3P solvent padding in nm')
    ap.add_argument('--skip-md',action='store_true',help='stop after NPT equilibration')
    a=ap.parse_args()
    for p in [a.aptamer,a.ligand_pdbqt,a.ligand_sdf]:
        if not Path(p).expanduser().is_file(): raise FileNotFoundError(p)
    for d in ['input','complex','simulation','analysis','logs','parameters']: (ROOT/d).mkdir(exist_ok=True)
    for source, target in [
        (Path(a.aptamer).expanduser(), ROOT/'input/aptamer.pdb'),
        (Path(a.ligand_pdbqt).expanduser(), ROOT/'input/ligand.pdbqt'),
        (Path(a.ligand_sdf).expanduser(), ROOT/'input/ligand.sdf'),
    ]:
        if source.resolve() != target.resolve():
            shutil.copy2(source, target)
    # Infer/check nucleic acid residue family before invoking tleap.
    residues=[]
    for line in (ROOT/'input/aptamer.pdb').read_text(errors='replace').splitlines():
        if line.startswith(('ATOM  ','HETATM')): residues.append(line[17:20].strip().upper())
    dna={'DA','DT','DG','DC'}; rna={'A','C','G','U','RA','RC','RG','RU'}
    found=set(residues)
    if a.polymer=='DNA' and not (found & dna): raise RuntimeError('PDB 未检测到 DA/DT/DG/DC DNA 残基；请检查 --polymer 和 PDB 命名')
    if a.polymer=='RNA' and not (found & rna): raise RuntimeError('PDB 未检测到常见 RNA 残基命名；请检查 --polymer 和 PDB 命名')
    # 1) ligand mapping and protonation
    run([sys.executable,'src/prepare_ligand.py'], '01_mapping.log')
    run([sys.executable,'src/protonate_ligand.py','--charge-sites',a.charge_sites], '02_protonation.log')
    # 2) GAFF2 / AM1-BCC parameters
    run(['antechamber','-i','complex/ligand_protonated.mol','-fi','mdl','-o','complex/ligand_gaff2.mol2','-fo','mol2','-at','gaff2','-c','bcc','-nc',str(a.charge),'-s','2'], '03_antechamber.log')
    run(['parmchk2','-i','complex/ligand_gaff2.mol2','-f','mol2','-o','complex/ligand.frcmod','-s','gaff2'], '04_parmchk2.log')
    leaprc='leaprc.DNA.OL15' if a.polymer=='DNA' else 'leaprc.RNA.OL3'
    build=f'''source {leaprc}\nsource leaprc.gaff2\nloadamberparams complex/ligand.frcmod\nLIG = loadmol2 complex/ligand_gaff2.mol2\nAPT = loadpdb input/aptamer.pdb\ncheck LIG\ncheck APT\nCOM = combine {{ APT LIG }}\ncheck COM\nsaveamberparm COM complex/complex_dry.prmtop complex/complex_dry.inpcrd\nsavepdb COM complex/complex_dry.pdb\nquit\n'''
    (ROOT/'src/build_complex.in').write_text(build)
    run(['tleap','-f','src/build_complex.in'],'05_tleap_build.log')
    solvate=f'''source {leaprc}\nsource leaprc.gaff2\nsource leaprc.water.tip3p\nloadamberparams complex/ligand.frcmod\nLIG = loadmol2 complex/ligand_gaff2.mol2\nAPT = loadpdb input/aptamer.pdb\nCOM = combine {{ APT LIG }}\nsolvatebox COM TIP3PBOX {a.water_padding*10:.1f}\naddions COM Na+ 0\naddions COM Cl- 0\ncheck COM\nsaveamberparm COM complex/complex_solvated.prmtop complex/complex_solvated.inpcrd\nsavepdb COM complex/complex_solvated.pdb\nquit\n'''
    (ROOT/'src/solvate_complex.in').write_text(solvate)
    run(['tleap','-f','src/solvate_complex.in'],'06_tleap_solvate.log')
    # 3) minimization / NVT / NPT / production MD
    run([sys.executable,'src/minimize.py'],'07_minimize.log')
    run([sys.executable,'src/equil_nvt.py'],'08_nvt.log')
    run([sys.executable,'src/equil_npt.py'],'09_npt.log')
    if a.skip_md:
        print('\n完成至 NPT。'); return
    steps=round(a.md_ns*1000/0.002) # ns -> ps / 0.002 ps per step
    run([sys.executable,'src/run_md.py','--steps',str(steps)],'10_md.log')
    run([sys.executable,'src/analyze_all.py'],'11_analysis.log')
    print('\nPipeline 完成。主要结果：analysis/md_summary.txt、analysis/md_frame_metrics.csv、analysis/dna_rmsf.csv')

if __name__=='__main__':
    try: main()
    except Exception as e:
        print('\nPIPELINE ERROR:',e,file=sys.stderr); sys.exit(1)
