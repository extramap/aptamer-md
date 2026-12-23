# AptamerMD

**An automated molecular dynamics pipeline for aptamer–small molecule interaction studies.**

AptamerMD is an automated molecular dynamics (MD) workflow designed to investigate interactions between nucleic acid aptamers and small-molecule ligands.

The pipeline integrates ligand preparation, force-field parameterization, complex construction, solvation, energy minimization, equilibration, production MD simulation, and trajectory analysis into a unified workflow.

> **Project status:** Early development / experimental release.  
> The current workflow has been tested on a 36-nucleotide DNA aptamer–azithromycin system with a 100 ps production simulation. Broader validation across different aptamers and ligands is ongoing.

## Features

- Accepts an aptamer structure in PDB format.
- Accepts ligand structures in PDBQT and SDF formats.
- Performs ligand atom mapping and topology preparation.
- Generates ligand parameters using GAFF2 and AM1-BCC charges.
- Builds and solvates aptamer–ligand complexes.
- Performs energy minimization and NVT/NPT equilibration.
- Runs molecular dynamics simulations using OpenMM.
- Analyzes RMSD, RMSF, ligand–aptamer distances, and contact pairs.
- Generates summary tables and trajectory analysis files.

## Workflow

```text
Aptamer PDB + Ligand PDBQT + Ligand SDF
                  |
                  v
        Input structure validation
                  |
                  v
          Ligand preparation
       (GAFF2 / AM1-BCC)
                  |
                  v
       Complex construction
                  |
                  v
          Solvation and ions
                  |
                  v
         Energy minimization
                  |
                  v
          NVT equilibration
                  |
                  v
          NPT equilibration
                  |
                  v
         Production MD (OpenMM)
                  |
                  v
         Trajectory analysis
                  |
                  v
          Results and reports
```

## Requirements

- Linux or Windows with WSL2 (Ubuntu recommended)
- Miniconda or Anaconda
- Python 3.10 or later
- AmberTools
- OpenMM
- MDTraj
- RDKit
- NumPy, SciPy, and pandas

An NVIDIA GPU is recommended for faster simulations, but a CPU platform can also be used.

## Installation

### 1. Install Miniconda

If Conda is not already installed, install Miniconda first.

For Linux / WSL2:

```bash
wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh
bash Miniconda3-latest-Linux-x86_64.sh
```

Restart the terminal or reload the shell configuration:

```bash
source ~/.bashrc
```

Check the installation:

```bash
conda --version
```

### 2. Create the Conda environment

Create a dedicated environment named `aptamermd`:

```bash
conda create -n aptamermd python=3.11 -y
conda activate aptamermd
```

### 3. Install AmberTools and scientific dependencies

Install the main dependencies from conda-forge:

```bash
conda install -c conda-forge -y \
    ambertools \
    openmm \
    parmed \
    pdbfixer \
    biopython \
    mdtraj \
    openbabel \
    rdkit \
    numpy \
    pandas
```

These packages provide the main tools used in the workflow:

| Package | Purpose |
|---|---|
| AmberTools | Molecular mechanics preparation and ligand parameterization |
| OpenMM | Molecular dynamics simulation |
| MDTraj | Trajectory processing and analysis |
| RDKit | Molecular structure processing |
| NumPy / SciPy | Numerical calculations |
| pandas | Data processing |
| Matplotlib | Plotting and visualization |

### 4. Verify the installation

Check that the main packages can be imported:

```bash
python -c "import openmm, mdtraj, rdkit, numpy, scipy, pandas; print('Python dependencies OK')"
```

Check AmberTools:

```bash
tleap -h
antechamber -h
```

Check OpenMM:

```bash
python -c "import openmm; print(openmm.__version__)"
```

Check available OpenMM platforms:

```bash
python - <<'PY'
import openmm

for i in range(openmm.Platform.getNumPlatforms()):
    platform = openmm.Platform.getPlatform(i)
    print(platform.getName())
PY
```

If CUDA is available, `CUDA` should appear in the platform list.

### 5. GPU configuration (optional)

For NVIDIA GPU acceleration:

1. Install a compatible NVIDIA GPU driver on the host system.
2. Make sure GPU access is available inside WSL2 if using Windows.
3. Verify GPU availability:

```bash
nvidia-smi
```

4. Check whether OpenMM detects CUDA:

```bash
python - <<'PY'
import openmm

try:
    platform = openmm.Platform.getPlatformByName("CUDA")
    print("CUDA platform available:", platform.getName())
except Exception as e:
    print("CUDA platform unavailable:", e)
PY
```

OpenMM uses the CUDA runtime available to the environment and system. A compatible NVIDIA driver is required. If CUDA is unavailable, the workflow may use the CPU platform if supported by the configuration.

### 6. Clone the repository

```bash
git clone https://github.com/YOUR_USERNAME/AptamerMD.git
cd AptamerMD
```

Replace `YOUR_USERNAME` with your GitHub username.

## Input Files

AptamerMD currently requires three input files:

| Input | Format | Description |
|---|---|---|
| Aptamer structure | PDB | Three-dimensional aptamer structure |
| Ligand structure | PDBQT | Docking-derived ligand pose |
| Ligand structure | SDF | Ligand chemical structure and stereochemical information |

Example:

```text
input/
├── aptamer.pdb
├── ligand.pdbqt
└── ligand.sdf
```

The PDBQT file provides the ligand pose, while the SDF file provides chemical structure information for ligand preparation.

The correspondence between ligand atoms in the two files must be validated before parameterization. Ambiguous atom mappings should be treated as errors rather than silently accepted.

## Usage

Activate the environment:

```bash
conda activate aptamermd
```

Run the pipeline:

```bash
python run_pipeline.py \
    --aptamer input/aptamer.pdb \
    --ligand-pdbqt input/ligand.pdbqt \
    --ligand-sdf input/ligand.sdf \
    --polymer DNA \
    --charge 2 \
    --charge-sites 12,13 \
    --md-ns 0.1
```

The example above uses a 0.1 ns production simulation for a quick test.

**Important:** The `--charge 2 --charge-sites 12,13` settings are specific to the azithromycin protonation model used in the example. They should not be copied blindly to other ligands. Protonation states and charge assignments must be determined for each ligand.

For other supported options, run:

```bash
python run_pipeline.py --help
```

## Simulation Protocol

The current workflow uses the following general settings:

| Component | Method / Parameter |
|---|---|
| DNA force field | Amber OL15 |
| Ligand force field | GAFF2 |
| Ligand charges | AM1-BCC |
| Water model | TIP3P |
| Temperature | 300 K |
| Pressure | 1 atm |
| Integration time step | 2 fs |
| NVT equilibration | 100 ps |
| NPT equilibration | 500 ps |
| Production simulation | User-defined |
| Long-range electrostatics | PME |

The protocol may require adjustment depending on the aptamer, ligand, protonation state, and system composition.

## Output

The pipeline generates simulation and analysis outputs, including:

- Prepared molecular structures
- Force-field and system files
- Energy minimization and equilibration outputs
- Production MD trajectory
- Final simulation state
- RMSD and RMSF results
- Ligand–aptamer contact analysis
- Simulation summary report

The exact output directory structure depends on the current pipeline configuration.

## Analysis

The current analysis workflow includes:

- **RMSD:** Structural deviation during simulation.
- **RMSF:** Residue-level or atom-level structural fluctuations.
- **Ligand RMSD:** Ligand positional stability after aptamer alignment.
- **Contact analysis:** Number of ligand–aptamer atom pairs within a specified distance.
- **Distance analysis:** Minimum ligand–aptamer distance.
- **Simulation statistics:** Temperature, potential energy, total energy, density, and volume.

These metrics describe structural behavior during the simulated trajectory. They do not independently establish binding affinity or prove experimental binding.

## Example Test

A preliminary 100 ps simulation was performed for a 36-nt DNA aptamer–azithromycin system.

| Metric | Result |
|---|---:|
| Production simulation time | 0.1 ns |
| Number of trajectory frames | 10 |
| System atom count | 32,626 |
| Mean temperature | 300.31 K |
| Mean density | 1.0173 g/cm³ |
| Mean DNA RMSD | 0.1827 nm |
| Mean ligand RMSD after DNA alignment | 0.1387 nm |
| Mean ligand–DNA contact pairs (within 0.4 nm) | 24.7 |

This is a preliminary workflow test, not evidence of stable binding or a quantitative estimate of binding affinity. Longer simulations, replicate trajectories, appropriate controls, and experimental validation are needed for biological interpretation.

## Limitations

- Atom mapping between PDBQT and SDF files requires careful validation.
- Ligand protonation states may affect simulation results.
- Force-field compatibility should be checked for each new system.
- Simulation duration and sampling may be insufficient for slow conformational changes.
- The current workflow has not been comprehensively validated for all DNA/RNA aptamers and ligand classes.
- Solvent and ion compositions are simplified representations of experimental environments.

## Roadmap

- [ ] Improve input validation and error reporting.
- [ ] Expand support for different aptamer and ligand systems.
- [ ] Improve periodic boundary condition handling in trajectory analysis.
- [ ] Add hydrogen-bond occupancy analysis.
- [ ] Support replicate simulations.
- [ ] Improve automated report generation.
- [ ] Add example datasets and reproducible benchmark cases.

## Citation

If you use AptamerMD in academic work, please cite this repository.

A formal citation will be added when a manuscript or software publication is available.

## License

The license will be specified in the repository.

## Acknowledgements

AptamerMD builds upon open-source molecular simulation and cheminformatics tools, including AmberTools, OpenMM, MDTraj, and RDKit.
