# Configurational Effects on the Electronic Structure and Charge Transport of Al-Doped ZnO

## Authors

Costantino Zazza, Nico Sanna and Ines Delfino

## Overview

This repository contains the computational data and post-processing code supporting the manuscript *Configurational Effects on the Electronic Structure and Charge Transport of Al-Doped ZnO*, submitted to Computational Materials Science.

The study investigates the influence of substitutional Al concentration and local dopant configuration on the structural, electronic and electrical transport properties of wurtzite ZnO using density functional theory (DFT) and semiclassical Boltzmann transport calculations.

The original computational dataset exceeds 120 GB. To facilitate public distribution and reproducibility, a compact dataset of approximately 365 MiB has been prepared, retaining the relevant computational inputs, outputs, intermediate data and post-processing scripts required to reproduce the numerical results discussed in the manuscript.

## Investigated systems

| System | Al concentration (at%) | Substitutional sites |
|---|---:|---|
| ZnO | 0.00 | None |
| AZO_6.25 | 6.25 | 19 |
| AZO_12.50A | 12.50 | 19, 23 |
| AZO_12.50B | 12.50 | 19, 25 |
| AZO_18.75 | 18.75 | 19, 23, 25 |
| AZO_25.00 | 25.00 | 19, 23, 25, 29 |

Al concentrations are defined with respect to the 16 cation sites of the 32-atom wurtzite supercell.

Structural relaxation inputs and outputs are provided for all 15 substitutional configurations investigated in the study.

## Repository structure

    .
    ├── pwscf/
    ├── pdos_cond/
    ├── reproduction/
    │   ├── structural/
    │   ├── electronic/
    │   └── transport/
    ├── documentation/
    ├── requirements.txt
    ├── requirements-lock.txt
    ├── python-version.txt
    └── README.md

### pwscf

Contains the original Quantum ESPRESSO input and output files for structural optimization and electronic-structure calculations.

The dataset includes:

- Structural relaxation inputs and outputs for pristine ZnO and all 15 AZO configurations.
- SCF and NSCF calculations for the six representative systems.
- Band-structure calculations.
- Total and projected density-of-states calculations.
- Dense-grid NSCF calculations for BoltzTraP2.
- Original atomic-resolved PDOS archives.
- Pseudopotentials and associated checksums.
- Scripts for energy analysis, PDOS aggregation and electronic-structure calculations.

Large projwfc.x output files are distributed in gzip-compressed form. Their decompressed contents have been verified against the original files using SHA-256 checksums.

### pdos_cond

Contains the processed electronic-structure and transport datasets for the six representative systems.

Each system directory includes:

- Electronic band energies.
- Total density of states.
- Orbital-resolved projected densities of states.
- Element-resolved projected densities of states.
- Element- and orbital-resolved projected densities of states.
- Quantum ESPRESSO XML structural data.
- A dedicated btp2 directory containing transport-related data.

The btp2 directories contain:

- interpolation.bt2: native BoltzTraP2 interpolation data.
- interpolation.condtens.gz: compressed ASCII conductivity-tensor data.
- data-file-schema.xml: dense-grid Quantum ESPRESSO electronic data.
- btp2.conf: historical configuration information.
- SHA-256 integrity information.

The larger native BoltzTraP2 integration files (BTJ) are not included because their relevant conductivity data and chemical-potential metadata are preserved in the distributed dataset.

The conductivity tensors extracted from the ASCII files have been independently validated against the original native BoltzTraP2 results.

## Computational methods

The original calculations were performed using:

- Quantum ESPRESSO 7.4.1.
- BoltzTraP2 25.3.1.
- PBE exchange-correlation functional.
- Scalar-relativistic PAW datasets from PSLibrary.
- Plane-wave and charge-density cutoffs of 60 and 480 Ry, respectively.

Structural optimizations were performed at the PBE level using the BFGS algorithm, keeping the lattice parameters fixed.

Subsequent electronic-structure and transport calculations employed the PBE-relaxed geometries and Hubbard corrections of 10 eV for Zn-3d and 7 eV for O-2p states, using orthonormalized atomic projectors.

The electronic-structure calculations employed the following k-point meshes:

| Calculation | k-point mesh |
|---|---|
| Structural relaxation: pristine ZnO and configurations with 2–4 Al atoms | 6 × 6 × 4 |
| Structural relaxation: singly doped configurations | 8 × 8 × 4 |
| SCF electronic structure | 6 × 6 × 4 |
| NSCF DOS/PDOS | 12 × 12 × 8 |
| NSCF for BoltzTraP2 | 20 × 20 × 12 |

Additional computational parameters are available in the original input files.

## Software requirements

The post-processing workflows have been tested using:

| Software | Version |
|---|---|
| Python | 3.8.10 |
| NumPy | 1.24.4 |
| Matplotlib | 3.7.5 |
| Pandas | 2.0.3 |

Quantum ESPRESSO and BoltzTraP2 are not required to reproduce the distributed post-processing results and numerical figures.

To prepare the Python environment, execute the following commands from the repository root:

    python3 -m venv .venv
    source .venv/bin/activate
    python -m pip install -r requirements.txt
    python -m pip check

The complete tested Python environment is documented in requirements-lock.txt.

## Reproducing the results

All commands below should be executed from the repository root.

### 1. Structural energetics

    bash pwscf/energy_analysis.sh

This script extracts the final total energies from the original relaxation outputs and calculates relative energies within each compositional family.

The PBE energy separation between the representative 12.50A and 12.50B configurations is 0.255334 eV.

Additional PBE+U single-point calculations performed on the PBE-relaxed geometries yield an energy separation of 0.289781 eV, preserving the same energetic ordering.

### 2. Structural descriptors

    python reproduction/structural/run.py
    python reproduction/structural/energy_plot.py

The structural workflow reproduces:

- Al–O bond-length distributions.
- Local tetrahedral distortions.
- O–Al–O angular deviations.
- Al–Al distances.
- Shared oxygen connectivity.
- Direction-resolved structural RMSD.
- Numerical data underlying Figures 3 and 4.

The original XYZ geometries used for the RMSD analysis are also provided.

### 3. Electronic structure

    python reproduction/electronic/run.py

The electronic workflow reproduces:

- Electronic band-structure analysis.
- Conduction-band tracking based on the original eigenvalue-based procedure.
- Total and projected density-of-states analysis.
- Element- and orbital-resolved spectral fractions.
- Figures 5–7.

Spectral fractions are evaluated within symmetric energy windows of ±50, ±100 and ±250 meV around the Fermi level and normalized to the independently calculated total density of states.

### 4. Electrical transport

    python reproduction/transport/extract_transport.py
    python reproduction/transport/validate_transport.py
    python reproduction/transport/generate_figures.py

The transport workflow reproduces:

- Conductivity tensors at 300 K.
- Conductivity anisotropy of the 12.50A and 12.50B configurations.
- Concentration-dependent relaxation times.
- Conductivity rescaling against Wu et al. (2017).
- Directional conductivity trends.
- Low-concentration extrapolations.
- Figures 8–11.

Conductivity tensors are sampled at the chemical-potential grid point closest to the temperature-dependent chemical potential corresponding to charge neutrality.

The necessary chemical-potential metadata were extracted from the original native BoltzTraP2 integration files and are provided in transport_metadata.csv.

The original native results are preserved numerically in transport_300K_reference.csv.

The maximum relative deviation between conductivity values extracted from the distributed ASCII files and the original native BoltzTraP2 results is 0.00036643%, consistent with the numerical precision of the ASCII representation.

### 5. Atomic PDOS aggregation

The original atomic-resolved PDOS files are distributed as compressed archives.

For example, the PDOS aggregation for configuration 1923 can be reproduced using:

    mkdir -p work/1923
    tar -xzf pwscf/1923/pdos_atomic.tar.gz -C work/1923
    cd work/1923
    python ../../pwscf/aggregate_pdos.py 1923 -o pdos_aggregated

The aggregation script also reports numerical consistency checks against the original Quantum ESPRESSO projected density of states.

## Reproducibility and validation

The distributed structural, electronic and transport post-processing workflows have been executed successfully using the archived datasets.

The validation includes:

- Verification of Quantum ESPRESSO calculation completion.
- SHA-256 integrity checks for compressed and transferred computational data.
- Numerical validation of atomic PDOS aggregation.
- Comparison of XML and XYZ structural coordinates.
- Reproduction of structural descriptors and direction-resolved RMSD.
- Reproduction of the electronic spectral fractions.
- Independent comparison of native and ASCII-exported conductivity tensors.
- Regeneration of numerical figures.

The portable Quantum ESPRESSO workflow is also provided to facilitate new calculations. Its shell syntax has been checked, but the complete ab initio workflow has not been rerun as part of the repository preparation.

Similarly, the archived BoltzTraP2 interpolation and electronic data support further transport calculations, although full regeneration of the original native integration files has not been independently tested.

Figures 1 and 2 are illustrative crystallographic representations. The underlying structures and substitutional configurations are provided. The numerical energy diagram associated with Figure 4 is reproducible, while the molecular illustrations are separate graphical elements.

## Pseudopotentials

The original PAW datasets were obtained from the official Quantum ESPRESSO pseudopotential repository:

https://pseudopotentials.quantum-espresso.org/

The following datasets were employed:

- Al.pbe-n-kjpaw_psl.1.0.0.UPF
- O.pbe-n-kjpaw_psl.0.1.UPF
- Zn.pbe-dnl-kjpaw_psl.1.0.0.UPF

Relevant references:

P. E. Blöchl, Projector augmented-wave method, Physical Review B 50, 17953 (1994).
https://doi.org/10.1103/PhysRevB.50.17953

A. Dal Corso, Pseudopotentials periodic table: From H to Pu, Computational Materials Science 95, 337–350 (2014).
https://doi.org/10.1016/j.commatsci.2014.07.043

Third-party pseudopotentials remain subject to their respective original licensing conditions.

## Data availability

This repository provides the computational data and post-processing code supporting the numerical results presented in the associated manuscript.

The complete original computational archive, including large intermediate wavefunction files and temporary calculation directories, is not included because of its size.

## Citation

When using these data or scripts, please cite the associated manuscript:

C. Zazza, N. Sanna and I. Delfino, *Configurational Effects on the Electronic Structure and Charge Transport of Al-Doped ZnO*.

Publication details and DOI will be added upon publication.

## License

The licensing terms for the original research data and post-processing code are specified in the accompanying license files. Third-party software and pseudopotentials retain their respective licenses.
