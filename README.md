# Biochar Atomistic Models
**UPDATE 2026:** This code is being improved as part of [CharMap(https://www.valentinasierrajimenez.com/charmap)]. A new version will be released soon, as well as molecular models of different biochar structures with their corresponding parameters to be used in LAMMPS.

This README/User Guide provides information about Biochar Atomistic Builder, a program that converts characterization data into 3D large-scale molecular representations of biochar.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.12160319.svg)](https://doi.org/10.5281/zenodo.12160319)

This new approach, implemented in Jupyter Notebook and visualized using PyMOL, considers chemical constraints and characterization data. It incorporates polyaromatic structures and ring defects, randomly assigns functional groups and radicals, creates a cross-linked network between clusters, and captures microporosity at a large-scale molecular level. Figure 1 illustrates the methodology employed.

![plot](./Figures/1.png)
### Figure 1. Methodology to interpret characterization data and obtain atomistic representations of biochar. 
*Randomly select n-molecules to include the n-functional groups needed. Molecules can be selected multiple times, except for the inclusion of holes. 
Modifications are sequentially illustrated for the same molecule, but the process involves randomly selecting the molecule for each step. 

During construction stages, the structures are in a well-dispersed grid to prevent molecule overlap and facilitate modification. After the cross-linking, the grid is reconstructed to place all the molecules closer, mimicking a gas phase. As a result, the final coordinates of the modified clusters are converted from a Protein Data Bank (PDB) file to a Large-scale Atomic/Molecular Massively Parallel Simulator (LAMMPS) data file with an atom-style charge, and the file conversion is carried out using OVITO. 

![plot](./Figures/2.png)
### Figure 2. Approach to obtain the 3D representation of biochar. 

LAMMPS is used to construct a molecular dynamics-based biochar model. We employed a canonical ensemble (NVT) at 298 K to mimic a compression process by reducing the simulation box size by < 1% in each time step until the target density is achieved. The temperature ensures a nonreactive environment by preventing bonds from breaking and forming. The C/H/O/N force field is applied with a 0.07 fs timestep.

You can use any other tool, methodology, or force field to obtain the 3D representation from the PBD file obtained after running Biochar.ipynb 

> [!NOTE]
> To construct the atomistic representation, you require, at a minimum, the characterization data from the ultimate analysis, <sup>13</sup>C NMR (quantitative), helium density, and BPCA yields. To validate the atomistic representation, you can use any characterization technique that gives information about the atomistic structure at the molecular level.

> [!IMPORTANT]
> Version used: Python 3.10.13 and PyMOL 2.5.5. The code is applicable for molar ratios of O/C ≤ 0.217 and H/C ≤ 0.627 and elemental composition including C, H, N, and O. 

### How to install it?

```
git clone https://github.com/BiocharModeling/BiocharAtomisticModels
cd BiocharAtomisticBuilder
```
- Install PyMol using the same environment as Python (I use conda): conda install -c conda-forge pymol-open-source
- Then, open a jupyter notebook in another terminal, in the folder that contains all the files in this repository (BiocharAtomisticBuilder).
- Run BPCA.ipynb and then Biochar.ipynb 

###  [How to use it? :computer:](https://www.youtube.com/watch?v=V4YJs-slrXk)

### Contributing :bulb:
We welcome your collaboration and input to help us enhance this project. Please contact us if you have improvements or modifications to suggest or if you encounter any issues running the code. We're here to work together and resolve any problems you may face.

### Contact us :email:
**Email**: 
[Valentina Sierra](mailto:v.sierrajimenez@wsu.edu) <br>

This research used resources from the Center for Institutional Research Computing at Washington State University.
## Citation
If you use any of the models or data published here, please cite:

Biochar data into structure: A methodology for generating large-scale atomistic representations. Sierra-Jimenez, V., Mathews, J. P., Yoo, P., Budai, A., Chejne, F., Dufour, A., & Garcia-Perez, M. (2024). *Carbon*, 228, 119391.[https://doi.org/10.1016/j.carbon.2024.119391](https://doi.org/10.1016/j.carbon.2024.119391)

Influence of acid-catalyzed dehydration and pressure on woody biomass carbonization: Exploring carbon yield, heteroatom functionalities, and biochar atomistic structure. Sierra-Jimenez, V., Macias, R. J., Mathews, J. P., Carré, V., Leclerc, S., Budai, A., Chejne, F., Castro-Gutiérrez, J., Celzard, A., Fierro, V., & Garcia-Perez, M. (2025). *Carbon*, 242, 120474.[https://doi.org/10.1016/j.carbon.2025.120474](https://doi.org/10.1016/j.carbon.2025.120474)
