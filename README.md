# Glycine in 3D: a beginner project for learning DFT with Python

This is a beginner project I made to learn density-functional theory (DFT), the method scientists use to calculate where electrons are in molecules and materials, and to practice scientific Python.

It runs a real calculation on glycine, the simplest amino acid, and shows the results as an interactive 3D model in the browser.
## Pipeline

1. **`compute.py`**: builds a starting geometry from SMILES with RDKit, optimizes it with DFT (B3LYP/6-31G*) in PySCF, and saves the orbitals.
2. **`meshes.py`**: evaluates orbitals and electron density on a 3D grid, extracts isosurfaces with marching cubes, computes the electrostatic potential on the density surface, and writes `glycine.json`.
3. **`index.html`**: renders everything with three.js.

## Run it

pip install pyscf geometric rdkit scikit-image
python compute.py    
python meshes.py     
python -m http.server 

## Results

| | |
|---|---|
| Total energy | −284.4126 Ha |
| HOMO | −6.59 eV, nitrogen lone pair |
| LUMO | +0.23 eV, C=O π* |
| HOMO–LUMO gap | 6.82 eV |
| SCF iterations | 11 |

