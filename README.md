# Glycine in 3D: DFT orbitals in the browser

An interactive 3D viewer for a real density-functional theory (DFT) calculation on glycine, the simplest amino acid. Rotate the molecule, click an energy level to see that molecular orbital, or switch to the electron cloud colored by electrostatic potential.

## Pipeline

1. **`compute.py`**: builds a starting geometry from SMILES with RDKit, optimizes it with DFT (B3LYP/6-31G*) in PySCF, and saves the orbitals.
2. **`meshes.py`**: evaluates orbitals and electron density on a 3D grid, extracts isosurfaces with marching cubes, computes the electrostatic potential on the density surface, and writes `glycine.json`.
3. **`index.html`**: renders everything with three.js.

## Run it

```bash
pip install pyscf geometric rdkit scikit-image
python compute.py    # about 1 minute
python meshes.py     # writes glycine.json
python -m http.server   # then open http://localhost:8000
```

To host it free, turn on **GitHub Pages** in the repo settings (Settings → Pages → deploy from the main branch).

## Results

| | |
|---|---|
| Total energy | −284.4126 Ha |
| HOMO | −6.59 eV, nitrogen lone pair |
| LUMO | +0.23 eV, C=O π* |
| HOMO–LUMO gap | 6.82 eV |
| SCF iterations | 11 |

These results are for one neutral conformer in the gas phase. In water, glycine is mostly a zwitterion.
