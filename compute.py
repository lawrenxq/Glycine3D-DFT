"""Real DFT calculation on glycine (B3LYP/6-31G*) with PySCF.
Steps: build 3D geometry from SMILES -> DFT geometry optimization -> orbitals on a 3D grid."""
import json, time
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from pyscf import gto, dft
from pyscf.geomopt.geometric_solver import optimize

# 1. Starting geometry from the chemical formula (SMILES) using a force field
mol_rd = Chem.AddHs(Chem.MolFromSmiles("NCC(=O)O"))
AllChem.EmbedMolecule(mol_rd, randomSeed=7)
AllChem.MMFFOptimizeMolecule(mol_rd)
conf = mol_rd.GetConformer()
atoms = [(a.GetSymbol(), tuple(conf.GetAtomPosition(i))) for i, a in enumerate(mol_rd.GetAtoms())]

mol = gto.M(atom=atoms, basis="6-31g*", unit="Angstrom")
mf = dft.RKS(mol); mf.xc = "b3lyp"
t = time.time()
mol_opt = optimize(mf, maxsteps=50)
print("opt time", time.time()-t)

# 2. Final DFT calculation, recording the SCF energy each iteration
mf = dft.RKS(mol_opt); mf.xc = "b3lyp"
hist = []
mf.callback = lambda env: hist.append(float(env["e_tot"]))
e = mf.kernel()
print("E =", e, "Ha; SCF iterations:", len(hist))
np.savez("result.npz", coords=mol_opt.atom_coords(unit="Angstrom"), mo_coeff=mf.mo_coeff,
         mo_energy=mf.mo_energy, mo_occ=mf.mo_occ, dm=mf.make_rdm1(), hist=np.array(hist), e=e)
mol_opt.output = None
import pickle; pickle.dump(mol_opt.dumps(), open("mol.pkl","wb"))
