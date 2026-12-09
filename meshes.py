"""Turn the DFT orbitals and density into 3D surfaces (marching cubes) for the web viewer."""
import json, pickle
import numpy as np
from pyscf import gto
from pyscf.dft import numint
from skimage.measure import marching_cubes

B2A = 0.529177210903
r = np.load("result.npz"); mol = gto.loads(pickle.load(open("mol.pkl","rb")))
coords_b = mol.atom_coords()  # bohr
pad, h = 6.5, 0.26  # bohr
lo, hi = coords_b.min(0) - pad, coords_b.max(0) + pad
axes = [np.arange(lo[i], hi[i] + h, h) for i in range(3)]
G = np.stack(np.meshgrid(*axes, indexing="ij"), -1).reshape(-1, 3)
shape = tuple(len(a) for a in axes); print("grid", shape)
ao = numint.eval_ao(mol, G)

def surf(field, level):
    if field.max() < level: return None
    v, f, _, _ = marching_cubes(field.reshape(shape), level, spacing=(h, h, h))
    v = (v + lo) * B2A
    return v, f

def pack(v, f, extra=None):
    d = {"v": np.round(v, 3).ravel().tolist(), "f": f.ravel().astype(int).tolist()}
    if extra is not None: d["c"] = np.round(extra, 4).tolist()
    return d

nocc = int((r["mo_occ"] > 0).sum()); homo = nocc - 1
out = {"atoms": [], "orbitals": [], "energy": float(r["e"]), "scf": r["hist"].tolist()}
for i in range(mol.natm):
    out["atoms"].append({"el": mol.atom_symbol(i), "p": np.round(coords_b[i] * B2A, 4).tolist()})

idx = list(range(homo - 7, homo + 4))
for k in idx:
    psi = ao @ r["mo_coeff"][:, k]
    if psi[np.argmax(np.abs(psi))] < 0: psi = -psi
    iso = 0.05
    entry = {"index": k, "label": ("HOMO" if k == homo else "LUMO" if k == homo + 1 else
             f"HOMO−{homo-k}" if k < homo else f"LUMO+{k-homo-1}"),
             "eV": round(float(r["mo_energy"][k]) * 27.211386, 3), "occ": bool(k <= homo)}
    for name, fld in (("pos", psi), ("neg", -psi)):
        s = surf(fld, iso); entry[name] = pack(*s) if s else None
    out["orbitals"].append(entry)
    print(entry["label"], entry["eV"], len(entry["pos"]["v"])//3 if entry["pos"] else 0)

# Electron density surface, coloured by electrostatic potential
rho = numint.eval_rho(mol, ao, r["dm"])
v, f = surf(rho, 0.002)
pts_b = v / B2A
esp = np.zeros(len(pts_b))
for s in range(0, len(pts_b), 1500):
    p = pts_b[s:s+1500]
    ints = mol.intor("int1e_grids", grids=p)
    el = np.einsum("gij,ij->g", ints, r["dm"])
    nuc = sum(mol.atom_charge(a) / np.linalg.norm(p - coords_b[a], axis=1) for a in range(mol.natm))
    esp[s:s+1500] = nuc - el
esp_kcal = esp * 627.509
print("density verts", len(v), "ESP kcal/mol range", esp_kcal.min(), esp_kcal.max())
out["density"] = pack(v, f, esp_kcal)
json.dump(out, open("glycine.json", "w"), separators=(",", ":"))
import os; print("json MB", os.path.getsize("glycine.json")/1e6)
