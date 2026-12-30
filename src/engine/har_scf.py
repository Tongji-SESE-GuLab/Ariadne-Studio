"""Local, isolated, all-electron wavefunction for Hirshfeld-atom refinement."""
import json
import os
from pathlib import Path
import numpy as np
import pyscf
from pyscf import dft, gto, lib, scf
from pyscf.tools import wfn_format


def main():
    p = json.loads(Path("calculation.json").read_text())
    if lib.num_threads() > 1:
        lib.num_threads(p["threads"])
    mol = gto.M(atom="molecule.xyz", basis=p["basis"], unit="Angstrom",
                spin=p["multiplicity"] - 1, charge=p["charge"], verbose=4,
                max_memory=p["memory_mb"])
    if mol.has_ecp():
        raise ValueError("All-electron basis required")
    method = p["method"]
    if method == "HF":
        mf = scf.UHF(mol) if mol.spin else scf.RHF(mol)
    else:
        mf = dft.UKS(mol) if mol.spin else dft.RKS(mol)
        mf.xc = method
        mf.grids.level = p["grid"]
    mf.max_cycle = 120
    mf.conv_tol = 1e-9
    density = None
    if Path("density.npy").exists():
        density = np.load("density.npy", allow_pickle=False)
    mf.kernel(dm0=density)
    if not mf.converged:
        raise RuntimeError("SCF did not converge")
    coeff, energy, occ = map(np.asarray, (mf.mo_coeff, mf.mo_energy, mf.mo_occ))
    if mol.spin:
        coeff = np.hstack(coeff)
        energy = energy.flatten()
        occ = occ.flatten()
    active = occ > 0
    with open("molecule.wfn", "w", encoding="ascii") as f:
        wfn_format.write_mo(f, mol, coeff[:, active], energy[active], occ[active])
    np.save("density.npy", mf.make_rdm1(), allow_pickle=False)
    Path("wavefunction.json").write_text(json.dumps({
        "program": "PySCF", "version": pyscf.__version__, "energy_Eh": float(mf.e_tot),
        "iterations": mf.cycles, "basis_functions": mol.nao_nr(),
        "electrons": mol.nelectron, "converged": True}, indent=2))


if __name__ == "__main__":
    main()
