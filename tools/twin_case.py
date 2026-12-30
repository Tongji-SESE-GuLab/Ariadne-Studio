"""Reproducible intensity twin for cross-engine integration checks."""
import argparse
from pathlib import Path
import numpy as np
from ariadne_xtal.model import Cell, Atom, Structure
from ariadne_xtal.scattering import calculated_intensities


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    args = cli.parse_args()
    args.folder.mkdir(parents=True)
    cell = Cell(7.5, 7.5, 10.1)
    xyz = [[0, 0, 0], [.225, .336, .192], [.817, .712, .220], [.585, .394, .434], [.681, .166, .772]]
    elements = ["Cl", "O", "N", "C", "C"]
    atoms = [Atom(f"{e}{i+1}", e, p) for i, (e, p) in enumerate(zip(elements, xyz))]
    model = Structure(cell, atoms)
    law = np.array([[0, 1, 0], [1, 0, 0], [0, 0, -1]])
    hkl = np.indices([17, 17, 23]).reshape(3, -1).T - np.array([8, 8, 11])
    q = np.linalg.norm(hkl @ cell.reciprocal.T, axis=1)
    hkl = hkl[(q > .10) & (q <= 1.18)]
    intensities = calculated_intensities(model, hkl, 1.4, [law], [.72, .28])
    sigmas = .15 + .005 * intensities
    obs = intensities + np.random.default_rng(2411).normal(size=len(sigmas))*sigmas
    header = """TITL Synthetic P1 twin, fraction 0.28
CELL 0.71073 7.5 7.5 10.1 90 90 90
LATT -1
SFAC Cl O N C
UNIT 1 1 1 2
TWIN 0 1 0 1 0 0 0 0 -1 2
BASF 0.20
"""
    for ext, atom_list in [("ins", []), ("res", atoms)]:
        with (args.folder / ("sample."+ext)).open("w") as f:
            f.write(header)
            for a in atom_list:
                f.write(f"{a.label} {elements.index(a.element)+1} {' '.join(map(str, a.frac))} 11.0 0.02\n")
            f.write("HKLF 4\nEND\n")
    with (args.folder / "sample.hkl").open("w") as f:
        for (h, k, l), i, s in zip(hkl, obs, sigmas):
            f.write(f"{h:4d}{k:4d}{l:4d}{i:8.3f}{s:8.4f}\n")
        f.write("   0   0   0    0.00    0.00\n")


if __name__ == "__main__":
    main()
