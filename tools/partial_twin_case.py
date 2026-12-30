"""A noisy partially overlapping two-domain dataset using Gemmi scattering factors."""
import argparse
import json
from pathlib import Path

import gemmi
import numpy as np


def generate(folder, fraction=0.28):
    folder.mkdir(parents=True)
    cell = np.array([10., 10.012, 9.996])
    hkl = np.indices((23, 23, 23)).reshape(3, -1).T-11
    q = np.linalg.norm(hkl / cell, axis=1)
    hkl = hkl[(q > .09) & (q < 1.09)]
    atoms = [
        ('Cl', [.0, .0, .0], .023),
        ('O', [.2423, .3254, .1816], .033),
        ('N', [.6373, .5471, .2131], .028),
        ('C', [.5947, .3792, .3546], .021),
        ('C', [.6813, .1862, .7642], .019),
        ('C', [.8612, .1401, .6473], .024),
    ]

    def intensity(indices):
        s2 = np.square(indices/cell).sum(axis=1) / 4.
        fc = np.zeros(len(s2), complex)
        for name, xyz, u in atoms:
            element = gemmi.Element(name)
            real, imag = gemmi.cromer_liberman(element.atomic_number, 12398.419843/.71073)
            f = np.array([element.it92.calculate_sf(s) for s in s2]) + real + 1j*imag
            fc += f*np.exp(-8*np.pi**2*u*s2+2j*np.pi*(indices@xyz))
        return np.abs(fc)**2

    # The nearly cubic metric keeps the misfit < 0.005/Angstrom for
    # h+k+l divisible by three; all other spots are single-domain.
    sums = hkl.sum(axis=1)
    overlap = (sums % 3 == 0)
    mates = 2*(sums[overlap]//3)[:, None]-hkl[overlap]
    calc = (1.-fraction)*intensity(hkl)
    calc[overlap] += fraction*intensity(mates)
    calc *= 1.3
    sigma = .20+.012*calc
    observed = calc + np.random.default_rng(14680).normal(size=len(calc))*sigma
    text = ['TITL Partial overlap · synthetic', 'CELL 0.71073 10 10.012 9.996 90 90 90',
            'LATT -1', 'SFAC Cl O N C', 'UNIT 1 1 1 3', 'L.S. 8', 'WGHT 0 0']
    for i,(name,xyz,u) in enumerate(atoms):
        text.append(f"{name}{i+1} {min(i+1,4)} "+' '.join(map(str,xyz))+f" 11 {u}")
    (folder/'sample.res').write_text('\n'.join(text+['HKLF 4','END','']))
    with (folder/'sample.hkl').open('w') as f:
        for (h,k,l),i,s in zip(hkl,observed,sigma):
            f.write(f"{h:4d}{k:4d}{l:4d}{i:8.3f}{s:8.4f}\n")
        f.write("   0   0   0    0.00    0.00\n")
    expected = dict(seed=14680, hkl=len(hkl), overlap=int(overlap.sum()), fraction=fraction, scale=1.3,
                    rotation_deg=180, axis=[1, 1, 1], frame='direct')
    (folder/'truth.json').write_text(json.dumps(expected,indent=2))
    return expected


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder', type=Path)
    parser.add_argument('--fraction', type=float, default=0.28)
    args = parser.parse_args()
    print(generate(args.folder,args.fraction))
