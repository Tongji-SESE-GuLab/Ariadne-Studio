"""Independent direct sum for NoSpherA2 TSCB and Studio LIST 6 FCF.

Pass the model exported as Studio JSON to retain coordinates and ADPs at
full precision. Symmetry comes from Gemmi, using the actual HM setting.
"""
from pathlib import Path
from argparse import ArgumentParser
import json
import struct
import numpy as np
import gemmi


def table(path):
    with path.open("rb") as f:
        def text():
            n, = struct.unpack("<I", f.read(4))
            return f.read(n).decode()
        h, columns = text(), text().split()
        assert "AD: TRUE" not in h
        n, = struct.unpack("<I", f.read(4))
        rows = np.fromfile(f, dtype=[("h", "<3i4"), ("f", f"<{len(columns)}c16")])
        assert n == len(rows)
        return [x.upper() for x in columns], {tuple(r["h"]): r["f"] for r in rows}


def check(model, tsc, fcf):
    keys, tab = table(tsc)
    x = json.loads(model.read_bytes())
    b = gemmi.cif.read_file(str(fcf)).sole_block()
    hkls = np.array(list(b.find(["_refln_index_"+k for k in "hkl"])), dtype=int)
    expected = np.array(b.find_values("_refln_F_calc"), dtype=float) * np.exp(
        1j*np.deg2rad(np.array(b.find_values("_refln_phase_calc"), dtype=float)))
    groups = gemmi.SpaceGroup(x["group"]).operations()
    lattice = gemmi.UnitCell(*x["cell"]["params"])
    reciprocal = lattice.reciprocal()
    scale = np.array(reciprocal.parameters[:3])
    assets = Path(__file__).resolve().parents[1] / "assets"
    disp = json.loads((assets/"dispersion.json").read_bytes())[str(x["wavelength"])]
    calc = np.zeros(len(hkls), dtype=complex)
    for op in groups:
        h = np.array([op.apply_to_hkl(idx.tolist()) for idx in hkls])
        scatter = np.array([tab[tuple(idx)] if tuple(idx) in tab else tab[tuple(-idx)].conjugate()
                           for idx in h])
        d = np.array([lattice.calculate_1_d2(idx.tolist()) for idx in hkls])
        for a in x["atoms"]:
            if a["el"] == "Q":
                continue
            f = scatter[:, keys.index(a["label"].upper())] + complex(*disp.get(a["el"], [0,0]))
            phase = 2j*np.pi*(hkls @ op.apply_to_xyz(a["p"]))
            if a["aniso"]:
                u, v, w, l, m, n = a["aniso"]
                tensor = np.array([[u,l,m], [l,v,n], [m,n,w]])
                b = np.einsum("ij,ij->i", h*scale @ tensor, h*scale)
            else:
                b = d*a["u"]
            copies = sum(max(abs(np.mod(np.array(g.apply_to_xyz(a["p"]))-a["p"]+0.5,1)-0.5))
                         < 1e-5 for g in groups)
            calc += a["occ"]*f*np.exp(phase-2*np.pi**2*b)/copies
    delta = np.abs(calc-expected)
    print(json.dumps(dict(n=len(hkls), max_amplitude_error=float(np.max(abs(abs(calc)-abs(expected)))),
                          max_complex_error=float(delta.max()), rms=float(np.mean(delta**2)**0.5)), indent=2))
    np.testing.assert_allclose(calc, expected, rtol=1e-8, atol=7e-8)


if __name__ == "__main__":
    args = ArgumentParser()
    for key in ("model", "tscb", "fcf"):
        args.add_argument(key, type=Path)
    p = args.parse_args()
    check(p.model, p.tscb, p.fcf)
