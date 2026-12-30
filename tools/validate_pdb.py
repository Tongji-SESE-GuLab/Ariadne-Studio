"""Compare fixed-column PDB and PDBx/mmCIF against direct tensor conversion."""
from argparse import ArgumentParser
from pathlib import Path
import json
import subprocess
from tempfile import TemporaryDirectory

import gemmi
import numpy as np


def orthogonal(model):
    c = gemmi.UnitCell(*model['cell']['params'])
    A = np.array(c.orth.mat.tolist())
    U = A @ np.diag(c.reciprocal().parameters[:3])
    for atom in model['atoms']:
        if atom['el'] == 'Q':
            continue
        pos = A @ atom['p']
        t = atom['aniso']
        adp = None
        if t is not None:
            a, b, c, d, e, f = t
            adp = U @ np.array([[a,d,e], [d,b,f], [e,f,c]]) @ U.T
        yield pos, adp, atom['el']


def validate(binary, source):
    with TemporaryDirectory() as tmp:
        dest = Path(tmp)
        def convert(src, filename):
            path = dest / filename
            subprocess.run([binary, "convert", src, "-o", path], check=True, capture_output=True)
            return path
        def sites(src, name):
            return list(orthogonal(json.loads(convert(src, name + ".json").read_text())))
        expected = sites(source, "expected")
        results = []
        for ext in ("pdb", "mmcif"):
            path = convert(source, "model." + ext)
            st = gemmi.read_structure(str(path))
            independent = [(np.array(list(q.atom.pos)),
                            np.array(q.atom.aniso.as_mat33().tolist()) if q.atom.aniso.nonzero() else None,
                            q.atom.element.name) for q in st[0].all()]
            for method,actual in (('gemmi',independent), ('roundtrip',sites(path,ext))):
                dx,du = [],[]
                for (p,u,e),(x,t,el) in zip(expected,actual,strict=True):
                    assert e == el and (u is None) == (t is None)
                    dx.append(float(np.max(np.abs(p-x))))
                    if u is not None:
                        du.append(float(np.max(np.abs(u-t))))
                assert max(dx) < (0.0005001 if ext=='pdb' else 1e-7)
                assert max(du) < (0.00005001 if ext=='pdb' else 1e-7)
                results.append(dict(format=ext,reader=method,sites=len(dx),
                                    tensors=len(du),max_x=max(dx),max_u=max(du)))
        return results


if __name__ == "__main__":
    p = ArgumentParser()
    p.add_argument('--bin',type=Path,default=Path('target/release/ariadne-studio'))
    p.add_argument('model',type=Path,nargs='?',default=Path("examples/Co110.res"))
    args = p.parse_args()
    print(json.dumps(validate(args.bin, args.model), indent=2))
