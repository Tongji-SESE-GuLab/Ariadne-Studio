"""Check structure recovery with Gemmi symmetry, metric and bijective matching.
Call with two CIF paths or set BIN to allow Studio conversion of other formats.
"""
import argparse
import json
import os
from pathlib import Path
import subprocess
import tempfile

import gemmi
import numpy as np
from scipy.optimize import linear_sum_assignment
from scipy.spatial import cKDTree


def load(path):
    path = Path(path)
    with tempfile.TemporaryDirectory() as temp:
        if path.suffix.lower() != '.cif':
            target = Path(temp) / 'data.cif'
            subprocess.run([os.environ['BIN'], 'convert', path, '-o', target],
                           capture_output=True, check=True)
            path = target
        structure = gemmi.read_small_structure(str(path))
    return structure


def array(cell, mult, hydrogen=False):
    # Expand each independent site with Gemmi symmetry. A short split can be
    # closer than the default special-position merging radius. Coalesce only
    # symmetry copies of the same site within the coordinate rounding error.
    ops = [gemmi.Op(op) for op in cell.symops]
    if not ops and cell.spacegroup is not None:
        ops = list(cell.spacegroup.operations())
    if not mult or not ops:
        ops = [gemmi.Op("x,y,z")]
    mat = np.array(cell.cell.orth.mat)
    xyz, el, labels = [], [], []
    for site in cell.sites:
        if bool(site.element.is_hydrogen) != hydrogen:
            continue
        seen = []
        for op in ops:
            p = np.array(op.apply_to_xyz(list(site.fract)))
            if seen:
                dv = p - np.array(seen)
                if np.any(np.linalg.norm((dv-np.rint(dv)) @ mat.T,axis=1) < .002):
                    continue
            seen.append(p)
            xyz.append(p)
            el.append(site.element.name)
            labels.append(site.label)
    return np.asarray(xyz).reshape(-1,3), np.asarray(el), np.asarray(labels)


def evaluate(a,b):
    x,e,n = array(a,True)
    y,f,l = array(b,True)
    mat = np.array(a.cell.orth.mat)
    if not np.allclose(np.array(a.cell.parameters),b.cell.parameters,rtol=1e-4):
        raise ValueError("cells differ")
    shifts = np.indices((3,3,3)).reshape(3,-1).T-1
    images = (x[None,:,:]%1 + shifts[:,None,:]).reshape(-1,3)
    tree = cKDTree(images @ mat.T)
    candidates = [np.zeros(3)]
    for el in sorted(set(e),key=lambda z:(np.sum(e==z),z))[:2]:
        candidates.extend(p-q for p in x[e==el][:8] for q in y[f==el][:12])
    best = None
    for sign in (1,-1):
        for trial in candidates if sign==1 else [p+t for p in x[:2] for t in y[:12]]:
            delta=trial
            for _ in range(4):
                test=(y*sign+delta)%1
                dist,idx=tree.query(test @ mat.T)
                delta = delta+np.median(images[idx]-test,axis=0)
            score=np.mean(np.minimum(dist,.65)**2)
            if best is None or score<best[0]:
                best=(float(score),sign,delta)
    _,sign,delta=best
    test=y*sign+delta
    difference=x[:,None,:]-test[None,:,:]
    difference-=np.round(difference)
    distance = np.full(difference.shape[:2], np.inf)
    for shift in shifts:
        np.minimum(distance, np.linalg.norm((difference+shift)@mat.T,axis=-1), out=distance)
    ids,query=linear_sum_assignment(distance)
    dist=distance[ids,query]
    wrong = [(n[i],e[i],l[j],f[j],float(d)) for i,j,d in zip(ids,query,dist) if e[i]!=f[j] or d>.2]
    # Fix hand and origin using the framework before inspecting any H site.
    # Keep denominators for both files, so leaving a site out cannot score it.
    hx, _, hn = array(a, True, True)
    hy, _, hl = array(b, True, True)
    hcheck = dict(reference=len(hx), candidate=len(hy))
    if len(hx) and len(hy):
        dh = hx[:, None, :] - (hy * sign + delta)[None, :, :]
        dh -= np.round(dh)
        hd = np.full(dh.shape[:2], np.inf)
        for shift in shifts:
            np.minimum(hd, np.linalg.norm((dh+shift)@mat.T,axis=-1),out=hd)
        hi, hj = linear_sum_assignment(hd)
        err = hd[hi, hj]
        hcheck.update(rms_A=float(np.sqrt(np.mean(err**2))), max_A=float(err.max()),
                      within_0_2_A=int(np.sum(err <= .2)), within_0_35_A=int(np.sum(err <= .35)),
                      deviations=[(hn[i], hl[j], float(d)) for i,j,d in zip(hi,hj,err) if d > .2])
    return dict(reference=len(x),candidate=len(y),sign=sign,shift=delta.tolist(),hydrogen=hcheck,
                position_rms_A=float(np.sqrt(np.mean(dist**2))),max_A=float(np.max(dist)),
                within_0_2_A=int(np.sum(dist<=.2)),same_species=int(np.sum(e[ids]==f[query])),
                within_0_2_A_and_type=int(np.sum((dist<=.2)&(e[ids]==f[query]))),
                deviations=wrong)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('reference')
    p.add_argument('candidate')
    args=p.parse_args()
    print(json.dumps(evaluate(load(args.reference),load(args.candidate)),ensure_ascii=False))
