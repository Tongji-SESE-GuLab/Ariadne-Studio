"""Evaluate TPT placement by omitting every light atom before the search.

Run with a Studio binary and an input directory of ZnX2–TPT host models
(.res or .ins). The independent comparison uses NumPy/SciPy with periodic
images, same-element distances and one-to-one assignments of whole ligands.
Group 18 C, 6 N ligands by residue, or by bonds for unlabelled molecules.
"""
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
import argparse
import json
import os
import subprocess
import tempfile

import numpy as np
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist
from scipy.sparse.csgraph import connected_components


def run(exe, model, work, *cmd):
    file = work/"input.json"
    file.write_text(json.dumps(model))
    args=[str(exe),"run",str(file),"--json"]
    for step in cmd:
        args.extend(["-c",step])
    data = subprocess.check_output(args, text=True, cwd=work,
                      env=dict(os.environ,ARIADNE_STUDIO_HOME=str(work)))
    return [json.loads(s)["payload"] for s in data.splitlines()]


def split_host(model):
    host={k:v for k,v in model.items() if k in ("cell","group","ops","wavelength","z","hklf")}
    host.update(title="Omitted host", sfac=[], unit=[], fvar=[1.], cards=[], atoms=[],
                metrics={}, extra=[], metadata={}, notes=[], bonds=[], exclude=[], omit=[])
    ligs=defaultdict(list)
    for a in model["atoms"]:
        if a["el"] in ("Zn","Co","Fe","Mn","Cu","Cd","Ni","Cl","Br","I"):
            host["atoms"].append(dict(a,afix=0,coord_code=[None]*3,u_code=[None]*6,
                                    u_link=None,sof=None))
        if a["el"] in ("C","N"):
            ligs[a["resi"]].append(a)
    refs=[r for r in ligs.values() if Counter(a["el"] for a in r)==Counter(C=18,N=6)]
    # Several CIF/INS files use one unnumbered ASU with multiple TPTs.
    # Establish the reference from covalently connected clusters independently
    # of any metal sites or predicted ligand positions.
    group=ligs.get("",[])
    if len(group)>24:
        xyz=np.array([a["p"] for a in group])@np.array(model["cell"]["a"]).reshape((3,3))
        lengths=cdist(xyz,xyz)
        n,labels=connected_components((lengths<1.75)&(lengths>1.),directed=False)
        for j in range(n):
            mol=[a for a,k in zip(group,labels) if k==j]
            if Counter(a["el"] for a in mol)==Counter(C=18,N=6):
                refs.append(mol)
    if not refs:
        raise ValueError("No complete 18 C, 6 N TPT residue or connected component")
    return host,refs


def compare(model,refs,li):
    # Try a coherent space-group operation and lattice shift for each entire
    # reference molecule. The three pyridyl arms may be permuted.
    cell=np.array(model["cell"]["a"]).reshape((3,3))
    ref=np.array([[a["p"] for a in group] for group in refs])
    typ=np.array([[a["el"] for a in group] for group in refs])
    centers=ref.mean(axis=1)
    predicted=np.array([[a["frac"] for a in l["atoms"]] for l in li])
    elements=np.array([[a["element"] for a in l["atoms"]] for l in li])
    diff=np.full((len(ref),len(predicted),24),np.inf)
    if not li:
        return diff,np.array([]),np.array([])
    vec=np.array(list(product([-1,0,1],repeat=3)))
    for op in model["ops"]:
        r=np.array(op["r"]).reshape(3,3)
        a=centers@r+op["t"]
        for i,c in enumerate(a):
            for j,q in enumerate(predicted):
                shift=q.mean(axis=0)-c
                steps=vec+np.round(shift)
                norm=np.linalg.norm((shift-steps)@cell,axis=-1)
                k=norm.argmin()
                if norm[k]>min(3.,np.linalg.norm(diff[i,j])/np.sqrt(24)):continue
                target=ref[i]@r+op["t"]+steps[k]
                costs=cdist(target@cell,q@cell,"sqeuclidean")
                costs[typ[i,:,None]!=elements[j,None,:]]=1e5
                distances=np.sqrt(costs[linear_sum_assignment(costs)])
                if distances@distances < diff[i,j]@diff[i,j]:
                    diff[i,j]=distances
    cost=np.linalg.norm(diff,axis=2)/np.sqrt(24)
    ix,jx=linear_sum_assignment(np.minimum(cost,1e3))
    return diff[ix,jx],ix,jx


def evaluate(binary, f, work, cached=False):
    if cached:
        model=json.loads(f.with_suffix(".json").read_text())
    else:
        target=work/"model.json"
        subprocess.run([str(binary),"convert",str(f),"-o",str(target),"--overwrite"],
                        check=True,cwd=work,stdout=subprocess.DEVNULL)
        model=json.loads(target.read_text())
    host,refs=split_host(model)
    before,added,after=run(binary,host,work,"sponge.analyse","sponge.build_net","sponge.analyse")
    pred=before["ligands"]
    assert all(l["matched"]==0 for l in pred)
    assert added["added"]==len(pred)*24
    assert len(pred)==len(after["ligands"])
    match,_,idx=compare(model,refs,pred)
    if len(match)!=len(refs) or not np.isfinite(match).all():
        raise AssertionError(f"{f.name} unmatched TPT ligands")
    return dict(file=f.name,nodes=len(before["nodes"]),expected=len(refs),predicted=len(pred),
                matched=sum(l["matched"] for l in after["ligands"]),new_atoms=added["added"],
                rms=np.sqrt(np.mean(match**2,axis=-1)).tolist(),
                matched_within_05=(match<.5).sum(axis=-1).tolist(),max=float(match.max()))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("binary",type=Path)
    p.add_argument("directory",type=Path)
    p.add_argument("--cached",action="store_true",help="Use paired .json model files from 'convert'")
    args=p.parse_args()
    rows=[];failed={}
    with tempfile.TemporaryDirectory() as folder:
        base=args.directory.resolve()
        for f in sorted(base.glob("*")):
            if f.suffix.lower() not in (".res",".ins"): continue
            try:
                rows.append(evaluate(args.binary.resolve(), f, Path(folder),args.cached))
            except Exception as err:
                failed[f.name]=str(err)
    if not rows:
        raise RuntimeError(f"No valid host inputs. {failed}")
    rms=[v for r in rows for v in r["rms"]]
    n=sum(r["expected"] for r in rows)
    print(json.dumps(dict(files=len(rows),failures=failed,total=n,
        predictions=sum(r["predicted"] for r in rows),rms=float(np.sqrt(np.mean(np.square(rms)))),
        max_rms=max(rms),under_05=sum(x<.5 for x in rms),
        sites_under_05=sum(sum(r["matched_within_05"]) for r in rows),rows=rows),indent=2))
    if failed: raise SystemExit(1)


if __name__=="__main__":
    main()
