"""Generate known occupancies from Gemmi scattering factors without calling Pro to synthesize data."""
import argparse
import csv
import io
import json
import os
from pathlib import Path
import sys
import tempfile
import numpy as np
import gemmi

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"sdk/python"))
from ariadne_studio import Studio

CENTRE = np.array([.473, .553, .517])
AXIS = np.array([.6, .8, 0.])
CELL = np.array([10., 10., 12.])
LAW = np.array([[0,1,0],[1,0,0],[0,0,-1]])
OCC = 0.63
U = 0.05


def case(folder, twinning, p):
    folder.mkdir(parents=True)
    elements = ["Cl","S","C","N","O","F"]
    host = [("Cl",[.05,.13,.18]),("S",[.88,.14,.13]),("C",[.09,.71,.16]),("C",[.69,.95,.81]),
            ("O",[.08,.19,.79]),("N",[.71,.07,.14]),("O",[.91,.53,.08]),("F",[.94,.87,.41])]
    lines = ["TITL Synthetic guest-free host · Gemmi IT92", "CELL 0.71073 10 10 12 90 90 90","LATT -1",
             "SFAC " + " ".join(elements),"UNIT 1 1 2 1 2 1", "FVAR 1"]
    if twinning:
        lines.extend(["TWIN 0 1 0 1 0 0 0 0 -1 2","BASF 0.15"])
    lines.extend("DISP "+e+" 0 0" for e in elements)
    lines.extend(f"{e}{i+1} {elements.index(e)+1} {' '.join(map(str, x))} 11.0 0.024" for i,(e,x) in enumerate(host))
    (folder/"input.res").write_text("\n".join([*lines, "HKLF 4","END",""]), encoding="utf-8")
    hkl = np.indices((19,19,23)).reshape(3,-1).T - [9,9,11]
    r = np.linalg.norm(hkl/CELL,axis=1)
    hkl = hkl[(r >= .08) & (r <= .96)]

    def calculate(h):
        s2 = ((h/CELL)**2).sum(axis=1)/4
        factors = {}
        def atom(el, frac, u):
            if el not in factors:
                it = gemmi.Element(el).it92
                factors[el] = np.array([it.calculate_sf(t) for t in s2])
            return factors[el]*np.exp(2j*np.pi*(h@frac) - 8*np.pi**2*s2*u)
        fc = sum(atom(el, x, .024) for el,x in host)
        guest = atom("N", CENTRE, U)
        for sign,w in ((1,p),(-1,1-p)):
            guest += w*(atom("N",CENTRE - sign*1.128*AXIS/CELL,U) + atom("O",CENTRE + sign*1.184*AXIS/CELL,U))
        return np.abs(fc + OCC*guest)**2
    y = calculate(hkl)
    if twinning:
        y = .76*y + .24*calculate(hkl@LAW.T)
    y *= 1.42
    s = .055 + .004*y
    obs = np.random.default_rng(4721).normal(y,s)
    with (folder/"input.hkl").open("x") as f:
        for (h,k,l),i,d in zip(hkl,obs,s):
            f.write(f"{h:4}{k:4}{l:4}{i:8.2f}{d:8.3f}\n")
        f.write("   0   0   0    0.00    0.00\n")


def validate(folder,twin,auto):
    p=.5 if auto else .79
    case(folder,twin,p)
    options=dict(decision="dual" if auto else "free", samples=360, u_iso=U, limit=2, size=64,draws=500)
    if not auto:
        options["pose"]=dict(centre=CENTRE.tolist(),axis=AXIS.tolist(),u_iso=U)
    with Studio(folder/"input.res",folder/"input.hkl") as c:
        job=c.run("guest",options=options)
        d=job["details"]["guest"]
        a=d["models"][d["selected"]]
        result=a["parameters"]
        roles={}
        for row in csv.DictReader(io.StringIO(c.download("job",id=job["id"],name="split.csv").decode("ascii"))):
            assert roles.setdefault(row["group"],row["role"])==row["role"]
        assert set(roles.values())=={"work","selection","audit"}
        ds = np.array(d["pose"]["centre"])-CENTRE
        error=np.linalg.norm((ds-ds.round())*CELL)
        cosine=abs(np.asarray(d["pose"]["axis"])@AXIS)
        print(json.dumps(dict(mode=d["search"],twin=twin,centre_error_A=error,axis_cos=cosine,
              parameters=result, audit_R1=a["audit"]["R1"],delta=d["audit_selected_minus_empty"],groups=len(roles))))
        assert error<.07 and cosine>.998
        assert abs(result["occupancy"]-OCC)<.02 and abs(result["plus_fraction"]-p)<.025
        assert abs(result["twin_fraction"]-(.24 if twin else 0))<.01
        assert d["audit_selected_minus_empty"]["ci95"][1]<0
        assert len(c.call("preview",id=job["id"])["atoms"])==13
        c.call("apply",id=job["id"])
        c.export(folder/"fitted.cif")
        res=c.export(folder/"fitted.res")
        state=c.load(res)["state"]
        atoms=state["atoms"][-5:]
        assert atoms[0]["label"]=="NG0" and atoms[1]["part"]!=atoms[-1]["part"]
        assert abs(atoms[0]["occ"] - sum(x["occ"] for x in atoms if x["el"]=="O"))<1e-5
        assert all(all(a["fixed"]) for a in atoms)
        assert bool([l for l in state["cards"] if l.startswith("TWIN")])==twin


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--out",type=Path)
    args=cli.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        root=args.out or Path(tmp)
        validate(root/"specified",True,False)
        validate(root/"search",False,True)
