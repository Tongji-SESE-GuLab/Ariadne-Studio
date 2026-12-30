"""Tabulate dispersion vs photon energy using the Cromer–Liberman routine
in Gemmi. Preserve strong structure at absorption edges by bisecting intervals.
Energies are eV. The selected laboratory lines use the direct tabulation.
"""
from pathlib import Path
import json
import math
import gemmi
import random

root=Path(__file__).resolve().parent.parent/'assets'
edges=json.loads((root/'attenuation.json').read_text())
data={}

def grid(z):
    el=gemmi.Element(z).name
    points={2000.,50000.}
    en=2000.
    while en<50000:
        points.add(round(en,5))
        en*=1.025
    for i,(e,coef) in enumerate(edges[el]):
        if 2000<e*1e6<50000 and e==edges[el][i-1][0]:
            points.update(e*1e6+delta for delta in (-2,-.1,0,.1,2))
    def f(e):
        return gemmi.cromer_liberman(z,e)
    def segments(a,b,out):
        x,y=f(a),f(b)
        c=round(.5*(a+b),6)
        err=max(abs(u-.5*(v+w)) for u,v,w in zip(f(c),x,y))
        if b-a>0.015 and err>0.002:
            segments(a,c,out)
            segments(c,b,out)
        elif all(math.isfinite(t) for t in x):
            out.append([a,round(x[0],6),round(x[1],6)])
    out=[]
    points=sorted(points)
    for a,b in zip(points,points[1:]):
        segments(a,b,out)
    out.append([points[-1],*f(points[-1])])
    return el,out

for z in range(3,93):
    el,rows=grid(z)
    data[el]=rows
(root/'dispersion_grid.json').write_text(json.dumps(data,separators=(',',':'),allow_nan=False)+'\n')
print(gemmi.__version__,sum(len(x) for x in data.values()))
