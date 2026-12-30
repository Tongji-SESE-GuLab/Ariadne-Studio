"""Extract the OlexSys Henke grid and Gaussian coefficients.

The inputs are from the OlexSys Development Framework xlib/ sources.
Copyright (c) 2004–2011 O. Dolomanov, OlexSys. See licenses/OlexSys.txt.
Use the local checkout as the sole command-line argument.
"""
from pathlib import Path
import sys
import re
import json

root=Path(__file__).resolve().parents[1] / 'assets'
lib=Path(sys.argv[1])/'xlib'
atoms=json.loads((root/'elements.json').read_bytes())
source=(lib/'chemdata.cpp').read_text()
pattern=r'^static const cm_Gaussians _cm_gaussians_(\w+)\((.*?)\)'
coef={n:[float(x)for x in line.split(',')]for n,line in re.findall(pattern,source,re.M)}
grid={}
for path in sorted((lib/'henke').glob('henke_*.cpp')):
    key=path.stem.split('_')[-1]
    z=atoms[key]['z']
    values=[]
    for e,a,b in re.findall(r'\{\s*([\d.eE+-]+),\s*([\d.eE+-]+),\s*([\d.eE+-]+)\s*\}',path.read_text()):
        values.append([float(e),round(float(a)-z,10),float(b)])
    assert len(values)>300 and values==sorted(values)
    grid[key]=values
print(len(coef),len(grid))
(root/'henke.json').write_text(json.dumps(dict(gaussian=coef,dispersion=grid),separators=(',',':'))+'\n')
