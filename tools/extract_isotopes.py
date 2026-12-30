"""Convert OlexSys xlib/chemdata.cpp into the compact tables used by Rust.

Usage: python3 tools/extract_isotopes.py /path/to/olex2/xlib/chemdata.cpp
Source credit and redistribution terms: licenses/OlexSys.txt.
"""
from pathlib import Path
import re
import json
import sys

source = Path(sys.argv[1]).read_text()
neutron = {}
isotopes = {}
for name, data in re.findall(r'cm_Neutron_Scattering _cm_neutron_(\w+)\(([^)]+)\)', source):
    row = list(map(float, data.split(',')))
    assert len(row) == 3
    neutron[name] = row
for name, body in re.findall(r'cm_Isotope _cm_isotope_(\w+)\[\]\s*=\s*\{(.*?)\}\s*;', source, re.S):
    values = [list(map(float, row.split(',')[:2])) for row in re.findall(r'\{([^}]+)\}', body)]
    assert values and all(mass > 0 and weight >= 0 for mass, weight in values), name
    if abs(sum(p for _, p in values)-1) > .002:
        print('Check relative abundances:', name, values)
    isotopes['Lr' if name == 'Lw' else name] = values
neutron['D'] = neutron['H2']
isotopes['D'] = [[isotopes['H'][1][0], 1.0]]
assert len(neutron) > 320 and len(isotopes) > 100
out = Path(__file__).resolve().parents[1] / 'assets' / 'isotopes.json'
out.write_text(json.dumps(dict(isotopes=isotopes, neutron=neutron), separators=(',', ':'))+'\n')
print(len(isotopes), 'elements and D,', len(neutron), 'neutron scattering entries')
