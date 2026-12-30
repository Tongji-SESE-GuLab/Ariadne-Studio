"""Export NIST tabulated total mass attenuation coefficients (cm²/g).
The two entries at an absorption edge are kept distinct; energies in MeV.
Source: Hubbell & Seltzer, NIST SRD 126, tabulated in cctbx.eltbx.
"""
import json
from pathlib import Path
from cctbx.eltbx import attenuation_coefficient as nist

table = {}
for el in nist.nist_elements().symbol_list()[:92]:
    coef = nist.get_table(el)
    table[el] = [[coef.energy(i), coef.mu_rho(i)] for i in range(coef.size())]
out = Path(__file__).resolve().parent.parent / 'assets' / 'attenuation.json'
out.write_text(json.dumps(table, separators=(',', ':')) + '\n')
print(len(table), list(table)[:2], list(table)[-2:])
