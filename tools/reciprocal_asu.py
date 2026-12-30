"""Export the Gemmi reciprocal reference-setting ASU choices and validate hand and basis."""
import itertools
import json
from pathlib import Path
import gemmi
import numpy as np

def check(i, h, k, l):
    return ((h >= 0 and k > 0) or (h == 0 and k == 0 and l >= 0),
            h >= 0 and ((l >= h and k > h) or (l == h and k == h)),
            h >= 0 and k >= 0 and l >= 0,
            h >= k and k >= 0 and (h > k or l >= 0),
            h >= k and k >= 0 and (k > 0 or l >= 0),
            h >= k and k >= 0 and l >= 0,
            k >= 0 and (l > 0 or (l == 0 and h >= 0)),
            k >= l and l >= h and h >= 0,
            l > 0 or (l == 0 and (h > 0 or (h == 0 and k >= 0))),
            l >= 0 and ((h >= 0 and k > 0) or (h == 0 and k == 0)))[i]


rules = sorted(set(gemmi.ReciprocalAsu(s).condition_str() for s in gemmi.spacegroup_table()))
groups = {}
test = list(itertools.product(range(-2, 3), repeat=3))
for g in gemmi.spacegroup_table():
    asu = gemmi.ReciprocalAsu(g)
    idx = rules.index(asu.condition_str())
    for b in [g.basisop, g.basisop.inverse()]:
        matrix = np.array(b.rot, dtype=int).T
        if all(bool(asu.is_in(h)) == check(idx, *v) for h, v in zip(test, np.asarray(test) @ matrix.T)):
            groups[g.xhm()] = [idx, matrix.tolist()]
            break
    else:
        raise ValueError(g.xhm())
file = Path(__file__).resolve().parent.parent/'assets'/'asu.json'
file.write_text(json.dumps(groups,separators=(',',':'))+'\n')
print(len(groups), 'settings,',len(test)*len(groups),'checks',gemmi.__version__)
