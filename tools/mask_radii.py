"""Extract the cctbx mask-radius table from cctbx/eltbx/van_der_waals_radii.py.
See licenses/cctbx.txt. Read only the literal table, without importing cctbx.
"""
from pathlib import Path
import ast
import sys
import json

tree=ast.parse(Path(sys.argv[1]).read_text())
vdw=next(x for x in tree.body if isinstance(x,ast.ClassDef) and x.name=='vdw')
table=next(ast.literal_eval(x.value) for x in vdw.body if isinstance(x,ast.Assign) and x.targets[0].id=='table')
assert table['C']==1.775 and table['O']==1.45
(Path(__file__).resolve().parents[1]/'assets/mask_radii.json').write_text(json.dumps(table,indent=2)+"\n")
