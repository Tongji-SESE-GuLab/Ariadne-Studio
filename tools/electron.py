"""Regenerate the five-term neutral-atom C4322 tables from Gemmi."""
import gemmi
import json
from pathlib import Path
table = {}
for z in [*range(1,119), 'D']:
    e = gemmi.Element(z)
    if e.c4322 is not None:
        table[e.name] = [float(f"{v:.8g}") for v in e.c4322.get_coefs()]
(Path(__file__).resolve().parents[1] / "assets" / "electron.json").write_text(json.dumps(table,separators=(',',':'))+'\n')
print(f"Gemmi {gemmi.__version__}, {len(table)} scattering entries")
