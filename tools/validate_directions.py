"""Compare signed least-squares directions to an installed smtbx.

Run with an interpreter providing smtbx to write a JSON-lines reference.
Run with --check path/to/ariadne-studio to evaluate a saved reference.
"""

import argparse
import json
import math
import random
import subprocess
import tempfile
from pathlib import Path


def reference(path):
    from cctbx import crystal, xray
    from cctbx.array_family import flex
    from smtbx.refinement import constraints as c
    gen = random.Random(1329)
    cs = crystal.symmetry(unit_cell=(10, 10, 10, 90, 90, 90), space_group_symbol="P 1")
    with Path(path).open("w", encoding="utf8") as output:
        for i in range(200):
            ps = [tuple(round(gen.random(), 6) for _ in range(3)) for j in range(4+i % 6)]
            atoms = [xray.scatterer(label="C"+str(k+1), site=p) for k, p in enumerate(ps)]
            xs = xray.structure(crystal_symmetry=cs, scatterers=flex.xray_scatterer(atoms))
            r = c.ext.reparametrisation(xs.unit_cell())
            sites = tuple(r.add(c.independent_site_parameter, a) for a in xs.scatterers())
            n = c.static_direction.calc_best_plane_normal(xs.unit_cell(), sites)
            d = c.static_direction.calc_best_line(xs.unit_cell(), sites)
            print(json.dumps((ps, tuple(n), tuple(d))), file=output)


def evaluate(binary, reference_file):
    errors = {"normal": [], "vector": []}
    records = [json.loads(line) for line in Path(reference_file).read_text().splitlines() if line.strip()]
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder)/"axis.ins"
        for start in range(0, len(records), 20):
            block = records[start:start+20]
            lines = ["TITL axis", "CELL 0.71 10 10 10 90 90 90", "LATT -1", "SFAC C", "UNIT 1", "FVAR 1"]
            commands = []
            at = 1
            for points, _, _ in block:
                names = []
                for p in points:
                    names.append("C"+str(at))
                    at += 1
                    lines.append(f"{names[-1]} 1 {p[0]} {p[1]} {p[2]} 11 0.04")
                for mode, site in zip(errors, names[1:3]):
                    commands += ["-c", f"radp {names[0]} {site} @{mode} {' '.join(names)} @angles 120"]
            path.write_text("\n".join(lines+["HKLF 4", "END", ""]))
            res = subprocess.check_output([binary, "run", path, *commands, "-c", "xf.rm.GetCR()", "--json"], text=True)
            rows = json.loads(res.splitlines()[-1])["payload"]
            assert len(rows) == 2*len(block)
            for i, (_, n, d) in enumerate(block):
                for j, (mode, expected) in enumerate(zip(errors, (n, d))):
                    errors[mode].append(math.dist(rows[2*i+j]["axis"], expected))
    for mode, values in errors.items():
        print(mode, len(values), "max deviation", max(values), "reversed", sum(e > 1 for e in values))
    assert all(max(values) < 1.e-8 for values in errors.values())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference_file")
    parser.add_argument("--check")
    args = parser.parse_args()
    if args.check:
        evaluate(args.check, args.reference_file)
    else:
        reference(args.reference_file)
