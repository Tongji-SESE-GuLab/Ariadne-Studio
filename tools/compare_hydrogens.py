"""Compare alternative hydrogen models against a common H-omit difference map.
Use the same refinement options and reflector list. Input must include H sites.
"""
from pathlib import Path
import argparse
import json
import os
import subprocess

import gemmi
import numpy as np


def calculate(source, output, shelxl):
    output.mkdir()
    env = dict(os.environ, ARIADNE_STUDIO_HOME=str(output.resolve() / "runs"))

    def run(model, *lines, target=None):
        cmd = [env.get("BIN", "ariadne-studio"), "run", model, source.with_suffix(".hkl"),
               "--apply", "--json"]
        for line in lines:
            cmd += ["-c", line]
        if target is not None:
            cmd += ["-o", output / target]
        proc = subprocess.run(cmd, env=env, capture_output=True, text=True)
        if proc.returncode:
            raise RuntimeError(proc.stderr)
        return [json.loads(line) for line in proc.stdout.splitlines()]

    run(source, "delh", "refine rust 8", "map diff 0.12", target="omit.ccp4")
    run(source, target="reference.json")
    run(source, "delh", "refine rust 8", "hadd -map", target="proposed.json")
    m = gemmi.read_ccp4_map(str(output / "omit.ccp4"), setup=True)
    density = m.grid
    sigma = float(np.std(np.asarray(density)))
    result = dict(map_sigma=sigma)
    for key in ["reference", "proposed"]:
        model = output / (key + ".json")
        xyz = json.loads(model.read_text())["atoms"]
        positions = {a["label"]: a["p"] for a in xyz if a["el"] == "H"}
        strength = {k: density.interpolate_value(gemmi.Fractional(*p))/sigma
                    for k,p in positions.items()}
        r = dict(density_sigma=strength, mean_sigma=float(np.mean(list(strength.values()))))
        fixed = run(model,"refine rust 8")[0]
        r["rust"] = fixed["model"]["metrics"]
        if shelxl:
            xl = run(model,"refine shelxl 8",target=key + "-xl.res")[0]
            r["shelxl"] = xl["model"]["metrics"]
        result[key] = r
    text = json.dumps(result, indent=2)
    (output / "compare.json").write_text(text)
    print(text)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("model", type=Path)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--shelxl", action="store_true")
    args = p.parse_args()
    calculate(args.model, args.out, args.shelxl)
