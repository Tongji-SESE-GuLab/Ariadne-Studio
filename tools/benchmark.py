"""Evaluate end-to-end structure solution on paired SHELX/HKL data.

The CLI is run in a fresh workspace with a site-free instruction file.
Only after the result has been saved are its coordinates matched to reference.
Requires the local Studio executable, Gemmi, NumPy and SciPy.
"""
import argparse
import json
import os
import platform
import subprocess
from pathlib import Path

from check_sites import evaluate, load


def run_one(path, root, engine):
    folder = root / path.stem
    folder.mkdir()
    valid = {"CELL", "ZERR", "LATT", "SYMM", "SFAC", "UNIT"}
    header = ["TITL unknown"]
    for line in path.read_text(errors="replace").splitlines():
        fields = line.split()
        if fields and fields[0].upper() in valid:
            header.append(line)
        if fields and fields[0].upper() == "UNIT":
            break
    source = folder / "input.ins"
    source.write_text("\n".join(header+["HKLF 4", "END", ""]))
    observations = path.with_suffix(".hkl")
    result = folder / "candidate.cif"
    env = dict(os.environ, ARIADNE_STUDIO_HOME=str(folder / "work"))
    # Keep each benchmark private, but use the registered local interpreter.
    runtime = Path(os.environ.get("ARIADNE_STUDIO_HOME", Path.home()/".ariadne-studio"))/"engines/ariadne-pro"
    if not (runtime/"runtime.json").is_file():
        runtime = Path.home()/".ariadne-studio/engines/ariadne-pro"
    if engine == "ariadne-pro" and (runtime/"runtime.json").is_file():
        env.setdefault("ARIADNE_PRO_HOME", str(runtime))
        env.setdefault("ARIADNE_PRO_PYTHON", json.loads((runtime/"runtime.json").read_text())["interpreter"])
    proc = subprocess.run([os.environ["BIN"], "run", source, observations,
                           "-c", "autosolve "+engine, "--json", "--apply", "-o", result],
                          env=env, capture_output=True, text=True)
    if proc.returncode:
        return {"error": proc.stderr[-800:]}
    job = json.loads(proc.stdout.splitlines()[0])
    details = job["details"]
    brief = dict(elapsed_s=job["elapsed"], engine=engine, model=job["model"], notes=job["notes"],
                 selected=details.get("selected_candidate"), stages=details.get("stages"),
                 phase=details.get("phase_search"), audit=details.get("audit"),
                 chosen=details.get("chosen_engine", engine), comparison=details.get("comparison"),
                 full_rank=details.get("metrics",{}).get("identifiable"))
    reference = load(path)
    if len(reference.sites):
        brief["matching"] = evaluate(reference, load(result))
    return brief


def main():
    p = argparse.ArgumentParser()
    p.add_argument("inputs", nargs="+", type=Path)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--engine", default="rust")
    p.add_argument("--bin", default=os.environ.get("BIN", "ariadne-studio"))
    args = p.parse_args()
    args.out.mkdir(parents=True)
    os.environ["BIN"] = args.bin
    system = f"{platform.system()} {platform.machine()}"
    results = {}
    for path in args.inputs:
        try:
            item = run_one(path, args.out, args.engine)
        except Exception as exc:
            item = {"error": str(exc)}
        results[path.stem] = item
        match = item.get("matching", {})
        print(path.stem, item.get("model", {}).get("metrics", {}).get("r1"),
              match.get("within_0_2_A_and_type"), "/", match.get("reference"),
              "elapsed", round(item.get("elapsed_s", 0), 3), item.get("error", ""), flush=True)
        data = {"system": system, "samples": results}
        (args.out / "results.json").write_text(json.dumps(data, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
