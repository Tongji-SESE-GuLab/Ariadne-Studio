"""Swap chemically distinct sites in measured-data examples, optionally refining
the incorrect model first. Original positions and ADPs provide the starting point.
The reference and perturbations use the same command. Each seed gets a new run.
"""
from pathlib import Path
import argparse
import os
import random
import subprocess
import json


def measure(path, out, action, cycles=0, seed=215):
    exe = os.environ.get("ARIADNE_STUDIO_BIN", "ariadne-studio")
    row = out/path.stem
    row.mkdir()
    inp = row/"base.json"
    sub = row/"perturbed.json"
    hkls = path.with_suffix(".hkl")
    subprocess.run([exe, "convert", str(path), "-o", str(inp)], stdout=subprocess.PIPE, check=True)
    data = json.loads(inp.read_bytes())
    ids = [i for i, a in enumerate(data["atoms"]) if a["el"] in ("C", "N", "O", "F")
           and a["occ"] > 0.75 and a["part"] == 0]
    random.Random(seed).shuffle(ids)
    used, target = set(), {}
    for i in ids:
        a = data["atoms"][i]
        if i in used:
            continue
        j = next((k for k in ids if k not in used and
                  a["el"] != data["atoms"][k]["el"]), None)
        if j is None:
            break
        used.update([i, j])
        b = data["atoms"][j]
        target[i], target[j] = a["el"], b["el"]
        a["el"], b["el"] = b["el"], a["el"]
        if len(used) >= 4:
            break
    assert used
    sub.write_text(json.dumps(data))
    if cycles:
        fit = row/'fit.json'
        env = dict(os.environ, ARIADNE_STUDIO_HOME=str(row.resolve()/'work'))
        command = [exe, 'run', str(sub), str(hkls), '-c', f'refine rust {cycles}', '--apply', '-o', str(fit)]
        with (row/'fit.log').open('w') as log:
            subprocess.run(command, check=True, stdout=log, env=env)
        # Refinement can drop unassigned difference peaks and reorder riding groups.
        new = json.loads(fit.read_bytes())
        lookup = {(a["label"], a["resi"]): i for i, a in enumerate(new["atoms"])}
        target = {lookup[(data["atoms"][i]["label"], data["atoms"][i]["resi"])]: e for i, e in target.items()}
        sub = fit

    def check(src, act):
        run = subprocess.run([exe, "run", str(src), str(hkls), "-c", act, "--json"],
                             check=True, stdout=subprocess.PIPE)
        result = json.loads(run.stdout)["payload"]
        (row/(src.stem+'-results.json')).write_text(json.dumps(result, ensure_ascii=False, indent=2))
        return result
    original = check(inp, action+' -1')
    result = check(sub, action)
    changes = {x['site']: x['candidate'] for x in result["rows"] if x["change"]}
    good = sum(target.get(i) == e for i, e in changes.items())
    return dict(seed=seed, cycles=cycles, original_sites=len(original['rows']), control_changes=original["suggestions"],
                target=target, suggested=changes, expected=len(target), recovered=good,
                other_changes=len(changes)-good, r1=result['r1_comparison'])


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--seed', type=int, default=215)
    p.add_argument('--cycles', type=int, default=0)
    p.add_argument('--out', required=True, type=Path)
    p.add_argument('--action', choices=['ata', 'fata'], default='fata')
    p.add_argument('cases', nargs='+', type=Path)
    args = p.parse_args()
    args.out.mkdir(parents=True)
    summary = {}
    for path in args.cases:
        try:
            r = measure(path, args.out, args.action, args.cycles, args.seed)
        except Exception as ex:
            r = {'error': str(ex)}
        print(path.stem, r, flush=True)
        summary[path.stem] = r
        (args.out/"results.json").write_text(json.dumps(summary, indent=2))
    assert all('error' not in x for x in summary.values())
