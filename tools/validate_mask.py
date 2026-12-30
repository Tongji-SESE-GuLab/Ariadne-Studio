"""Reproduce a 2 x acetonitrile omission with independent IT92 observations.
Supply the smtbx masks test file from the cctbx source distribution.
"""
from pathlib import Path
import argparse
import ast
import json
import subprocess
import gemmi
import numpy as np


def calculate(binary, *args, folder):
    proc = subprocess.run([binary, 'run', *args, '--json'], cwd=folder, capture_output=True, text=True)
    if proc.returncode:
        raise RuntimeError(proc.stderr)
    return [json.loads(line) for line in proc.stdout.splitlines() if line.startswith("{")]


def prepare(binary, test, folder):
    tree = ast.parse(test.read_text())
    value = next(t.value.value for t in tree.body if isinstance(t, ast.Assign)
                 and getattr(t.targets[0], "id", "") == "YAKRUY_ins")
    folder.mkdir(parents=True,exist_ok=True)
    # Match Gemmi's neutral atom form factors without anomalous corrections.
    ins = 'TITL YAKRUY\n' + value.replace('HKLF 4', '\n'.join(
        [f"DISP {x} 0 0" for x in ['C','H','N','O']] + ["HKLF 4"]))
    (folder / "full.ins").write_text(ins)
    run = lambda *args: calculate(binary, *args, folder=folder)
    run("full.ins","--overwrite","-o","full.cif")
    run("full.ins","-c","kill C20 C21 N4 H211 H212 H213","-c","fixunit",
        "--overwrite","-o","omit.ins")
    xtal = gemmi.read_small_structure(str(folder/'full.cif'))
    assert xtal.spacegroup_hm == 'P -1'
    hkl = gemmi.make_miller_array(xtal.cell,gemmi.SpaceGroup(xtal.spacegroup_hm),0.5)
    calc = gemmi.StructureFactorCalculatorX(xtal.cell)
    obs = np.array([abs(calc.calculate_sf_from_small_structure(xtal,h.tolist()))**2 for h in hkl])
    # Arbitrary scale cancels between Fo and Fc.
    obs *= 1.63**2
    rng = np.random.default_rng(231028)
    for name, keep in [('complete',np.ones(len(hkl),bool)),
                       ('no001',np.any(hkl!=[0,0,1],axis=1)),
                       ('incomplete',rng.random(len(hkl))<0.95)]:
        with (folder/(name+'.hkl')).open('w') as out:
            for (h,k,l),i in zip(hkl[keep],obs[keep]):
                out.write(f"{h} {k} {l} {i:.9g} 0.05\n")
    rc = run("full.ins","complete.hkl","-c","calcr")[0]['payload']
    print("Full model",rc.get("r1_all"),len(hkl))
    assert rc['r1_all']<0.001


def check(binary,folder,step,cycles,extra):
    cases={}
    full=calculate(binary,"full.ins","-c",f"calcsolv 1.2 {step}",folder=folder)[0]['payload']['info']
    assert full['component_count']==0, full
    for name in ('complete','no001','incomplete'):
        answer=calculate(binary,"omit.ins",name+".hkl","-c","calcr",
            "-c",f"mask 1.2 {step} {cycles} {extra}","-c","ABIN","-c","calcr",folder=folder)
        corr=answer[1]['payload']['info']
        data=corr["integral"]
        cases[name]=dict(electrons=data["electrons"],volume=data['volume'],voids=data['component_count'],
            sites=[{k:x[k] for k in ('volume','electrons','dimension','points','centroid')} for x in data["components"][:8]],
            before=answer[0]['payload']['r1_all'],after=answer[-1]['payload']['r1_all'],
            cycles=corr['iterations'])
    print(json.dumps(cases,indent=2))
    return cases


def verify_engines(binary,folder,step,cycles,programs):
    for engine in programs:
        rows=calculate(binary,"omit.ins","complete.hkl","-c",f"mask 1.2 {step} {cycles}",
                       "-c","ABIN","-c","calcr","-c",f"refine {engine} 10",folder=folder)
        unrefined, task=rows[-2]["payload"],rows[-1]
        metrics=task["model"]["metrics"]
        n=metrics["reflections"]
        assert n==15119 and metrics["r1_all"]<0.006,metrics
        if engine=="ariadne-pro":
            fit=task["details"]
            assert fit["success"]
            assert fit["corrections"]["coverage"]["matched"]==[n]
            assert abs(fit["history"][0]["r1_all"]-unrefined["r1_all"])<1e-7
            assert fit["metrics"]["jacobian_rank"]==metrics["parameters"]
        print(engine,n,metrics["r1_all"],metrics["wr2"])


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument('--bin',type=Path,default=Path("target/release/ariadne-studio"))
    p.add_argument('--test',type=Path)
    p.add_argument('--folder',type=Path,required=True)
    p.add_argument('--step',type=float,default=1/6)
    p.add_argument('--cycles',type=int,default=10)
    p.add_argument('--extra',default="")
    p.add_argument('--verify',action='store_true')
    p.add_argument('--engines',nargs="+",choices=["ariadne-pro","shelxl","rust"],default=[])
    p.add_argument('--only-engines',action='store_true')
    args=p.parse_args()
    binary=args.bin.resolve()
    if args.test:
        prepare(binary,args.test,args.folder)
    verify_engines(binary,args.folder,args.step,args.cycles,args.engines)
    if args.only_engines:
        if not args.engines:
            p.error("--only-engines needs --engines")
        raise SystemExit
    cases=check(binary,args.folder,args.step,args.cycles,args.extra)
    if args.verify:
        for row in cases.values():
            assert row["voids"]==2
            if abs(args.step-1/6)<1e-7:
                assert [q['points'] for q in row['sites']]==[21074,21074]
                assert np.allclose(np.sum([q['centroid'] for q in row['sites']],axis=0),1.,atol=1e-6)
            assert abs(row["electrons"]-44)<1.
            assert row["after"]<0.006
