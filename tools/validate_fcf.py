"""Compare three FCF list types to a separately installed Olex2 console.

Run in a fresh output directory with copies from --samples. Co110, sucrose,
183, water, ZP2, thpp and ZZULI2 refer to their original Olex2 sample files.
"""
from pathlib import Path
from argparse import ArgumentParser
import json
import os
import shutil
import subprocess
import gemmi
import numpy as np


def read(path):
    b = gemmi.cif.read_file(str(path)).sole_block()
    table = b.find_loop('_refln_index_h').get_loop()
    data = np.array(table.values).reshape(-1, table.width())[:, :7].astype(float)
    return [gemmi.Op(gemmi.cif.as_string(s)) for s in b.find_values('_space_group_symop_operation_xyz')], data


def compare(folder, n):
    ops, left = read(folder/f'o{n}.fcf')
    _, right = read(folder/f's{n}.fcf')
    cols = {3: ['Fo','sigma','A','B'], 4: ['Fc2','Fo2','sigma','weight'],
            6: ['Fo2','sigma','Fc','phase_deg']}[n]
    r = {tuple(t[:3]): t[3:] for t in right}
    pairs = []
    missing = []
    # F(R^T h) = exp(-2pi i h.t) F(h). Convert each model value back
    # to the reference representative of the reciprocal-space orbit.
    for t in left:
        index = t[:3].astype(int).tolist()
        for op in ops:
            key = tuple(op.apply_to_hkl(index))
            if key in r:
                other = r.pop(key).copy()
                shift = -op.phase_shift(index)
                if n == 6:
                    other[3] += np.rad2deg(shift)
                    other[3] = t[6]+((other[3]-t[6]+180) % 360)-180
                if n == 3:
                    z = complex(*other[2:]) * np.exp(1j*shift)
                    other[2:] = z.real,z.imag
                pairs.append(t[3:]-other)
                break
        else:
            missing.append(index)
    delta = np.abs(pairs)
    tol = 5.01e-7 if n==3 else 0.00500001
    return dict(list=n, reference=len(left), studio=len(right), paired=len(pairs),
                missing=len(missing), extra=len(r), max_error=dict(zip(cols,delta.max(0).tolist())),
                outside_print_precision=dict(zip(cols,(delta>tol).sum(0).tolist())))


def run(args, case):
    src = args.samples / case
    d = args.out / src.stem
    d.mkdir(parents=True,exist_ok=True)
    model = 'job'+src.suffix
    if not args.compare:
        if not args.reuse_reference:
            shutil.copyfile(src,d/model)
            shutil.copyfile(src.with_suffix('.hkl'),d/'job.hkl')
            home = args.olex.parent
            env = dict(os.environ, HOME=str(d), OLEX2_DATADIR=str(d))
            if (home/'lib/libpython3.8.dylib').exists():
                env.update(DYLD_LIBRARY_PATH=str(home/'lib'), PYTHONHOME=str(home))
            lines = ['@reap '+model]+[f'fcfcreate {n} o{n}.fcf -scale=external' for n in [3,4,6]]+['quit']
            with (d/'console.log').open('wb') as f:
                subprocess.run([args.olex],input=('\n'.join(lines)+'\n').encode(),stdout=f,stderr=f,
                               env=env,cwd=d,check=True,timeout=90)
        cmd = [args.bin,'run',model,'job.hkl','--overwrite']
        for n in [3,4,6]:
            cmd.extend(['-c',f'fcfcreate {n} s{n}.fcf -scale=external'])
        subprocess.run(cmd,cwd=d,check=True,stdout=subprocess.DEVNULL,timeout=90)
    return dict(name=case,lists=[compare(d,n) for n in [3,4,6]])


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('--bin',type=Path,required=True)
    p.add_argument('--samples',type=Path,required=True)
    p.add_argument('--olex',type=Path)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--reuse-reference',action='store_true')
    p.add_argument('--compare',action='store_true')
    p.add_argument('cases',nargs='*',default=['Co110/Co110.res','sucrose/sucrose.res','water/water.ins',
                     'ZP2/ZP2.ins','ZZULI2/ZZULI2.ins','THPP/thpp.res','183/183.res'])
    args=p.parse_args()
    args.out=args.out.resolve()
    args.bin=args.bin.resolve()
    if args.olex:args.olex=args.olex.resolve()
    out=[]
    for case in args.cases:
        result=run(args,case)
        print(case,[(r['list'],r['paired'],sum(r['outside_print_precision'].values())) for r in result['lists']],flush=True)
        out.append(result)
        (args.out/'comparison.json').write_text(json.dumps(out,indent=2))
    if any(q['missing'] or q['extra'] or any(q['outside_print_precision'].values()) for r in out for q in r['lists']):
        raise SystemExit(1)
