"""Compare reduced metrics for primitive and centred lattices to Gemmi."""
import gemmi as g
import argparse
import json
import os
from pathlib import Path
import random
import subprocess
import tempfile

def cases(seed):
    rng=random.Random(seed)
    for i in range(80):
        p=[rng.uniform(2,43) for _ in range(3)] + [rng.uniform(67,118) for _ in range(3)]
        for symbol in 'PABCFIR':
            yield symbol,p
    for symbol in 'PABCFIR':
        for p in [[6.,6.,6.,90.,90.,90.],[5.1,5.1,14.,90.,90.,120.],
                  [9.,8.,11.,90.,111.,90.],[7.,7.,7.,83.,83.,83.]]:
            yield symbol,p

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--bin",default=os.environ.get("BIN","ariadne-studio"))
    args=p.parse_args()
    examples=list(cases(7919))
    def line(symbol,p):
        return f'ReduceCell({symbol},'+','.join(map(str,p))+')'
    with tempfile.TemporaryDirectory() as d:
        path=Path(d)/"input.oxc"
        path.write_text("\n".join(line(*ex) for ex in examples))
        proc=subprocess.run([args.bin,"run","--json","-s",path],text=True,capture_output=True)
    replies=[json.loads(line)['payload'] for line in proc.stdout.splitlines()]
    if proc.returncode:
        raise RuntimeError((proc.stderr,examples[len(replies)]))
    assert len(replies)==len(examples)
    errors=[]
    worst=0.
    for (symbol,values),out in zip(examples,replies):
        gr=g.GruberVector(g.UnitCell(*values),symbol,False)
        gr.niggli_reduce(epsilon=1e-8,iteration_limit=1000)
        expected=gr.cell_parameters()
        delta=max(abs(x-y) for x,y in zip(out,expected))
        worst=max(delta,worst)
        if delta>1e-6:
            errors.append((symbol,values,out,expected))
    print(g.__version__,"cells",len(examples),"differences",len(errors),"max absolute error",worst)
    if errors:print(json.dumps(errors[:4],indent=2))
    raise SystemExit(int(bool(errors)))
if __name__=='__main__':main()
