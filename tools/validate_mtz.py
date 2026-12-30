"""Compare MTZ export to direct raw-data symmetry reduction via Gemmi."""
import argparse
import csv
import json
import os
from pathlib import Path
import subprocess
import tempfile
import gemmi
import numpy as np


def run(exe, inp, output):
    subprocess.run([exe, "convert", inp, "-o", output], check=True, capture_output=True)


def inspect(exe, path, root):
    dest=root/(path.stem+".mtz")
    run(exe,path,dest)
    mtz=gemmi.read_mtz_file(str(dest))
    asu=gemmi.ReciprocalAsu(mtz.spacegroup)
    ops=mtz.spacegroup.operations()
    raw=[]
    grouped={}
    cutoff,upper,lower,angle=-np.inf,np.inf,0,180
    omit=set()
    for record in path.read_text().splitlines():
        fields=record.split()
        if not fields:continue
        if fields[0].upper()=="HKLF":break
        if fields[0].upper()=="CELL":
            wave=float(fields[1])
            cell=gemmi.UnitCell(*map(float,fields[2:8]))
        if fields[0].upper()=="SHEL":upper,lower=map(float,fields[1:3])
        if fields[0].upper()=="OMIT":
            if len(fields)==3:cutoff,angle=map(float,fields[1:])
            elif len(fields)==4:omit.add(tuple(map(int,fields[1:])))
    if 0<angle<180:lower=max(lower,wave/(2*np.sin(np.radians(angle/2))))
    for line in path.with_suffix(".hkl").read_text().splitlines():
        if len(line)<28:continue
        h=tuple(int(line[k:k+4])for k in (0,4,8))
        if h==(0,0,0):break
        value,sigma=float(line[12:20]),float(line[20:28])
        if sigma<=0 or value<cutoff*sigma or not lower<=cell.calculate_d(h)<=upper or h in omit:continue
        raw.append((*h,value,sigma))
        rh,sym=asu.to_asu(h,ops)
        plus=sym%2==1 or ops.is_reflection_centric(rh)
        key=tuple(rh)+(plus,)
        sums=grouped.setdefault(key,np.zeros(2))
        sums+=np.array([value,1])/sigma**2
    arr=mtz.array
    maxerr=0
    for row in arr:
        rh=tuple(int(v)for v in row[:3])
        assert asu.is_in(rh)
        for j in range(3,len(row),2):
            if np.isnan(row[j]):continue
            sy,wt=grouped.pop(rh+(j==3,))
            expect=[sy/wt,wt**-.5]
            actual=row[j:j+2]
            err=np.max(np.abs(expect-actual)/(np.abs(expect)+1))
            maxerr=max(maxerr,err)
    assert not grouped,(len(grouped),list(grouped)[:3])
    assert maxerr<1e-6,maxerr
    result=root/(path.stem+".csv")
    subprocess.run([exe,"convert",dest,"-o",result,"--format","reflections"],check=True,capture_output=True)
    got=list(csv.DictReader(result.open()))
    count=int(np.isfinite(arr[:,3::2]).sum())
    assert len(got)==count,(len(got),count)
    unmerged=root/(path.stem+"-all.mtz")
    subprocess.run([exe,"convert",path,"-o",unmerged,"--format","unmerged-mtz"],check=True,capture_output=True)
    all_rows=gemmi.read_mtz_file(str(unmerged))
    assert all_rows.batches and all_rows.switch_to_original_hkl()
    original=np.asarray(raw)
    actual=all_rows.array[:,[0,1,2,5,6]]
    assert (actual[:,:3]==original[:,:3]).all()
    assert np.allclose(actual[:,3:],original[:,3:],rtol=1e-6)
    return dict(group=mtz.spacegroup.xhm(),asu_rows=len(arr),intensities=count,max_error=float(maxerr),observations=len(original))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("paths",type=Path,nargs="+")
    p.add_argument("--bin",default=os.environ.get("BIN","ariadne-studio"))
    args=p.parse_args()
    with tempfile.TemporaryDirectory()as directory:
        for item in args.paths:
            try:
                print(item.stem,json.dumps(inspect(args.bin,item,Path(directory))))
            except subprocess.CalledProcessError as exc:
                print(exc.stderr.decode())
                raise
