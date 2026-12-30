"""Check an actual Co110 refinement against HKL and the exported LIST 6 amplitudes.
Requires Gemmi, NumPy and SciPy. Run with the Studio binary, plus optional --engine ariadne-pro.
"""
import argparse
from collections import defaultdict
import json
import os
from pathlib import Path
import subprocess
import tempfile
import gemmi
import numpy as np
from scipy.ndimage import maximum_filter

EXAMPLE = Path(__file__).resolve().parents[1] / "examples" / "Co110"


def merge_values(stats):
    groups = defaultdict(list)
    for line in EXAMPLE.with_suffix(".hkl").read_text().splitlines():
        h = tuple(int(line[i:i + 4]) for i in (0, 4, 8))
        if not any(h):
            break
        i, sig = float(line[12:20]), float(line[20:28])
        groups[max(h, tuple(-x for x in h))].append((i, sig))
    dev = meas = pim = den = total = sigmas = 0.
    gt = 0
    cell = gemmi.UnitCell(*map(float, next(line for line in EXAMPLE.with_suffix(".res").read_text().splitlines() if line.startswith("CELL ")).split()[2:]))
    resolution = {h:cell.calculate_d(h) for h in groups}
    high = min(resolution.values())
    bins = [dict(unique=0, observed=0, measurements=0, numerator=0., denominator=0., sigma=0., intensity=0., ios=0.) for _ in range(10)]
    residuals = {}
    for h, rows in groups.items():
        shell=bins[min(9, int(10*(high/resolution[h])**3))]
        shell["unique"] += 1
        shell["measurements"] += len(rows)
        i, s = np.asarray(rows).T
        n = len(rows)
        if n > 1:
            diff = abs(i - i.mean()).sum()
            dev += diff
            residuals[h] = diff
            shell["numerator"] += diff
            shell["denominator"] += abs(i).sum()
            meas += diff * np.sqrt(n / (n - 1))
            pim += diff / np.sqrt(n - 1)
            den += abs(i).sum()
        y = np.average(i, weights=1/s**2)
        sigma = 1 / np.sqrt(np.sum(1/s**2))
        total += y
        sigmas += sigma
        gt += int(y > 2 * sigma)
        shell["observed"] += int(y > 2*sigma)
        shell["sigma"] += sigma
        shell["intensity"] += y
        shell["ios"] += y/sigma
    assert len(stats["shells"]) == len(bins)
    for row, b in zip(stats["shells"],bins):
        assert (row["merge_count"],row["unique"],row["unique_gt"]) == (b["measurements"],b["unique"],b["observed"])
        np.testing.assert_allclose([row["r_int"],row["r_sigma"],row["merged_i_sigma"]],
            [b["numerator"]/b["denominator"],b["sigma"]/b["intensity"],b["ios"]/b["unique"]],rtol=1e-12)
    assert len(stats["rint_groups"]) == 12
    for row,h in zip(stats["rint_groups"],sorted(residuals,key=residuals.get,reverse=True)):
        k=tuple(row["hkl"])
        assert max(k,tuple(-x for x in k))==h
        np.testing.assert_allclose(row["share"],residuals[h]/dev,rtol=1e-12)
    return dict(unique=len(groups), measured=sum(map(len,groups.values())), observed=gt,
                r_int=dev/den, r_sigma=sigmas/total, r_meas=meas/den, r_pim=pim/den)


def extremes(file, shape):
    block = gemmi.cif.read_file(str(file)).sole_block()
    cols = [block.find_values('_refln_' + name) for name in
            ('index_h', 'index_k', 'index_l', 'F_squared_meas', 'F_calc', 'phase_calc')]
    h, k, l, fo2, fc, phase = np.array(cols, dtype=float)
    idx = np.array([h,k,l],dtype=int)
    # For this P -1 crystal inversion and Friedel averaging project a complex
    # coefficient onto its real part. The 000 term is absent.
    delta = (np.sqrt(np.maximum(fo2,0)) - fc) * np.cos(np.deg2rad(phase))
    terms = np.zeros(shape)
    terms[tuple(idx)] = delta
    terms[tuple(-idx)] = delta
    cell = gemmi.UnitCell(*(float(block.find_value('_cell_'+tag)) for tag in
                            ('length_a','length_b','length_c','angle_alpha','angle_beta','angle_gamma')))
    rho = np.fft.fftn(terms).real / cell.volume
    result = []
    # Rank the peaks after sub-grid interpolation. Two nearby minima
    # can exchange order when the grid point is displaced from the peak.
    for sign in (-1,1):
        signed = sign*rho
        selected = (maximum_filter(signed, size=3, mode="wrap") == signed) & (signed > rho.std())
        centers = signed[selected]
        values = centers.copy()
        for axis in range(3):
            tril = np.stack([np.roll(signed,j,axis=axis)[selected] for j in (-1,0,1)])
            a,b,c = np.polyfit([-1.,0.,1.],tril,2)
            values -= np.divide(b*b,4*a,out=np.zeros_like(centers),where=a<0.)
        result.append(sign*values.max())
    return dict(residual=result, residual_rms=float(rho.std()))


def diagnostics(job):
    # Independent calculation from parameter increment and the final covariance.
    metrics=job["model"]["metrics"]
    files=Path(job["directory"])
    if job["engine"]=="ariadne-pro":
        r=json.loads((files/"response.json").read_text())
        covariance=np.asarray(r["covariance"])
        valid=np.asarray(r["shift_active_mask"],dtype=bool)
        shifts=np.abs(np.asarray(r["last_parameter_step"]))/np.sqrt(np.diag(covariance))
        largest=np.argmax(np.where(valid,shifts,0))
        assert metrics["shift_parameter"]==r["parameter_names"][largest]
        np.testing.assert_allclose([metrics["shift"],metrics["mean_shift"]],[shifts[largest],shifts[valid].mean()],rtol=1e-12)
        idx=np.flatnonzero(valid)
        scale=np.sqrt(np.diag(covariance)[idx])
        rho=covariance[np.ix_(idx,idx)]/np.outer(scale,scale)
        np.fill_diagonal(rho,0.)
        if abs(rho).max()>0.7:
            np.testing.assert_allclose(abs(metrics["max_correlation"]),abs(rho).max(),rtol=1e-12)
        return dict(parameter=metrics["shift_parameter"],max_shift=metrics["shift"],mean_shift=metrics["mean_shift"])
    obs=np.genfromtxt(files/"intensities.csv",delimiter=",",names=True)
    sel=obs["I_observed"]>2*obs["sigma"]
    weights=obs["weight"][sel]
    ratio=np.sqrt(np.average((obs["I_observed"][sel]-obs["I_calc"][sel])**2,weights=weights)/
                  np.average(obs["I_observed"][sel]**2,weights=weights))
    np.testing.assert_allclose(ratio,metrics["wr2_gt"],rtol=2e-6)
    return dict(wr2_gt=metrics["wr2_gt"])


def main():
    arg=argparse.ArgumentParser(description=__doc__)
    arg.add_argument('binary',type=Path)
    arg.add_argument('--engine',default='rust',choices=['rust','ariadne-pro'])
    args=arg.parse_args()
    with tempfile.TemporaryDirectory() as name:
        fcfile=Path(name)/'fit.fcf'
        cmd=[str(args.binary.resolve()), 'run', str(EXAMPLE.with_suffix('.res')),
             str(EXAMPLE.with_suffix('.hkl')), '-c', 'refine '+args.engine+' 8', '--apply',
             '-c','refstats','-c', 'map diff -result', '-o', str(fcfile), '--json']
        env=dict(os.environ,ARIADNE_STUDIO_HOME=name)
        job, report, grid, _=map(json.loads,subprocess.check_output(cmd,cwd=name,text=True,env=env).splitlines())
        model=job['model']['metrics']
        reference={**merge_values(report["payload"]["stats"]),**extremes(fcfile,grid['payload']['dims'])}
        differences={}
        for key,expected in reference.items():
            actual=model[key]
            differences[key]=float(np.max(np.abs(np.array(actual)-expected)))
            np.testing.assert_allclose(actual,expected,rtol=0,atol=1e-6 if key.startswith('residual') else 1e-11)
        print(json.dumps(dict(engine=job['engine'],shells=10,top_orbits=12,diagnostics=diagnostics(job),reference=reference,absolute_errors=differences),indent=2))


if __name__=='__main__':
    main()
