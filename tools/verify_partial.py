"""Cross-check partial-twin screening, HKLF 5 and joint fits using the CLI."""
import argparse
import json
from pathlib import Path
import subprocess
import tempfile


def verify(binary, case, engines):
    truth = json.loads((case / "truth.json").read_text())
    def run(*commands, save=None):
        args = [str(binary), "run", str(case/"sample.res"), str(case/"sample.hkl"), "--json"]
        for cmd in commands:
            args.extend(["-c",cmd])
        if save is not None:
            args.extend(["--apply", "-o", str(save)])
        output = subprocess.check_output(args,text=True)
        outcomes = [json.loads(x) for x in output.splitlines()]
        return next(x["details"] for x in outcomes if x.get("action"))

    screen = run("testr -n=8")
    best = screen["laws"][0] if screen["laws"] else None
    report = {"expected":truth, "axes":screen["directions"], "held_out":screen["holdout"],
              "supported":sum(bool(row["positive_holdout"]) for row in screen["laws"]),
              "first":best}
    if truth["fraction"] == 0.:
        assert not best or not best["positive_holdout"]
        return report
    assert best["overlaps"] == truth["overlap"]
    assert best["direction"] == truth["axis"]
    assert best["positive_holdout"]
    assert abs(best["fraction"]-truth["fraction"]) < .002
    transform = " ".join(str(x) for row in best["matrix"] for x in row)
    apply = f"partialtwin {best['fraction']} {transform}"
    report["engines"] = {}
    with tempfile.TemporaryDirectory() as tmp:
        for engine in engines:
            target = Path(tmp)/(engine+".json")
            details = run(apply, "joint-refine "+engine+" 24 -same", save=target)
            model = json.loads(target.read_text())
            assert model["hklf"].startswith("HKLF 5")
            saved = float(next(x for x in model["cards"] if x.startswith("BASF")).split()[1])
            fractions = details["domain_fraction_estimates"]
            su = details["domain_fraction_standard_uncertainties"]
            fraction = fractions[1]
            assert abs(saved - fraction) < 1.e-7
            assert abs(fraction-truth["fraction"]) < 4*su[1]
            assert abs(su[0]-su[1]) < 1.e-12
            assert details["domain_fraction_status"] == ["estimable","estimable"]
            assert details["metrics"]["n_work"] == truth["hkl"]
            assert model["metrics"]["reflections"] == truth["hkl"]
            assert 0 < model["metrics"]["r1"] < 0.03
            assert .8 < model["metrics"]["gof"] < 1.2
            xyz = model["xyz_cov"]
            n = 3*len(model["atoms"])
            assert len(xyz) == n*(n+1)//2
            report["engines"][engine] = {"fraction":fraction, "su":su[1],
                "r1":model["metrics"]["r1"],"wr2":model["metrics"]["wr2"],
                "gof":model["metrics"]["gof"],"n":model["metrics"]["reflections"]}
    return report


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("binary",type=Path)
    cli.add_argument("cases",type=Path,nargs="+")
    cli.add_argument("--engines",nargs="+",default=["ariadne-pro","rust"])
    options=cli.parse_args()
    print(json.dumps([verify(options.binary.resolve(),d,options.engines) for d in options.cases],indent=2))
