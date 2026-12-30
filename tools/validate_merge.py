"""Compare active HKL populations to paired SHELXL L.S. 0 .ins/.hkl/.lst sets."""
import argparse
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "sdk/python"))
from ariadne_studio import Studio


def test(binary, stem):
    log = stem.with_suffix(".lst").read_text(errors="replace")
    n = int(re.search(r"R1\s*=.*?for all\s+(\d+)\s+data", log).group(1))
    recorded = re.search(r"R\(int\)\s*=\s*(\S+)\s+R\(sigma\)\s*=\s*(\S+)", log)
    with Studio(binary=binary) as app:
        app.load(stem.with_suffix(".ins"), stem.with_suffix(".hkl"))
        state = app.call("state")
        # A raw SHELX file supplied without a listing defaults to inverse
        # variance. Use the same selection and weights as the reference here.
        fit = app.run("refine", engine="rust", options=dict(cycles=0, merge_method="shelx"))
        q = fit["model"]["metrics"]
        result = dict(case=stem.name, cards=[c for c in state["cards"] if c.startswith("MERG")],
                      omit=state["omit"], shelxl=n, rust=q["reflections"])
        if recorded:
            for name, observed in zip(("r_int", "r_sigma"), recorded.groups()):
                result[name] = q[name]
                result["delta_" + name] = q[name] - float(observed)
        return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("binary", type=Path)
    p.add_argument("folder", type=Path)
    args = p.parse_args()
    results = [test(args.binary.resolve(), f) for f in sorted(args.folder.glob("*.lst"))]
    print(json.dumps(results, indent=2))
    assert results
    assert all(t["shelxl"] == t["rust"] for t in results)
    for t in results:
        if "delta_r_int" in t:
            assert max(abs(t["delta_r_int"]), abs(t["delta_r_sigma"])) <= 0.00005001, t
