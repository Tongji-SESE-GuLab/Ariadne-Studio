"""Example studio.engine/1 plugin. Distribution of unmerged I / sigma(I)."""
import json
import os
from pathlib import Path
import statistics


def analyze(req):
    if req["schema"] != "studio.engine/1" or req["action"] != "strength":
        raise ValueError("Expected studio.engine/1 strength")
    if not req["data"]:
        raise ValueError("Attach observations first")
    limit = req["options"]["cutoff"]
    rows = req["data"]["rows"]
    omitted = set(map(tuple, req["model"]["omit"]))
    eligible = [r for r in rows if r["sig"] > 0 and r["batch"] >= 0 and
                not r["excluded"] and tuple(r["h"]) not in omitted]
    if not eligible:
        raise ValueError("No active observations with a positive standard uncertainty")
    values = [r["i"]/r["sig"] for r in eligible]
    strong = sum(x > limit for x in values)
    name = "strength.csv"
    with Path(name).open("x", encoding="utf-8") as f:
        print("h,k,l,I_over_sigma", file=f)
        for r, v in zip(eligible, values):
            print(*r["h"], v, sep=",", file=f)
    return {"schema": req["schema"], "ok": True, "observations": len(values),
            "cutoff": limit, "above": strong, "fraction": strong / len(values),
            "median": statistics.median(values), "mean": statistics.mean(values)}


if __name__ == "__main__":
    try:
        response = analyze(json.loads(Path(os.environ["ARIADNE_REQUEST"]).read_text(encoding="utf-8")))
    except Exception as exc:
        response = {"ok": False, "error": str(exc)}
    Path(os.environ["ARIADNE_RESPONSE"]).write_text(json.dumps(response, allow_nan=False), encoding="utf-8")
