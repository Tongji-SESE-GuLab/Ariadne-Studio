"""Exercise two live Ariadne Pro jobs through the public SDK and validate their records."""
import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "sdk/python"))
from ariadne_studio import Studio, StudioError

DATA = [ROOT / "examples" / ("Co110." + ext) for ext in ("res", "hkl")]


def until(app, job, expect, limit=90):
    end = time.monotonic() + limit
    while time.monotonic() < end:
        info = app.progress(job["id"])
        if expect(info):
            return info
        assert info["status"] in ("running", "cancelling"), info
        time.sleep(0.04)
    raise TimeoutError(job["id"])


def main():
    with Studio(*DATA) as app:
        old = app.guard()
        params = {"cycles": 8, "parameters": {"jacobian": "finite_difference"}}
        long = app.run("refine", engine="ariadne-pro", wait=False, options=params)
        one = until(app, long, lambda j: "progress" in j)
        assert one["progress"]["provisional"] and one["progress"]["latest"]["wr2"] > 0
        app.command("SetOlex2RefinementListener(off)")
        assert app.progress(long["id"])["listening"] is False
        assert "progress" not in app.call("job", id=long["id"])
        assert app.guard() == old
        app.load(*DATA)
        other = app.guard()
        assert old["project"] != other["project"]
        assert app.command("SetOlex2RefinementListener()")["payload"] is True
        assert "progress" not in app.call("jobs")[0]
        assert not app.command("停止精修").get("payload")
        assert app.progress(long["id"])["status"] == "running"
        # Asking the active document to wait for a different document's job
        # must fail, even if the two source files have the same base name.
        try:
            app.command("waitfor " + long["id"])
            raise AssertionError("cross-document wait")
        except StudioError:
            pass
        second = app.run("refine", engine="ariadne-pro", wait=False, options=params)
        two = until(app, second, lambda j: "progress" in j)
        assert two["project"] == other["project"]
        assert app.command("停止精修")["payload"]["id"] == second["id"]
        until(app, second, lambda j: j["status"] == "cancelled")
        assert app.guard() == other
        app.call("switch", id=old["project"])
        assert app.guard() == old
        app.command("SetOlex2RefinementListener(on)")
        assert app.progress(long["id"])["progress"]["latest"]["wr2"] > 0
        app.call("cancel")
        until(app, long, lambda j: j["status"] == "cancelled")
        print("Active project isolated, both originals unchanged, listener restored", flush=True)

        steps = []
        job = app.run("refine", engine="ariadne-pro", options={"cycles": 8}, on_progress=steps.append)
        assert job["status"] == "succeeded"
        assert app.command("waitfor refine")["payload"]["id"] == job["id"]
        assert app.guard() == old
        trace = job["model"]["metrics"]["trace"]["rows"]
        events = [json.loads(line) for line in app.download("job", id=job["id"], name="progress.jsonl").splitlines()]
        assert len(events) == len(trace)
        key = lambda x: (x["cycle"], x["stage"], x["step"])
        assert steps and len(set(map(key, steps))) == len(steps)
        assert list(map(key, steps)) == list(map(key, trace[:len(steps)]))
        for p, row in zip(events, trace):
            for field in ("r1_gt", "r1_all", "wr2", "gof"):
                assert abs(row[field] - p[field]) < 1e-9, (row, p)
        print("Progress callbacks", len(steps), "accepted records", len(trace), "final wR2", trace[-1]["wr2"])


if __name__ == "__main__":
    main()
