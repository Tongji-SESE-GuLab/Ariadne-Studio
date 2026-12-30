"""Check the released binary across its public Python, HTTP and MCP interfaces."""
from pathlib import Path
import csv
import io
import json
import os
import shutil
import statistics
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "sdk/python"))
from ariadne_studio import Studio, StudioError

BIN = os.environ.get("ARIADNE_STUDIO_BIN", "ariadne-studio")


def install_example(dir):
    path = dir / "plugins" / "intensity-summary"
    shutil.copytree(ROOT / "sdk/plugins", path)
    spec = path / "manifest.json"
    manifest = json.loads(spec.read_text(encoding="utf-8"))
    manifest["program"] = sys.executable
    spec.write_text(json.dumps(manifest), encoding="utf-8")


def reference():
    ratio = []
    asu = set()
    for line in (ROOT / "examples/Co110.hkl").read_text().splitlines():
        if not line.strip():
            continue
        index = [int(line[k:k+4]) for k in range(0, 12, 4)]
        if not any(index):
            break
        if float(line[20:28]) > 0:
            ratio.append(float(line[12:20])/float(line[20:28]))
            # P -1 has exactly the orbit {h,-h}
            asu.add(min(tuple(index), tuple(-x for x in index)))
    return ratio, len(asu)


def test_plugin(c):
    data, _ = reference()
    j = c.run("strength", engine="intensity-summary", wait=False, **c.guard())
    job = c.wait(j["id"])
    result = job["details"]
    assert result["observations"] == len(data), result
    assert result["above"] == sum(r > 2 for r in data), result
    assert abs(result["median"]-statistics.median(data)) < 1e-7
    raw = c.download("job", id=j["id"], name="strength.csv")
    values = [float(r["I_over_sigma"]) for r in csv.DictReader(io.StringIO(raw.decode()))]
    assert values == data
    print("I/sigma", len(data), result["above"], result["median"])
    for opts in ({"cutoff": -1}, {"cutoff": "bad"}, {"cutoff": 1, "x": True}):
        try:
            c.run("strength", engine="intensity-summary", options=opts)
            raise AssertionError("Expected option validation")
        except StudioError:
            pass


def test_sdk(dir):
    env = dict(os.environ, ARIADNE_STUDIO_HOME=str(dir))
    install_example(dir)
    with Studio(env=env) as local:
        test_plugin(local)
        assert local.call("engines")["default"]["analysis"] == "ariadne-do"
        assert next(x for x in local.call("engines")["engines"] if x["id"] == "ariadne-do")["kind"] == "local"
        assert local.call("summary")["demo"]
        old = local.guard()
        saved = local.refinement_summary(**old)
        assert abs(saved["metrics"]["r_int"] - .0289532291) < 1e-9
        assert saved["metrics"]["residual"] == [-.377,.635]
        fresh = local.refinement_summary(calculate=True, **old)
        assert fresh["metrics"]["residual_sites"][0]["near"]=="CO"
        assert fresh["metrics"]["residual"][1] > .66
        assert local.guard()==old
        script = local.script("# sample\nsel $1 $2\ndist $1 $2", "CO", "N21", **old)
        assert script["preview"]["selection"] == ["CO", "N21"] and old == local.guard()
        report = local.batch(["name CO Co3", "sel Co3"], dry_run=True, **old)
        assert report["preview"]["selection"] == ["Co3"] and old == local.guard()
        local.batch(["name CO Co3", "sel Co3"], **old)
        arc = local.export(dir / "模型.ariadne")
        assert abs(local.query("dist Co3 N21")["value"] - 1.9723) < 0.001
        local.command("undo")
        assert local.guard() != old
        assert "Co3" not in local.call("text", format="res")
        try:
            local.command("kill CO", **old)
            raise AssertionError("Expected revision conflict")
        except StudioError:
            pass
        assert local.load(arc)["state"]["selection"] == [0]
        mtz = local.export(dir / "反射.mtz")
        snapshot = local.guard()
        checked = local.update_parameters(arc, **snapshot)
        assert local.guard() == snapshot
        assert checked["count"] == 49 and checked["maximum"] == 0
        assert checked["evaluation"]["residual"][1] > .66
        assert local.update_parameters(arc, apply=True, **snapshot) == checked
        local.command("undo")
        assert local.download("ariadne").startswith(b"PK")
    proc = subprocess.Popen([BIN, "serve", "--no-open"], stdout=subprocess.PIPE, env=env)
    try:
        url = proc.stdout.readline().decode().strip()
        with Studio(url=url) as a, Studio(url=url) as b:
            assert a.guard() == b.guard()
            a.load(arc)
            version = b.call("changes")
            assert a.call("summary")["selection"] == ["Co3"]
            b.command("sel $N")
            assert a.call("changes")["serial"] > version["serial"]
            assert len(a.call("summary")["selection"]) == 4
            b.load(mtz, mode="attach")
            assert a.call("summary")["reflections"]["rows"] == reference()[1] == 4897
            model = a.run("refine", engine="rust", options={"cycles": 3})
            assert model["model"]["metrics"]["r1"] < 0.05
            b.call("apply", id=model["id"])
            assert a.call("summary")["metrics"]["r1"] < 0.05
            assert b.download("ariadne").startswith(b"PK")
            assert b.download("docx").startswith(b"PK")
            print("Shared project, MTZ, refinement", model["model"]["metrics"]["r1"])
            if shutil.which("node"):
                subprocess.run(["node", str(ROOT / "tools/test_js.mjs")], env=dict(env, STUDIO_TEST_URL=url), check=True)
            assert b.call("shutdown")
        assert proc.wait(timeout=5) == 0
    finally:
        if proc.poll() is None:
            proc.terminate()
            proc.wait(timeout=5)
    init = {"jsonrpc":"2.0","id":1,"method":"initialize","params":{"protocolVersion":"2025-11-25"}}
    ready = {"jsonrpc":"2.0","method":"notifications/initialized"}
    read = {"jsonrpc":"2.0","id":2,"method":"tools/call","params":{"name":"studio_read","arguments":{"paths":[arc.name]}}}
    api = {"jsonrpc":"2.0","id":3,"method":"tools/call","params":{"name":"studio_sites","arguments":{"selector":"Co3"}}}
    msg = "\n".join(json.dumps(x) for x in [init,ready,read,api])+"\n"
    out = subprocess.check_output([BIN, "mcp", "--workspace", str(dir)], env=env, text=True, input=msg)
    rows = [json.loads(x) for x in out.splitlines()]
    assert [x["id"] for x in rows] == [1,2,3]
    assert rows[2]["result"]["structuredContent"]["result"]["rows"][0]["key"] == "Co3"
    print("MCP", rows[0]["result"]["protocolVersion"], "restored Co3")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as d:
        test_sdk(Path(d))
