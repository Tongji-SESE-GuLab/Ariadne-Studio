"""Prepare a per-user Ariadne Pro runtime from an existing local kit, offline."""
import argparse
import json
import os
from pathlib import Path, PurePosixPath
import shutil
import subprocess
import sys
import tempfile
import zipfile


def install(args):
    destination = args.home.expanduser().absolute() / "engines" / "ariadne-pro"
    if destination.exists():
        raise FileExistsError(f"Existing installation preserved at {destination}. To install a separate build set --home DIR")
    destination.parent.mkdir(parents=True, exist_ok=True)
    interpreter = args.interpreter.expanduser().absolute()
    if not interpreter.is_file():
        raise FileNotFoundError(interpreter)
    with tempfile.TemporaryDirectory(dir=destination.parent) as d:
        stage = Path(d) / "pro"
        source = stage / "native" / "src" / "ariadne_xtal"
        source.mkdir(parents=True)
        with zipfile.ZipFile(args.zip) as z:
            roots = [p[:-len("__init__.py")] for p in z.namelist() if p.endswith("/ariadne_xtal/__init__.py")]
            if len(roots) != 1:
                raise ValueError("Expected exactly one native Ariadne Pro package in the supplied kit")
            root = roots[0]
            for p in z.infolist():
                if p.is_dir():
                    continue
                name = PurePosixPath(p.filename)
                if "\\" in p.filename or any(q in ("..", ".") or ":" in q for q in name.parts) or name.is_absolute():
                    raise ValueError("Invalid kit path")
                if p.filename.startswith(root):
                    local = p.filename[len(root):]
                    native = ((sys.platform == "darwin" and local.endswith("darwin.so"))
                              or (os.name == "nt" and local.endswith(".pyd"))
                              or (sys.platform == "linux" and "linux" in local and local.endswith(".so")))
                    if not local.endswith((".py", ".cpp")) and not native:
                        continue
                    target = source / local
                elif name.name in ("LICENSE", "LICENSE-MIT", "NOTICE.md", "LICENSING.md", "requirements.txt"):
                    target = stage / name.name
                elif "licenses" in name.parts:
                    target = stage / "licenses" / name.name
                else:
                    continue
                target.parent.mkdir(parents=True, exist_ok=True)
                with z.open(p) as src, target.open("xb") as out:
                    shutil.copyfileobj(src, out)
        # Import exactly the package that the bridge will see, including through
        # the macOS shell launcher, which constructs its own Python environment.
        cmd = [str(interpreter)] + (["python"] if interpreter.name == "ariadne-pro-env" else [])
        check = """
import sys, json, pathlib
sys.path.insert(0,sys.argv[1])
import ariadne_xtal as package
from ariadne_xtal import refinement, model, kernels
from importlib.util import find_spec
assert pathlib.Path(package.__file__).is_relative_to(sys.argv[1])
print(json.dumps(dict(api=package.__version__,kernel=kernels.resolve_backend(),
    modules=[m for m in ('twin_assignment','guest','guest_search','pixel_profiles','count_refinement')
             if find_spec('ariadne_xtal.'+m) is not None])))
"""
        result = subprocess.check_output([*cmd, "-B", "-c", check, str(source.parent)], text=True, timeout=60)
        info = dict(kit=args.zip.name, interpreter=str(interpreter), **json.loads(result))
        (stage / "runtime.json").write_text(json.dumps(info, ensure_ascii=False, indent=2), encoding="utf-8")
        stage.rename(destination)
    print(json.dumps(dict(directory=str(destination), **info), ensure_ascii=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("zip", type=Path, help="Ariadne Pro agent or Twins ZIP")
    parser.add_argument("--interpreter", type=Path, default=Path(sys.executable),
                        help="Python with Pro dependencies or ariadne-pro-env")
    parser.add_argument("--home", type=Path, default=Path(os.environ.get("ARIADNE_STUDIO_HOME", Path.home()/".ariadne-studio")))
    install(parser.parse_args())
