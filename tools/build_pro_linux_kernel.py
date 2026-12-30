"""Build the optional Linux CPU kernel from the user's own Pro kit."""
import json
import os
from pathlib import Path
import subprocess
import sys
import sysconfig
import tempfile

if not sys.platform.startswith("linux"):
    raise SystemExit("Run in Linux or WSL using the linked interpreter")
root = Path(os.environ.get("ARIADNE_STUDIO_HOME", Path.home()/".ariadne-studio"))/"engines/ariadne-pro"
runtime = json.loads((root/"runtime.json").read_text())
pkg = root/"native/src/ariadne_xtal"
code = pkg/"cpp/intensity_kernel.cpp"
target = pkg/("_intensity_cpp"+sysconfig.get_config_var("EXT_SUFFIX"))
if target.exists() or sys.executable != runtime["interpreter"]:
    raise SystemExit("Choose linked interpreter and a fresh kernel target")
with tempfile.TemporaryDirectory(dir=pkg) as tmp:
    dest = Path(tmp)/target.name
    subprocess.run([os.environ.get("CXX", "c++"), "-std=c++17", "-O3", "-fPIC", "-shared",
                    "-I"+sysconfig.get_path("include"), str(code), "-o", str(dest)],check=True)
    subprocess.run([sys.executable, "-B", "-c",
                    "import sys;sys.path.insert(0,sys.argv[1]);import _intensity_cpp as c;print(c.build_info())",tmp],check=True)
    os.link(dest,target)
    runtime["kernel"]="cpp"
    new=Path(tmp)/"runtime.json"
    new.write_text(json.dumps(runtime,indent=2,ensure_ascii=False))
    new.replace(root/"runtime.json")
