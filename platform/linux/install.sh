#!/usr/bin/env bash
# Optional per-user desktop shortcut for an unpacked portable distribution.
# Leave the unpacked directory in place.
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
test -x "$here/ariadne-studio" && test -f "$here/mark.svg" ||
    { printf '%s\n' 'Run install.sh from the unpacked Linux package.' >&2; exit 2; }
applications="${XDG_DATA_HOME:-$HOME/.local/share}/applications"
mkdir -p "$applications"
# Escape the Desktop Entry string and command layers separately.
python3 - "$here" "$applications/org.ariadne.studio.desktop" <<'PY'
from pathlib import Path
import sys, os, tempfile
root = Path(sys.argv[1])
dest = Path(sys.argv[2])
if any(c in str(root) for c in '\n\r\t'):
    raise SystemExit('Use a directory name with no control characters.')
def escape(s):
    return str(s).replace('\\','\\\\')
def quoted(s):
    raw = ''.join(('\\' if ch in '\\"$`' else '')+ch for ch in str(s))
    return '"' + escape(raw.replace('%','%%')) + '"'
entry = f"""[Desktop Entry]
Version=1.0
Type=Application
Name=Ariadne Studio
Comment=Single-crystal structure refinement
Comment[zh_CN]=单晶结构解析与精修
Exec={quoted(root/'ariadne-studio')} %F
Icon={escape(root/'mark.svg')}
Categories=Education;Science;Chemistry;
Terminal=false
StartupNotify=true
X-Ariadne-Studio-Launcher=1
"""
if dest.exists() and 'X-Ariadne-Studio-Launcher=1' not in dest.read_text(encoding='utf-8'):
    raise SystemExit(f'Preserving existing shortcut {dest}')
with tempfile.NamedTemporaryFile(dir=dest.parent, mode='w', delete=False, encoding='utf-8') as temp:
    temp.write(entry)
os.chmod(temp.name,0o644)
os.replace(temp.name, dest)
print(dest)
PY
