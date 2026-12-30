#!/usr/bin/env python3
"""Create a standalone desktop archive or the redistributable source tree.

Every input comes from an explicit project tree. Per-user engines, open
projects, run history and validation work directories stay outside the kit.
"""
import argparse
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
import tarfile
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parents[1]
VERSION = re.search(r'(?m)^version = "([^"]+)"', (ROOT / 'Cargo.toml').read_text(encoding='utf-8'))[1]
SHARED = ['docs', 'licenses', 'examples', 'sdk', 'README.md', 'assets/commands.tsv',
          'assets/command-queries.tsv', 'tools/link_pro.py']
SOURCE = ['Cargo.toml', 'Cargo.lock', 'build.rs', 'src', 'ui', 'tests', 'tools',
          'platform', 'assets', 'sdk', 'examples', 'licenses', 'docs', 'README.md', '.gitignore', '.gitattributes']


def copy(root, inputs):
    for item in inputs:
        src = ROOT / item
        if not src.exists():
            raise FileNotFoundError(src)
        for file in sorted(src.rglob('*')) if src.is_dir() else [src]:
            rel = file.relative_to(ROOT)
            if file.is_symlink():
                raise ValueError(f"Symlink in package inputs: {rel}")
            if not file.is_file() or '__pycache__' in rel.parts or file.suffix in ('.pyc', '.log', '.tmp'):
                continue
            if file.name not in ('.gitignore', '.gitattributes') and any(p.startswith('.') for p in rel.parts):
                continue
            dest = root / rel
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(file, dest)


def target_name(kind):
    if kind == 'src':
        return 'src'
    target = {'Darwin': 'macos', 'Windows': 'windows', 'Linux': 'linux'}.get(platform.system())
    if target != kind:
        raise ValueError(f"Run the {kind} build on the target OS")
    arch = {'AMD64': 'x86_64', 'aarch64': 'arm64', 'ARM64': 'arm64'}.get(platform.machine(), platform.machine())
    return f'{kind}-{arch}'


def prepare(kind, binary, root):
    if kind == 'src':
        copy(root, SOURCE)
        return
    copy(root, SHARED)
    if kind == 'macos':
        app = ROOT / 'dist' / 'Ariadne Studio.app'
        if not (app / 'Contents/MacOS/ariadne-studio').is_file():
            raise FileNotFoundError('Run python3 platform/macos/bundle.py first')
        shutil.copytree(app, root / app.name)
        exe=root / app.name / 'Contents/MacOS/ariadne-studio'
        with (root / 'sdk/openapi.json').open('wb') as output:
            subprocess.run([str(exe),'schema'],cwd=root,check=True,stdout=output)
        return
    if not binary or not binary.is_file():
        raise FileNotFoundError('Supply --binary PATH to the native release executable')
    exe = root / ('ariadne-studio.exe' if kind == 'windows' else 'ariadne-studio')
    shutil.copy2(binary, exe)
    if kind == 'windows':
        cmd = (ROOT / 'platform/windows/Studio.cmd').read_text(encoding='ascii')
        (root / 'Studio.cmd').write_bytes(cmd.replace('\n', '\r\n').encode('ascii'))
    else:
        copy(root, ['tools/build_pro_linux_kernel.py'])
        shutil.copy2(ROOT / 'platform/linux/install.sh', root)
        shutil.copy2(ROOT / 'ui/mark.svg', root)
        exe.chmod(0o755)
    with (root / 'sdk/openapi.json').open('wb') as output:
        subprocess.run([str(exe), 'schema'], cwd=root, check=True, stdout=output)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('kind', choices=['linux', 'windows', 'macos', 'src'])
    p.add_argument('--out', type=Path, default=ROOT / 'dist')
    p.add_argument('--binary', type=Path)
    opt = p.parse_args()
    name = f'Ariadne-Studio-{VERSION}-{target_name(opt.kind)}'
    output = opt.out.resolve()
    output.mkdir(parents=True, exist_ok=True)
    if any(output.is_relative_to(ROOT / d) for d in SOURCE if (ROOT / d).is_dir()):
        raise ValueError('Place --out outside the source folders')
    with tempfile.TemporaryDirectory(dir=output) as folder:
        root = Path(folder) / name
        root.mkdir()
        prepare(opt.kind, opt.binary, root)
        if opt.kind == 'linux':
            # Do not carry the build user's name and group in the archive.
            def no_owner(info):
                info.uid = info.gid = 0
                info.uname = info.gname = ''
                return info
            archive = root.parent / (name + '.tar.gz')
            with tarfile.open(archive, 'w:gz', compresslevel=6) as out:
                out.add(root, arcname=name, filter=no_owner)
        else:
            archive = root.parent / (name + '.zip')
            with zipfile.ZipFile(archive, 'w', compression=zipfile.ZIP_DEFLATED, compresslevel=7) as out:
                for file in sorted(root.rglob('*')):
                    if file.is_file() and file.name != '.DS_Store':
                        out.write(file, file.relative_to(root.parent).as_posix())
        final = output / archive.name
        os.replace(archive, final)
        print(final)


if __name__ == '__main__':
    main()
