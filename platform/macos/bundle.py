#!/usr/bin/env python3
"""Build the desktop bundle with the system SDK and the checked-in logo."""
from pathlib import Path
import argparse,os,plistlib,re,shutil,subprocess,tempfile

ROOT=Path(__file__).resolve().parents[2]
NAME="Ariadne Studio"
EXE="ariadne-studio"
VERSION=re.search(r'(?m)^version = "([^"]+)"',(ROOT/'Cargo.toml').read_text())[1]

def run(*args):
    subprocess.run([str(a) for a in args],check=True,cwd=ROOT,stdout=subprocess.DEVNULL)

def icon(dest):
    with tempfile.TemporaryDirectory() as d:
        icons=Path(d)/'Studio.iconset'
        icons.mkdir()
        for pixels in [16,32,128,256,512]:
            for scale in (1,2):
                n=pixels*scale
                tag='@2x' if scale==2 else ''
                run('sips','-s','format','png','-z',n,n,'ui/mark.svg','--out',icons/f'icon_{pixels}x{pixels}{tag}.png')
        run('iconutil','-c','icns',icons,'-o',dest)

def bundle(exe,output):
    app=output/(NAME+'.app')
    info={'CFBundleName':NAME,'CFBundleDisplayName':NAME,'CFBundleExecutable':EXE,
          'CFBundleIdentifier':'org.ariadne.studio','CFBundlePackageType':'APPL',
          'CFBundleShortVersionString':VERSION,'CFBundleVersion':VERSION,'CFBundleIconFile':'Studio.icns',
          'LSMinimumSystemVersion':'14.0','NSHighResolutionCapable':True,'NSSupportsAutomaticGraphicsSwitching':True,
          'CFBundleDevelopmentRegion':'zh_CN','CFBundleLocalizations':['zh_CN','en'],
          'NSAppTransportSecurity':{'NSAllowsLocalNetworking':True},
          'CFBundleDocumentTypes':[
            {'CFBundleTypeName':label,'CFBundleTypeExtensions':ext.split(),'CFBundleTypeRole':'Viewer','LSHandlerRank':'Alternate'}
            for label,ext in [('Ariadne Project','ariadne arx'),('Crystallographic data','cif mcif mmcif ins res hkl fcf p4p crs lst mtz sca'),
                             ('Molecular coordinates','pdb xyz mol mol2 sdf')]]}
    output.mkdir(parents=True,exist_ok=True)
    if app.exists():
        old=app/'Contents/Info.plist'
        if not old.is_file() or plistlib.loads(old.read_bytes()).get('CFBundleIdentifier')!=info['CFBundleIdentifier']:
            raise FileExistsError(app)
    contents=app/'Contents'
    resources=contents/'Resources'
    binary=contents/'MacOS'
    binary.mkdir(parents=True,exist_ok=True)
    resources.mkdir(exist_ok=True)
    (contents/'Info.plist').write_bytes(plistlib.dumps(info))
    shutil.copytree(ROOT/'licenses',resources/'licenses',dirs_exist_ok=True)
    if (ROOT/'docs').is_dir():shutil.copytree(ROOT/'docs',resources/'docs',dirs_exist_ok=True)
    if (ROOT/'README.md').is_file():shutil.copyfile(ROOT/'README.md',resources/'README.md')
    icon(resources/'Studio.icns')
    shutil.copy2(exe,binary/(EXE+'.new'))
    os.replace(binary/(EXE+'.new'),binary/EXE)
    print(app)
    return app

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--binary',type=Path,help='Path to a binary built with mac-window')
    p.add_argument('--out',type=Path,default=ROOT/'dist')
    args=p.parse_args()
    if not args.binary:
        os.environ['MACOSX_DEPLOYMENT_TARGET']='14.0'
        run('cargo','build','--locked','--release','--features','mac-window')
        args.binary=Path(os.environ.get('CARGO_TARGET_DIR',ROOT/'target'))/'release'/EXE
    bundle(args.binary,args.out.resolve())
