"""Select the offline Lucide 1.96 SVG subset. Usage: python tools/icons.py lucide-static-1.96.0.tgz"""
from pathlib import Path
import tarfile, sys, json
names = """
atom box boxes move-3d scan rotate-3d scan-line scan-search scan-eye network orbit component
folder-open folder-plus folder chevron-down chevron-up chevron-right chevron-left
undo-2 redo-2 search command save download upload file-up file-down file file-text file-code-2 file-plus-2 files
share-2 layers layers-2 layers-3 panel-right-close panel-right-open expand shrink maximize minimize
chart-scatter chart-no-axes-combined chart-column chart-line activity waves crosshair plus minus plus-circle
sliders-horizontal sliders-vertical settings-2 settings list-checks list-filter list-restart list list-tree table table-2
arrow-left arrow-right arrow-down arrow-up history clock clock-3 timer rotate-cw rotate-ccw
eye eye-off x check circle-check circle-alert triangle-alert circle-help info help-circle asterisk
grid-2x2 grid-3x3 layout-grid columns-2 panel-bottom grip-vertical grip-horizontal fullscreen
ruler triangle axis-3d move-diagonal scale move move-horizontal orbit mouse-pointer-2 mouse-pointer-click
square-dashed-mouse-pointer lasso-select hand grab mouse pointer pointer-off
trash-2 pencil pencil-line edit-3 eraser paintbrush palette pipette inspect focus target
zoom-in zoom-out view shapes type tag tags baseline box-select scan-text
link link-2 unlink split combine merge git-branch git-compare-arrows git-compare diff
play pause square circle-play loader-circle bot workflow binary cpu plug plug-zap blocks
book-open library book flask-conical test-tube-diagonal microscope database calculator
wrench hammer filter funnel check-check copy clipboard clipboard-list keyboard terminal
ellipsis ellipsis-vertical menu more-horizontal eclipse image image-down camera printer
braces code-2 code scroll-text archive package external-link grab plus-square minus-square
shield-check badge-check toggle-left toggle-right square-check circle-dot circle circle-x
replace replace-all sigma chart-spline between-horizontal-start route arrow-up-right arrow-down-to-line
refresh-cw refresh-cw-off arrow-right-left repeat corner-down-left corner-left-up corner-right-down
fullscreen panel-left-close panel-left-open sun moon sun-moon blend droplet sparkle sparkles
wand-sparkles highlighter diamond gem radius triangle-right arrow-up-down arrow-down-up
pin pin-off star bookmark bookmark-check text-search case-sensitive file-clock diff files copy-plus save-all cable logs
""".split()
folder=Path(__file__).resolve().parents[1]/'ui'
with tarfile.open(sys.argv[1]) as f:
    result={}
    for name in sorted(set(names)):
        try:
            svg=f.extractfile('package/icons/'+name+'.svg').read().decode()
        except KeyError:
            print('Missing',name)
            continue
        result[name]=svg[svg.index('>',svg.index('<svg'))+1:svg.index('</svg>')].replace('\n','').strip()
    (folder/'icons.js').write_text('// Lucide icons, ISC. See licenses/lucide.txt\nexport default '+json.dumps(result,separators=(',',':'))+';\n')
    (folder.parent/'licenses/lucide.txt').write_bytes(f.extractfile('package/LICENSE').read())
