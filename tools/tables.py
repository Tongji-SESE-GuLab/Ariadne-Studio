"""Generate tabulations using the Python binding of Gemmi, used only at development time."""
from pathlib import Path
import json, gemmi as g
root=Path(__file__).resolve().parent.parent/'assets'
groups=[dict(no=a.number,hm=a.hm,xhm=a.xhm(),short=a.short_name(),hall=a.hall,reference=a.is_reference_setting(),system=a.crystal_system_str(),point=a.point_group_hm(),ops=[o.triplet() for o in a.operations()]) for a in g.spacegroup_table()]
elements={}
for n in list(range(1,119))+['D']:
    e=g.Element(n)
    elements[e.name]=dict(z=e.atomic_number,mass=e.weight,metal=e.is_metal,cov=round(e.covalent_r,4),vdw=round(e.vdw_r,4),f=[float('%0.8g'%v) for v in e.it92.get_coefs()] if e.it92 else None)
for name,data in [('groups',groups),('elements',elements)]:
    (root/(name+'.json')).write_text(json.dumps(data,separators=(',',':'))+'\n')
print('Gemmi',g.__version__,len(groups),len(elements))
# Neutral atomic dispersion at common characteristic X-ray wavelengths.
disp={str(w):{g.Element(z).name:[round(t,7) for t in g.cromer_liberman(z,12398.41984332/w)] for z in range(3,93)} for w in [0.56087,0.55941,0.71073,0.70930,1.54184,1.54178,1.54056,1.34139,1.78897,2.2897]}
(root/'dispersion.json').write_text(json.dumps(disp,separators=(',',':'))+'\n')
