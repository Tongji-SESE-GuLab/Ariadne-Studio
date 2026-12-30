import {el,all,esc,fmt,pct,table,btn,download,safeBase} from './common.js';
import {v,vec,quat,xAxis,yAxis,zAxis} from './geometry.js';

const format=x=>Number(x.toPrecision(5)).toString();
const label=h=>'('+h.join(' ').replaceAll('-','−')+')';
export function habitRows(p){
 const f=p.mm_per_unit||1;
 return p.shape.faces.map(x=>({h:x.hkl[0],k:x.hkl[1],l:x.hkl[2],d_A:x.spacing,
   [p.mm_per_unit?'distance_mm':'distance']:f*x.offset,[p.mm_per_unit?'area_mm2':'area']:f*f*x.area,
   area_pct:100*x.area/p.shape.area,nx:x.normal[0],ny:x.normal[1],nz:x.normal[2]}))
}
export function habitView(p){
 const h=p.shape,f=p.mm_per_unit||1,mm=p.mm_per_unit?' mm':'',trans=p.transmission;
 const list=h.faces.map((x,i)=>({attrs:`data-facet="${i}"`,cells:[
   `<button type="button" aria-pressed="false" title="选择晶面 ${label(x.hkl)}">${label(x.hkl)}</button>`,
   fmt(x.spacing,4),format(x.offset*f),format(x.area*f*f),pct(x.area/h.area,1)]}));
 return `<div id="habit">
  <div class="habit-model"><svg xmlns="http://www.w3.org/2000/svg" role="img" tabindex="0" aria-label="晶形，可拖动或按方向键旋转" viewBox="0 0 320 240"></svg>
   <div><button type="button" id="habit-reset">复位</button><button type="button" id="habit-save">SVG</button><button type="button" id="habit-mesh">OBJ</button></div>
  </div><div class="habit-body">
  <div class="habit-summary"><span>表面积 <b>${format(h.area*f*f)}${mm?mm+'²':''}</b></span><span>体积 <b>${format(h.volume*f*f*f)}${mm?mm+'³':''}</b></span>
  ${mm?'':'<small>原始距离单位</small>'}${btn('habit-edit','晶面设置','pencil','text')}</div>
  ${trans?`<p class="msg">估计透射率 ${fmt(trans.value,6)}　μ = ${fmt(trans.mu,4)} mm⁻¹　${trans.samples} 点与半数点之差 ${fmt(trans.delta,6)}</p>`:''}
  <p id="habit-measure" aria-live="polite"></p>
  ${table(['晶面','d / Å','面距'+mm,'面积'+(mm?mm+'²':''),'占比'],list,'left')}
  ${h.inactive.length?`<p class="hint">不构成外表面的晶面　${esc(h.inactive.map(label).join('　'))}</p>`:''}
  </div></div>`
}
export function initHabit(p){
 const faces=p.shape.faces,center=v(p.shape.centroid);
 const radius=faces.reduce((r,item)=>item.vertices.reduce((q,x)=>Math.max(v(x).distanceTo(center),q),r),0);
 const scale=109/radius;
 const root=el('#habit'),svg=el('svg',root);
 const initial=()=>quat().setFromAxisAngle(xAxis,-.37).multiply(quat().setFromAxisAngle(yAxis,-.57));
 let q=initial(),picked=[],active=-1;
 const rows=all('tr[data-facet]',root);
 const light=vec(-.4,.75,.8).normalize();
 const project=x=>v(x).sub(center).applyQuaternion(q).multiplyScalar(scale);
 const coords=x=>[fmt(160+x.x,3),fmt(119-x.y,3)];
 function paint(){
    let polys='',labels='';
    faces.forEach((f,i)=>{
      const n=v(f.normal).applyQuaternion(q);if(n.z<1e-7)return;
      const projected=f.vertices.map(project);
      const points=projected.map(x=>coords(x).join(',')).join(' ');
      const tint=Math.round(74+14*light.dot(n)),selected=picked.includes(i);
      const color=active===i?'#c2c9b4':selected?'#86a8a7':`hsl(189,14%,${tint}%)`;
      polys+=`<polygon data-index="${i}" points="${points}" fill="${color}" stroke="#566e71" stroke-width="1" stroke-linejoin="round"><title>${label(f.hkl)}</title></polygon>`;
      const mid=project(f.center),width=3.7*label(f.hkl).length+2;
      // Keep each text box within the projected convex facet.
      const fits=projected.every((u,j)=>{
        const v=projected[(j+1)%projected.length],dx=v.x-u.x,dy=v.y-u.y;
        return dx*(mid.y-u.y)-dy*(mid.x-u.x)>Math.abs(dx)*8+Math.abs(dy)*width
      });
      if(fits){
        const [x,y]=coords(mid);
        labels+=`<text x="${x}" y="${y}" dy="4" fill="#263639" font-family="monospace" font-size="12" text-anchor="middle" pointer-events="none">${label(f.hkl)}</text>`
      }
    });
    svg.innerHTML=polys+labels
 }
 function update(){
    rows.forEach((r,i)=>{r.classList.toggle('picked',picked.includes(i));el('button',r).setAttribute('aria-pressed',String(picked.includes(i)))});
    const chosen=picked.map(i=>faces[i]);let text='拖动旋转，选择两个晶面测量夹角';
    if(chosen.length===1)text=label(chosen[0].hkl)+'　再选择一个晶面';
    if(chosen.length===2){
      const angle=v(chosen[0].normal).angleTo(v(chosen[1].normal))*180/Math.PI;
      text=chosen.map(f=>label(f.hkl)).join(' · ')+`　法向 ${fmt(angle,3)}°　平面 ${fmt(Math.min(angle,180-angle),3)}°`;
    }
    el('#habit-measure').textContent=text;paint()
 }
 const choose=i=>{picked=picked.includes(i)?picked.filter(n=>n!==i):[...picked.slice(-1),i];active=-1;update()};
 rows.forEach((row,i)=>{
   row.onpointerenter=()=>{active=i;paint()};
   row.onpointerleave=()=>{active=-1;paint()};
   row.onclick=()=>{
     const normal=v(faces[i].normal).applyQuaternion(q);
     if(normal.z<.25)q.premultiply(quat().setFromUnitVectors(normal,zAxis));
     choose(i)
   }
 });
 const turn=(x,y)=>{
   q.premultiply(quat().setFromAxisAngle(yAxis,x)).premultiply(quat().setFromAxisAngle(xAxis,y)).normalize();paint()
 };
 svg.onpointerdown=e=>{
   e.preventDefault();svg.setPointerCapture(e.pointerId);
   const at=e.target.closest('polygon')?.dataset.index;
   let x=e.clientX,y=e.clientY,drag=false;
   svg.onpointermove=t=>{
     const a=t.clientX-x,b=t.clientY-y;
     if(!drag&&Math.hypot(a,b)<3)return;
     drag=true;turn(a*.012,b*.012);x=t.clientX;y=t.clientY
   };
   svg.onpointerup=()=>{svg.onpointermove=null;if(!drag&&at!=null)choose(Number(at))};
   svg.onpointercancel=()=>{svg.onpointermove=null}
 };
 svg.onkeydown=e=>{
   const delta={ArrowLeft:[-.12,0],ArrowRight:[.12,0],ArrowUp:[0,-.12],ArrowDown:[0,.12]}[e.key];
   if(delta){e.preventDefault();e.stopPropagation();turn(...delta)}
 };
 el('#habit-reset').onclick=()=>{q=initial();picked=[];update()};
 el('#habit-save').onclick=()=>download(svg.outerHTML,safeBase()+'-habit.svg','image/svg+xml');
 el('#habit-mesh').onclick=()=>{
   const factor=p.mm_per_unit||1;
   const out=['# Coordinates in '+(p.mm_per_unit?'mm':'input distance units')],points=new Map();
   for(const f of faces){
     out.push('g hkl_'+f.hkl.join('_'));
     const ids=f.vertices.map(x=>{
       const key=x.map(c=>Math.round(c*1e8/radius)).join('/');
       if(!points.has(key)){points.set(key,1+points.size);out.push('v '+x.map(v=>v*factor).join(' '))}
       return points.get(key)
     });
     out.push('f '+ids.join(' '))
   }
   download(out.join('\n')+'\n',safeBase()+'-habit.obj','text/plain')
 };
 update()
}
