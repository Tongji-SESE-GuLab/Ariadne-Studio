import * as T from './vendor/three.module.min.js';
import {U,el,esc,fmt,colour,binary,showError,toast} from './common.js';
import {v,vec,quat,yAxis,zAxis,xAxis,key,code,visible,siteStyle,principalAxes,shape,probability,clip,basisMatrix,orientation,autoOrient,polyhedra} from './geometry.js';
import {createInteraction} from './interact.js';
import {paintFlat,paintLabels,paintAxes,ellipse} from './projection.js';

function mesh(geometry,mat,items,group){
 if(!items.length){geometry.dispose();mat.dispose();return null}
 const p=new T.InstancedMesh(geometry,mat,items.length),m=new T.Matrix4();
 for(let i=0;i<items.length;i++){
   const x=items[i];m.compose(x.pos,x.rotation,x.scale);p.setMatrixAt(i,m);p.setColorAt(i,new T.Color(x.color))
 }
 p.instanceMatrix.needsUpdate=true;p.instanceColor.needsUpdate=true;p.frustumCulled=false;group.add(p);return p;
}
const mat=(more={})=>new T.MeshPhongMaterial({specular:0x363938,shininess:35,...more});
function modelMaterial(style,bond=false,extra={}){
 if(style==='flat')return new T.MeshBasicMaterial(extra);
 const [specular,shininess]=style==='gloss'?[0x606060,57]:style==='matte'?[0x191919,10]:[0x373737,32];
 return mat({specular:bond?0x222222:specular,shininess,...extra})
}
// Principal sections are exact zero sets in the unit-sphere frame.
function ringMaterial(finish){
 const m=modelMaterial(finish);
 m.onBeforeCompile=shader=>{
   shader.vertexShader='varying vec3 surfaceU;\n'+shader.vertexShader.replace('#include <begin_vertex>','#include <begin_vertex>\nsurfaceU = position;');
   shader.fragmentShader='varying vec3 surfaceU;\n'+shader.fragmentShader.replace('#include <opaque_fragment>',`
     vec3 d = abs(surfaceU) / max(fwidth(surfaceU),vec3(0.00001));
     float rings = 1.0 - smoothstep(0.0,1.18,min(d.x,min(d.y,d.z)));
     float coverage = 1.0 - smoothstep(0.105,0.32,max(fwidth(surfaceU.x),max(fwidth(surfaceU.y),fwidth(surfaceU.z))));
     outgoingLight *= 1.0 - 0.64*rings*coverage;
     #include <opaque_fragment>`);
 };
 m.customProgramCacheKey=()=>'adp-sections';
 return m
}
function segment(a,b,r,color){
 const h=b.clone().sub(a);
 return {a,b,pos:a.clone().lerp(b,.5),scale:vec(r,h.length(),r),rotation:quat().setFromUnitVectors(yAxis,h.normalize()),radius:r,color}
}
function lineSegments(group,points,c,w=1,dashed=false,opacity=1){
 if(!points.length)return;
 const props={color:c,linewidth:w,transparent:opacity<1,opacity};
 const m=dashed?new T.LineDashedMaterial({...props,dashSize:.16,gapSize:.11}):new T.LineBasicMaterial(props);
 const geo=new T.BufferGeometry().setFromPoints(points);
 const obj=new T.LineSegments(geo,m);if(dashed)obj.computeLineDistances();group.add(obj);
}
function triangles(group,faces,color,opacity=.25){
 if(!faces.length)return;
 const geo=new T.BufferGeometry().setFromPoints(faces.flat());geo.computeVertexNormals();
 const m=mat({color,transparent:true,opacity,depthWrite:false,side:T.DoubleSide,flatShading:true});group.add(new T.Mesh(geo,m));
}
function clear(group){
 group.traverse(x=>{x.geometry?.dispose();x.material?.dispose();if(x.isInstancedMesh)x.dispose()});group.clear();
}
const ramp=['#607e9b','#789c9f','#91aa93','#c4a36f','#b56555'].map(c=>new T.Color(c));
function colorscale(x){
 const value=clip((Math.asinh(x/2)+2.7)/7.2,0,1);
 const t=value*4,i=Math.min(3,Math.floor(t));
 return '#'+ramp[i].clone().lerp(ramp[i+1],t-i).getHexString()
}

export class Viewer{
 constructor(host,events){
  this.host=host;this.events=events;
  const canvas=document.createElement('canvas');
  this.ink=document.createElement('canvas');
  const gl=canvas.getContext('webgl2',{alpha:true,antialias:true,preserveDrawingBuffer:true,powerPreference:'high-performance'});
  if(gl){
   this.renderer=new T.WebGLRenderer({canvas,context:gl,alpha:true,antialias:true,preserveDrawingBuffer:true});
   this.renderer.setClearColor(0,0);host.append(canvas);
  }
  host.append(this.ink);this.ctx=this.ink.getContext('2d');
  this.scene=new T.Scene();this.world=new T.Group();this.scene.add(this.world);
  this.solids=new T.Group();this.density=new T.Group();this.ghost=new T.Group();this.world.add(this.solids,this.density,this.ghost);
  this.scene.add(new T.HemisphereLight(0xffffff,0xcccccc,1.74));
  const add=(color,amount,pos)=>{let l=new T.DirectionalLight(color,amount);l.position.copy(pos);this.scene.add(l)};
  add(0xffffff,1.85,vec(-4,6,4));add(0xffffff,.47,vec(4,.8,2));add(0xffffff,.95,vec(2,3,-4));
  this.ortho=new T.OrthographicCamera(-10,10,10,-10,.01,1e6);
  this.perspective=new T.PerspectiveCamera(28,1,.001,1e6);
  this.sites=[];this.lines=[];this.atoms=[];this.bonds=[];this.points=[];this.labels=[];
  this.quaternion=quat();this.center=vec();this.pan=vec();this.zoom=1;this.span=10;
  this.dpr=Math.min(2.5,window.devicePixelRatio||1);
  this.version=0;this.hover=null;this.saved={};this.channel='structure';
  this.observer=new ResizeObserver(()=>this.resize());this.observer.observe(host);
  createInteraction(this);
  this.resize()
 }
 resize(){
   const {clientWidth:w,clientHeight:h}=this.host;if(!w||!h)return;
   if(w===this.w&&h===this.h&&this.dpr===Math.min(2.5,window.devicePixelRatio||1))return;
   this.dpr=Math.min(2.5,window.devicePixelRatio||1);
   this.w=w;this.h=h;this.ink.width=w*this.dpr;this.ink.height=h*this.dpr;
   this.ink.style.width=w+'px';this.ink.style.height=h+'px';
   if(this.renderer){this.renderer.setPixelRatio(this.dpr);this.renderer.setSize(w,h)}
   this.draw()
 }
 get scale(){
  const useX=this.w>590?this.w-128:this.w-75;
  const useY=this.h>480?this.h-165:this.h-98;
  return Math.max(1,Math.min(useX/this.boundsWidth,useY/this.boundsHeight)*this.zoom)
 }
 get q(){return this.quaternion}
 set q(x){this.quaternion=x.normalize()}
 capture(){return {quaternion:this.q.toArray(),target:this.center.toArray(),pan:this.pan.toArray(),frame:[this.boundsWidth,this.boundsHeight],zoom:this.zoom}}
 restore(d){
   if(d?.quaternion&&d.target){this.q=quat().fromArray(d.quaternion);this.center=v(d.target);this.pan=v(d.pan||[0,0,0]);
    if(d.frame?.length===2&&d.frame.every(x=>x>0&&x<1e7))[this.boundsWidth,this.boundsHeight]=d.frame;
    this.zoom=d.zoom||1;this.draw()}
   else if(d?.along||d?.matrix)this.orient(d)
 }
 fit(chosen=false,reorient=false,points=null){
   let a=chosen?this.selected():this.atoms;
   if(!a.length&&chosen)a=this.atoms;
   const all=points?.length?points.slice():a.map(x=>x.pos);
   if(!chosen&&!points?.length)all.push(...this.extra);
   if(!all.length)all.push(...(this.data?.scene.cell||[]).map(v));
   if(!all.length)all.push(vec());
   const aspect=clip((this.w-100)/Math.max(this.h-165,100),.58,2.8);
   if(reorient)this.q=this.channel==='reciprocal'?orientation(vec(.68,.7,1)):points?.length?
      autoOrient(points.map(pos=>({pos,radius:.32})),aspect):a.length?autoOrient(a,aspect):orientation(vec(.8,.5,1));
   const box=new T.Box3();for(const p of all)box.expandByPoint(p.clone().applyQuaternion(this.q));
   this.pan.set(0,0,0);this.center=box.getCenter(vec()).applyQuaternion(this.q.clone().invert());
   const size=box.getSize(vec());this.span=Math.max(1,size.length());
   const r=this.channel==='reciprocal'?this.span*.04:a.reduce((mx,p)=>Math.max(mx,p.radius),.55);
   const min=this.channel==='reciprocal'?.1:3;
   this.boundsWidth=Math.max(min,(size.x+2.25*r)*1.045);this.boundsHeight=Math.max(min,(size.y+2.25*r)*1.045);this.zoom=1;
   this.draw()
 }
 selected(){
   let s=this.data;if(!s)return [];
   if(s.picked.length){let set=new Set(s.picked.map(key));return this.atoms.filter(x=>set.has(x.key))}
   let set=new Set(s.selection);return this.atoms.filter(x=>set.has(x.site))
 }
 orient(o){
   if(o?.along)this.q=orientation(v(o.along));
   else if(o?.matrix){let x=o.matrix;this.q=quat().setFromRotationMatrix(new T.Matrix4().set(x[0],x[1],x[2],0,x[3],x[4],x[5],0,x[6],x[7],x[8],0,0,0,0,1))}
   this.fit();
 }
 rotate(axis,value){this.q=quat().setFromAxisAngle(axis,value).multiply(this.q);this.draw()}
 direction(){
   const d=zAxis.clone().applyQuaternion(this.q.clone().invert());const axis=d.clone().applyMatrix3(basisMatrix(this.data).invert());
   axis.divideScalar(Math.max(Math.abs(axis.x),Math.abs(axis.y),Math.abs(axis.z)));
   const a=new T.Matrix4().makeRotationFromQuaternion(this.q).transpose().elements;
   return {cartesian:d.toArray(),fractional:axis.toArray(),matrix:[0,1,2,4,5,6,8,9,10].map(i=>a[i])}
 }
 fitPreview(ids,rotation,offset){
   if(!ids){
     clear(this.ghost);this.ghost.position.set(0,0,0);this.ghost.quaternion.identity();
     this.fitTrace=null;this.draw();return
   }
   if(!this.fitTrace){
     const selected=new Set(ids),take=p=>p.primary&&selected.has(p.site);
     const items=this.atoms.filter(take),bonds=this.bonds.filter(t=>t.end.every(take));
     this.fitTrace={items,bonds};
     if(this.renderer){
       const glass=()=>mat({opacity:.73,transparent:true,depthWrite:false});
       mesh(new T.SphereGeometry(1,28,18),glass(),items,this.ghost);
       mesh(new T.CylinderGeometry(1,1,1,16),glass(),bonds,this.ghost)
     }
   }
   this.ghost.quaternion.copy(rotation);this.ghost.position.copy(offset);
   this.draw()
 }
 update(s,{refit=false,reset=false,onlySelection=false}={}){
   const type=U.tab==='reciprocal'?'reciprocal':'structure',prior=this.channel,project=s.project||'preview';
   if(this.fitTrace)this.fitPreview(null);
   const old=this.data;this.data=s;this.hover=null;el('#hover').hidden=true;
   const key=project+'|'+type;
   if(onlySelection&&!s.scene.focused&&!old?.scene?.focused&&this.camera&&this.current===key&&s.view.adp_axes!=='selected'){this.draw();return}
   if(this.current&&this.current!==key)this.saved[this.current]=this.capture();
   this.channel=type;
   const first=this.current!==key;
   this.current=key;
   const bg=s.view.background.split(/\s+/).filter(x=>/^#[a-f0-9]{3,6}$|^(white|black|red|green|blue|orange|yellow|gray)$/i.test(x));
   this.background=bg[0]||'#f0f2f1';const css=bg.length>1?'linear-gradient(155deg,'+bg.join(',')+')':this.background;
   const c=new T.Color(this.background);
   this.dark=.2*c.r+.7*c.g+.1*c.b<.21;
   el('#stage').classList.toggle('dark',this.dark);
   el('#stage').style.background=css;
   const version=++this.version;
   if(type==='reciprocal'){
      if(!s.reflections){this.clear();this.fit();return}
      const id=project+s.revision;
      if(this.hklId!==id){this.clear();this.fit();
        binary('reciprocal').then(data=>{if(this.version!==version)return;this.hklData=new Float32Array(data);this.hklId=id;this.renderHKL();this.fit(false,true);if(this.saved[key])this.restore(this.saved[key])}).catch(showError);
      }else {this.renderHKL();if(first||refit)this.fit(false,first);if(first&&this.saved[key])this.restore(this.saved[key])}
      return
   }
   // Isolating one fragment and restoring the molecule should keep the
   // visible part in frame. Toggling individual atoms leaves the camera alone.
   const oldVisible=(old?.atoms.length||0)-(old?.view.hidden.length||0);
   const newVisible=s.atoms.length-s.view.hidden.length;
   const changedSubset=s.view.hidden.length!==old?.view.hidden.length&&Math.max(oldVisible,newVisible)>Math.max(1,Math.min(oldVisible,newVisible))*1.5;
   const fitAgain=first||reset||refit||changedSubset||prior!==type||JSON.stringify(s.view.packing)!==JSON.stringify(old?.view.packing)||s.view.cell!==old?.view.cell||s.view.style!==old?.view.style;
   this.buildModel(s);
   if(fitAgain){
     this.fit(false,first||reset);
     if(first&&!reset)this.restore(this.saved[key]||s.view.orientation);
   }
   if(U.tab==='density'&&s.grid)this.renderMap(version).catch(showError);
   else{clear(this.density);this.surfaces=[];this.mapId=null}
   this.draw()
 }
 clear(){
  clear(this.solids);this.sites=[];this.atoms=[];this.bonds=[];this.extra=[];this.lines=[];this.labels=[];this.faces=[];this.annotations=[];this.hover=null;
  this.wire=false;this.circle=null;
  if(this.channel==='reciprocal'){clear(this.density);this.mapId=null;this.surfaces=[]}
 }
 buildModel(s){
  this.clear();
  const o=s.view,sc=s.scene,ratio=probability(o.ellipsoid),mask=new Set(o.hidden),count=sc.atoms.length;
  const seg=count>12000?9:count>1800?15:([24,20,36,56,72][o.quality]||36);
  const ort=[],normal=[],ellipsoids=[],wire=[],cross=[],axes=[[],[],[]];
  const picks=new Set(s.picked.map(key)),selected=new Set(s.selection);
  this.sites=new Array(count);
  for(let i=0;i<count;i++){
    const q=sc.atoms[i];if(mask.has(q.site)||!visible(q,s))continue;
    const a=s.atoms[q.site],el=a.el;const style=siteStyle(s,q);
    let p={...q,pos:v(q.pos),key:key(q),id:i,el,h:['H','D'].includes(el),metal:s.elements[el]?.metal,style,
      color:o.colors[s.keys[q.site]]||colour(el,s),...shape(s,q,style,ratio)};
    if(p.npd)p.color='#ae6261';
    p.rings=p.anisotropic&&(o.adp_rings||style==='ortep');
    p.axes=p.anisotropic&&(o.adp_axes==='all'||o.adp_axes==='selected'&&(picks.size?picks.has(p.key):selected.has(q.site)));
    if(p.axes)principalAxes(p).forEach((axis,n)=>{
      const group=axes[n];group.color=axis.color;group.push(segment(...axis.points,Math.min(.019,p.radius*.059),axis.color));
    });
    this.sites[i]=p;this.atoms.push(p);
    if(style==='wire'){for(const axis of [xAxis,yAxis,zAxis])cross.push(p.pos.clone().addScaledVector(axis,-.08),p.pos.clone().addScaledVector(axis,.08))}
    else if(style==='ortep'&&p.columns)ort.push(p);
    else if(p.rings)ellipsoids.push(p);
    else normal.push(p);
    const t=o.labels;
    if((t!=='off'&&(t!=='nonh'||!p.h)&&(t!=='selection'||s.selection.includes(p.site))&&(t!=='peak'||el==='Q')&&(t!=='fixed'||a.fixed.slice(0,3).some(Boolean)))||o.named.includes(p.site)){
      let label=({occu:fmt(a.occ,3),u:fmt(a.u,4),afix:a.afix,element:el,part:a.part,resi:a.resi||'0',peak:fmt(a.peak,2)})[t]??s.keys[p.site];
      this.labels.push({pos:p.pos,radius:p.radius,text:String(label),type:'site',key:p.key})
    }
  }
  // Orders refer to ASU identities. Orient the secondary strokes in the
  // local molecular plane, including when a ring crosses a cell boundary.
  const orders=new Map(),near=new Map();
  if(o.show_bonds&&s.bond_orders?.length){
    for(const [i,j,n] of s.bond_orders)if(n>1)orders.set(i+'/'+j,n);
    if(orders.size)for(const {a,b}of sc.bonds){
      if(!near.has(a))near.set(a,[]);
      if(!near.has(b))near.set(b,[]);
      near.get(a).push(b);near.get(b).push(a)
    }
  }
  if(o.show_bonds)for(const e of sc.bonds){
     const a=this.sites[e.a],b=this.sites[e.b];if(!a||!b)continue;
     const order=orders.size?orders.get(Math.min(a.site,b.site)+'/'+Math.max(a.site,b.site))||1:1;
     let r=o.bond_radius*(a.h||b.h?.78:1);
     if([a,b].some(p=>p.style==='ortep'||p.style==='ellipsoid'))r*=.62;
     if(a.style==='wire'&&b.style==='wire')r=.019;
     if(a.style==='sticks'&&b.style==='sticks')r*=1.18;
     const c=o.bond_color;
     const pair=(x,y,radius)=>{
       const mid=x.clone().lerp(y,.5);
       const aa=segment(x,mid,radius,c||a.color),bb=segment(mid,y,radius,c||b.color);
       aa.end=bb.end=[a,b];this.bonds.push(aa,bb)
     };
     if(order===1){pair(a.pos,b.pos,r);continue}
     const z=b.pos.clone().sub(a.pos).normalize();
     const reject=t=>t.addScaledVector(z,-t.dot(z));
     const candidates=[];
     for(const p of [a,b])for(const id of near.get(p.id)||[]){
        const t=this.sites[id];
        if(!t||t===a||t===b)continue;
        const v=reject(t.pos.clone().sub(p.pos));
        if(v.lengthSq()>.01)candidates.push({priority:(t.h?0:1)+(orders.get(Math.min(p.site,t.site)+'/'+Math.max(p.site,t.site))===4?2:0),v})
     }
     candidates.sort((a,b)=>b.priority-a.priority||b.v.lengthSq()-a.v.lengthSq());
     const perp=(candidates[0]?.v||reject((Math.abs(z.y)>.84?xAxis:yAxis).clone())).normalize();
     const offset=Math.max(.058,Math.min(.145,r*1.38));
     const along=(x,y,d)=>x.clone().lerp(y,d).addScaledVector(perp,offset*1.65);
     if(order===4){
       pair(a.pos,b.pos,r*.79);
       for(const t of [.13,.34,.55,.76]){
         const dash=segment(along(a.pos,b.pos,t),along(a.pos,b.pos,t+.115),r*.46,c||(t<.5?a.color:b.color));
         dash.end=[a,b];this.bonds.push(dash)
       }
     }else for(let k=0;k<order;k++){
        const d=(k-(order-1)/2)*offset*(order===2?1.44:1.05);
        pair(a.pos.clone().addScaledVector(perp,d),b.pos.clone().addScaledVector(perp,d),r*(order===2?.66:.52))
     }
  }
  if(o.cell||!this.atoms.length){
    const cell=sc.cell.map(v);this.extra.push(...cell);
    this.lines.push({points:cell,color:this.dark?'#c0cbcd':'#788c90',width:1.3});
  }
  if(o.polyhedra){this.faces=polyhedra(this.sites,sc.bonds);triangles(this.solids,this.faces,'#819caa',.24)}
  for(const h of s.hbonds||[]){
    let id=s.keys.indexOf(h.H);if(id<0)continue;
    let a=sc.atoms.find(t=>t.site===id&&t.primary);
    if(a)this.lines.push({points:[v(a.pos),v(h.acceptor.cartesian)],color:'#487d77',dash:true,width:1.5})
  }
  for(const ov of o.overlays){
    let points=ov.atoms.map(a=>v(a.pos));this.extra.push(...points);
    for(const e of ov.bonds)wire.push(points[e.a],points[e.b]);
    const ghosts=points.map(p=>({pos:p,scale:vec(.1,.1,.1),rotation:quat(),color:'#b2778a'}));
    mesh(new T.SphereGeometry(1,16,12),mat({opacity:.55,transparent:true}),ghosts,this.solids);
  }
  if(wire.length)this.lines.push({points:wire,color:'#a96b83',width:2});
  if(cross.length)this.lines.push({points:cross,color:'#4e6b71',width:1.1});
  for(const item of o.lines){
    const pts=item.points?.map(v);if(!pts?.length)continue;
    const lines=[];for(let n=1;n<pts.length;n++)lines.push(pts[n-1],pts[n]);
    const center=pts.reduce((x,y)=>x.add(y),vec()).multiplyScalar(1/pts.length);
    this.annotations.push({points:lines,color:'#466d75',dash:true,width:2});
    this.labels.push({pos:center,radius:.1,text:item.label,kind:'info'})
  }
  for(const t of o.tools){
    if(t.type==='sponge'){
      const points=t.positions.map(v);this.extra.push(...points);
      const ghosts=points.map(pos=>({pos,scale:vec(.17,.17,.17),rotation:quat(),color:'#9d7685'}));
      mesh(new T.SphereGeometry(1,16,12),mat({opacity:.68,transparent:true}),ghosts,this.solids);
      this.lines.push({points:t.lines.map(v),color:'#926477',width:2.25});
      this.lines.push({points:t.links.map(v),color:'#476b70',width:1.5,dash:true});
    }
    if(t.type==='centroid'){this.labels.push({pos:v(t.center),radius:.04,text:t.label,kind:'info'})}
    if(t.type==='box'){
      const a=v(t.min),b=v(t.max),corners=Array.from({length:8},(_,i)=>vec(i&1?b.x:a.x,i&2?b.y:a.y,i&4?b.z:a.z));const edges=[];
      for(let i=0;i<8;i++)for(let k=1;k<8;k*=2)if(!(i&k))edges.push(corners[i],corners[i+k]);
      this.lines.push({points:edges,dash:true,color:'#5d8188',width:1})
    }
    if(t.type==='plane'||t.type==='line'){
      const c=v(t.center),n=v(t.normal);
      this.lines.push({points:[c.clone().addScaledVector(n,-t.radius),c.clone().addScaledVector(n,t.radius)],color:'#68969b',dash:true,width:1.7});
      if(t.type==='plane'){
        const pl=new T.Mesh(new T.CircleGeometry(t.radius,64),new T.MeshBasicMaterial({color:'#8ca5af',side:T.DoubleSide,transparent:true,opacity:.22,depthWrite:false}));
        pl.position.copy(c);pl.quaternion.setFromUnitVectors(zAxis,n);this.solids.add(pl)
      }
    }
  }
  for(const l of this.lines)lineSegments(this.solids,l.points,l.color,l.width,l.dash);
  mesh(new T.CylinderGeometry(1,1,1,Math.max(8,Math.round(seg*.68)),1),modelMaterial(o.finish,true),this.bonds,this.solids);
  mesh(new T.SphereGeometry(1,seg,Math.max(8,Math.round(seg*.7))),modelMaterial(o.finish),normal,this.solids);
  if(ellipsoids.length)mesh(new T.SphereGeometry(1,seg,Math.max(12,Math.round(seg*.7))),ringMaterial(o.finish),ellipsoids,this.solids);
  if(ort.length)this.ortep(ort,seg,o.finish);
  for(const group of axes)if(group.length)mesh(new T.CylinderGeometry(1,1,1,10,1),new T.MeshBasicMaterial(),group,this.solids);
 }
 ortep(items,seg,finish){
   const cut=modelMaterial(finish,false,{side:T.DoubleSide});
   cut.onBeforeCompile=shader=>{
     shader.vertexShader='varying vec3 ellipsoid;\n'+shader.vertexShader.replace('#include <begin_vertex>','#include <begin_vertex>\nellipsoid = position;');
     shader.fragmentShader='varying vec3 ellipsoid;\n'+shader.fragmentShader.replace('#include <clipping_planes_fragment>','#include <clipping_planes_fragment>\nif (all(greaterThan(ellipsoid,vec3(0.)))) discard;');
   };
   mesh(new T.SphereGeometry(1,seg,seg),cut,items,this.solids);
   const arcs=[];
   for(const p of items){
      const axes=p.columns.map((a,i)=>a.clone().multiplyScalar(p.scale.getComponent(i)*1.004));
      for(let j=0;j<3;j++){
        const a=axes[j],b=axes[(j+1)%3];
        const point=t=>p.pos.clone().addScaledVector(a,Math.cos(t)).addScaledVector(b,Math.sin(t));
        for(let i=0;i<52;i++)arcs.push(point(i*Math.PI/26),point((i+1)*Math.PI/26));
        for(let i=1;i<13;i+=2)arcs.push(point(i*Math.PI/26),p.pos.clone().addScaledVector(a,Math.cos(i*Math.PI/26)))
      }
   }
   lineSegments(this.solids,arcs,'#4b5a60',1,false,.87);
 }

 renderHKL(){
  this.clear();const r=U.rec,cols=[],attrs=[],p=this.hklData;
  const layer=['h','k','l'].indexOf(r.layer);
  let max=0;
  for(let i=0;i<p.length;i+=10){
    const x=p[i],y=p[i+1],z=p[i+2],h=p[i+3],k=p[i+4],l=p[i+5],I=p[i+6],sigma=p[i+7],batch=p[i+8],flags=p[i+9];
    const snr=sigma>0?I/sigma:0;
    if((layer>=0&&[h,k,l][layer]!==r.index)||snr<r.snr||(!r.excluded&&(flags&3)))continue;
    let color=flags&3?'#9cabae':flags&4?'#b16466':r.color==='batch'?'#'+new T.Color().setHSL((Math.abs(batch)*.382+.6)%1,.26,.54,T.SRGBColorSpace).getHexString():r.color==='intensity'?colorscale(I/7):colorscale(snr);
    let rad=clip(.005+.004*Math.asinh(Math.abs(snr)),.005,.027)*r.scale;
    const pos=vec(x,y,z);max=Math.max(max,pos.length());
    this.atoms.push({pos,hkl:[h,k,l],I,sigma,batch,flags,color,radius:rad,row:i/10+1,scale:vec(rad,rad,rad),rotation:quat()});
    cols.push(...new T.Color(color).toArray());attrs.push(x,y,z)
  }
  this.extra=[vec(-max),vec(max)];
  const m=basisMatrix(this.data).invert().transpose();
  for(const [i,axis]of [xAxis,yAxis,zAxis].entries()){
    const a=axis.clone().applyMatrix3(m).normalize().multiplyScalar(max*1.1||1),color=['#b8655e','#508675','#557999'][i];
    const ps=[a.clone().negate(),a];lineSegments(this.solids,ps,color,1,false,.75);
    this.lines.push({points:ps,color,width:1});
    this.labels.push({pos:a,radius:.008,text:'abc'[i]+'*'})
  }
  if(this.atoms.length<65000)mesh(new T.SphereGeometry(1,8,6),mat({shininess:16}),this.atoms,this.solids);
  else{
    const g=new T.BufferGeometry();g.setAttribute('position',new T.Float32BufferAttribute(attrs,3));g.setAttribute('color',new T.Float32BufferAttribute(cols,3));
    this.solids.add(new T.Points(g,new T.PointsMaterial({size:3*r.scale,vertexColors:true,sizeAttenuation:false})))
  }
  this.draw();
 }
 async renderMap(version=this.version){
   const s=this.data,g=s.grid;if(!g)return;
   const opt=U.maps;
   const isVoid=g.kind==='void',diff=['difference','fcf','mask','external'].includes(g.kind);
   let bounds=[0,1,0,1,0,1];
   if(opt.range==='model'&&this.atoms.length&&g.kind!=='patterson'&&!isVoid){
     const points=this.atoms.filter(a=>a.el!=='Q');
     if(points.length)for(let i=0;i<3;i++){
       const lo=points.reduce((a,b)=>Math.min(a,b.frac[i]),Infinity);
       const hi=points.reduce((a,b)=>Math.max(a,b.frac[i]),-Infinity);
       bounds[2*i]=lo-1.6/s.params[i];bounds[2*i+1]=hi+1.6/s.params[i];
     }
   }
   this.mapBounds=bounds;
   const level=isVoid?0:g.sigma*opt.level;
   const id=JSON.stringify([s.project,s.revision,g.kind,g.dims,g.sigma,level,bounds,opt.positive,opt.negative]);
   if(id!==this.mapId){
     const ranges=[];
     if(opt.positive)ranges.push({level,color:isVoid?'#6c92a3':'#548d7f',negative:false});
     if(diff&&opt.negative&&!isVoid)ranges.push({level:-level,color:'#bf7069',negative:true});
     clear(this.density);this.surfaces=[];
     for(const k of ranges){
       const raw=await binary('surface',{bounds,level:k.level,negative:k.negative,preview_id:s.preview_id});
       if(version!==this.version)return;
       const array=new Float32Array(raw);if(array.length)this.surfaces.push({...k,array});
     }
     this.mapId=id;
     for(const {color,array}of this.surfaces){
       const geo=new T.BufferGeometry();const b=new T.InterleavedBuffer(array,6);
       geo.setAttribute('position',new T.InterleavedBufferAttribute(b,3,0));
       geo.setAttribute('normal',new T.InterleavedBufferAttribute(b,3,3));
       const material=mat({color,transparent:true,opacity:opt.alpha,depthWrite:false,side:T.DoubleSide,wireframe:opt.mesh,shininess:25});
       this.density.add(new T.Mesh(geo,material));
     }
   }
   for(const x of this.density.children){x.material.opacity=opt.alpha;x.material.wireframe=opt.mesh}
   if((isVoid||g.kind==='patterson'||opt.range==='cell')&&this.lastGrid!==id){
     this.extra.push(...s.scene.cell.map(v));this.fit();
   }
   this.lastGrid=id;this.draw();
   if(!this.surfaces?.length&&opt.positive)toast('当前阈值没有等值面，可调低阈值或扩大显示范围')
 }
 draw(){
   if(!this.data||!this.w||!this.h||!this.boundsWidth||this.scheduled)return;
   if(document.hidden){
     // WebKit pauses animation frames in a hidden window. Complete the first
     // render and any pending export before a window is restored.
     this.scheduled=-1;
     queueMicrotask(()=>{if(this.scheduled===-1){this.scheduled=0;this.render()}});
   }else this.scheduled=requestAnimationFrame(()=>{this.scheduled=0;this.render()})
 }
 flushFrame(){
   if(!this.scheduled)return;
   if(this.scheduled>0)cancelAnimationFrame(this.scheduled);
   this.scheduled=0;
   this.render()
 }
 updateCamera(){
   const s=this.data.view,w=this.w,h=this.h,f=this.scale;
   const depth=Math.max(12,this.span*4);
   const camera=s.perspective?this.perspective:this.ortho;
   if(s.perspective){
     camera.aspect=w/h;camera.position.z=h/(2*f*Math.tan(camera.fov*Math.PI/360));camera.near=Math.max(camera.position.z/2000,.001);camera.far=camera.position.z+depth;
   }else{
     camera.left=-w/(2*f);camera.right=-camera.left;camera.top=h/(2*f);camera.bottom=-camera.top;camera.position.z=depth;camera.far=depth*2;
   }
   camera.updateProjectionMatrix();camera.updateMatrixWorld();
   this.world.quaternion.copy(this.quaternion);
   this.world.position.copy(this.center).multiplyScalar(-1).applyQuaternion(this.quaternion).add(this.pan);
   this.world.position.add(vec(0,this.h>485?-10/f:2/f,0));
   this.world.updateMatrixWorld(true);this.camera=camera;
   this.transform=new T.Matrix4().multiplyMatrices(camera.projectionMatrix,camera.matrixWorldInverse).multiply(this.world.matrixWorld);
   this.inverse=this.transform.clone().invert();
 }
 project(p){
   const t=p.clone().applyMatrix4(this.transform);
   const factor=this.camera.isPerspectiveCamera?this.camera.position.z/Math.max(.0001,this.camera.position.z-(p.clone().applyMatrix4(this.world.matrixWorld)).z):1;
   return {x:(t.x+1)*this.w/2,y:(1-t.y)*this.h/2,z:t.z,f:this.scale*factor}
 }
 unproject(x,y,z){return vec(2*x/this.w-1,1-2*y/this.h,z).applyMatrix4(this.inverse)}
 render(){
   if(!this.data||!this.w||!this.h)return;
   this.updateCamera();
   const ctx=this.ctx,c=this.data;
   ctx.setTransform(this.dpr,0,0,this.dpr,0,0);ctx.clearRect(0,0,this.w,this.h);
   if(this.renderer){
     if(c.view.stereo)this.stereo();
     else this.renderer.render(this.scene,this.camera);
   }else{
     paintFlat(this,ctx);
     if(this.fitTrace){
       const project=p=>this.project(p.clone().applyQuaternion(this.ghost.quaternion).add(this.ghost.position));
       ctx.save();ctx.globalAlpha=.8;
       for(const b of this.fitTrace.bonds){
         const a=project(b.a),d=project(b.b);
         ctx.beginPath();ctx.moveTo(a.x,a.y);ctx.lineTo(d.x,d.y);ctx.strokeStyle=b.color;ctx.lineWidth=Math.max(1.5,b.radius*2*a.f);ctx.stroke()
       }
       for(const a of this.fitTrace.items){
         const p=project(a.pos);ctx.beginPath();ctx.arc(p.x,p.y,Math.max(3,p.f*a.radius),0,Math.PI*2);ctx.fillStyle=a.color;ctx.fill()
       }
       ctx.restore()
     }
   }
   this.projected=this.atoms.map(p=>{const t=this.project(p.pos);return {...t,r:Math.max(t.f*p.radius,3),p}});
   if(!c.view.stereo||!this.renderer)paintLabels(this,ctx);
   if(c.view.axes)paintAxes(this,ctx);
   const ang=this.channel==='reciprocal';
   const base=Math.pow(10,Math.floor(Math.log10(72/this.scale)));
   const length=[5,2,1,.5].map(x=>x*base).find(x=>x*this.scale<85)||base;
   el('#scale').innerHTML=`<span>${+length.toPrecision(3)} ${ang?'Å⁻¹':'Å'}</span><i style="width:${length*this.scale}px"></i>`;
 }
 stereo(){
   const r=this.renderer,w=this.w,h=this.h,q=this.q.clone();
   r.setScissorTest(true);
   const cam=this.camera;
   const tmp=cam.clone();if(tmp.isPerspectiveCamera)tmp.aspect*=.5;else{tmp.top*=2;tmp.bottom*=2}
   tmp.updateProjectionMatrix();
   for(const i of [0,1]){
     this.world.quaternion.copy(quat().setFromAxisAngle(yAxis,(i-.5)*.09).multiply(q));
     this.world.position.copy(this.center).multiplyScalar(-1).applyQuaternion(this.world.quaternion).add(this.pan);
     r.setViewport(w*i/2,0,w/2,h);r.setScissor(w*i/2,0,w/2,h);r.render(this.scene,tmp)
   }
   r.setScissorTest(false);r.setViewport(0,0,w,h);this.updateCamera()
 }
 hit(x,y){
   if(this.data.view.stereo&&this.renderer)return null;
   let closest=Infinity,candidate=null;
   for(const t of this.projected||[]){
     const r=Math.max(this.channel==='reciprocal'?4:7,t.r);
     const dx=x-t.x,dy=y-t.y,d=dx*dx+dy*dy;
     if(t.z< -1||t.z>1)continue;
     let inside=d<=t.r*t.r;
     if(t.p.columns){
       if(d>Math.max(r,t.f*Math.max(...t.p.scale.toArray()))**2)continue;
       const {angle,rx,ry}=ellipse(t.p,t,this),c=Math.cos(angle),s=Math.sin(angle);
       inside=((c*dx+s*dy)/rx)**2+((c*dy-s*dx)/ry)**2<=1;
       if(!inside&&d>49)continue
     }else if(d>r*r)continue;
     const score=this.channel==='reciprocal'?d:t.z+(inside?0:.13);
     if(score<closest){candidate=t;closest=score}
   }
   return candidate
 }
 bondAt(x,y){
   let best=7,answer;
   for(const b of this.bonds){
     const a=this.project(b.a),c=this.project(b.b);
     const u=c.x-a.x,v=c.y-a.y;
     const f=clip(((x-a.x)*u+(y-a.y)*v)/(u*u+v*v||1),0,1);
     const d=Math.hypot(x-a.x-u*f,y-a.y-v*f);
     if(d<best){best=d;answer=b.end}
   }return answer
 }
 hoverAt(x,y){
   if(!this.data)return;
   const t=this.hit(x,y),b=!t&&this.channel==='structure'?this.bondAt(x,y):null;
   const node=el('#hover');this.hover=t?.p||null;
   if(!t&&!b){node.hidden=true;this.host.style.cursor=U.tool==='pan'?'move':'grab';return}
   const p=t?.p,s=this.data;
   this.host.style.cursor='pointer';let title='',text='';
   if(p?.hkl){title='('+p.hkl.join(' ')+')';text=`I ${fmt(p.I,1)}   σ ${fmt(p.sigma,2)}   d ${fmt(1/p.pos.length())} Å`}
   else if(p){title=s.keys[p.site]+(p.primary?'':' '+code(p));const a=s.atoms[p.site];text=`${a.el}   ${a.el==='Q'?fmt(a.peak)+' e/Å³':'occ '+fmt(a.occ,2)+(a.aniso?'   Ueq ':'   Uiso ')+fmt(a.u,4)+' Å²'+(p.npd?'   NPD':'')}`}
   else if(b){title=s.keys[b[0].site]+' – '+s.keys[b[1].site];text=fmt(b[0].pos.distanceTo(b[1].pos),4)+' Å'}
   node.innerHTML=`<strong>${esc(title)}</strong>${esc(text)}`;node.hidden=false;
   node.style.left=Math.max(8,Math.min(x+16,this.w-node.offsetWidth-8))+'px';node.style.top=(y>64?y-52:y+23)+'px';
 }
}
