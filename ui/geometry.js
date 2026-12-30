import * as T from './vendor/three.module.min.js';
export const v=p=>new T.Vector3(...p);
export const vec=(x=0,y=0,z=0)=>new T.Vector3(x,y,z);
export const quat=()=>new T.Quaternion();
export const xAxis=vec(1),yAxis=vec(0,1),zAxis=vec(0,0,1);
export const clip=(x,a,b)=>Math.min(b,Math.max(a,x));
export const norm=x=>Math.sqrt(x.reduce((a,t)=>a+t*t,0));
export const unit=x=>{let n=norm(x);return n>1e-10?x.map(c=>c/n):x};
export const basisMatrix=s=>new T.Matrix3().fromArray(s.basis.flat());
export const toCartesian=(s,frac)=>v(frac).applyMatrix3(basisMatrix(s));
export const key=q=>[q.site,q.op,...q.shift].join('/');
export const pickData=q=>({site:q.site,op:q.op,shift:q.shift});
export const code=q=>q.primary?'':(q.op+1)+'_'+q.shift.map(x=>x+5).join('');
export const selectKeys=s=>new Set(s.picked.map(key));
export function colourValue(c){
  const x=new T.Color(c);return '#'+x.getHexString()
}
export function visible(q,s){
 const a=s.atoms[q.site],o=s.view;
 return (o.hydrogen||!['H','D'].includes(a.el))&&(o.peaks||a.el!=='Q')&&(!o.parts.length||o.parts.includes(a.part));
}
export function probability(p){
  // Radius of a 3-D normal distribution enclosing p percent.
  const cdf=r=>{
    const x=r*r*.5;
    let term=2/3,sum=term;
    for(let n=1;n<160;n++){term*=x/(1.5+n);sum+=term;if(term<sum*1e-16)break}
    return 2/Math.sqrt(Math.PI)*x*Math.sqrt(x)*Math.exp(-x)*sum
  };
  let lo=0,hi=7;for(let n=0;n<52;n++){const x=(lo+hi)/2;if(cdf(x)<p*.01)lo=x;else hi=x}
  return (lo+hi)/2;
}
// Jacobi rotation of a symmetric Cartesian U tensor in 11 22 33 12 13 23 order.
export function eigen([a,b,c,d,e,f]){
 const epsilon=Number.EPSILON*Math.max(...[a,b,c,d,e,f].map(Math.abs));
 let m=[[a,d,e],[d,b,f],[e,f,c]],q=[[1,0,0],[0,1,0],[0,0,1]];
 for(let k=0;k<32;k++){
  let p=0,r=1;
  if(Math.abs(m[0][2])>Math.abs(m[p][r]))r=2;
  if(Math.abs(m[1][2])>Math.abs(m[p][r])){p=1;r=2}
  if(Math.abs(m[p][r])<=epsilon)break;
  const angle=.5*Math.atan2(2*m[p][r],m[r][r]-m[p][p]);
  const C=Math.cos(angle),S=Math.sin(angle);
  for(let i=0;i<3;i++){
   let x=m[i][p],y=m[i][r];m[i][p]=C*x-S*y;m[i][r]=S*x+C*y;
   x=q[i][p];y=q[i][r];q[i][p]=C*x-S*y;q[i][r]=S*x+C*y;
  }
  for(let i=0;i<3;i++){let x=m[p][i],y=m[r][i];m[p][i]=C*x-S*y;m[r][i]=S*x+C*y}
 }
 const columns=[0,1,2].map(i=>vec(q[0][i],q[1][i],q[2][i]));
 const rotation=quat().setFromRotationMatrix(new T.Matrix4().makeBasis(...columns));
 return {values:[m[0][0],m[1][1],m[2][2]],rotation,columns};
}
export const axisColors=['#975c47','#45756a','#4c6986'];
export function principalAxes(p){
 if(!p.columns)return [];
 return [0,1,2].sort((i,j)=>p.scale.getComponent(j)-p.scale.getComponent(i)).map((i,j)=>{
   const axis=p.columns[i],len=p.scale.getComponent(i)*1.78;
   return {color:axisColors[j],points:[p.pos.clone().addScaledVector(axis,-len),p.pos.clone().addScaledVector(axis,len)]}
 });
}
export function siteStyle(s,q){
 const a=s.atoms[q.site],o=s.view,k=o.site_style[q.site]||o.style;
 if(k!=='auto')return k;
 return a.aniso&&!['H','D','Q'].includes(a.el)?'ellipsoid':'ball'
}
export function shape(s,q,style,r){
 const a=s.atoms[q.site],el=s.elements[a.el]||{},o=s.view,scale=(o.site_scale[q.site]??o.atom_scale)*(o.element_scale?.[a.el]??1);
 const h=['H','D'].includes(a.el);
 const ball=x=>({scale:vec(x,x,x).multiplyScalar(scale),radius:x*scale,rotation:quat()});
 if(a.el==='Q')return ball(clip(.16+.08*Math.abs(a.peak||0),.12,.42)*o.q_scale);
 if(style==='spacefill')return ball(el.vdw||1.7);
 if(style==='ellipsoid'||style==='ortep'){
    const {values,rotation,columns}=eigen(q.u);
    if(values.some(n=>n<=0))return {...ball(.15),npd:true};
    const axes=v(values.map(n=>Math.sqrt(n)*r*scale));
    return {scale:axes,rotation,radius:Math.cbrt(axes.x*axes.y*axes.z),columns,anisotropic:!!a.aniso};
 }
 if(style==='wire')return ball(.035);
 if(style==='sticks')return ball(o.bond_radius*1.18);
 if(o.radius==='vdw'||o.radius==='sfil')return ball(el.vdw||1.7);
 if(o.radius==='cov')return ball(el.cov||.7);
 if(['isot','isoth'].includes(o.radius))return ball(Math.sqrt(Math.max(.001,a.u))*r);
 return ball(h?.179:el.metal?.485:clip(.21+.132*(el.cov||.78),.26,.415));
}
export function orientation(along,up=yAxis){
 const z=along.clone().normalize(),x=up.clone().cross(z);
 if(x.length()<1e-6)x.copy(zAxis).cross(z);x.normalize();
 const y=z.clone().cross(x);
 return quat().setFromRotationMatrix(new T.Matrix4().makeBasis(x,y,z).transpose());
}
export function autoOrient(points,ratio){
 if(points.length<2)return quat();
 if(points.length>350)return orientation(vec(.65,.45,1),zAxis);
 const n=points.length;
 let best=-Infinity,answer=quat();
 const p=points.map(a=>a.pos);
 // Select a view with minimal atom overlap while keeping the long axis legible.
 const probes=n<90?140:40;
 for(let k=0;k<probes;k++){
  const z=k/probes,u=Math.sqrt(1-z*z),phi=k*2.39996323;
  const rot=orientation(vec(u*Math.cos(phi),u*Math.sin(phi),z));
  const t=p.map(x=>x.clone().applyQuaternion(rot));
  const mean=t.reduce((a,b)=>a.add(b),vec()).multiplyScalar(1/n);
  let dxx=0,dyy=0,dxy=0;
  for(const x of t){x.sub(mean);dxx+=x.x*x.x;dyy+=x.y*x.y;dxy+=x.x*x.y}
  let occlusion=0;
  for(let i=0;i<n;i++)for(let j=0;j<i;j++){
    const x=t[i],y=t[j],d2=(x.x-y.x)**2+(x.y-y.y)**2;
    const d=points[i].radius+points[j].radius+.22;
    if(d2<d*d)occlusion+=(1-d2/(d*d))*(points[i].radius+points[j].radius);
  }
  let axis=-.5*Math.atan2(2*dxy,dxx-dyy)+(ratio<.9?Math.PI/2:0);
  for(const spin of [-.34,.18,-.65,.64,0]){
    const a=axis+spin,c=Math.cos(a),s=Math.sin(a);
    let minx=Infinity,maxx=-Infinity,miny=Infinity,maxy=-Infinity;
    for(const o of t){
      let x=c*o.x-s*o.y,y=s*o.x+c*o.y;
      minx=Math.min(minx,x);miny=Math.min(miny,y);maxx=Math.max(maxx,x);maxy=Math.max(maxy,y);
    }
    const w=maxx-minx+.7,h=maxy-miny+.7;
    const score=-occlusion/Math.sqrt(n)-.18*Math.abs(Math.log(w/h/ratio))+.22*Math.log((dxx+dyy)/n+.01)+.07*Math.log(w*h)-.02*Math.abs(spin-.16);
    if(score>best){best=score;answer=quat().setFromAxisAngle(zAxis,a).multiply(rot)}
  }
 }
 return answer;
}
export function polyhedra(points,edges){
 const linked=new Map(),faces=[];
 for(const b of edges){
   for(const [a,c]of [[b.a,b.b],[b.b,b.a]])if(points[a]?.metal&&points[c]&&!points[c].h){
     if(!linked.has(a))linked.set(a,[]);linked.get(a).push(points[c].pos);
   }
 }
 for(const [site,p]of linked){
   if(p.length<3||p.length>24)continue;
   // Collect coplanar faces before triangulating square and polygonal facets.
   const hull=new Map();
   for(let i=0;i<p.length;i++)for(let j=0;j<i;j++)for(let k=0;k<j;k++){
      const n=p[j].clone().sub(p[i]).cross(p[k].clone().sub(p[i]));
      if(n.length()<1e-6)continue;n.normalize();
      const d=p.map(x=>x.clone().sub(p[i]).dot(n));
      if(d.some(x=>x>.025)&&d.some(x=>x<-.025))continue;
      const ids=d.map((x,l)=>Math.abs(x)<=.025?l:-1).filter(x=>x>=0);
      const key=ids.join(';');if(hull.has(key))continue;
      hull.set(key,true);
      const center=ids.reduce((q,x)=>q.add(p[x]),vec()).multiplyScalar(1/ids.length);
      const u=p[ids[0]].clone().sub(center).normalize(),v=n.clone().cross(u);
      let phi=x=>Math.atan2(p[x].clone().sub(center).dot(v),p[x].clone().sub(center).dot(u));
      ids.sort((a,b)=>phi(a)-phi(b));
      for(let l=2;l<ids.length;l++)faces.push([p[ids[0]],p[ids[l-1]],p[ids[l]]]);
   }
 }
 return faces;
}
