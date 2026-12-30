import {placeLabels} from './placement.js';

import {v,vec,clip,key,code,xAxis,yAxis,zAxis,basisMatrix,principalAxes} from './geometry.js';

function path(c,points,closed=false){
 c.beginPath();for(let i=0;i<points.length;i++){
   const p=points[i];if(i)c.lineTo(p.x,p.y);else c.moveTo(p.x,p.y)
 }
 if(closed)c.closePath();
}
function segments(view,c,line){
 c.setLineDash(line.dash?[5,4]:[]);c.strokeStyle=line.color;c.lineWidth=line.width||1;
 for(let j=1;j<line.points.length;j+=2){
   path(c,[view.project(line.points[j-1]),view.project(line.points[j])]);c.stroke()
 }
 c.setLineDash([])
}
function disk(c,x,y,r){c.beginPath();c.arc(x,y,r,0,2*Math.PI)}
export function ellipse(p,t,view){
 if(!p.columns)return {rx:t.r,ry:t.r,angle:0};
 let a=0,b=0,d=0;
 p.columns.forEach((axis,i)=>{
  const v=axis.clone().applyQuaternion(view.q).multiplyScalar(p.scale.getComponent(i)*t.f);
  a+=v.x*v.x;b-=v.x*v.y;d+=v.y*v.y
 });
 const s=(a+d)/2,k=Math.hypot((a-d)/2,b);
 return {rx:Math.sqrt(Math.max(.16,s+k)),ry:Math.sqrt(Math.max(.16,s-k)),angle:Math.atan2(2*b,a-d)/2}
}
// At a point A x on an ellipsoid, the outward normal is A^-T x.
// Project the visible arcs, including the finite camera correction.
export function sections(p,view){
 if(!p.columns||!p.anisotropic)return [];
 const output=[];
 const sight=view.camera.isPerspectiveCamera?view.camera.position.clone().applyMatrix4(view.world.matrixWorld.clone().invert()).sub(p.pos):zAxis.clone().applyQuaternion(view.q.clone().invert());
 const threshold=view.camera.isPerspectiveCamera?1:0;
 const d=p.columns.map((a,i)=>sight.dot(a)/p.scale.getComponent(i));
 if(p.rings)for(let i=0;i<3;i++){
   const j=(i+1)%3,len=Math.hypot(d[i],d[j]);if(len<=threshold)continue;
   const start=Math.atan2(d[j],d[i]),angle=Math.acos(threshold/len);
   const points=[];
   for(let k=0;k<=42;k++){
     const u=start+angle*(k/21-1);
     const pt=p.pos.clone().addScaledVector(p.columns[i],p.scale.getComponent(i)*Math.cos(u)).addScaledVector(p.columns[j],p.scale.getComponent(j)*Math.sin(u));
     points.push(view.project(pt))
   }
   output.push({points,color:'#323232',width:.87,opacity:.51});
 }
 if(p.axes)for(const line of principalAxes(p)){
    const [a,b]=line.points;
    for(const x of [a,b])output.push({points:[view.project(p.pos.clone().lerp(x,1/1.78)),view.project(x)],color:line.color,width:1.7,opacity:1})
 }
 return output
}
function drawSections(p,view,c){
 c.save();
 for(const l of sections(p,view)){
    c.strokeStyle=l.color;c.globalAlpha=l.opacity;c.lineWidth=l.width;
    path(c,l.points);c.stroke();
 }
 c.restore()
}
export function paintFlat(view,c){
 // Depth-sort the same 3-D coordinates if a machine lacks WebGL 2.
 const draw=[];
 for(const t of view.lines)segments(view,c,t);
 for(const tri of view.faces){
   path(c,tri.map(p=>view.project(p)),true);c.fillStyle='#60888a44';c.fill();
 }
 if(view.channel==='structure')for(const surf of view.surfaces||[]){
   const x=surf.array;
   c.fillStyle=surf.color;c.strokeStyle=surf.color;c.lineWidth=.6;c.globalAlpha=.3;
   for(let i=0;i<x.length;i+=18){
     const point=k=>view.project(vec(x[i+k],x[i+k+1],x[i+k+2]));
     path(c,[point(0),point(6),point(12)],true);c.fill();c.stroke()
   }c.globalAlpha=1
 }
 for(const b of view.bonds){
  const a=view.project(b.a),z=view.project(b.b);
  draw.push({z:(a.z+z.z)*.5+1e-7,a,b:z,color:b.color,r:b.radius*a.f})
 }
 for(const p of view.atoms){
   const t=view.project(p.pos);t.r=t.f*p.radius;
   draw.push({...t,p})
 }
 draw.sort((a,b)=>b.z-a.z);
 for(const t of draw){
  if(t.z>1||t.z< -1)continue;
  if(t.b){
    const {a,b}=t;
    c.lineCap='round';c.lineWidth=Math.max(.9,t.r*2);c.strokeStyle=t.color;path(c,[a,b]);c.stroke();
    if(t.r>2){c.lineWidth=t.r*.6;c.strokeStyle='#ffffff42';c.stroke()}continue
  }
  const {x,y,p,r}=t;if(r>2e4)continue;
  if(r<3||view.channel==='reciprocal'){disk(c,x,y,Math.max(r,1));c.fillStyle=p.color;c.fill();continue}
  const {rx,ry,angle}=ellipse(p,t,view);
  c.save();c.translate(x,y);c.rotate(angle);c.scale(rx,ry);
  disk(c,0,0,1);
  const finish=view.data.view.finish;
  if(finish==='flat'){c.fillStyle=p.color;c.fill();c.restore();drawSections(p,view,c);continue}
  const g=c.createRadialGradient(-.36,-.42,.006,-.12,-.2,1.19);
  g.addColorStop(0,finish==='matte'?p.color:'#fff');g.addColorStop(finish==='gloss'?.18:.32,p.color);g.addColorStop(.7,p.color);g.addColorStop(1,'#3a3a3a');
  c.fillStyle=g;c.fill();
  const gloss=c.createLinearGradient(0,-.8,0,.98);gloss.addColorStop(0,'#ffffff29');gloss.addColorStop(.46,'#ffffff00');gloss.addColorStop(.9,'#11111139');
  c.fillStyle=gloss;c.fill();c.restore();drawSections(p,view,c)
 }
}
export function paintAxes(view,c){
 const r=Math.max(10,Math.min(32,view.w/15,view.h/16)),x=r+28,y=view.h-r-27;
 const tags=[];
 const a=basisMatrix(view.data);
 if(view.channel==='reciprocal')a.invert().transpose();
 const colors=view.dark?['#e6a19c','#96c8b7','#94b4d2']:['#ac5d57','#508572','#4d7095'];
 const axes=[xAxis,yAxis,zAxis].map((b,i)=>({i,t:b.clone().applyMatrix3(a).normalize().applyQuaternion(view.q)})).sort((p,q)=>p.t.z-q.t.z);
 c.save();c.lineCap='round';c.textAlign='center';c.textBaseline='middle';c.font='italic 600 15px Georgia,serif';
 for(const {i,t}of axes){
   const dx=t.x*r,dy=-t.y*r,L=Math.hypot(dx,dy);
   c.fillStyle=c.strokeStyle=colors[i];c.lineWidth=2.2;
   if(L<4){disk(c,x,y,4);c.stroke()}
   else{
     path(c,[{x,y},{x:x+dx,y:y+dy}]);c.stroke();
     const u=dx/L,v=dy/L;
     path(c,[{x:x+dx+4*u,y:y+dy+4*v},{x:x+dx-3*u-3*v,y:y+dy-3*v+3*u},{x:x+dx-3*u+3*v,y:y+dy-3*v-3*u}],true);c.fill()
   }
   const label='abc'[i]+(view.channel==='reciprocal'?'*':'');
   const width=c.measureText(label).width;
   let px=0,py=0;
   for(const delta of [0,.36,-.36,.78,-.78,1.3,-1.3,Math.PI]){
     const angle=(L>4?Math.atan2(dy,dx):-Math.PI/2)+delta;
     const xx=x+dx+Math.cos(angle)*14,yy=y+dy+Math.sin(angle)*14;
     px=Math.max(width/2+2,Math.min(view.w-width/2-2,xx));
     py=Math.max(9,Math.min(view.h-9,yy));
     if(tags.every(t=>Math.abs(px-t.x)>(width+t.w)/2+2||Math.abs(py-t.y)>15)&&Math.hypot(px-x,py-y)>9)break;
   }
   tags.push({x:px,y:py,w:width,label,color:colors[i]});
 }
 disk(c,x,y,3.4);c.fillStyle=view.dark?'#f9fcfc':'#526468';c.fill();
 for(const t of tags){c.fillStyle=t.color;c.fillText(t.label,t.x,t.y)}c.restore();
}
function pill(c,x,y,w,h,r){c.beginPath();c.roundRect(x,y,w,h,r)}
export function paintLabels(view,c,includeSelection=true){
 const s=view.data,info=view.annotations;
 for(const a of info)segments(view,c,a);
 const picks=s.picked.length?new Map(s.picked.map((p,i)=>[key(p),i])):null;
 const sel=new Map(s.selection.map((n,i)=>[n,i]));
 const labels=view.labels.slice(),reserved=[];
 if(view.channel==='structure'&&includeSelection){
   for(const t of view.projected){
     const id=picks?picks.get(t.p.key):sel.get(t.p.site);
     if(id===undefined||t.z< -1||t.z>1)continue;
     const {x,y,r}=t;
     const e=ellipse(t.p,t,view);
     c.beginPath();c.ellipse(x,y,e.rx+4,e.ry+4,e.angle,0,2*Math.PI);
     c.lineWidth=4.6;c.strokeStyle='#ffffffeb';c.stroke();c.lineWidth=2.5;c.strokeStyle='#3e6a72';c.stroke();
     if((picks?.size??sel.size)<=15){
      if((picks?.size??sel.size)>1){
        const X=x+r*.78,Y=y-r*.78;
        reserved.push({x:X,y:Y,w:18,h:18});disk(c,X,Y,8);c.fillStyle='#3d666b';c.fill();c.fillStyle='#fff';c.font='bold 10px system-ui';c.textAlign='center';c.textBaseline='middle';c.fillText(String(id+1),X,Y+.3)
      }
      if(!labels.some(l=>l.key===t.p.key))labels.push({pos:t.p.pos,radius:t.p.radius,text:s.keys[t.p.site]+(t.p.primary?'':'@'+code(t.p)),kind:'selected'})
     }
   }
 }
 if(view.peak){
   const {pos,label,site}=view.peak;
   const a=view.project(pos);
   reserved.push({x:a.x,y:a.y,w:36,h:36});
   if(label)labels.unshift({pos,radius:14/Math.max(.1,a.f),text:label,kind:'info'});
   if(site&&label){
     const near=view.atoms.find(p=>s.keys[p.site]===site.near&&Math.abs(pos.distanceTo(p.pos)-site.distance)<.002);
     if(near){
       segments(view,c,{points:[pos,near.pos],dash:true,width:1.7,color:view.dark?'#ffe1ba':'#734e34'});
       const i=labels.findIndex(t=>t.key===near.key);
       if(i>=0)labels.splice(i,1);
       labels.unshift({pos:near.pos,radius:near.radius,text:site.near+'  '+site.distance.toFixed(3)+' Å',kind:'selected'})
     }
   }
   for(const [ink,width] of [['#ffffffdd',4],['#915a32',2]]){
      disk(c,a.x,a.y,11);c.strokeStyle=ink;c.lineWidth=width;c.stroke();
      for(const k of [-1,1]){path(c,[{x:a.x+k*7,y:a.y},{x:a.x+k*16,y:a.y}]);c.stroke();path(c,[{x:a.x,y:a.y+k*7},{x:a.x,y:a.y+k*16}]);c.stroke()}
   }
 }
 const font=clip(s.view.font,7,48);
 c.save();c.textBaseline='middle';c.textAlign='center';c.font='600 '+font+'px "Avenir Next",system-ui,sans-serif';
 const chosen=placeLabels(view,c,labels,font,reserved);
 for(const {item,x,y,w,h,leader} of chosen){
    if(leader){c.lineWidth=1;c.strokeStyle=view.dark?'#dbedf1':'#637a7f';path(c,leader);c.stroke()}
    if(item.kind){
     pill(c,x-w/2,y-h/2,w,h,5);c.fillStyle=item.kind==='selected'?'#3f777c':'#283d41';c.fill();c.fillStyle='#fff';
    }else{
     c.lineJoin='round';c.strokeStyle=view.dark?'#202c2e':'#f8fafb';c.lineWidth=3.5;c.strokeText(item.text,x,y);
     c.fillStyle=view.dark?'#fff':'#2b3d41'
    }c.fillText(item.text,x,y)
 }
 if(view.dragBox){
    const {x,y,w,h}=view.dragBox;
    c.fillStyle='#3d666b1a';c.strokeStyle='#3d666b';c.setLineDash([5,3]);c.lineWidth=1.4;c.fillRect(x,y,w,h);c.strokeRect(x,y,w,h)
 }
 c.restore();
}
