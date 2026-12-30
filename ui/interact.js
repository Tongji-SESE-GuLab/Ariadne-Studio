import {U,el,showError} from './common.js';
import {vec,clip,quat,xAxis,yAxis,zAxis,basisMatrix,pickData,v} from './geometry.js';

export function createInteraction(view){
  const node=view.host;
  const pointers=new Map();
  let drag=null,pinch=null,click=0,suppress=false;
  function cancelFit(){
    if(drag?.fit){drag=null;suppress=true;view.fitPreview(null)}
  }
  window.addEventListener('keydown',e=>{if(e.key==='Escape')cancelFit()},true);
  window.addEventListener('blur',cancelFit);
  function fitDrag(d,t){
    const f=d.fit;
    if(view.data!==f.state){cancelFit();return}
    const x=t.x-d.origin.x,y=t.y-d.origin.y;
    if(f.rotate){
      const scale=3.5/Math.max(180,Math.min(view.w,view.h));
      const a=(f.roll?vec(0,0,-x):vec(y,x,0)).multiplyScalar(scale).applyQuaternion(f.inverse);
      f.angles=a.clone().multiplyScalar(180/Math.PI);
      if(a.length()>1e-9)f.rotation.setFromAxisAngle(a.clone().normalize(),a.length());else f.rotation.identity()
    }else{
      f.translation=view.unproject(t.x,t.y,f.depth).sub(view.unproject(d.origin.x,d.origin.y,f.depth));
    }
    const shift=f.center.clone().add(f.translation).sub(f.center.clone().applyQuaternion(f.rotation));
    view.fitPreview(f.state.fit_sites,f.rotation,shift)
  }
  function zoom(delta,x,y){
    const old=view.zoom;
    view.zoom=clip(view.zoom*delta,.015,100);
    const change=(view.zoom/old-1)/view.scale;
    view.pan.x-=(x-view.w/2)*change;view.pan.y+=(y-view.h/2)*change;
    view.draw()
  }
  function p(e){const b=node.getBoundingClientRect();return {x:e.clientX-b.left,y:e.clientY-b.top}}
  function shift(dx,dy){view.pan.x+=dx/view.scale;view.pan.y-=dy/view.scale;view.draw()}
  function midpoint(){
    const [a,b]=[...pointers.values()];return {x:(a.x+b.x)/2,y:(a.y+b.y)/2,len:Math.max(.01,Math.hypot(a.x-b.x,a.y-b.y))}
  }
  node.addEventListener('wheel',e=>{
    e.preventDefault();
    if(!view.camera||drag?.fit)return;
    const {x,y}=p(e);
    if(e.shiftKey)shift(-e.deltaX,-e.deltaY);
    else zoom(Math.exp(-clip(e.deltaY,-180,180)*(e.ctrlKey?.01:e.deltaMode===1?.045:.002)),x,y);
    el('#hover').hidden=true;
  },{passive:false});
  node.addEventListener('contextmenu',e=>e.preventDefault());
  node.addEventListener('pointerdown',e=>{
    if(!view.camera)return;
    el('#hover').hidden=true;
    node.focus({preventScroll:true});node.setPointerCapture(e.pointerId);
    const t=p(e);pointers.set(e.pointerId,t);
    if(pointers.size===1){
      let type=U.tool;
      if(e.button===2||e.button===1||e.altKey)type='pan';else if(e.shiftKey&&type==='select')type='box';
      const hit=view.hit(t.x,t.y);
      if(type==='move'&&(!hit||view.channel!=='structure'||U.preview))type='select';
      drag={origin:t,last:t,type,button:e.button,hit,moved:false,add:e.shiftKey||e.ctrlKey||e.metaKey};
      if(type==='fit'&&!U.preview&&view.channel==='structure'&&(view.data.fit_sites?.length||view.data.fit_warning)){
        const s=view.data;
        const roll=e.ctrlKey||e.metaKey,rotate=roll||e.shiftKey;
        const selected=hit?.p?.primary&&s.selection.includes(hit.p.site);
        if(rotate||selected){
          if(s.fit_warning){showError(new Error(s.fit_warning));drag=null;return}
          const center=s.fit_sites.reduce((p,i)=>p.add(v(s.atoms[i].p)),vec()).multiplyScalar(1/s.fit_sites.length).applyMatrix3(basisMatrix(s));
          drag.fit={state:s,center,rotate,roll,depth:view.project(center).z,inverse:view.q.clone().invert(),translation:vec(),angles:vec(),rotation:quat()}
        }
      }
      suppress=false;
    }else{
      cancelFit();pinch=midpoint();suppress=true;drag=null;view.dragBox=null
    }
  });
  node.addEventListener('pointermove',e=>{
    const t=p(e);
    if(!pointers.has(e.pointerId)){if(!pointers.size)view.hoverAt(t.x,t.y);return}
    pointers.set(e.pointerId,t);
    if(pointers.size>=2&&pinch){
      const v=midpoint();zoom(v.len/pinch.len,v.x,v.y);shift(v.x-pinch.x,v.y-pinch.y);pinch=v;return
    }
    if(!drag||suppress)return;
    const D=drag,dx=t.x-D.last.x,dy=t.y-D.last.y;
    if(!D.moved&&Math.hypot(t.x-D.origin.x,t.y-D.origin.y)<(e.pointerType==='touch'?7:3))return;
    D.moved=true;D.last=t;
    if(D.fit)fitDrag(D,t);
    else if(D.type==='pan')shift(dx,dy);
    else if(D.type==='box'){
      view.dragBox={x:D.origin.x,y:D.origin.y,w:t.x-D.origin.x,h:t.y-D.origin.y};view.draw();
    }else if(D.type==='move'){
      const x=D.hit;
      const dest=view.unproject(x.x+t.x-D.origin.x,x.y+t.y-D.origin.y,x.z);
      view.annotations=[{points:[x.p.pos,dest],width:2.5,color:'#bc785e',dash:true}];view.draw();
      D.delta=dest.sub(x.p.pos).applyMatrix3(basisMatrix(view.data).invert())
    }else if(e.ctrlKey||e.metaKey)view.rotate(zAxis,-dx*.012);
    else{
      const r=3.3/Math.max(200,Math.min(view.w,view.h));
      view.q=quat().setFromAxisAngle(yAxis,dx*r).multiply(quat().setFromAxisAngle(xAxis,dy*r)).multiply(view.q);view.draw();
    }
  });
  async function end(e){
    pointers.delete(e.pointerId);
    if(pointers.size<2)pinch=null;
    if(!drag||suppress||e.type==='pointercancel'){cancelFit();drag=null;view.dragBox=null;view.draw();return}
    const D=drag,t=p(e);drag=null;
    if(D.moved){
      if(D.fit){
        const f=D.fit;view.fitPreview(null);
        if(view.data!==f.state||f.translation.length()+f.angles.length()<1e-8)return;
        const split=f.state.view.mode.split(/\s+/).find(s=>s==='-s'||s.startsWith('-s='));
        const values=[...f.translation.toArray(),...f.angles.toArray()].map(x=>x.toFixed(9));
        const command=['fitmove',...values,...(split?[split]:[])].join(' ');
        await view.events.command(command,f.state)
      }else if(D.type==='box'&&view.dragBox){
        const a=view.dragBox;
        const picks=view.projected.filter(x=>(x.x-a.x)*(x.x-a.x-a.w)<=0&&(x.y-a.y)*(x.y-a.y-a.h)<=0).map(t=>t.p);
        view.dragBox=null;view.draw();
        await view.events.box(picks,D.add);
      }else if(D.type==='move'&&D.delta){
        if(!D.hit.p.primary){view.update(view.data);throw Error('拖动前请先采用该对称副本')}
        const command='move '+D.delta.toArray().map(x=>x.toFixed(8)).join(' ')+' #'+(D.hit.p.site+1);
        await view.events.command(command);
      }
      return
    }
    const hit=view.hit(t.x,t.y),bond=!hit?view.bondAt(t.x,t.y):null;
    if(D.button===2){await view.events.context(e.clientX,e.clientY,hit?.p,bond);return}
    if(D.button===1)return;
    const double=performance.now()-click<290&&hit?.p?.key&&hit?.p?.key===view.lastClick;
    click=performance.now();view.lastClick=hit?.p?.key;
    await view.events.pick(hit?.p,bond,D.add,!!double)
  }
  node.addEventListener('pointerup',e=>end(e).catch(showError));
  node.addEventListener('pointercancel',e=>end(e).catch(showError));
  node.addEventListener('pointerleave',()=>{el('#hover').hidden=true});
}
