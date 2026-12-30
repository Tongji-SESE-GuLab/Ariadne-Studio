import {U,el,esc,fmt,btn,field,select,input,check,openDialog,download,binary,safeBase,val,checked,readN,mapNames,csv} from './common.js';
import {v,clip} from './geometry.js';

// The basis in the plane is generally oblique. Work in Cartesian ångströms,
// inverse-map each pixel to fractional coordinates and sample periodically.
export async function sectionMap(){
 const g=U.s.grid;
 if(!g)throw Error('请先生成网格');
 const d=g.dims,values=new Float32Array(await binary('grid'));
 if(values.length!==d[0]*d[1]*d[2])throw Error('网格尺寸与数据不符');
 const units=g.info.units||(g.kind==='void'?'':'e/Å³');
 openDialog('平面切片 · '+(mapNames[g.kind]||g.kind),
  `<div class="actions mb">${select('slice-axis',[[2,'ab 面'],[1,'ac 面'],[0,'bc 面']],2,'平面')}${input('slice-index',0,'range','class="stretch" min="0" step="1" aria-label="切片位置"')}<small id="slice-position"></small>${check('slice-atoms','位点',true)}</div>
   <canvas width="1100" height="660" id="section-map" aria-label="网格切片"></canvas>
   <div class="between mt"><small id="slice-value">移动光标读取坐标和值</small>${g.kind==='void'?'':field('色阶 (σ)',input('slice-sd',4,'number','min=".01" max="100" step=".25" style="width:80px"'))}</div>`,
  'large',btn('slice-csv','数据 CSV','download')+btn('slice-png','图片 PNG','image','primary'));
 const canvas=el('#section-map'),c=canvas.getContext('2d'),range=el('#slice-index'),xyz='xyz',basis='abc';
 let k=2,i,j,n,pixelAt,pos,label,scale,amplitude;
 const value=(x,y)=>{
   const p=[0,0,0];p[i]=(x+d[i])%d[i];p[j]=(y+d[j])%d[j];p[k]=n;
   return values[p[0]+d[0]*(p[1]+d[1]*p[2])]
 };
 const between=(x,y)=>{
   const a=x*d[i],b=y*d[j],u=Math.floor(a),w=Math.floor(b),s=a-u,t=b-w;
   return (1-t)*((1-s)*value(u,w)+s*value(u+1,w))+t*((1-s)*value(u,w+1)+s*value(u+1,w+1))
 };
 function render(){
   n=+range.value;
   [i,j]=[0,1,2].filter(x=>x!==k);
   const a=v(U.s.basis[i]),b=v(U.s.basis[j]),width=a.length(),offset=a.dot(b)/width,height=Math.sqrt(Math.max(0,b.lengthSq()-offset*offset));
   label=xyz[k]+' = '+fmt(n/d[k],4);
   el('#slice-position').textContent=label+'   ·   '+(n+1)+' / '+d[k];
   const W=canvas.width,H=canvas.height;
   scale=Math.min((W-135)/(width+Math.abs(offset)),(H-160)/height);
   const x0=(W-scale*(width+offset))/2,y0=(H+scale*height)/2-14;
   pos=(u,w)=>[x0+scale*(width*u+offset*w),y0-scale*height*w];
   pixelAt=(x,y)=>{const w=(y0-y)/scale/height,u=((x-x0)/scale-offset*w)/width;return[u,w]};
   const buffer=c.createImageData(W,H),rgba=buffer.data;rgba.fill(255);
   amplitude=g.kind==='void'?1:Math.max(1e-10,g.sigma*(+val('slice-sd')||4));
   const rgb=[0,1,2],colors=[[190,48,88],[0,132,124]];
   for(let y=0;y<H;y++){
     for(let x=0;x<W;x++){
       const [u,w]=pixelAt(x+.5,y+.5);if(u<0||w<0||u>1||w>1)continue;
       const t=between(u,w)/amplitude,target=colors[+(t>=0)],ratio=Math.min(1,Math.abs(t));
       for(const h of rgb)rgba[4*(y*W+x)+h]=247+(target[h]-247)*ratio;
     }
   }
   c.putImageData(buffer,0,0);
   c.beginPath();c.moveTo(...pos(0,0));c.lineTo(...pos(1,0));c.lineTo(...pos(1,1));c.lineTo(...pos(0,1));c.closePath();c.strokeStyle='#607276';c.lineWidth=1.6;c.stroke();
   c.fillStyle='#314347';c.font='22px system-ui';c.textAlign='center';
   c.fillText(basis[i]+'   '+fmt(width,3)+' Å',pos(.5,0)[0],y0+30);
   const m=pos(0,.5);c.save();c.translate(...m);c.rotate(Math.atan2(-height,offset));c.fillText(basis[j]+'   '+fmt(b.length(),3)+' Å',0,-16);c.restore();
   c.fillText((mapNames[g.kind]||g.kind)+'     '+label,W/2,31);
   if(checked('slice-atoms')){
     const distance=U.s.volume/(width*height);
     const used=new Set();
     const rot=U.s.ops;
     const seen=U.s.scene.atoms;
     for(const a of seen){
       const p=a.frac;let z=p[k]-n/d[k];z-=Math.round(z);
       if(Math.abs(z)*distance>Math.max(.45,distance/d[k]/2))continue;
       const xy=pos(p[i]-Math.floor(p[i]),p[j]-Math.floor(p[j]));
       const key=xy.map(Math.round).join();if(used.has(key))continue;used.add(key);
       c.fillStyle='#213438';c.strokeStyle='#ffffff';c.lineWidth=4;
       c.beginPath();c.arc(...xy,4,0,2*Math.PI);c.stroke();c.fill();
       const name=U.s.keys[a.site];c.font='bold 17px system-ui';c.strokeText(name,xy[0],xy[1]-10);c.fillText(name,xy[0],xy[1]-10);
     }
   }
   c.font='18px system-ui';const left=W/2-150,grad=c.createLinearGradient(left,0,left+300,0);
   if(g.kind!=='void'){grad.addColorStop(0,'#b66965');grad.addColorStop(.5,'#f7f7f7')}else grad.addColorStop(0,'#f7f7f7');
   grad.addColorStop(1,'#568474');c.fillStyle=grad;c.fillRect(left,H-41,300,14);
   c.fillStyle='#435559';c.textAlign='right';c.fillText(g.kind==='void'?'0':'−'+fmt(amplitude,3),left-14,H-28);c.textAlign='left';c.fillText(fmt(amplitude,3)+' '+units,left+314,H-28);
 }
 function orient(){
   k=+val('slice-axis');range.max=d[k]-1;range.value=0;render()
 }
 let requested=false;
 const schedule=()=>{if(requested)return;requested=true;requestAnimationFrame(()=>{requested=false;if(canvas.isConnected)render()})};
 el('#slice-axis').onchange=orient;
 range.oninput=el('#slice-atoms').onchange=schedule;
 if(el('#slice-sd'))el('#slice-sd').onchange=schedule;
 canvas.onpointermove=e=>{
   const b=canvas.getBoundingClientRect(),[u,w]=pixelAt((e.clientX-b.left)*canvas.width/b.width,(e.clientY-b.top)*canvas.height/b.height);
   if(u<0||w<0||u>1||w>1)return;
   const f=[0,0,0];f[k]=n/d[k];f[i]=u;f[j]=w;
   el('#slice-value').textContent='('+f.map(q=>fmt(q,4)).join(', ')+')    '+fmt(between(u,w),5)+' '+units
 };
 U.saveSlice=async format=>{
    const name=safeBase()+'-'+g.kind+'-'+xyz[k]+n+'.'+format;
    if(format==='png')return canvas.toBlob(b=>download(b,name));
    const data=[[xyz[i],xyz[j],xyz[k],'value ('+units+')']];
    for(let y=0;y<d[j];y++)for(let x=0;x<d[i];x++)data.push([x/d[i],y/d[j],n/d[k],value(x,y)]);
    download(csv(data),name,'text/csv')
 };
 orient()
}
