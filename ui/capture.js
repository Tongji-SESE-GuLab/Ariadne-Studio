import {placeLabels} from './placement.js';
import * as T from './vendor/three.module.min.js';
import {U,el,esc,fmt,num,icon,iconButton,btn,select,check,field,input,sub,hint,table,row,api,guard,readN,checked,val,toast,openDialog,closeDialog,fetchFile,download,safeBase,binary} from './common.js';
import {v,vec,quat,yAxis,zAxis,clip} from './geometry.js';
import {paintAxes,paintLabels,paintFlat,ellipse,sections} from './projection.js';
import {powderAction} from './results.js';
const outputs=[
 ['结构与精修',[['cif','CIF'],['full-cif','CIF 含附件','cif'],['geometry-cif','CIF 含几何表','cif'],['res','SHELX RES'],['ins','SHELX INS'],['p4p','晶胞 P4P'],['crs','晶胞与晶面 CRS'],['json','结构 JSON']]],
 ['分子与坐标',[['xyz','晶体 XYZ'],['visible-xyz','可见片段 XYZ','xyz'],['pdb','PDB · ANISOU'],['mmcif','PDBx/mmCIF'],['mol','MOL'],['mol2','MOL2'],['sdf','SDF'],['csv','坐标 CSV']]],
 ['衍射与密度',[['hkl','HKL'],['mtz','合并 MTZ'],['unmerged-mtz','未合并 MTZ','mtz'],['fcf','FCF'],['reflections','反射 CSV','csv'],['fab','掩膜 FAB'],['ccp4','CCP4 网格'],['obj','OBJ 等值面']]],
 ['原子散射',[['tsc','TSC 文本'],['tscb','TSCB 二进制'],['har-cif','计算用 CIF','cif'],['cluster-xyz','晶体簇 XYZ','xyz']]],
 ['投稿与归档',[['deposit','投稿归档包','zip'],['metacif','实验信息','cif'],['cifextract','原始附件','zip'],['publication','归档检查','json']]],
 ['报告与项目',[['docx','Word 表格'],['html','打印报告'],['tables','CSV 表格','zip'],['validation','检查 JSON','json'],['history','历史 JSON','json'],['bundle','完整数据包','zip'],['ariadne','项目存档'],['macros','用户宏','json'],['ata','原子环境库']]]
];
export function exportDialog(){
 const s=U.s;
 const unavailable=k=>(['tsc','tscb'].includes(k)&&!s.tsc)||(k==='cifextract'&&!s.originals.some(n=>/\.(?:m?cif|mmcif|metacif|cif_od)$/i.test(n)))||(['hkl','mtz','unmerged-mtz','reflections','fcf'].includes(k)&&!s.reflections)||(['mtz','unmerged-mtz'].includes(k)&&s.reflections?.format===5)||(['ccp4','obj'].includes(k)&&!s.grid)||(k==='fab'&&!s.has_fab);
 const list=outputs.map(([title,values])=>`<div class="section">${sub(title)}<div class="grid3">${values.map(([k,l])=>btn('export:'+k,l,'download','',unavailable(k)?'disabled':'')).join('')}</div></div>`).join('');
 openDialog('导出 '+s.file,`<div class="grid2">${btn('picture','当前视图','camera','primary lg')}${btn('originals','项目文件','folder-open','lg')}</div>`+list,'medium')
}
export async function exportFormat(kind,name){
 if(kind==='svg'){if(U.tab==='powder')return powderAction('svg');return vector('svg',name)}
 if(kind==='ariadne')await U.events.syncCamera();
 const item=outputs.flatMap(([k,items])=>items).find(q=>q[0]===kind);let option={};
 const suffix=item?.[2]||kind;
 if(kind==='obj'){
   const g=U.s.grid;if(!g)throw Error('请先计算密度网格');
   const negative=U.maps.negative&&!U.maps.positive;option={level:g.kind==='void'?0:g.sigma*U.maps.level*(negative?-1:1),negative,bounds:U.view.mapBounds};
 }
 const out=name||safeBase()+(suffix!==kind?'-'+kind:'')+'.'+suffix;
 await fetchFile(kind,out,option);closeDialog()
}
export function pictureDialog(){
 if(U.tab==='powder')return powderAction('svg');
 const body=field('输出格式',select('picture-format',[['png','PNG 位图'],['jpg','JPEG 位图'],['bmp','BMP 位图'],['svg','SVG 矢量图'],['ps','PostScript'],['pov','POV-Ray 场景'],['gltf','glTF 3D 场景']],'png'))+
 field('像素宽度',input('pic-width',Math.round(U.view.w*2),'number','min="200" max="10000"'))+
 field('分辨率 (dpi)',input('pic-dpi',300,'number','min="1" max="4800"'))+
 `<div class="grid2 mt">${check('transparent','透明背景',true)}${check('capture-labels','包含标注',true)}${check('capture-scale','晶轴与标尺',false)}${check('stereo','左右立体图',false)}</div>`+
 hint('位图保留当前可见的等值面与光照。SVG 和 PostScript 分别绘制每个原子和连接。');
 openDialog('导出结构图',body,'',btn('close','取消')+btn('capture','导出','download','primary'))
}
export async function picture(){
 const kind=val('picture-format');
 const opt={width:readN('pic-width'),dpi:readN('pic-dpi'),labels:checked('capture-labels'),transparent:checked('transparent'),axes:checked('capture-scale'),stereo:checked('stereo')};
 await savePicture(kind,undefined,opt);closeDialog()
}
export async function commandExport(p){
 const args=p.args||[],first=args[0]||'',file=/^[^<>:\/\\]+(?:\.\w+)$/.test(first)?first:undefined;
 const ext=file?.split('.').at(-1).toLowerCase();
 if(p.format.startsWith('pict')||p.format==='svg'){
    const kind=({pictps:'ps',pictpr:'pov',svg:'svg'})[p.format]||ext||'png';
    const num=args.filter(x=>!x.startsWith('-')&&Number.isFinite(Number(x))).map(Number)[0]||((p.format==='pict')?2:1);
    const arg=(k,d)=>Number(args.find(x=>x.startsWith('-'+k+'='))?.split('=')[1])||d;
    return savePicture(kind,file,{width:Math.round(num<10?num*U.view.w:num),dpi:arg('dpi',300),labels:true,axes:false,stereo:p.format==='picts',angle:arg('a',6),gap:arg('s',10),transparent:args.includes('-nbg')})
 }
 if(p.format==='project-file')return fetchFile(p.format,p.name.split(/[\\/]/).at(-1),{source:p.source});
 if(p.format==='simulated-hkl')return fetchFile(p.format,p.name,{d_min:p.d_min,wavelength:p.wavelength,multiplier:p.multiplier});
 if(p.format==='hklcreate')return exportFormat('hkl',p.name);
 if(p.format==='fcfcreate')return fetchFile('fcf',p.name||safeBase()+'.fcf',{list:p.list,convert:p.convert,scale:p.scale,merge_method:p.merge_method,dispersion:p.dispersion});
 if(['tsc','tscb','har-cif','cluster-xyz'].includes(p.format))return fetchFile(p.format,p.name,{sites:p.sites,radius:p.radius});
 if(p.format==='ata')return fetchFile('ata',p.name||safeBase()+'.ata');
 if(p.format==='cifextract')return fetchFile('cifextract',file||safeBase()+'-source.zip',{source:p.source,block:p.block});
 const f=({deposit:'deposit',metacif:'metacif',cif2doc:'docx',cif2tab:'tables',res:'res',cifcreate:'full-cif',fcfcreate:'fcf',hklcreate:'hkl',table:'tables',report:'html'})[p.format]||ext||(p.format==='save'?'ariadne':null);
 if(!f)return exportDialog();
 return exportFormat(f,file)
}
function bmp(canvas){
 const w=canvas.width,h=canvas.height,row=(w*3+3)&~3,n=54+h*row;
 const out=new Uint8Array(n);const d=new DataView(out.buffer);const set=(i,v)=>d.setUint32(i,v,true);
 out.set([66,77]);set(2,n);set(10,54);set(14,40);set(18,w);set(22,h);set(26,(24<<16)+1);set(34,h*row);
 const x=canvas.getContext('2d').getImageData(0,0,w,h).data;
 for(let j=0;j<h;j++)for(let i=0;i<w;i++){const a=((h-1-j)*w+i)*4,b=54+j*row+3*i;out[b]=x[a+2];out[b+1]=x[a+1];out[b+2]=x[a]}
 return out
}
function withDpi(b,dpi){
 const out=new Uint8Array(b.length+21),chunk=new Uint8Array(21),d=new DataView(chunk.buffer);
 d.setUint32(0,9);chunk.set([112,72,89,115],4);d.setUint32(8,Math.round(dpi/.0254));d.setUint32(12,Math.round(dpi/.0254));chunk[16]=1;
 let crc=0xffffffff;
 for(const n of chunk.slice(4,17)){crc^=n;for(let m=0;m<8;m++)crc=(crc>>>1)^((crc&1)?0xedb88320:0)}
 d.setUint32(17,~crc);
 const has=b[37]===112&&b[38]===72&&b[39]===89&&b[40]===115;
 out.set(b.slice(0,33));out.set(chunk,33);out.set(b.slice(has?54:33),54);return has?out.subarray(0,b.length):out
}
async function savePicture(kind,name,o){
 if(kind==='jpeg')kind='jpg';
 if(!['jpg','png','bmp','svg','ps','pov','gltf'].includes(kind))throw Error('请选用 PNG、JPEG、BMP、SVG、PS、POV 或 glTF');
 if(U.tab==='powder')return powderAction('svg');
 const view=U.view;const file=name||safeBase()+'.'+kind;
 if(kind==='svg'||kind==='ps'||kind==='pov')return vector(kind,file,o);
 if(kind==='gltf')return gltf(file);
 const w=Math.round(o.width),h=Math.round(w*view.h/view.w);
 if(w<100||w>10000||w*h>45000000)throw Error('请将输出宽度设为 100–10000 像素，单幅不超过 4500 万像素');
 const total=o.stereo?2:1;
 const gap=o.stereo?Math.round(w*clip((o.gap??10)/100,0,1)):0;
 const canvas=document.createElement('canvas');canvas.width=w*total+gap;canvas.height=h;
 const c=canvas.getContext('2d');
 if(!o.transparent||kind!=='png'){c.fillStyle=view.background;c.fillRect(0,0,canvas.width,h)}
 const q=view.q.clone(),scale=w/view.w;
 try{
    for(let i=0;i<total;i++){
       if(o.stereo)view.q=quat().setFromAxisAngle(yAxis,(i*2-1)*(o.angle||6)*Math.PI/180).multiply(q);
       view.updateCamera();const offset=i*(w+gap);
       c.save();c.setTransform(scale,0,0,scale,offset,0);c.beginPath();c.rect(0,0,view.w,view.h);c.clip();
       if(view.renderer){
          const gl=view.renderer;
          gl.setPixelRatio(1);gl.setSize(w,h,false);gl.render(view.scene,view.camera);
          c.drawImage(gl.domElement,0,0,view.w,view.h)
       }else paintFlat(view,c);
       if(o.labels)paintLabels(view,c,false);
       if(o.axes){
         paintAxes(view,c);const bar=el('#scale i');if(bar){
           const end=view.w-24,y=view.h-25;const len=parseFloat(bar.style.width);c.lineWidth=1.2;c.strokeStyle=c.fillStyle=view.dark?'white':'#506165';c.beginPath();c.moveTo(end-len,y-5);c.lineTo(end-len,y);c.lineTo(end,y);c.lineTo(end,y-5);c.stroke();
           c.textAlign='center';c.font='13px system-ui';c.fillText(el('#scale span').textContent,end-len/2,y-10)
         }
       }
       c.restore()
    }
 }finally{view.q=q;view.resize();view.draw()}
 if(kind==='bmp'){download(bmp(canvas),file,'image/bmp');return}
 const blob=await new Promise(r=>canvas.toBlob(r,kind==='jpg'?'image/jpeg':'image/png',.96));
 if(!blob)throw Error('图片生成失败，请缩小尺寸');
 if(kind==='png')download(withDpi(new Uint8Array(await blob.arrayBuffer()),o.dpi||300),file,'image/png');
 else download(blob,file)
}
function vector(format,name,opts={transparent:true,labels:true}){
 const view=U.view,w=view.w,h=view.h,s=view.data;view.render();
 const f=x=>Number(x.toFixed(4));const title=esc(U.s.file);
 const rgb=c=>new T.Color(c).convertLinearToSRGB().toArray().map(f);
 const pscolor=c=>rgb(c).join(' ')+' setrgbcolor';
 const povcolor=c=>'pigment {color srgb <'+rgb(c).join(',')+'>} finish {phong 0.5 phong_size 40}';
 const pt=t=>'<' +[t.x,h-t.y,-t.z*view.scale*view.camera.position.z].map(f).join(',')+'>';
 const svg=[`<svg xmlns="http://www.w3.org/2000/svg" width="${w}" height="${h}" viewBox="0 0 ${w} ${h}"><title>${title}</title>`];
 const ps=[`%!PS-Adobe-3.0 EPSF-3.0\n%%BoundingBox: 0 0 ${Math.ceil(w)} ${Math.ceil(h)}\n1 setlinecap /Helvetica findfont ${s.view.font} scalefont setfont`];
 const pov=[`#version 3.7;\nglobal_settings { assumed_gamma 1.0 }\nbackground { color rgb 1 }\ncamera {orthographic location <${w/2},${h/2},-10000> right x*${w} up y*${h} look_at <${w/2},${h/2},0>}\nlight_source { <-800,1700,-2900> color rgb 1.2 }\nlight_source { <1000,-500,-1600> color rgb .45 }`];
 if(!opts.transparent)svg.push(`<rect width="100%" height="100%" fill="${esc(view.background)}"/>`);
 const draw=[];
 for(const b of view.bonds){
  const p=view.project(b.a),q=view.project(b.b);draw.push({a:p,b:q,z:(p.z+q.z)*.5,width:2*b.radius*p.f,color:b.color})
 }
 for(const l of [...view.lines,...view.annotations])for(let i=1;i<l.points.length;i+=2){
   const a=view.project(l.points[i-1]),b=view.project(l.points[i]);draw.push({a,b,z:(a.z+b.z)/2,width:l.width,color:l.color,dash:l.dash})
 }
 draw.push(...view.projected);draw.sort((a,b)=>b.z-a.z);
 const colors=new Map();
 for(const t of draw){
  if(t.b){
    const {a,b,width,color}=t;
    svg.push(`<path d="M${f(a.x)} ${f(a.y)}L${f(b.x)} ${f(b.y)}" stroke="${esc(color)}" stroke-width="${f(width)}" stroke-linecap="round" ${t.dash?'stroke-dasharray="6 4"':''}/>`);
    ps.push(`${pscolor(color)} ${f(width)} setlinewidth newpath ${f(a.x)} ${f(h-a.y)} moveto ${f(b.x)} ${f(h-b.y)} lineto stroke`);
    pov.push(`cylinder { ${pt(a)}, ${pt(b)}, ${f(width/2)} ${povcolor(color)} }`)
  }else{
    const {x,y,p,r}=t,{rx,ry,angle}=ellipse(p,t,view);
    const color='#'+new T.Color(p.color).getHexString();let id=colors.get(color);
    if(!id&&s.view.finish!=='flat'){
       id='s'+colors.size;colors.set(color,id);
       svg.push(`<defs><radialGradient id="${id}" cx="34%" cy="24%" r="79%"><stop offset="0" stop-color="${s.view.finish==='matte'?color:'white'}"/><stop offset="${s.view.finish==='gloss'?.18:.32}" stop-color="${color}"/><stop offset=".64" stop-color="${color}"/><stop offset="1" stop-color="#${new T.Color(color).multiplyScalar(.37).getHexString()}"/></radialGradient></defs>`)
    }
    svg.push(`<ellipse data-label="${esc(s.keys[p.site]||p.hkl?.join(' '))}" cx="${f(x)}" cy="${f(y)}" rx="${f(rx)}" ry="${f(ry)}" fill="${id?'url(#'+id+')':color}" transform="rotate(${f(angle*180/Math.PI)} ${f(x)} ${f(y)})"/>`);
    ps.push(`gsave ${pscolor(color)} ${f(x)} ${f(h-y)} translate ${f(-angle*180/Math.PI)} rotate ${f(rx)} ${f(ry)} scale newpath 0 0 1 0 360 arc fill grestore`);
    for(const {points,color,width,opacity} of sections(p,view)){
      svg.push(`<path data-adp="${points.length===2?'axis':'section'}" d="M${points.map(t=>f(t.x)+' '+f(t.y)).join('L')}" fill="none" stroke="${color}" stroke-width="${width}" opacity="${opacity}"/>`);
      ps.push(`${pscolor(color)} ${width} setlinewidth newpath ${points.map((t,n)=>f(t.x)+' '+f(h-t.y)+(n?' lineto':' moveto')).join(' ')} stroke`)
    }
    pov.push(`sphere { <0,0,0>, 1 scale <${f(rx)},${f(ry)},${f(r)}> rotate z*${f(-angle*180/Math.PI)} translate ${pt(t)} ${povcolor(color)} }`)
  }
 }
 const ctx=view.ctx;
 ctx.save();ctx.font='600 '+s.view.font+'px "Avenir Next",system-ui,sans-serif';
 const named=opts.labels?placeLabels(view,ctx,view.labels,s.view.font):[];ctx.restore();
 for(const {item:l,x:cx,y:cy,leader}of named){
   const x=f(cx-ctx.measureText(l.text).width/2),y=f(cy+s.view.font*.36);
   if(leader)svg.push(`<path d="M${f(leader[0].x)} ${f(leader[0].y)} L${f(leader[1].x)} ${f(leader[1].y)}" stroke="#7b8e92"/>`);
   svg.push(`<text x="${f(cx)}" y="${y}" text-anchor="middle" font-size="${s.view.font}" font-family="Arial,sans-serif" font-weight="600" paint-order="stroke" stroke="#fff" stroke-width="3" fill="#243235">${esc(l.text)}</text>`);
   ps.push(`0 setgray ${x} ${h-y} moveto (${l.text.replace(/[()\\]/g,'\\$&').replace(/[^\x20-\x7E]/g,'')}) show`)
 }
 svg.push('</svg>');ps.push('showpage\n%%EOF');
 download((format==='svg'?svg:format==='pov'?pov:ps).join('\n'),name||safeBase()+'.'+format,format==='svg'?'image/svg+xml':'text/plain')
}

function gltf(file){
 const w=U.view;const g={asset:{version:'2.0',generator:'Ariadne Studio'},scene:0,scenes:[{nodes:[]}],nodes:[],meshes:[],buffers:[],bufferViews:[],accessors:[],materials:[],extras:{lengthUnit:'angstrom',cell:w.data.params,group:w.data.group}};
 const buffers=[];let offset=0;
 const add=(a,type,componentType)=>{
    const b=new Uint8Array(a.buffer,a.byteOffset,a.byteLength),dim=type==='VEC3'?3:1;
    const v=g.bufferViews.push({buffer:0,byteOffset:offset,byteLength:b.length})-1;
    buffers.push(b);offset+=b.length;
    if(offset%4){const pad=4-offset%4;buffers.push(new Uint8Array(pad));offset+=pad}
    const x={bufferView:v,componentType,count:a.length/dim,type};
    if(dim===3){
      x.min=[Infinity,Infinity,Infinity];x.max=[-Infinity,-Infinity,-Infinity];
      a.forEach((f,i)=>{x.min[i%3]=Math.min(f,x.min[i%3]);x.max[i%3]=Math.max(f,x.max[i%3])})
    }
    return g.accessors.push(x)-1
 };
 const shape=geo=>{
    const p={attributes:{POSITION:add(geo.attributes.position.array,'VEC3',5126),NORMAL:add(geo.attributes.normal.array,'VEC3',5126)}};
    if(geo.index)p.indices=add(geo.index.array,'SCALAR',geo.index.array instanceof Uint16Array?5123:5125);
    geo.dispose();return p
 };
 const sphere=shape(new T.SphereGeometry(1,32,20)),cyl=shape(new T.CylinderGeometry(1,1,1,24));
 const materials=new Map(),nodes=new Map();
 function instance(x,name,geo,kind,alpha=1){
    const key=x.color+'-'+alpha;
    if(!materials.has(key)){
      const mat={pbrMetallicRoughness:{baseColorFactor:[...new T.Color(x.color).toArray(),alpha],metallicFactor:.04,roughnessFactor:.45}};
      if(alpha<1){mat.doubleSided=true;mat.alphaMode='BLEND'}
      materials.set(key,g.materials.push(mat)-1);
    }
    const id=kind+'-'+key;
    if(!nodes.has(id))nodes.set(id,g.meshes.push({primitives:[{...geo,material:materials.get(key)}]})-1);
    const node={mesh:nodes.get(id),name,translation:x.pos.toArray(),scale:x.scale.toArray(),rotation:x.rotation.toArray()};
    g.scenes[0].nodes.push(g.nodes.push(node)-1)
 }
 for(const a of w.atoms)instance(a,w.data.keys[a.site]||a.hkl?.join(' '),sphere,'atom');
 for(const b of w.bonds)instance(b,'bond',cyl,'bond');
 for(const surf of w.surfaces||[]){
   const pos=new Float32Array(surf.array.length/2),norm=new Float32Array(pos.length);
   for(let k=0;k<pos.length;k++){const i=Math.floor(k/3)*6+k%3;pos[k]=surf.array[i];norm[k]=surf.array[i+3]}
   const geo={attributes:{POSITION:add(pos,'VEC3',5126),NORMAL:add(norm,'VEC3',5126)}};
   instance({pos:vec(),scale:vec(1,1,1),rotation:quat(),color:surf.color},'isosurface',geo,'map',U.maps.alpha)
 }
 const packed=new Uint8Array(offset);offset=0;
 for(const b of buffers){packed.set(b,offset);offset+=b.length}
 let base='';for(let i=0;i<packed.length;i+=24576)base+=btoa(String.fromCharCode(...packed.subarray(i,i+24576)));
 g.buffers.push({byteLength:packed.length,uri:'data:application/octet-stream;base64,'+base});
 download(JSON.stringify(g),file,'model/gltf+json')
}
