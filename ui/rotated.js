import {U,el,all,esc,fmt,api,guard,field,input,check,checked,readN,val,btn,sub,hint} from './common.js';
import {eigen,probability} from './geometry.js';
import {Matrix3,Matrix4,Vector3,Euler} from './vendor/three.module.min.js';

// Cartesian U uses 11 22 33 12 13 23. The three-angle operation is
// Rx Ry Rz, whereas Olex's single-axis constraint uses the passive angle.
export function rotatedTensor([a,b,c,d,e,f],angles,scale=1,axis=null){
 const rad=Math.PI/180;
 const r=axis?new Matrix4().makeRotationAxis(new Vector3(...axis).normalize(),-angles[0]*rad):
     new Matrix4().makeRotationFromEuler(new Euler(...angles.map(v=>v*rad),'XYZ'));
 const q=new Matrix3().setFromMatrix4(r);
 const u=new Matrix3().set(a,d,e,d,b,f,e,f,c);
 const m=u.premultiply(q).multiply(q.transpose()).multiplyScalar(scale).elements;
 return [m[0],m[4],m[8],m[1],m[2],m[5]]
}
function projections(row,out,p){
 const src=row.u_source;
 const eigenvalues=eigen(src).values;
 if(eigenvalues.some(x=>x<=0))return '<div class="msg error">来源的 ADP 非正定，最小本征值 '+fmt(Math.min(...eigenvalues),6)+' Å²。</div>';
 const factor=probability(p);
 const major=factor*Math.sqrt(Math.max(...eigenvalues,...eigen(out).values));
 if(!(major>0&&Number.isFinite(major)))return hint('请填写有效的尺度和方向。');
 const pixels=52/major;
 const figure=[[0,1,3],[0,2,4],[1,2,5]].map(([i,j,k],index)=>{
   const ellipse=(u,cls)=>{
     const middle=(u[i]+u[j])/2,delta=Math.hypot((u[i]-u[j])/2,u[k]);
     const angle=-Math.atan2(2*u[k],u[i]-u[j])*90/Math.PI;
     const radius=v=>pixels*factor*Math.sqrt(Math.max(0,v));
     return `<ellipse class="${cls}" rx="${radius(middle+delta)}" ry="${radius(middle-delta)}" transform="rotate(${angle})"/>`
   };
   return `<g transform="translate(${88+index*178},77)">
      <path d="M -63 0 H 63 M 0 -63 V 63" stroke="var(--line)"/>
      ${ellipse(out,'radp-new')}${ellipse(src,'radp-ref')}
      <text y="79" text-anchor="middle">${'XYZ'[i]}${'XYZ'[j]}</text>
   </g>`
 }).join('');
 const bar=Number((major*.6).toPrecision(1));
 return `<svg viewBox="0 0 532 174" role="img" aria-label="热椭球的 XY、XZ 和 YZ 正交投影">${figure}</svg>
   <div class="between"><span class="flex"><i class="radp-ref"></i>${esc(row.source)}　<i class="radp-new"></i>${esc(row.target)}</span>
   <span class="flex"><svg width="${bar*pixels+2}" height="10"><path d="M1 1v8M1 5h${bar*pixels}m0 -4v8" stroke="currentColor"/></svg>${bar} Å</span>
   <span>Ueq　${fmt((out[0]+out[1]+out[2])/3,5)} Å²</span></div>`
}
const number=(id,label,x,extra='')=>field(label,input(id,+x.toFixed(9),'number','step="any" required '+extra),'stack');
const rows=(names,html)=>`<div class="grid${names.length}">${names.map(html).join('')}</div>`;
const value=(key,raw)=>readN(key)===+raw.toFixed(9)?raw:readN(key);
export async function rotationEditor(form,index){
 const s=U.s,editing=index!=null;
 const first=editing?s.rotated_adp[index]:null;
 let group=editing?s.rotated_adp.filter(row=>row.card===first.card):null;
 let key=editing?group.indexOf(first):0;
 let command=editing?'radp -edit='+first.card:'radp';
 if(!editing){
   const picks=s.selection;
   if(picks.length<2||picks.length>64||s.picked.some(q=>!q.primary)){
      const items=s.keys.filter((_,i)=>!['H','D','Q'].includes(s.atoms[i].el));
      form('旋转共享 ADP',field('来源位点',input('rot-start',picks.length===1?s.keys[picks[0]]:'','text','list="rot-sites" required autofocus'))+
        field('从属位点',input('rot-end','','text','list="rot-sites" required placeholder="可用空格分隔"'))+
        '<datalist id="rot-sites">'+items.map(x=>'<option>'+esc(x)+'</option>').join('')+'</datalist>'+
        hint('两个位点可调整三轴方向和 U 尺度。三个及以上位点自动确定局部旋转轴。'),async()=>{
          const tokens=[val('rot-start').trim(),...val('rot-end').trim().split(/[\s,，、]+/)];
          const ids=tokens.map(t=>s.keys.findIndex(k=>k.toUpperCase()===t.toUpperCase()));
          if(ids.some(i=>i<0)||new Set(ids).size!==ids.length||ids.length>64)throw Error('请选择 2–64 个不同的位点');
          await open(ids);
        },'预览','', 'axis-3d');
      return
   }
   return open(picks)
 }
 render();
 async function open(ids){
   const refs=ids.map(i=>'#'+(i+1)).join(' ');
   command='radp '+refs;
   group=(await api('query',{...guard(),line:'radp -preview '+refs})).payload;
   if(!group?.length)throw Error('旋转方向无法确定');
   render()
 }
 function render(){
   const base=group[0],pair=!!base.xyz;
   const direction=pair?'笛卡尔坐标系 · Rₓ Rᵧ R𝓏':({normal:'平面法向',vector:'旋转轴',static:'固定方向'})[base.direction.type]+'　'+(base.direction.sites?.join(' → ')||base.axis.map(v=>fmt(v,3)).join('  '));
   const head=`<div class="between"><strong>${esc(base.source)} → ${esc(group.map(r=>r.target).join(' · '))}</strong><span class="badge">${s.view.ellipsoid}% 热椭球</span></div>`+
     hint(direction)+'<div id="radp-projection"></div>';
   const controls=pair?
     rows(['α · X (°)','β · Y (°)','γ · Z (°)'],(n,j)=>number('radp-'+j,n,base.xyz[j]))+
     `<div class="radp-opts mt">${number('radp-u','U 尺度',base.scale,'min="0"')}<div>${check('radp-var','精修旋转角',base.refine_rotation)}${check('radp-scale','精修尺度',base.refine_scale)}</div><button type="button" class="btn sm" id="radp-zero">归零角度</button></div>`:
     '<div class="radp-list">'+group.map((r,i)=>`<div class="radp-opts" data-axis="${i}">
        <button type="button" aria-pressed="${i===key}" class="btn sm" title="查看投影">${esc(r.target)}</button>
        ${number('radp-'+i,'角度 (°)',r.angle)}${check('radp-v'+i,'精修角度',r.refine_rotation)}</div>`).join('')+'</div>';
   function args(){
     if(pair){
       const scale=value('radp-u',base.scale),xyz=base.xyz.map((v,i)=>value('radp-'+i,v));
       if(scale<=0)throw Error('U 尺度必须大于 0');
       return {angles:xyz,scale,line:`@size ${scale} @xyz ${xyz.join(' ')}${checked('radp-var')?'':' @fixed'}${checked('radp-scale')?' @s':''}`}
     }
     const angles=group.map((r,i)=>value('radp-'+i,r.angle));
     const vary=group.map((_,i)=>+checked('radp-v'+i));
     return {angles:[angles[key]],scale:1,line:'@angles '+angles.join(' ')+' @vary '+vary.join(' ')}
   }
   form(editing?'编辑旋转共享 ADP':'旋转共享 ADP',head+controls+
      hint(pair?'U 尺度作用于位移张量。椭球半轴长度随尺度的平方根变化。':'点选从属位点查看对应投影。角度正方向遵循 Olex2 单轴约定。'),
      ()=>command+' '+args().line,editing?'应用修改':'建立约束','medium','check');
   if(editing){
     const actions=el('#dialog-foot');
     actions.insertAdjacentHTML('afterbegin','<button type="button" id="rotate-unlink" class="btn danger">解除共享</button><span class="stretch"></span>');
     el('#rotate-unlink').onclick=()=>form('解除旋转共享',
        '<p>'+esc(base.source)+' → '+esc(group.map(row=>row.target).join('、'))+'</p>'+hint('整组位点将保留当前位移张量，后续可分别精修。'),
        ()=>'delins #'+base.card,'解除共享')
   }
   const box=el('#radp-projection');
   function update(){
     try{
        const {angles,scale}=args();
        const r=group[key],out=rotatedTensor(r.u_source,angles,scale,r.axis);
        box.innerHTML=projections(r,out,s.view.ellipsoid);
        box.dataset.u=out.join(',')
     }catch(e){box.textContent=e.message}
   }
   for(const it of all('#dialog-body input'))it.oninput=update;
   if(pair)el('#radp-zero').onclick=()=>{for(let j=0;j<3;j++)el('#radp-'+j).value=0;update()};
   else{
     const tabs=all('#dialog-body [data-axis]');
     for(const [i,item] of tabs.entries()){
       item.onfocusin=item.onclick=()=>{
         key=i;tabs.forEach((q,j)=>el('button',q).setAttribute('aria-pressed',String(j===i)));update()
       }
     }
     if(key)tabs[key].scrollIntoView({block:'nearest'})
   }
   update()
 }
}
