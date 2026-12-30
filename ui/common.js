import icons from './icons.js';
export const el=(q,root=document)=>root.querySelector(q);
export const all=(q,root=document)=>[...root.querySelectorAll(q)];
export const U={s:null,tab:'structure',panel:'home',selectionTab:'sites',tool:'select',engine:'ariadne-pro',engines:[],catalog:[],jobs:[],runs:new Map(),results:[],maps:{level:3,alpha:.62,range:'model',mesh:false,positive:true,negative:true},rec:{layer:'all',index:0,snr:-1000,scale:1,excluded:true,color:'signal'},preview:null,cycle:12,view:null,refFilter:{},pending:0};
export const esc=x=>String(x??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
export const fmt=(n,d=3)=>Number.isFinite(n)?n.toFixed(d):'—';
export const num=n=>Number.isFinite(n)?n.toLocaleString('en-US'):'—';
export const pct=(n,d=2)=>Number.isFinite(n)?fmt(n*100,d)+'%':'—';
export const unit=(v,s)=>v==='—'?v:`${v} <small>${s}</small>`;
export const formula=f=>esc(f).replace(/([A-Za-z])([0-9.]+)/g,'$1<sub>$2</sub>').replaceAll(' ','');
export const prettyGroup=s=>esc(s.short||s.group).replace(/-(\d)/g,'<span class="over">$1</span>');
export const icon=(name,sz=18)=>`<svg class="ic" width="${sz}" height="${sz}" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true">${icons[name]||icons.circle}</svg>`;
export const iconButton=(action,label,name,active=false,extra='')=>`<button type="button" class="iconbtn${active?' on':''}" data-do="${esc(action)}" title="${esc(label)}" aria-label="${esc(label)}" ${extra}>${icon(name)}</button>`;
export const btn=(action,label,name='',cls='',extra='')=>`<button type="button" class="btn ${cls}" data-do="${esc(action)}" ${extra}>${name?icon(name,16):''}${esc(label)}</button>`;
export const cmd=(command,label,name='',cls='',extra='')=>`<button type="button" class="btn ${cls}" data-cmd="${esc(command)}" title="${esc(command)}" ${extra}>${name?icon(name,16):''}${esc(label)}</button>`;
export const option=(v,label,selected,disabled=false)=>`<option value="${esc(v)}" ${String(v)===String(selected)?'selected':''} ${disabled?'disabled':''}>${esc(label)}</option>`;
export const opts=(list,val)=>list.map(x=>Array.isArray(x)?option(x[0],x[1],val,x[2]):option(x,x,val)).join('');
export const select=(id,list,val,label='',extra='')=>`<select id="${id}" aria-label="${esc(label||id)}" ${extra}>${opts(list,val)}</select>`;
export const input=(id,v,type='text',attr='')=>`<input type="${type}" id="${id}" value="${esc(v)}" autocomplete="off" ${attr}>`;
export const field=(label,body,cls='')=>`<label class="field ${cls}"><span>${esc(label)}</span>${body}</label>`;
export const check=(id,label,on=false,more='')=>`<label class="check"><input id="${id}" type="checkbox" ${on?'checked':''} ${more}>${esc(label)}</label>`;
export const sub=(name,b='')=>`<div class="sub"><h3>${esc(name)}</h3>${b}</div>`;
export const hint=s=>`<p class="hint">${esc(s)}</p>`;
export const empty=(name,help='')=>`<div class="empty"><strong>${esc(name)}</strong>${help?hint(help):''}</div>`;
export const val=id=>el('#'+id)?.value??'';
export const readN=(id,def)=>{const x=val(id);if(x===''&&def!==undefined)return def;const n=Number(x);if(x===''||!Number.isFinite(n))throw Error('请输入数值');return n};
export const checked=id=>!!el('#'+id)?.checked;
export const osMac=/Mac|iPhone|iPad/.test(navigator.platform);
export const mod=osMac?'⌘':'Ctrl';
export const safeBase=()=>U.s.file.replace(/\.[^.]*$/,'').replace(/[\\/:*?"<>|]/g,'-')||'model';
export const openDialog=(title,body,cls='',foot='')=>{
  const d=el('#dialog');d.className=cls;delete d.dataset.job;el('#dialog-body').onkeydown=null;
  el('#dialog-title').textContent=title;
  el('#dialog-body').innerHTML=body;el('#dialog-body').scrollTop=0;
  el('#dialog-foot').innerHTML=foot;
  if(!d.open)d.showModal();
  d.querySelector('[autofocus]')?.focus();
};
export function closeDialog(){const d=el('#dialog');if(d.open)d.close()}
let life;
export function toast(message,type='',delay=4100){
  if(!message)return;
  const box=el('#toast');clearTimeout(life);box.className=type;
  box.innerHTML=icon(type==='error'?'circle-alert':type==='busy'?'loader-circle':'circle-check',17)+`<span>${esc(message)}</span>`+iconButton('toast-close','关闭','x');
  box.hidden=false;if(delay>0)life=setTimeout(()=>{box.hidden=true},delay);
}
export function showError(err){console.warn(err);toast(err?.message||err,'error',8500)}
export function download(b,name,kind='application/octet-stream'){
  const link=document.createElement('a');link.href=URL.createObjectURL(b instanceof Blob?b:new Blob([b],{type:kind}));
  link.download=name;document.body.append(link);link.click();link.remove();setTimeout(()=>URL.revokeObjectURL(link.href),30000);
}
let key=location.hash.slice(1);
if(key){sessionStorage.setItem('studio-key',key);history.replaceState(null,'',location.pathname+location.search)}
else key=sessionStorage.getItem('studio-key')||'';
export function launchLink(){return location.origin+'/#'+key}
export function guard(){return U.s?{project:U.s.project,revision:U.s.revision}:{}}
export async function rpc(method,p={},raw=false){
  const file=p instanceof Blob;
  const r=await fetch('/api/v1/'+method,{method:'POST',headers:{'X-Studio-Key':key,'Content-Type':file?'application/octet-stream':'application/json'},
    body:file?p:JSON.stringify(p)});
  if(raw&&r.ok)return r.arrayBuffer();
  const data=await r.json();
  if(!data.ok)throw Error(data.error||'操作失败');
  return data;
}
export const api=async(method,p={})=>(await rpc(method,p)).result;
export const binary=(format,p={})=>rpc('download',{...guard(),format,...p},true);
export const upload=async(files,mode='open',block=null,options=[])=>{
  const description={...guard(),files:files.map(f=>({name:f.name,size:f.size})),mode,block,options};
  const h=new TextEncoder().encode(JSON.stringify(description));const u=new Uint8Array(4);new DataView(u.buffer).setUint32(0,h.length,true);
  return rpc('upload',new Blob([u,h,...files]));
};
export const fetchFile=async (format,name,more={})=>{const b=await binary(format,more);download(b,name);toast('已导出 '+name)};
export const plural=(n,word)=>num(n)+' '+word;
export const table=(headers,rows,cls='',attrs='')=>`<div class="scroll-table ${cls}"><table ${attrs}><thead><tr>${headers.map(h=>'<th>'+esc(h)+'</th>').join('')}</tr></thead><tbody>${rows.map(q=>`<tr ${q.attrs||''}>${(q.cells||q).map(x=>`<td>${x??'—'}</td>`).join('')}</tr>`).join('')}</tbody></table></div>`;
export const elementColors={H:'#fafaf8',D:'#c5d8d9',C:'#acacac',N:'#6c88aa',O:'#c2756a',F:'#7da899',S:'#caa362',P:'#c28d63',Cl:'#81a579',Br:'#a2695c',I:'#897392',Cu:'#b58162',Co:'#9382a7',Ni:'#6f9c8d',Fe:'#b6806b',Zn:'#7d9ba8',Na:'#8c88ac',K:'#9e85ae',Ca:'#9eb58e',Si:'#bea58d',B:'#d8aea1',Al:'#a1abae',Q:'#b27b88',Au:'#c5a46a',Ag:'#adb8bb',Ti:'#8299a5',Mg:'#93af83',Cr:'#719199',Zr:'#8aaab0',Mn:'#977b99',Ru:'#65898a'};
export const colour=(e,s=U.s)=>s?.view.colors[e]||elementColors[e]||'#84a3ad';
export const swatch=(e,s=U.s)=>`<i class="swatch" style="background:${esc(colour(e,s)).replace(/[^a-zA-Z0-9#]/g,'')}"></i>`;
export const row=(a,b)=>`<div class="kv"><span>${esc(a)}</span><strong>${b}</strong></div>`;
export const metrics=m=>[['R1',fmt(m?.r1,4)],['wR2',fmt(m?.wr2,4)],['GoF',fmt(m?.gof,3)]];
export function names(s=U.s){return s.selection.map(i=>s.keys[i])}
export const styles=[['auto','自动 · 热椭球与球棍'],['ball','球棍模型'],['ellipsoid','热椭球'],['ortep','ORTEP'],['sticks','棍状模型'],['wire','线框模型'],['spacefill','空间填充']];
export const mapNames={difference:'Fo − Fc','2fo-fc':'2Fo − Fc',fc:'Fc',fo:'Fo',patterson:'Patterson',void:'空隙',mask:'溶剂掩膜',fcf:'Fo − Fc · FCF','fcf-2fo':'2Fo − Fc · FCF','fcf-fo':'Fo · FCF'};
export function displayNumber(n){return Math.abs(n)<1e-5&&n!==0?n.toExponential(3):Number(n.toFixed(6)).toString()}
export function csv(rows){
  return '\ufeff'+rows.map(r=>r.map(v=>{let x=String(v??'');if(/^[+=@-]/.test(x)&&!Number.isFinite(Number(x)))x="'"+x;return '"'+x.replace(/"/g,'""')+'"'}).join(',')).join('\r\n');
}
