import {U,el,all,esc,api,icon,mod,showError,toast} from './common.js';
import {example} from './examples.js';
import {toCartesian} from './geometry.js';

const starters=['dfix','refine','sel','anis','adpinfo','hadd','sadi','eadp','occu','fix','style','part','split','rigu','simu','pack','map','dist','calcr','check'];
const primary=r=>r.commands.split(' ')[0];
const phrase=r=>/^(?:sel|mode|save|load|restrain) /.test(r.commands);
const moniker=r=>phrase(r)?r.commands:r.group==='精修'&&!primary(r).includes('.')?primary(r).toUpperCase():primary(r);
const lower=s=>{
 const raw=String(s||'').trim().toLowerCase();
 return /^bond[-+]$/.test(raw)?raw:raw.replace(/[ \u3000_-]+/g,'')
};
function words(q){
 if(q==='?')return ['?'];
 return q.trim().replace(/[？。！!]+$/,'').split(/\s+/).map(v=>lower(v
   .replace(/^(?:请问|我想知道|我想看|我想|请帮我|帮我|如何|怎么才能|怎么|怎样|在哪|哪里可以|关于)+/,'')
   .replace(/(怎么做|怎么用|怎么设置|怎么显示|的命令|的指令|的说明|是什么|命令|指令|[?？。])+$/,''))).filter(Boolean)
}
// Index once per session. Search, including incomplete questions, never
// dispatches a command or sends the current line to the server.
const index=new WeakMap();
function fields(r){
 if(index.has(r))return index.get(r);
 const f={cmds:r.commands.toLowerCase().split(' ').map(lower),name:lower(r.commands),help:lower(r.help),
   usage:lower(r.usage),syn:lower(r.syntax),keywords:lower(r.keywords),detail:lower(r.detail),
   alt:lower(r.alternate)+(/[一-龥]/.test(r.alternate)?'中文自然语言':r.alternate?'简写':''),
   head:lower(r.usage.split(/[ (]/)[0]),topics:(r.topics||'').split(' ').map(lower),pattern:r.pattern?new RegExp(r.pattern,'u'):null};
 index.set(r,f);return f
}
function score(r,terms){
 const {cmds,name,help,usage,syn,keywords,detail,alt,head,topics}=fields(r);
 let weight=0;
 for(const q of terms){
   const k=cmds[0]===q||name===q||head===q?0:cmds.includes(q)||topics.includes(q)?1:cmds.some(c=>c.startsWith(q))?2:help.includes(q)?3:keywords.includes(q)?4:
     cmds.some(c=>c.includes(q))?5:usage.includes(q)||syn.includes(q)?6:alt.includes(q)?7:detail.includes(q)?8:r.group.includes(q)?9:100;
   if(k===100)return Infinity;
   weight+=k
 }
 return weight
}
function nearby(a,b){
 if(a.length<4||b.length<4||Math.abs(a.length-b.length)>1||!/^[a-z]+$/.test(a+b))return false;
 let n=0;while(n<a.length&&a[n]===b[n])n++;
 if(a.length!==b.length)return a.length<b.length?a.slice(n)===b.slice(n+1):a.slice(n+1)===b.slice(n);
 return n<a.length&&(a.slice(n+1)===b.slice(n+1)||(a[n]===b[n+1]&&a[n+1]===b[n]&&a.slice(n+2)===b.slice(n+2)))
}
function lookup(q,rows,allowTypo=true){
 const terms=words(q);
 if(!terms.length)return {hits:rows};
 const raw=q.trim().toLowerCase(),simple=raw.replace(/\s+/g,'').slice(0,256),head=raw.split(/[ (\t]/)[0];
 const hits=[];
 for(const r of rows){
   const prefix=head!==raw&&head.length>=2&&(r.commands.split(' ').includes(head)||(head.startsWith(primary(r)+'_')&&head.length>primary(r).length+1));
   const exact=phrase(r)&&(raw===r.commands||raw.startsWith(r.commands+' '));
   const rate=exact?0:Math.min(score(r,terms),prefix?1:fields(r).pattern?.test(simple)?2:Infinity);
   if(Number.isFinite(rate))hits.push([r,rate])
 }
 if(!hits.length&&allowTypo&&terms.length===1&&terms[0].length<=32){
   return {hits:rows.filter(r=>r.commands.split(' ').some(c=>nearby(terms[0],c))),approximate:true}
 }
 return {hits:hits.sort((a,b)=>a[1]-b[1]).map(t=>t[0])}
}
export function findCommands(q,rows=U.catalog){return lookup(q,rows).hits}
function tool(action,label,ic,pressed){
 const toggle=pressed==null?'':` aria-pressed="${pressed}"`;
 return `<button type="button" class="iconbtn" data-guide="${action}" title="${label}" aria-label="${label}"${toggle}>${icon(ic,16)}</button>`
}
const compact=q=>q.trim().split(' ').filter(Boolean).join(' ');
export function exampleFor(r){return example(r,U.s).text}
function prerequisites(r){
 const s=U.s,k=primary(r),d=s?.reflections?.format;
 if(!s)return '';
 if(['cifextract','cifmerge'].includes(k)&&!s.originals?.some(x=>/\.(cif|mcif|mmcif|cif_od|metacif)$/i.test(x)))return '先打开或附加 CIF 数据文件。';
 if(['outliers','fitresiduals','calcr','wilson','fcfcreate','hklcreate','map','calcpatt','hklstat','hklview','refine','har','guest','sge','twinsearch','testr','mask','autosolve','solve','absolute','hklf5','hkledit','testhklf','hklbrush','partialtwin','twins','twin-solve'].includes(k)&&!d)
    return '先从“打开”载入配套的反射数据。';
 if(['maskinfo','maskcontent'].includes(k)&&!s.mask)return '先运行 mask 或打开包含空隙表的 CIF。';
 if(k==='abin'&&!s.has_fab)return '先计算溶剂掩膜，或附加与项目对应的 FAB 文件。';
 if(k==='voide'&&!d&&!s.grid)return '请载入 HKL、带相位的 FCF 或 CCP4 密度网格。';
 if(k==='crs'&&!s.originals?.some(x=>/\.crs$/i.test(x.name||x)))return '打开或附加 CRS 文件，可读取原始空间群和晶面记录。';
 if(['listing','lst'].includes(k)&&!s.listing)return '打开同名的 .lst 文件或在“附加”中选择精修日志。';
 if(k==='har'&&!U.engines.some(e=>e.id==='nosphera2'&&e.available&&e.pyscf))return '此示例需要 NoSpherA2 和 PySCF。打开“精修”查看可用的波函数来源。';
 if(k==='tsc'&&s.tsc)return s.tsc.name+' 已启用，可直接用 refine rust 精修。';
 if(['joint-refine','hklsplit'].includes(k)&&d!==5)return '先载入分畴的 HKLF 5 反射表。';
 if(['asr','absolute'].includes(k)&&s.centrosymmetric)return '当前空间群含反演中心，无法区分反演畴。';
 if(k==='addse'&&s.centrosymmetric)return '当前空间群已有反演中心。';
 if(k==='tolman'&&!s.elements.P)return '计算需要含磷的膦配体。';
 if(k==='symmetrize'&&s.ops.length!==1)return '先在 P1 模型中用 testsymm 检查对称操作。';
 if(k==='scalen'&&s.view.tools.filter(v=>v.type==='plane').length<2)return '先用 mpln 定义两个平面。';
 if(k==='qadd'&&!s.grid)return '先计算 map diff，检查正差值峰。';
 if(['ofiledel','ofileswap','mergefrag'].includes(k)&&!s.view.overlays.length)return '先用 overlay 载入参考结构。';
 if(k==='xf.rm.updatecr'&&!s.rotated_adp?.some(r=>r.type==='rotating_adp'))return '此例需要一对三轴关联的位点，先执行 xf.rm.ShareADP A B -s。';
 if(k==='load'&&!s.views.length)return '先输入 save view front 保存视图。';
 if(k==='fitgroup'&&!s.selection.length)return '请先选择包含左侧锚点的待移动片段。';
 if(k==='kill'&&!s.selection.length)return '请先点选要删除的位点。';
 if(k==='adopt'&&!s.picked.length)return '请先从堆积图中点选所需的对称副本。';
 return ''
}
export function selectionFor(r){
 const s=U.s, picks=s.picked.length?s.picked:s.selection.map(site=>({site,primary:true}));
 const n=picks.length, labels=picks.map(q=>s.keys[q.site]);
 if(!n||n>80||labels.some(l=>!l||!/^[A-Za-z][A-Za-z0-9_.:'\-]*$/.test(l)))return null;
 const k=primary(r);
 const imageRefs=['dfix','dang','flat','sadi','angle','torsion','dist','restrain','mpln','line','centroid','cent','rtab','vbur','d2cg','measure','calcvars'].includes(k);
 if(!imageRefs&&picks.some(p=>!p.primary))return null;
 const real=picks.every(p=>s.atoms[p.site].el!=='Q');
 const valid=({dfix:n===2,dang:n===2,flat:n>=4,sadi:n>=4&&n%2===0,angle:n===3,torsion:n===4,dist:n===2,
    rsa:true,fix:true,free:true,eadp:n>1,exyz:n>1,adpinfo:true,info:true,occu:true,setval:picks.every(p=>s.atoms[p.site].aniso),
    anis:true,isot:true,simu:true,rigu:true,isor:true,delu:true,part:true,fvar:n===2,ads:true,
    split:n===1&&!['H','D'].includes(s.atoms[picks[0].site].el),restrain:n===3||n===4,
    bondorder:n===2,addbond:n===2,delbond:n===2,hide:true,show:true,isolate:true,center:true,editatom:n===1,
    vbur:n<=3,envi:n===1,contact:true,coordination:true,calcvol:true,d2cg:n>=3,centroid:n>=2,cent:n>=2,
    mpln:n>=3,line:n>=2,rtab:n>=2&&n<=4,measure:n>=2&&n<=4,calcvars:n>=2&&n<=4,rigid:n>=3,radp:n>=2&&n<=64,'xf.rm.shareadp':n===2,'xf.rm.shareadp1':n>=3&&n<=64,
    fitmove:true,same:n>=4&&n%2===0,samegroup:n>=6&&n%2===0,disorder:true,uiso:true,conn:true,
    bang:true,shell:true,afix:n===2&&['H','D'].includes(s.atoms[picks[1].site].el),hfix:true,tria:n===3,
    sump:n>1,resi:true,hadd:true,delh:true,tls:n>=4
 })[k];
 if(r.commands==='restrain isor')return real&&picks.every(p=>p.primary)?{name:labels.join(' '),command:'restrain ISOR 0.01 '+labels.join(' ')}:null;
 if(!valid||(!real&&!['info','angle','torsion','dist','measure','hide','show','isolate','center'].includes(k)))return null;
 const refs=picks.map((p,i)=>p.primary?labels[i]:p.shift.every(x=>x>=-5&&x<=4)?labels[i]+'@'+(p.op+1)+'_'+p.shift.map(x=>x+5).join(''):null);
 if(!refs.every(Boolean))return null;
 const names=' '+refs.join(' ');
 const name=refs.slice(0,3).join(' ')+(n>3?' …':'');
 if(k==='calcvars')return {name,command:'calcvars add -'+names};
 if(['radp','xf.rm.shareadp','xf.rm.shareadp1'].includes(k)){
   if(picks.some(p=>['H','D','Q'].includes(s.atoms[p.site].el)||s.atoms[p.site].fixed[4])||s.rotated_adp?.some(o=>labels.includes(o.target)||labels.slice(1).includes(o.source)))return null;
   return {name,command:r.usage.split(' ')[0]+names+(k==='xf.rm.shareadp'?' -s':'')}
 }
 if(k==='dfix'||k==='dang'){
   const pts=picks.map(p=>p.pos||toCartesian(s,s.atoms[p.site].p).toArray());
   const d=Math.hypot(...pts[0].map((p,i)=>p-pts[1][i]));
   if(!(d>0))return null;
   const target=d.toFixed(4),sigma=k==='dfix'?'0.02':'0.04';
   return {name,command:k.toUpperCase()+' '+target+' '+sigma+names,target}
 }
 if(k==='restrain'){
   return {name,command:'restrain '+(n===3?'angle 120 1':'torsion 180 2')+names}
 }
 const prefix=({rtab:'RTAB D1',hide:'hide',show:'show',disorder:'disorder',isolate:'isolate',addbond:'BIND',delbond:'FREE'})[k];
 const base=prefix||r.usage.replace(/\s+(?:[A-Za-z]+\d+[A-Za-z]*|CO|nonh|all)(?:\s+[A-Za-z]+\d+[A-Za-z]*)*$/,'');
 return {name,command:compact(base+names)}
}
export function commandBook(saved=[]){
 const launcher=el('#guide-toggle'),box=el('#guide');
 const groups=[...new Set(U.catalog.map(r=>r.group))];
 launcher.innerHTML=icon('book-open',17)+'<span>指令</span>';
 launcher.title='指令速查  '+mod+' /';
 box.innerHTML=`<header class="book-head">
    <div class="book-handle" title="拖动窗口，双击复位">${icon('grip-vertical',16)}<h2>指令速查</h2><kbd>${mod} /</kbd></div>
    ${tool('pin','固定窗口','pin',false)}${tool('close','关闭速查','x')}
  </header>
  <div class="book-query">
    <label>${icon('search',16)}<input type="search" aria-controls="book-list" aria-autocomplete="list" id="guide-search" aria-label="速查指令" placeholder="命令名或用途，如 键长" autocomplete="off" spellcheck="false" autocapitalize="off"></label>
    <select id="guide-group" aria-label="指令分类"><option value="">全部分类</option>${groups.map(g=>`<option>${esc(g)}</option>`).join('')}</select>
  </div>
  <div class="book-tabs"><div role="group" aria-label="指令来源">${[['all','全部'],['common','常用'],['saved','收藏']].map(([key,label])=>`<button data-guide="${key}" aria-pressed="${key==='all'}">${label}</button>`).join('')}</div><small id="book-count" aria-live="polite"></small></div>
  <div id="book-list" role="listbox" aria-label="匹配的指令"></div>
  <div id="book-detail"></div>`;
 const search=el('#guide-search'),group=el('#guide-group'),list=el('#book-list'),detail=el('#book-detail'),header=el('.book-handle',box);
 let tab='all',lane=null,pinned=false,fromEditor=false,favorites=new Set(saved),matches=[],active=0,moved=false,busy=false;
 const pin=el('[data-guide="pin"]',box);
 function details(){
    const r=matches[active];
    if(!r){detail.replaceChildren();detail.hidden=true;return}
    detail.hidden=false;
    const selected=selectionFor(r),sample=example(r,U.s);
    const hint=prerequisites(r)||(sample.unbound?'示例沿用 Co110 位点，请替换为本项目的位点名。':'');
    detail.scrollTop=0;
    const starred=favorites.has(r.commands),line=sample.text;
    const more=r.detail||r.help,syntax=r.syntax||r.usage;
    const aliases=phrase(r)?[]:r.commands.split(' ').filter(w=>w!==line.split(/[ (]/)[0].toLowerCase());
    detail.innerHTML=`<div class="book-syntax"><code title="${esc(aliases.length?'相关指令　'+aliases.join(' · '):r.help)}">${esc(syntax)}</code>${tool('favorite',starred?'取消收藏':'收藏指令','star',starred)}</div>
     <div class="book-notes"><p>${esc(more)}</p>${hint?'<div class="book-hint">'+icon('info',13)+'<span>'+esc(hint)+'</span></div>':''}</div>
     <div class="book-example"><code title="${esc(line)}">${esc(line)}</code>${tool('copy','复制示例','copy')}</div>
     <div class="book-actions">${sample.alternate?`<button class="btn text" data-guide="alternate" title="${esc(sample.alternate)}">${/[一-龥]/.test(sample.alternate)?'中文写法':'简写'}</button>`:''}
       ${selected?`<button class="btn text" data-guide="selection" title="${esc(selected.command)} · Shift + Enter">${selected.target?'选区 '+selected.target+' Å':'用选区'}</button>`:''}
       <button class="btn primary sm" data-guide="insert">填入命令栏 ${icon('corner-down-left',14)}</button></div>`;
 }
 function choose(i,scroll=true){
   const previous=list.children[active];
   previous?.setAttribute('aria-selected','false');
   active=Math.max(0,Math.min(i,matches.length-1));const row=list.children[active];
   if(row&&matches.length){
     row.setAttribute('aria-selected','true');
     search.setAttribute('aria-activedescendant',row.id);
     if(scroll)row.scrollIntoView({block:'nearest'});
   }else search.removeAttribute('aria-activedescendant');
   details()
 }
 function render(preserve=false){
    const old=preserve&&matches[active];
    let rows=U.catalog.filter(r=>(!group.value||r.group===group.value)&&(tab==='common'?starters.includes(primary(r)):tab==='saved'?favorites.has(r.commands):true));
    if(!search.value.trim()){
       const rank=x=>{const i=starters.indexOf(primary(x));return i<0?100:i};
       rows=rows.sort((a,b)=>rank(a)-rank(b))
    }
    const result=lookup(search.value,rows);
    matches=result.hits;
    const outside=!matches.length&&search.value.trim()&&(group.value||tab!=='all')?findCommands(search.value,U.catalog):[];
    const reason=outside.length?'当前筛选没有结果，全部指令中有 '+outside.length+' 条匹配。':tab==='saved'&&!favorites.size?'点指令说明旁的星标，收藏常用指令。':'没有匹配项，试试“键长”或“热椭球”。';
    el('#book-count').textContent=(result.approximate&&matches.length?'相近拼写 · ':'')+matches.length+' 条';
    box.classList.toggle('few',matches.length<4);
    all('.book-tabs button',box).forEach(t=>t.setAttribute('aria-pressed',String(t.dataset.guide===tab)));
    list.innerHTML=matches.map((r,i)=>`<button type="button" tabindex="-1" role="option" title="${esc(r.help)}" id="guide-cmd-${i}" data-entry="${i}" aria-selected="false">
       <code>${esc(moniker(r))}</code><span>${esc(r.help)}</span>${favorites.has(r.commands)?icon('star',13):'<small>'+esc(r.group)+'</small>'}
      </button>`).join('')||`<p class="book-empty">${esc(reason)}<button class="btn text" data-guide="reset">${outside.length?'显示全部匹配':tab!=='all'||group.value?'搜全部分类':'重置搜索'}</button></p>`;
    if(!preserve)list.scrollTop=0;
    choose(old?matches.indexOf(old):0,preserve);
    if(!moved)position();else place(box.offsetLeft,box.offsetTop)
 }
 function place(x,y){
   box.style.left=Math.max(6,Math.min(window.innerWidth-box.offsetWidth-6,x))+'px';
   box.style.top=Math.max(6,Math.min(window.innerHeight-box.offsetHeight-6,y))+'px';
 }
 function position(){
   if(box.hidden)return;
   const a=launcher.getBoundingClientRect(),stage=el('#stage').getBoundingClientRect();
   const inspector=el('#inspector').getBoundingClientRect();
   const side=stage.width<800&&inspector.width>260&&inspector.left>=stage.right-2&&inspector.right<=innerWidth+1;
   box.classList.toggle('narrow',side);
   if(side)box.style.setProperty('--inspector-width',(inspector.width-16)+'px');
   const b=box.getBoundingClientRect();
   if(moved)place(b.left,b.top);
   else{
     // Keep the search field still as the result list shrinks and grows.
     const w=box.offsetWidth,h=Math.max(box.offsetHeight,Math.min(side?428:473,innerHeight-140)),margin=12;
     if(side){
       place(innerWidth-w-8,Math.max(6,Math.min(stage.top+20,stage.bottom-h-margin)));
       return
     }
     const left=a.right+10+w<stage.right-margin?a.right+10:stage.x+(stage.width-w)/2;
     const top=Math.max(6,Math.min(stage.bottom-h-margin,Math.max(stage.top+10,a.bottom-h+36)));
     // Choose once per opening. Avoid covering the selection; do not move as
     // the user types or rotates the model to choose another atom.
     if(lane===null){
       lane=0;
       const sites=U.view?.projected;
       if(stage.width>700&&U.tab==='structure'&&sites?.length){
         const right=stage.right-w-54,picked=new Set(U.s.selection);
         const cost=x=>sites.reduce((sum,p)=>{
           const px=stage.left+p.x,py=stage.top+p.y,rad=Math.min(50,p.r);
           if(px+rad<x||px-rad>x+w||py+rad<top||py-rad>top+h)return sum;
           return sum+(picked.has(p.p?.site)?1000:1)
         },0);
         if(right>left&&cost(right)+1<cost(left))lane=1
       }
     }
     place(lane&&stage.width>700?stage.right-w-54:left,top)
   }
 }
 function close(focus=false){
   box.hidden=true;launcher.setAttribute('aria-expanded','false');
   if(focus)(fromEditor?el('#command'):launcher).focus({preventScroll:true});
   fromEditor=false
 }
 function open(query,editor=false){
   fromEditor=editor;
   if(typeof query==='string'){group.value='';tab='all';search.value=query;matches=[]}
   lane=null;box.hidden=false;launcher.setAttribute('aria-expanded','true');render(true);position();search.focus({preventScroll:true});search.select()
 }
 function insert(text,target){
   if(!text)return;
   if(document.body.classList.contains('focus'))document.body.classList.remove('focus');
   const q=el('#command');
   const editStep=fromEditor;
   if(!pinned)close();
   else if(!moved){const v=el('#stage').getBoundingClientRect();place(box.offsetLeft,Math.max(6,v.bottom-box.offsetHeight-166))}
   const range=editStep?currentStep(q):{start:0,end:q.value.length};
   q.focus({preventScroll:true});
   q.setRangeText(text,range.start,range.end,'select');
   if(target){const start=range.start+text.indexOf(target);q.setSelectionRange(start,start+target.length);toast('已带入当前模型距离，请核对或改写目标值和标准差')}
   q.dispatchEvent(new Event('input',{bubbles:true}))
 }
 // F1 looks up the command at the caret. A deliberate insertion replaces
 // just that step, retaining both sides of a multi-command draft.
 function currentStep(q){
   const raw=q.value,i=q.selectionStart??0;
   let start=raw.lastIndexOf('>>',Math.max(0,i-2))+2;
   if(start===1)start=0;
   let end=raw.indexOf('>>',Math.max(i,start));
   if(end<0)end=raw.length;
   while(start<end&&/\s/.test(raw[start]))start++;
   while(end>start&&/\s/.test(raw[end-1]))end--;
   return {start,end}
 }
 function explain(){
   const q=el('#command'),{start,end}=currentStep(q);
   const step=q.value.slice(start,end).trim(),prefix=step.match(/^([a-z][\w.-]*)(?:\s|$|\()/i)?.[1]||'';
   const name=prefix.replace(/_.+$/,'');
   const exact=name&&U.catalog.some(r=>r.commands.split(' ').includes(name.toLowerCase()));
   const phrase=step.match(/^(?:mode|sel|restrain)\s+([a-z]+)\b/i)?.[0];
   const intent=U.interpret?.steps?.length===1&&U.interpret.command?.split(/\s/)[0];
   open(phrase||(exact?name:intent||step),true)
 }
 function toggle(){
   if(!box.hidden)return close(true);
   if(document.activeElement===el('#command')&&el('#command').value.trim())return explain();
   open()
 }
 launcher.onclick=toggle;
 el('#explain').onclick=explain;
 search.oninput=()=>{render()};group.onchange=()=>render();
 box.onclick=async e=>{
   const t=e.target.closest('button');if(!t)return;
   const r=matches[active],key=t.dataset.guide;
   if(t.dataset.entry!=null){choose(+t.dataset.entry);search.focus({preventScroll:true});return}
   if(['all','common','saved'].includes(key)){tab=key;render();return}
   if(key==='reset'){if(tab==='all'&&!group.value)search.value='';tab='all';group.value='';render();search.focus();return}
   if(key==='close')return close(true);
   if(key==='pin'){
     pinned=!pinned;pin.setAttribute('aria-pressed',String(pinned));
     pin.title=pinned?'取消固定':'固定窗口';pin.setAttribute('aria-label',pin.title);pin.innerHTML=icon(pinned?'pin-off':'pin',16);return
   }
   if(!r)return;
   if(key==='insert')return insert(exampleFor(r));
   if(key==='alternate')return insert(example(r,U.s).alternate);
   if(key==='selection'){const v=selectionFor(r);return insert(v?.command,v?.target)}
   try{
     if(key==='copy'){
       try{await navigator.clipboard.writeText(exampleFor(r))}
       catch{
          const code=el('.book-example code',detail),range=document.createRange();
          range.selectNodeContents(code);
          const selection=getSelection();
          selection.removeAllRanges();selection.addRange(range);
          if(!document.execCommand('copy')){toast('示例已选中，可按 '+mod+' C 复制');return}
          selection.removeAllRanges()
       }
       toast('已复制指令');return
     }
     if(key==='favorite'&&!busy){
       busy=true;
       const keys=await api('favorite',{key:r.commands,enabled:!favorites.has(r.commands)});
       favorites=new Set(keys);render(true)
     }
   }catch(e){showError(e)}finally{if(key==='favorite')busy=false}
 };
 document.addEventListener('keydown',e=>{
   if(e.isComposing||el('#dialog').open)return;
   const combo=(e.ctrlKey||e.metaKey)&&e.key==='/';
   if(e.key==='F1'&&e.target===el('#command')){e.preventDefault();e.stopImmediatePropagation();explain();return}
   if(combo){e.preventDefault();e.stopImmediatePropagation();toggle();return}
   if(box.hidden)return;
   if(e.key==='Escape'&&(box.contains(e.target)||!pinned)){
     e.preventDefault();e.stopImmediatePropagation();close(true);return
   }
   if(!box.contains(e.target))return;
   e.stopPropagation();
   if(e.target!==search)return;
   if(e.key==='ArrowDown'||e.key==='ArrowUp'){e.preventDefault();choose(active+(e.key==='ArrowDown'?1:-1))}
   if(e.key==='Enter'){
     e.preventDefault();
     const r=matches[active];
     if(!r){el('[data-guide="reset"]',list)?.click();return}
     if(e.shiftKey){
        const v=selectionFor(r);
        if(v)insert(v.command,v.target);else toast('当前选区与这条指令需要的位点不匹配');
        return
     }
     insert(exampleFor(r))
   }
 },true);
 document.addEventListener('pointerdown',e=>{
    if(!box.hidden&&!pinned&&!box.contains(e.target)&&!launcher.contains(e.target))close()
 });
 header.ondblclick=()=>{moved=false;position()};
 header.onpointerdown=e=>{
   if(e.button!==0)return;
   const b=box.getBoundingClientRect(),x=e.clientX-b.left,y=e.clientY-b.top;
   header.setPointerCapture(e.pointerId);
   header.onpointermove=p=>{
     if(Math.hypot(p.clientX-e.clientX,p.clientY-e.clientY)>3)moved=true;
     if(moved)place(p.clientX-x,p.clientY-y)
   };
   header.onlostpointercapture=()=>{header.onpointermove=null}
 };
 window.addEventListener('resize',position);new ResizeObserver(position).observe(el('#stage'));
 return {open,toggle,refresh:()=>{if(!box.hidden){details();position()}}}
}
