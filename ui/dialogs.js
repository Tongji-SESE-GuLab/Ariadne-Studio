import {U,el,all,esc,fmt,num,pct,icon,iconButton,btn,cmd,select,check,field,input,sub,hint,empty,table,row,api,rpc,binary,guard,readN,checked,val,toast,showError,openDialog,closeDialog,fetchFile,download,safeBase,upload,styles,swatch,mod,formula,prettyGroup,names,csv} from './common.js';
import {clip,toCartesian,basisMatrix,v,vec,pickData} from './geometry.js';
import {tile,renderPanel} from './panels.js';
import {startJob,optionsOf,engineSelect} from './tasks.js';
import {showOutput,result,readout} from './results.js';
import {haveResult} from './quality.js';
import {openScript} from './scripts.js';

export const menu=list=>list.map(t=>t==='-'?'<hr>':`<button data-do="${esc(t[0])}" class="${t[3]?'on':''}">${t[2]?icon(t[2],16):''}${esc(t[1])}${t[4]?'<span class="stretch"></span><small>'+esc(t[4])+'</small>':''}</button>`).join('');
export function pop(x,y,content){
 const p=el('#popover');p.innerHTML=content;p.hidden=false;
 p.style.left=clip(x,7,innerWidth-p.offsetWidth-7)+'px';p.style.top=clip(y,7,innerHeight-p.offsetHeight-7)+'px'
}
export function closePop(){el('#popover').hidden=true}
function at(node,content,align=false){const b=node.getBoundingClientRect();pop(align?b.right-204:b.left,b.bottom+6,content)}
export function chooseFile(mode='open',options=[]){
 U.fileMode=mode;U.fileOptions=options;const t=el('#files');
 t.accept=mode==='attach'?'.oxm,.ascr,.mac,.olx,.hkl,.hkl4,.hkl5,.fcf,.fab,.tsc,.tscb,.wfn,.wfx,.gbw,.fchk,.molden,.dist,.ata,.txt,.tsv,.dat,.lst,.log,.csv,.sca,.mtz,.p4p,.crs,.cif,.mmcif,.metacif,.cif_od,.ccp4,.map,.mrc':'.ins,.res,.p4p,.crs,.lst,.sca,.mtz,.cif,.mcif,.mmcif,.pdb,.ent,.mol,.mol2,.sdf,.xyz,.json,.hkl,.hkl4,.hkl5,.fcf,.fab,.tsc,.tscb,.wfn,.wfx,.gbw,.fchk,.molden,.dist,.ata,.map,.ccp4,.mrc,.csv,.ariadne,.arx,.zip';
 if(mode==='importfrag')t.accept='.xyz,.frag,.mol,.mol2,.sdf,.pdb,.cif,.mcif,.mmcif,.ins,.res';
 if(mode.startsWith('update'))t.accept='.ins,.res,.cif,.mcif,.mmcif,.ariadne,.arx,.json';
 t.multiple=mode!=='importfrag'&&!mode.startsWith('update');t.click()
}
export async function files(files,mode='open',block,options=[]){
 const groups=files.filter(x=>/\.(ins|res|p4p|crs|mtz|sca|cif|mcif|mmcif|pdb|ent|xyz|mol2?|sdf|json|ariadne|arx|zip)$/i.test(x.name));
 const stem=x=>x.name.replace(/\.[^.]+$/,'').toLowerCase();
 if(mode==='open'&&files.length===1&&/\.hkl$/i.test(files[0].name)&&
    (await files[0].slice(0,256).text()).includes('!FORMAT=XDS_ASCII'))return loadGroup(files,mode,block);
 if(mode==='open'&&!groups.length&&files.every(x=>/\.(oxm|ascr|mac|olx|hkl[45]?|fcf|fab|tscb?|wfn|wfx|gbw|fchk|molden|dist|ata|map|txt|lst|log|dat|tsv|ccp4|mrc|csv)$/i.test(x.name)))mode='attach';
 if(mode==='open'&&new Set(groups.map(stem)).size>1){
    for(const key of new Set(groups.map(stem)))await loadGroup(files.filter(f=>stem(f)===key),mode);
    return
 }
 if(block===undefined&&groups.length===1&&/\.(m?cif|mmcif)$/i.test(groups[0].name)){
   const b=(await upload([groups[0]],'blocks')).result.filter(x=>x.cell);
   if(b.length>1){
     U.pendingBlocks={files,mode,b,options};
     return openDialog('选择 CIF 数据块',b.map((x,i)=>tile('block:'+i,'box',x.name,x.atoms+' 个位点')).join(''))
   }
 }
 return loadGroup(files,mode,block,options)
}
async function loadGroup(files,mode,block,options){
 toast('正在读取 '+files.map(x=>x.name).join('、'),'busy',1400);
 await U.events.syncCamera();
 if(mode==='update'||mode==='update-preview'){
    const key=guard();
    const report=(await upload(files,'update-preview',block,options)).result;
    return parameterUpdate(report,mode!=='update'?null:{files,block,options,key})
 }
 const q=await upload(files,mode,block,options);closeDialog();
 if(mode==='importfrag'){U.tool='fit';U.selectionTab='sites';U.tab='structure'}
 U.events.consume(q,{refit:true});
 if(mode==='open')toast('已载入 '+U.s.file);
 if(mode==='overlay')U.events.panel('analyze');
 if(mode==='importfrag')U.events.panel('atom');
 if(U.s.grid)U.events.tab('density')
}
export async function reload(){
 const f=[];for(const n of U.s.originals){const b=await binary('original',{name:n});f.push(new File([b],n))}
 if(!f.length)throw Error('当前项目没有原始文件');
 return files(f)
}
import {findCommands,exampleFor} from './book.js';
export function matchCommands(q){return findCommands(q)}
export const suggestions=(a,prefix)=>a.map((r,i)=>`<button class="suggest" data-do="${prefix}:${i}"><small>${esc(r.group)}</small><code>${esc(exampleFor(r))}</code><span>${esc(r.help)}</span></button>`).join('');
export function palette(q=''){
 openDialog('搜索命令',`<label class="searchbar">${icon('search')}<input id="query" autofocus autocomplete="off" placeholder="例如  占位、pack、hkl 或热椭球" value="${esc(q)}"></label><div id="filtered" class="palette-list"></div>${hint('按 ↑ ↓ 浏览，回车将示例填入命令栏。修改参数后再执行。')}`,'medium');
 const x=el('#query'),list=el('#filtered');let i=0;
 const highlight=()=>{all('button',list).forEach((b,j)=>b.classList.toggle('on',i===j));all('button',list)[i]?.scrollIntoView({block:'nearest'})};
 function render(){U.suggestions=matchCommands(x.value);list.innerHTML=suggestions(U.suggestions,'insert')||empty('未找到命令');i=0;highlight()}
 render();x.oninput=render;
 x.onkeydown=e=>{
  if(['ArrowDown','ArrowUp'].includes(e.key)){e.preventDefault();i=clip(i+(e.key==='ArrowDown'?1:-1),0,U.suggestions.length-1);highlight()}
  else if(e.key==='Enter'&&!e.isComposing){e.preventDefault();all('button',list)[i]?.click()}
 };x.focus();x.select()
}

const stack=(label,body)=>field(label,body,'stack');
const columns=(parts,n=2)=>`<div class="grid${n}">${parts.join('')}</div>`;
const number=(id,v,extra='')=>input(id,v,'number','step="any" '+extra);
const triple=(prefix,labels,values,extra='')=>columns(values.map((x,i)=>stack(labels[i],number(prefix+i,x,extra))),3);
const numbers=(prefix,n)=>Array.from({length:n},(_,i)=>readN(prefix+i));
const word=id=>{
 const x=val(id).trim();
 if(!x||/[\s"'<>;\\]/.test(x))throw Error('请输入单个名称');
 return x
};
const selection=()=>names().length?`<div class="msg mono mb">${esc(names().slice(0,25).join(' '))}${names().length>25?' …':''}</div>`:'';
const line=x=>{if(/[\r\n]|>>/.test(x))throw Error('请每次输入一项指令');return x.trim()};
const date=t=>new Date(t).toLocaleString('zh-CN',{hour12:false});
const promptFooter=(label='应用',ic='check')=>btn('close','取消')+btn('submit',label,ic,'primary');
function form(title,body,fn,label,cls,ic){
 openDialog(title,body,cls,promptFooter(label,ic));
 const box=el('#dialog-body');
 const apply=el('#dialog-foot [data-do="submit"]');
 U.confirm=async()=>{
   if(apply.disabled)return;
   for(const it of all('input,textarea',box))if(!it.reportValidity())return;
   apply.disabled=true;
   try{
      const r=await fn();
      if(typeof r==='string')await U.events.execute(r);
      if(apply.isConnected)closeDialog()
   }finally{apply.disabled=false}
 };
 box.onkeydown=e=>{
    if(!apply.isConnected||e.key!=='Enter'||e.isComposing||e.target.matches('textarea,button,summary'))return;
    e.preventDefault();apply.click()
 }
}
export function reference(){
 const eng=U.engines.find(x=>x.id==='olex2c');
 if(!eng?.available)return U.events.actOn('settings');
 const list='info atominfo adpinfo bang lstsymm hklstat calcr calcchn calcvol molinfo calcvoid envi htab pipi pisig rsa testsymm testr wilson tls delta degen tolman ls lstins sginfo compaq grow pack isot anis fixunit fixhl clean sort hadd'.split(' ');
 form('Olex2 控制台',stack('对照命令',input('ref-command','lstsymm','text','autofocus list="ref-cmd-list"'))+
  `<datalist id="ref-cmd-list">${list.map(x=>`<option>${x}</option>`).join('')}</datalist>`+
  hint('将当前结构和反射副本交给本机 Olex2 控制台。结果和日志保存在任务中。'),
  ()=>startJob({engine:'olex2c',action:'reference',options:{command:val('ref-command').trim()}}),'运行对照',undefined,'play')
}
const proId=(action,preferred)=>preferred||U.engines.find(x=>x.available&&x.actions.includes(action))?.id;
export function symmetry(preferred){
 const lst=optionsOf('symmetry').groups.join('; ');
 form('筛选空间群',field('引擎',engineSelect('symmetry',proId('symmetry',preferred),'sg-engine'))+
  `<div id="metric-tol">${field('度量容差',number('sg-tol',0.008,'min="0.00000001" max="0.2"'))}${check('sg-all','遍历空间群设置',true)}</div>`+
  `<div id="sg-field">${stack('候选空间群',`<textarea id="sg-list" rows="4">${esc(lst)}</textarea>`)}${hint('请输入 Hermann–Mauguin 符号，用英文分号分隔。')} </div>`+
  hint('检查系统消光和对称等价反射。可把一个候选送入求解面板，当前结构保持不变。'),
  ()=>{const engine=val('sg-engine'),options=optionsOf('symmetry');
    if(engine==='rust'){options.tolerance=readN('sg-tol');if(checked('sg-all'))delete options.groups}
    return startJob({engine,action:'symmetry',options})},'开始筛选',undefined,'scan-search');
 const update=()=>{const native=val('sg-engine')==='rust';el('#metric-tol').hidden=!native;el('#sg-field').hidden=native&&checked('sg-all')};
 el('#sg-engine').onchange=update;el('#sg-all').onchange=update;update()
}
export function absolute(preferred){
 form('绝对结构',field('引擎',engineSelect('absolute',proId('absolute',preferred),'abs-engine'))+
  `<div id="abs-settings">${field('最小和强度显著性',number('abs-min',5,'min="0"'))}${check('abs-merge','按当前空间群合并对称等价反射',false)}</div>`+
  hint('用未合并的 Friedel 对估计反演分数。每一对的和强度需超过显著性阈值。'),
  ()=>startJob({engine:val('abs-engine'),action:'absolute',options:val('abs-engine')==='rust'?{merge:checked('abs-merge'),minimum_sum_significance:readN('abs-min')}:{}}),'计算反演分数');
 const update=()=>{el('#abs-settings').hidden=val('abs-engine')!=='rust'};el('#abs-engine').onchange=update;update()
}
export function partialTwins(){
 const formBody=columns([stack('方向指标上限',number('test-index',8,'min="1" max="16"')),stack('最少重叠数',number('test-min',30,'min="4" max="500000"'))])
    +columns([stack('倒易容差 (Å⁻¹)',number('test-dist',.005,'min=".000001" max=".06"')),stack('指数容差',number('test-tol',.25,'min=".000001" max=".5"'))])
    +`<div class="mt">${check('test-sigma','仅按实验 σ 加权')}</div>`
    +hint('遍历正、倒易晶格方向的 180° 旋转。按等价反射组留出约 20% 观测，比较单畴与双畴拟合结果。');
 form('部分重叠孪晶 · TestR',formBody,()=>{
   const n=readN('test-index'),min=readN('test-min');
   if(!Number.isInteger(n)||!Number.isInteger(min))throw Error('方向指标与最少重叠数应为整数');
   return startJob({engine:'rust',action:'testr',options:{max_index:n,min_overlaps:min,tolerance:readN('test-dist'),index_tolerance:readN('test-tol'),sigma_only:checked('test-sigma')}})
 },'筛查方向','medium','scan-search')
}
export function twins(){
 form('孪晶筛查',field('倒易度量容差',number('tw-tol',0.00001,'min="0.000000001" max="0.08"'))+
   hint('搜索晶格对称操作，排除点群内等价的矩阵。载入模型后，额外比较单畴和双畴的拟合残差。'),
   ()=>startJob({engine:'rust',action:'twins',options:{tolerance:readN('tw-tol')}}),'筛查操作',undefined,'scan-search')
}
export function twinSolve(law){
 const current=U.s.cards.find(x=>/^TWIN\s/i.test(x))?.split(/\s+/).slice(1,10).join(' ');
 form('Ariadne Pro · P1 孪晶求解',stack('二阶孪晶矩阵',input('p1-law',law?.flat().join(' ')||current||'','text','placeholder="按行输入 9 个整数" required'))+
  columns([stack('随机种子',number('p1-seed',1729,'min="0"')),stack('精修步数',number('p1-steps',80,'min="1" max="500"'))])+
  hint('使用晶胞非氢组成和 HKLF 4 强度，独立划分工作、选择与审查反射。此功能调用 Pro 的 twin_assignment 模块。'),
  ()=>{const v=val('p1-law').trim().split(/[\s,;]+/).map(Number);
   if(v.length!==9||!v.every(Number.isInteger))throw Error('需要 9 个整数');
   return startJob({engine:'ariadne-pro',action:'twin-solve',options:{twin_laws:[[v.slice(0,3),v.slice(3,6),v.slice(6)]],seed:readN('p1-seed'),steps:readN('p1-steps')}})},'开始求解',undefined,'play')
}
export function guest(){
 const s=U.s;
 if(!U.engines.some(x=>x.id==='ariadne-pro'&&x.available))return U.events.actOn('settings');
 if(!s.atoms.some(a=>a.el!=='Q')||!s.reflections)throw Error('请载入去掉目标 N₂O 的主体模型与配套 HKL');
 if(s.reflections.format===5)throw Error('客体定位需要 HKLF 4 或已分离的强度');
 const positions=s.picked.length?s.picked.map(x=>x.frac):s.selection.map(i=>s.atoms[i].p);
 const centre=positions[0]??s.grid?.peaks?.find(x=>x.value>0)?.p??[0.5,0.5,0.5];
 const axis=positions[1]?toCartesian(s,positions[1]).sub(toCartesian(s,centre)).normalize().toArray():[1,0,0];
 const twin=s.cards.find(l=>/^TWIN\b/i.test(l));
 let body=hint('以去掉目标 N₂O 的结构为主体。工作集拟合参数，选择集排序，独立反射检验所选模型。');
 body+=`<div class="section">${field('客体位置',select('guest-source',[['auto','搜索空腔'],['manual','给定中心和方向']],positions.length===2?'manual':'auto'))}
 <div id="guest-manual" class="mt">${sub('中心 N 的分数坐标')}${triple('guest-centre-','xyz',centre.map(p=>fmt(p,7)))}
 ${sub('指向 O 端的笛卡尔方向')}${triple('guest-axis-',['dx','dy','dz'],axis.map(p=>fmt(p,7)))}
 ${hint('依次选取中心与端点，可自动填入方向。中心坐标与方向在拟合中固定。')}</div>
 <div id="guest-search" class="mt">${columns([stack('最小接触 (Å)',number('guest-min',2.55,'min="0.1" max="12"')),stack('候选数',number('guest-top',4,'min="1" max="12"')),stack('取向采样',number('guest-n',1200,'min="8" max="20000"'))],3)}</div>
 </div>`;
 body+=field('取向模型',select('guest-decision',[['dual','双向等占位'],['free','拟合正反比例'],['plus','仅正向'],['minus','仅反向']],'dual'));
 body+=field('客体 Uiso (Å²)',number('guest-u',.13,'min="0" max="2"'));
 if(twin)body+=`<p class="msg mt">沿用 ${esc(twin)} ，联合拟合第二畴分数。</p>`;
 if(s.atoms.some(a=>a.part===1)&&s.atoms.some(a=>a.part===2))
   body+=check('guest-parts','将主体 PART 1、2 作为一组互补构象联合拟合');
 body+=`<details class="mt"><summary>反射分组与抽样</summary>${columns([stack('分组种子',number('guest-seed',1729,'min="0"')),stack('分组重采样次数',number('guest-draws',2000,'min="100" max="20000"'))])}
 ${hint('等价反射、Friedel 对和孪晶关联反射分到同一组。结果包含分组清单与 ΔR1 的 95% 区间。')}</details>`;
 form('Ariadne Pro · N₂O 客体定位',body,()=>{
   const options={decision:val('guest-decision'),seed:readN('guest-seed'),draws:readN('guest-draws'),u_iso:readN('guest-u'),host_parts:checked('guest-parts')};
   if(val('guest-source')==='manual')options.pose={centre:numbers('guest-centre-',3),axis:numbers('guest-axis-',3)};
   else Object.assign(options,{limit:readN('guest-top'),samples:readN('guest-n'),clearance:readN('guest-min')});
   return startJob({engine:'ariadne-pro',action:'guest',options})
 },'拟合与检验','medium','scan-search');
 const toggle=()=>{const manual=val('guest-source')==='manual';el('#guest-manual').hidden=!manual;el('#guest-search').hidden=manual;
    for(const x of all('#guest-manual input'))x.disabled=!manual;
    for(const x of all('#guest-search input'))x.disabled=manual;
 };
 el('#guest-source').onchange=toggle;toggle()
}
export function plugin(engine,action){
 const entry=U.engines.find(x=>x.id===engine),schema=entry.schemas?.[action];
 const keys=Object.entries(schema?.properties??{}),title=entry.title+' · '+(schema?.title||action);
 if(!keys.length){
   form(title,stack('参数 (JSON)',`<textarea id="plugin-json" class="mono" rows="9" spellcheck="false">{}</textarea>`)+hint('通过 studio.engine/1 传递当前结构与反射数据。'),
    ()=>{const options=JSON.parse(val('plugin-json'));if(!options||typeof options!=='object'||Array.isArray(options))throw Error('参数应为 JSON 对象');return startJob({engine,action,options})},'启动任务',undefined,'play');
   return
 }
 const content=keys.map(([name,x],i)=>{
   const id='var-'+i,required=schema.required?.includes(name),caption=(x.title||name)+(required?' *':'');
   const attrs=(required?'required ':'')+(Number.isFinite(x.minimum)?`min="${x.minimum}" `:'')+(Number.isFinite(x.maximum)?`max="${x.maximum}" `:'');
   const v=x.default??'';
   const ctl=x.enum?field(caption,select(id,x.enum.map((opt,k)=>[k,String(opt)]),Math.max(0,x.enum.indexOf(v)),caption)):
     x.type==='boolean'?check(id,caption,v===true):
     ['integer','number'].includes(x.type)?field(caption,input(id,v,'number',attrs+'step="'+(x.type==='integer'?'1':'any')+'"')):
     ['object','array'].includes(x.type)?stack(caption,`<textarea id="${id}" class="mono" rows="3" ${attrs}>${esc(x.default==null?'':JSON.stringify(x.default))}</textarea>`):
     field(caption,input(id,v,'text',attrs));
   return `<div class="mt">${ctl}${x.description?hint(x.description):''}</div>`
 }).join('');
 form(title,(schema.description?hint(schema.description):'')+content,()=>{
    const options=Object.create(null);
    keys.forEach(([name,x],i)=>{
       const id='var-'+i;
       if(x.enum)options[name]=x.enum[Number(val(id))];
       else if(x.type==='boolean')options[name]=checked(id);
       else if(val(id)!=='')options[name]=x.type==='string'?val(id):['integer','number'].includes(x.type)?readN(id):JSON.parse(val(id))
    });
    return startJob({engine,action,options})
 },'启动任务',undefined,'play')
}
export async function editor(format='res'){
 let source=await api('text',{...guard(),format});
 const formats=[['res','SHELX · RES'],['ins','SHELX · INS'],['cif','CIF'],['p4p','P4P · 晶胞与实验信息'],['crs','CRS · 晶胞与晶面'],['json','模型 JSON']];
 let current=format;
 const header=`<div class="flex between mb">${select('editor-mode',formats,current,'文件格式')}<small id="edit-count"></small>${btn('download-editor','导出文本','download','sm')}</div>`;
 form('编辑结构文件',header+`<textarea id="editor" wrap="off" spellcheck="false" autocapitalize="off" aria-label="结构文件内容">${esc(source)}</textarea>`+
  hint('应用时解析全文并更新模型。已载入的反射和原始文件保留，修改可撤销。'),
  async()=>{if(val('editor')!==source)await U.events.mutate('replace',{format:current,content:val('editor')},{refit:true})},'检查并应用','extra');
 const area=el('#editor'),mode=el('#editor-mode');
 const count=()=>{
   const text=area.value;
   el('#edit-count').textContent=(text===source?'':'有修改 · ')+text.slice(0,area.selectionStart).split('\n').length+' / '+text.split('\n').length+' 行'
 };
 source=area.value;count();
 area.onselect=area.oninput=area.onkeyup=area.onclick=count;
 area.onkeydown=e=>{
    if(e.key==='Tab'){e.preventDefault();area.setRangeText('  ',area.selectionStart,area.selectionEnd,'end');count()}
    if(e.key==='Enter'&&(e.ctrlKey||e.metaKey)){e.preventDefault();el('[data-do="submit"]').click()}
 };
 const drafts={};
 mode.onchange=()=>{
    const next=mode.value;drafts[current]={content:area.value,source};
    U.events.scheduled(async()=>{
     try{
       const previous=drafts[next],text=previous?.source??await api('text',{...guard(),format:next});
       if(!area.isConnected)return;
       current=next;source=text.replace(/\r\n/g,'\n');area.value=previous?.content??source;area.scrollTop=0;count()
     }catch(e){mode.value=current;throw e}
    })
 };
 area.focus()
}
export async function reflections(opts){
 if(!U.s.reflections){openDialog('反射表',tile('attach','file-up','载入反射文件','HKL、FCF 或 CSV'));return}
 const f=U.refFilter={start:0,size:120,filter:'all',hkl:[null,null,null],...(opts??U.refFilter)};
 const page=await api('reflections',{...guard(),...f});
 U.refPage=page;
 const filters=[['all','全部数据'],['weak','I ≤ 2σ'],['strong','I > 2σ'],['negative','I < 0'],['absences','系统消光位置'],['overlap','重叠分量'],['omitted','已排除']];
 const fields=f.hkl.map((x,i)=>input('rf-'+i,x??'','number',`step="1" placeholder="${'hkl'[i]}" aria-label="${'hkl'[i]}" style="width:70px"`)).join('');
 const keys=page.rows.map((r,i)=>{
   const status=[r.absent?'消光':'',r.excluded?'排除':'',r.omitted?'OMIT':''].filter(Boolean).join(' · ');
   return {attrs:`data-do="edit-ref:${i}" class="${f.focus===r.index?'sel':''}" tabindex="0"`,cells:[r.index,r.source_row||'—',...r.hkl,fmt(r.i,2),fmt(r.sigma,2),fmt(r.i/r.sigma,2),fmt(r.d,4),r.batch||'—',fmt(r.fc,2),fmt(r.phase,1),esc(status),icon('pencil',14)]}
 });
 const head=`<div class="actions mb" id="ref-filter">${select('rf-choice',filters,f.filter,'反射筛选')}${fields}${select('rf-orbit',[['exact','精确指数'],['equiv','等价反射'],['friedel','等价及 Friedel 对']],f.equivalent?(f.friedel?'friedel':'equiv'):'exact','指数匹配')} ${btn('filter-ref','查找','search','primary')}${btn('reset-ref','清空')}${U.s.reflections.format===4?btn('hkl-review','筛查 σ','list-checks')+btn('hkl-compare','对照原件','git-compare'):''}</div>`;
 const step=(n,txt,off)=>btn('page-ref:'+n,txt,'','sm',off?'disabled':'');
 const back=f.merge_only?btn('quality-tab:'+(f.shell?'shells':'groups'),f.shell?'返回分段':'返回等价组','arrow-left','text sm'):'';
 const foot=back+`<small class="stretch">${keys.length?num(f.start+1)+' – '+num(f.start+keys.length)+' / ':''}${num(page.count)} 条</small>`+
 step(0,'首页',!f.start)+step(f.start-f.size,'上一页',!f.start)+step(f.start+f.size,'下一页',f.start+f.size>=page.count)+step(Math.floor((page.count-1)/f.size)*f.size,'末页',f.start+f.size>=page.count)+btn('export:reflections','导出全部','download','sm');
 const info=f.merge_only?hint((f.shell?'第 '+f.shell+' 段 · ':'')+'仅显示参与合并的原始记录，点“清空”可查看全部。'):'';
 openDialog('反射表 · '+U.s.reflections.name,info+head+(keys.length?table(['序号','原始行','h','k','l','I','σ','I / σ','d (Å)','批次','Fc','φ','状态',''],keys,'data-list'):empty('没有匹配的反射')),'extra',foot);
 el('#ref-filter').onkeydown=e=>{if(e.key==='Enter'){e.preventDefault();el('[data-do="filter-ref"]').click()}};
 el('.data-list tr.sel')?.scrollIntoView({block:'nearest'})
}
function editRef(r){
 const msg=U.s.reflections.format===5?'HKLF 5 的强度、标准差和排除状态应用到整组重叠分量。':'勾选排除只影响这一条记录。整组排除可用 OMIT '+r.omit_hkl.join(' ')+'。';
 const body=triple('ref-', 'hkl',r.hkl)+`<div class="mt">${columns([stack('强度 I',number('ref-i',r.i)),stack('标准差 σ',number('ref-sig',r.sigma,'min="0"'))])}</div>`+
 `<div class="mt">${check('ref-out','排除记录',r.excluded)}</div>`+
 hint(msg)+(r.omitted?hint('此组指数同时受 OMIT 指令控制。'):'');
 form('编辑反射 · '+r.index,body,async()=>{
    const hkl=numbers('ref-',3);if(!hkl.every(Number.isInteger)||!hkl.some(Boolean))throw Error('请填写非零的整数指数');
    const x={index:r.index};
    if(hkl.some((k,i)=>k!==r.hkl[i]))x.hkl=hkl;
    if(readN('ref-i')!==r.i)x.i=readN('ref-i');
    if(readN('ref-sig')!==r.sigma)x.sig=readN('ref-sig');
    if(checked('ref-out')!==r.excluded)x.excluded=checked('ref-out');
    if(Object.keys(x).length>1)await U.events.mutate('reflection-edit',x);
    await reflections({...U.refFilter,focus:r.index})
 });
 el('#dialog-foot [data-do="close"]').dataset.do='reciprocal-table'
}
function siteTable(){
 openDialog('原子表',`<div class="flex mb">${input('site-find','','search','autofocus placeholder="按名称或元素筛选" class="stretch"')}${btn('site-choose','选择匹配项','check') }${btn('addatom','添加原子','plus')}</div><div id="full-atom-table"></div>`,'extra',hint('点击一行定位原子。按住 Shift 点击可追加选择。')+btn('close','完成','','primary'));
 const x=el('#site-find'),s=U.s;
 const render=()=>{
    const q=x.value.toLowerCase(),sel=new Set(s.selection);
    const matches=s.atoms.map((a,i)=>({a,i})).filter(({a,i})=>!q||s.keys[i].toLowerCase().includes(q)||a.el.toLowerCase()===q);
    U.matchedSites=matches.map(r=>r.i);
    const rows=matches.slice(0,2000).map(({a,i})=>({attrs:`data-site="${i}" tabindex="0" class="${sel.has(i)?'sel':''}"`,cells:[i+1,swatch(a.el)+esc(s.keys[i]),esc(a.el),...a.p.map(x=>fmt(x,6)),fmt(a.occ,4),fmt(a.u,5),a.part,a.afix,esc(a.resi),a.aniso?'Uij':'Uiso']}));
    el('#full-atom-table').innerHTML=(matches.length>2000?hint('已显示前 2,000 行，选择匹配项将包含所有 '+num(matches.length)+' 个位点。'):'')+table(['编号','名称','元素','x','y','z','占位','Ueq (Å²)','PART','AFIX','RESI','ADP'],rows,'data-list')
 };
 x.oninput=render;render()
}
async function siteApply(){
 const i=U.s.selection[0],a=U.s.atoms[i],x={site:i};
 if(!a||!el('#site-label'))throw Error('请先选中一个位点');
 const changed=id=>el('#'+id).value!==el('#'+id).defaultValue;
 for(const k of ['label','el','resi','part','afix','u','occ']){
    const id='site-'+k;if(changed(id))x[k]=['label','el','resi'].includes(k)?val(id).trim():readN(id)
 }
 if(a.p.some((_,j)=>changed('site-'+j)))x.p=a.p.map((q,j)=>changed('site-'+j)?readN('site-'+j):q);
 if(a.aniso&&a.aniso.some((_,j)=>changed('uij-'+j))){
    if('u' in x)throw Error('请单独修改 Ueq 或位移张量');
    x.aniso=a.aniso.map((q,j)=>changed('uij-'+j)?readN('uij-'+j):q)
 }
 const fixed=a.fixed.map((_,j)=>checked('fixed-'+j));
 if(fixed.some((q,j)=>q!==a.fixed[j]))x.fixed=fixed;
 if(Object.keys(x).length===1)return toast('位点参数保持原值');
 await U.events.mutate('edit',x)
}


async function cellEdit(create=false){
 const s=U.s;
 U.groups??=await api('groups');
 const sg=`<datalist id="sg-list-all">${U.groups.map(g=>`<option value="${esc(g.xhm)}">№ ${g.no} · ${esc(g.short)}</option>`).join('')}</datalist>`;
 const values=create?[10,10,10,90,90,90]:s.params;
 const unit=s.unit.length!==s.sfac.length?'':s.sfac.map((e,i)=>e+(s.unit[i]!=null?+(s.unit[i]/s.z).toFixed(6):'')).join(' ');
 const needFormula=create||!s.atoms.some(a=>a.el!=='Q');
 const body=stack(create?'项目文件名':'结构标题',input('new-name',create?'Untitled.ins':s.title,'text','required autofocus'))+
    `<div class="section">${columns([stack('空间群',input('new-sg',create?'P 1':s.group,'text','list="sg-list-all" required')+sg),stack('Z',number('new-z',create?1:s.z,'required min="0.00001"')),stack('λ (Å)',number('new-wave',create?.71073:s.wavelength,'required min="0.00001"'))],3)}</div>`+
    field('衍射类型',select('new-probe',[['xray','X 射线 · IT92'],['neutron','中子 · 相干散射长度'],['electron','电子 · C4322']],create?'xray':s.probe))+
    `<div class="section">${sub('晶胞参数 (Å, °)')}${triple('axis-','abc',values.slice(0,3),'min="0.01" required')}<div class="mt">${triple('axis2-','αβγ',values.slice(3),'min=".01" max="179.99" required')}</div></div>`+
    (needFormula?`<div class="section">${stack('每个化学式的组成',input('new-formula',create?'':unit,'text','placeholder="C16 H16 Co F6 N4 O4 S2"'))}${!create&&s.sfac.length&&!s.unit.length?hint('仪器记录中的元素  '+s.sfac.join('、')):''}${hint('元素按散射因子表顺序输入。将组成乘以 Z 计算晶胞内容。')}</div>`:hint('更改晶胞或空间群时保留原子分数坐标。变换指标和坐标请使用重指标。'));
 form(create?'新建晶体项目':'编辑晶体信息',body,async()=>{
    const name=val('new-name').trim(),cell=[...numbers('axis-',3),...numbers('axis2-',3)],group=val('new-sg').trim(),z=readN('new-z'),wavelength=readN('new-wave'),composition=val('new-formula').trim(),probe=val('new-probe');
    if(create){
       await U.events.syncCamera();
       await U.events.mutate('new',{name,cell,group,z,wavelength,composition,probe},{refit:true})
    }else{
       const p={title:name,z};
       if(probe!==s.probe)p.probe=probe;
       if(group!==s.group)p.group=group;
       if(wavelength!==s.wavelength)p.wavelength=wavelength;
       if(cell.some((c,i)=>c!==s.params[i]))p.cell=cell;
       if(needFormula&&(composition!==unit||z!==s.z))p.composition=composition;
       await U.events.mutate('metadata',p,{refit:'cell' in p})
    }
 },create?'新建':'应用修改','medium')
}
function metadata(){
 const s=U.s;
 const fields=[
   ['chemical_name_common','化学名称'],['diffrn_ambient_temperature','衍射温度 (K)'],['exptl_crystal_colour','晶体颜色'],['exptl_crystal_description','形貌'],['exptl_crystal_size_max','最长尺寸 (mm)'],['exptl_crystal_size_mid','中间尺寸 (mm)'],['exptl_crystal_size_min','最短尺寸 (mm)'],['diffrn_measurement_device_type','衍射仪'],['diffrn_radiation_type','辐射类型'],['diffrn_radiation_source','光源'],['diffrn_measurement_method','采集方法'],['diffrn_radiation_monochromator','单色器'],['audit_author_name','作者'],['publ_section_title','出版标题']
 ];
 const body=stack('结构标题',input('metadata-title',s.title))+`<div class="section">${columns(fields.map(([key,label],i)=>stack(label,input('mf-'+i,s.metadata[key]||'','text',`title="_${key}"`))))}</div>`+
   `<details><summary>其余文件属性</summary>${table(['字段','值'],Object.entries(s.metadata).filter(([k])=>!fields.some(([q])=>q===k)).map(([k,x])=>[esc(k),esc(x)]),'left data-list')}</details>`;
 form('实验信息',body,async()=>{
    const changes={};
    fields.forEach(([key],i)=>{const x=val('mf-'+i).trim();if(x!==(s.metadata[key]||''))changes[key]=x||null});
    const title=val('metadata-title').trim();
    if(Object.keys(changes).length||s.title!==title)await U.events.mutate('metadata',{fields:changes,title})
 },'应用修改','medium')
}
async function snapshot(label){
 await U.events.syncCamera();
 return api('snapshot',{...guard(),label})
}
async function snapshots(){
 const rows=await api('snapshots');
 const body=rows.map((r,i)=>`<div class="between section"><div class="stretch"><strong>${esc(r.label)}</strong><p class="hint">${esc([r.name,'v'+r.revision,date(r.time),fmt(r.bytes/1024,1)+' KiB'].join('　'))}</p>${formula(r.formula)}</div>${iconButton('download-snapshot:'+i,'下载项目','download')}${btn('restore:'+i,'打开副本','folder-open','sm')}</div>`).join('');
 U.snapshots=rows;
 openDialog('本机存档',body||empty('还没有存档','保存时自动记录当前结构、视角、反射数据和操作历史。'),'medium',btn('save-as','下载项目','download')+btn('save-named','保存新版本','save','primary'))
}
function projects(node){
 const list=U.s.projects.map((p,i)=>['switch:'+i,p.name+'  ·  v'+p.revision,p.active?'check':'file',p.active]);
 at(node,menu([...list,'-',['open','打开文件','folder-open',false,mod+' O'],['new','新建晶体','plus'],['attach','附加衍射数据','file-up'],['update','导入精修参数','refresh-cw'],['editor','编辑结构文件','file-code-2',false,'F3'],['originals','项目文件','files'],['script-editor','命令脚本','terminal'],['snapshots','本机存档','history'],['save-as','下载项目','download',false,mod+' ⇧ S'],['example','载入示例','box'],'-',['close-project','关闭当前项目','x'],['quit','退出工作台','log-out']]))
}
import {rotationEditor} from './rotated.js';
function rest(k){
 if(k==='RADP')return rotationEditor(form);
 if(k==='WGHT'){
   const value=(U.s.cards.findLast(l=>/^WGHT\b/i.test(l))||'WGHT 0 0').split(/\s+/).slice(1).join(' ');
   return form('编辑权重',stack('a  b  c  d  e  f',input('rest-args',value,'text','autofocus required'))+
      hint('通常填写 a 和 b。可增加 c、d、e 和 f。最后一项为 Fo² 在 P 中的比例，默认 1/3。')+
      (U.s.proposed_weighting?`<p class="msg mono">建议　${esc(U.s.proposed_weighting)}</p>`:''),()=>'WGHT '+line(val('rest-args')),'应用权重');
 }
 const defs={
   DFIX:['1.39 0.02','按顺序选取原子对，输入目标键长与标准差 (Å)。'],
   DANG:['2.42 0.04','按顺序选取跨角的原子对，输入目标距离与标准差 (Å)。'],
   TRIA:['1.40 1.40 120 0.02','依次选三个原子，输入两条边长、夹角 (°) 和标准差。'],
   SADI:['0.02','输入标准差 (Å)，依次选择至少两对原子。'],
   SAME:['2','将选区分成等长的片段，输入片段数。'],FLAT:['0.03','输入平面标准差 (Å)，选择四个或更多原子。'],
   CHIV:['0','目标手性体积 (Å³)。'],RRINGS:['','识别环并添加平面及距离限制。'],
   SIMU:['0.04','输入 Uij 相似性限制标准差 (Å²)。'],DELU:['0.01','刚性键限制，填写标准差 (Å²)。'],RIGU:['0.004','增强刚性键限制。'],
   ISOR:['0.10','各向同性近似限制。'],EADP:['','选中的位点共享位移参数。'],EXYZ:['','选中的位点共享坐标。'],
   AFIX:['43','对选中位点设置 AFIX 编号。'],HFIX:['43','对选中位点添加 HFIX 指令。'],
   SUMP:['1 0.01','输入目标和与标准差，或完整 SUMP 参数。'],FVAR:['0.5','两个位置互补占位，多个位置通过 SUMP 限制。'],PART:['1','输入无序分组编号，可追加占位。']
 };
 const [defaultValue,desc]=defs[k]||['',''];
 form(k,selection()+hint(desc)+`<div class="mt">${stack('参数和位点',input('rest-args',defaultValue,'text','autofocus placeholder="默认使用当前选择"'))}</div>`+
   hint('可在参数后指定原子名。'),()=>k.toLowerCase()+' '+line(val('rest-args')),'应用 '+k)
}
function edits(k){
 const s=U.s,chosen=selection();
 const command=(title,body,fn)=>form(title,chosen+body,fn);
 switch(k){
 case 'rename':{
   const multi=s.selection.length>1;
   return command('重命名',field(multi?'起始序号或元素':'新名称或元素',input('rename-to',multi?'1':s.atoms[s.selection[0]]?.label||'C','text','autofocus required'))+
     `<div class="mt">${check('sequence','按点击顺序命名',!s.selection.length)}</div>`+
     field('连续命名起点',input('name-start',1,'number','min="0"'))+hint('连续命名时使用元素符号作为前缀，按 Esc 结束。'),
     ()=>checked('sequence')?'mode name '+word('rename-to').replace(/[0-9]+$/,'')+' '+readN('name-start'):'name '+word('rename-to'))
 }
 case 'addatom':return form('添加原子',field('元素或名称',input('atom-label','C','text','autofocus required'))+
   `<div class="section">${triple('atom-p','xyz',[.5,.5,.5])}<div class="mt">${check('cart','使用笛卡尔坐标 (Å)')}</div></div>`+
   columns([stack('占位',number('atom-occ',1,'min="0" max="1"')),stack('Uiso (Å²)',number('atom-u',.04,'min="0"'))]),
   ()=>['addatom',word('atom-label'),...numbers('atom-p',3),readN('atom-occ'),readN('atom-u'),checked('cart')?'-cart':''].join(' '),'添加');
 case 'translate':return command('平移选区',triple('delta-','xyz',[0,0,0])+`<div class="mt">${check('cart','使用笛卡尔位移 (Å)')}</div>`,()=>['move',...numbers('delta-',3),checked('cart')?'-cart':''].join(' '));
 case 'sort':return form('排列原子',field('排序方式',select('sort-by',[['name','按名称'],['z','原子序数从大到小'],['u','Ueq 从大到小'],['occ','占位从大到小'],['part','PART'],['resi','残基编号'],['peak','峰高']],'name')),()=>'sort '+val('sort-by'));
 case 'occupancy':return command('设置占位',field('占位',number('occ-value',.5,'min="0" max="1"')),()=>'occu '+readN('occ-value'));
 case 'part':return command('无序分组',field('起始 PART',input('part-start',1,'number'))+field('等分组数',input('part-count',1,'number','min="1" max="100"'))+field('占位（可选）',number('part-occ','','min="0" max="1"'))+check('part-link','关联各组占位'),()=>['part',readN('part-start'),val('part-occ'),'-p='+readN('part-count'),checked('part-link')?'-lo':''].join(' '));
 case 'resi':return command('设置残基',field('残基编号',input('resi-n',1,'number'))+hint('输入 0 移除残基编号。'),()=>'resi '+readN('resi-n'));
 case 'split':return command('沿位移主轴拆分',field('两位置距离 (Å)',number('split-d',.4,'min="0.01" max="4.99"'))+field('位移参数处理',select('split-adp',[['none','分别精修'],['eadp','EADP'],['simu','SIMU'],['isor','ISOR']],'eadp'))+hint('建立 PART 1 和 2 并关联互补占位。'),()=>'split '+readN('split-d')+' -r='+val('split-adp'));
 case 'addins':return form('添加 SHELX 指令',stack('单条指令',input('ins-card','','text','placeholder="例如  WGHT 0.05 0" required autofocus')),()=>'addins '+line(val('ins-card')));
 case 'fvar':return form('自由变量',s.fvar.map((q,i)=>field('FVAR '+(i+1),number('var-'+i,q))).join(''),()=>s.fvar.map((q,i)=>q===readN('var-'+i)?'':'fvar set '+(i+1)+' '+readN('var-'+i)).filter(Boolean).join(' >> '));
 case 'packing':return form('晶胞堆积',columns(s.view.packing.bounds.map((x,i)=>stack('abc'[i>>1]+(i%2?' 最大值':' 最小值'),number('p-b'+i,x))))+`<div class="mt">${check('pack-c','补齐相邻片段',s.view.packing.complete)}</div>`,()=>'pack '+numbers('p-b',6).join(' ')+(checked('pack-c')?' -c':''));
 case 'orientation':return form('自定晶向',triple('uvw-','uvw',[0,0,1])+hint('按直接晶格方向 [uvw] 观察。'),()=>'matr '+numbers('uvw-',3).join(' '));
 case 'buried':{
   const ids=s.atoms.flatMap((a,i)=>a.el==='Q'?[]:[i]);
   const center=s.selection[0]??ids.find(i=>s.elements[s.atoms[i].el]?.metal)??ids[0];
   const opts=ids.map(i=>[i,s.keys[i]]);
   const parts=[...new Set(ids.map(i=>s.atoms[i].part).filter(Boolean))];
   const selector=(key,label,choices,v)=>stack(label,select('vb-'+key,choices,v,label));
   const opt=[['','自动'],...opts];
   return form('配位中心的埋藏体积',columns([selector('center','中心',opts,center),selector('z','z 轴原子',opt,s.selection[1]??''),selector('xz','xz 平面原子',opt,s.selection[2]??'')],3)
     +hint('以中心为原点，第二个原子指定 z 正向，第三个原子限定 xz 平面。')
     +columns([stack('球半径 (Å)',number('vb-radius',3.5,'min="0.5" max="12"')),stack('范德华半径倍数',number('vb-scale',1.17,'min="0.2" max="3"'))])
     +(parts.length?field('无序构象',select('vb-part',[['','自动'],...parts.map(p=>[p,'PART '+p])],'','无序构象')):'')
     +`<div class="actions mt">${check('vb-h','计入氢原子')}${check('vb-metals','计入其他金属')}</div>`
     +hint('纳入相交的周期副本，合并重叠体积。计算结果可展开查看原子明细。'),()=>{
       if(!ids.length)throw Error('请先打开结构');
       if(val('vb-xz')&&!val('vb-z'))throw Error('请先选择 z 轴方向');
       const picked=['center','z','xz'].map(k=>val('vb-'+k)).filter(v=>v!=='').map(Number);
       const labels=picked.length===s.selection.length&&picked.every((k,i)=>k===s.selection[i])?'':picked.map(k=>s.keys[k]).join(' ');
       if(!labels.match(/^[a-z0-9_ '.()-]*$/i))throw Error('可在工作区点选这些原子后直接输入 vbur');
       return `vbur ${labels} -r=${readN('vb-radius')} -scale=${readN('vb-scale')}${checked('vb-h')?' -h':''}${checked('vb-metals')?' -metals':''}${parts.length&&val('vb-part')?' -part='+val('vb-part'):''}`;
     },'计算','medium');
 }
 case 'supercell':return form('生成 P1 超胞',triple('super-','abc',[2,1,1],'min="1" max="20"')+hint('按三个方向的整数倍展开晶胞与位点。'),()=>'supercell '+numbers('super-',3).join(' '));
 case 'reindex':return form('重指标',sub('变换矩阵')+columns([1,0,0,0,1,0,0,0,1].map((x,i)=>number('reindex-'+i,x,`aria-label="第 ${1+Math.floor(i/3)} 行 第 ${1+i%3} 列"`)),3)+hint('按行输入 3 × 3 矩阵。同步更新晶胞、坐标、位移张量和反射指数。'),()=>'reindex '+numbers('reindex-',9).join(' '));
 case 'void-e':{
   const q=U.output?.project===s.project&&U.output?.revision===s.revision&&U.output?.payload?.kind==='void-electrons'?U.output.payload:null;
   const grid=['mask','difference','fcf'].includes(s.grid?.kind);
   const options=[['-diff','Fo − Fc',!s.reflections],['-fcf','Fo − Fc · FCF',!s.has_fcf],['-mask','试算掩膜',!s.reflections],['-grid','当前差值图或掩膜',!grid],['-ccp4-e','CCP4 · 已确认 e/Å³',s.grid?.kind!=='ccp4']];
   if(!options.some(o=>!o[2]))throw Error('请载入衍射数据、FCF 或电子密度网格');
   form('空隙电子积分',
     field('积分来源',select('ve-src',options,grid?'-grid':options.find(x=>!x[2])[0]))+
     `<div id="ve-params"><div id="ve-swept">${field('积分区域',select('ve-domain',[['center','探针中心可达'],['swept','探针扫过区域']],q?.support||'center'))}</div>${field('探针半径 (Å)',number('ve-radius',q?.probe??1.2,'min="0" max="5"'))}<div id="ve-spacing">${field('步长 (Å)',number('ve-step',q?.step||.25,'min=".08" max="2"'))}</div><div id="ve-shrinking">${field('回缩半径 (Å)',number('ve-shrink',q?.shrink!=null&&q.shrink!==q.probe?q.shrink:'','min="0" max="5" placeholder="默认等于探针半径"'))}</div></div>`+
     `<div id="ve-cycles">${field('迭代轮数',input('ve-n',q?.iterations?.length||10,'number','min="1" max="50"'))}</div>`+
     hint('差值图分别积分正负密度。试算掩膜会重建零频项，保留当前网格和 FAB。'),
     ()=>{
       const mode=val('ve-src');
       if(mode==='-grid'&&s.grid.kind==='mask')return 'voide -grid';
       const swept=mode==='-mask'||val('ve-domain')==='swept';
       const spacing=swept&&['-grid','-ccp4-e'].includes(mode)?'':' '+readN('ve-step');
       return `voide ${readN('ve-radius')}${spacing} ${mode}`+(mode==='-mask'?' '+readN('ve-n'):swept?' -swept':'')+
         (swept&&val('ve-shrink')!==''?' -shrink='+readN('ve-shrink'):'')
     },'积分');
   const refresh=()=>{
     const mode=val('ve-src'),mask=mode==='-mask',swept=mask||val('ve-domain')==='swept';
     el('#ve-cycles').hidden=!mask;el('#ve-params').hidden=mode==='-grid'&&s.grid?.kind==='mask';
     el('#ve-swept').hidden=mask;el('#ve-shrinking').hidden=!swept;
     el('#ve-spacing').hidden=swept&&['-grid','-ccp4-e'].includes(mode);
     for(const item of all('#ve-params input,#ve-cycles input'))item.disabled=!!item.closest('[hidden]')
   };
   el('#ve-domain').onchange=el('#ve-src').onchange=refresh;refresh();return
 }
 case 'voids':case 'mask':return form(k==='mask'?'溶剂掩膜':'晶胞空隙',field('探针半径 (Å)',number('void-probe',1.2,'min="0" max="5"'))+field('步长 (Å)',number('void-step',.25,'min=".08" max="2"'))+(k==='mask'?field('迭代步数',input('void-n',10,'number','min="1" max="50"')):''),()=>k+' '+readN('void-probe')+' '+readN('void-step')+' '+val('void-n'),'计算');
 case 'merge-hkl':return form('合并反射',field('权重与误差',select('merge-method',[['variance','方差倒数加权'],['shelx','SHELX 强度加权']],'variance','合并方式'))+check('friedel','合并 Friedel 对',false)+hint('SHELX 合并考虑组内离散程度，按 OMIT 条件调整极弱观测。原始反射保存在项目中。'),()=>'hklmerge -'+val('merge-method')+(checked('friedel')?' -f':''),'合并');
 case 'save-camera':return form('保存视角',field('名称',input('camera-name','view-'+(s.views.length+1),'text','autofocus required')),()=>'save view '+word('camera-name'));
 }
 throw Error('未识别的操作 '+k)
}


import {sectionMap} from './slice.js';
function about(){
 const a=U.application;
 openDialog('关于 Ariadne Studio',`<div class="flex"><img src="/mark.svg" width="60" height="60" alt=""><div><h2>Ariadne Studio ${esc(a.version)}</h2>${hint('单晶结构求解、精修与分析工作台')}</div></div><div class="section">${row('平台',esc(a.os+' · '+a.arch))}${row('本机 API',esc(a.api))}${row('计算扩展',esc(a.protocol))}${row('项目格式',esc(a.project))}</div>`+
 hint('内置示例来自 Olex2 的 Co110 单晶数据。界面使用 Three.js 和 Lucide。晶体学表格来自 Gemmi。')+
 `<details class="mt"><summary>接口方法</summary><p class="hint mono">${esc(a.methods.join(' · '))}</p></details>`,'',btn('help','快捷键','keyboard')+btn('settings','引擎与扩展','plug')+btn('close','完成','','primary'))
}
function help(){
 const keys=[[mod+' O','打开模型和配套文件'],[mod+' S / '+mod+' ⇧ S','保存到本机 / 下载完整项目'],['V / B / G / M','选择、框选、平移、测量'],['拖动 / 滚轮 / 右键','旋转、缩放、上下文菜单'],['Shift + 单击','增减选区'],['F / Home','聚焦所选位点 / 完整模型'],['H / Q / L / C','氢原子、Q 峰、标签、晶胞'],['F2 / F3','重命名、编辑结构文件'],['F4 / F5','精修、检查'],[mod+' Z / '+mod+' ⇧ Z','撤销 / 重做'],[mod+' /','打开或收起指令速查'],['输入时按 F1','查当前步骤的说明，Esc 返回输入'],[mod+' K / :','搜索命令 / 输入命令'],['Shift + F / Esc','专注视图 / 返回']];
 openDialog('操作帮助',`<div class="msg mb">拖入 CIF、RES 或 INS，可同时附加 HKL、FCF、FAB。用左栏进入求解和精修，计算完成后预览候选并采用。点击模型或底部元素图例编辑原子。</div>`+
 table(['输入','操作'],keys.map(([x,y])=>['<kbd>'+esc(x)+'</kbd>',esc(y)]),'left')+
 `<details class="mt"><summary>组合命令</summary>${hint('在视图区点“指令”可搜索说明、收藏指令或带入选区。输入时按 F1 查光标所在的指令，按 Esc 返回原稿。拖动标题移动速查窗，双击复位，图钉可保持打开。按 ↑ ↓ 浏览，Enter 带入示例，Shift + Enter 带入选区。命令栏中按 Tab 将中文或简写转为命令。用 >> 串联多步修改，一次撤销。')}<pre class="msg">固定 Co 的坐标
C12-C13=1.50±0.02
C12.U11=0.025
sel $N,O &gt;&gt; labels selection
pack 0 1 -c
map diff 0.22</pre></details>`,'medium',btn('about','关于','info')+btn('command-guide','指令速查','book-open','primary'))
}
export function changed(t){
 const solve=['algorithm','iterations','trials','seed','sg-candidates','expand-obs','phase-sg','keep','type-elements','adaptive','anisotropic','disorder','add-hydrogens'];
 const refine=['xyz','adp','occupancy','controls','merge-rule','hydrogens','weights','fractions','twin-law','fit-fractions','same-phase','acta','list-value','positive-adp','rotors','scan-rotors','rust-wght','scale-esd'];
 if(solve.includes(t.id)||refine.includes(t.id)){
    const key=solve.includes(t.id)?'solve-'+val('solver')+'-'+val('solve-method'):'refine-'+val('refiner');
    U.fields??={};U.fields[key]??={};U.fields[key][t.id]=t.type==='checkbox'?t.checked:t.value
 }
 if(t.id==='map-step')U.step=+t.value;
 if(t.id==='probe')U.probe=+t.value
}
export async function action(k,arg,node){
 const s=U.s,ev=U.events;
 switch(k){
 case 'submit':return U.confirm?.();
 case 'script-editor':return openScript();
 case 'sc-preview':case 'sc-apply':case 'sc-save':case 'sc-export':case 'sc-import':return U.scriptAction?.(k.slice(3));
 case 'open':case 'attach':case 'overlay':case 'update':closeDialog();return chooseFile(k);
 case 'importfrag':return fragmentDialog();
 case 'fragment-pose':return poseDialog();
 case 'mergefrag':return fragmentDialog(Number(arg));
 case 'command-guide':closeDialog();U.book.toggle();return;
 case 'block':{const {files:input,mode,b,options}=U.pendingBlocks;return loadGroup(input,mode,b[+arg].name,options)}
 case 'projects':return projects(node);
 case 'new':return cellEdit(true);
 case 'mask-edit':{
   const out=U.output,record=out?.payload?.components?.[+arg];
   if(!record||out.payload.kind!=='mask-info'||out.project!==s.project||out.revision!==s.revision)throw Error('请重新打开当前掩膜记录');
   return form('空隙 '+record.region+' · 客体归属',row('积分电子数',fmt(record.electrons,3)+' e')+
     field('客体',input('mask-note',record.content||'','text','autofocus maxlength="120" placeholder="例如 CH₃CN"'))+
     hint('留空可清除归属。记录会保存在完整 CIF、项目和报告里。'),()=>{
       const note=line(val('mask-note'));
       if(/[";$]/.test(note))throw Error('请去掉双引号、分号和 $');
       return `maskcontent ${record.region} "${note||'?'}"`
     },'保存')
 }
 case 'habit-edit':{
   const last=!el('#output').hidden&&el('#habit')&&U.output?.payload?.kind==='habit'?U.output.payload:null;
   const faces=last?.input||(s.metadata['crs.faces']?JSON.parse(s.metadata['crs.faces']):[]);
   const text=faces.map(([h,d])=>[...h,d].join(' ')).join('\n');
   const trans=last?.transmission;
   const units=last?.mm_per_unit||s.metadata['crs.mm']||'';
   const body=stack('每行一个晶面 · h k l 到中心的距离',`<textarea id="habit-input" class="mono" rows="6" spellcheck="false" placeholder="1 0 0 1&#10;-1 0 0 1&#10;0 1 0 1&#10;0 -1 0 1&#10;0 0 1 0.6&#10;0 0 -1 0.6" required>${esc(text)}</textarea>`)+
    hint('可粘贴带 FACE 前缀的 CRS 记录。晶面法向朝外，面距取正值。')+
    check('habit-sym','按点群展开等价面',last?.symmetry||false)+check('habit-keep','记入项目并用于 CRS 导出',false)+
    field('每单位合多少毫米',number('habit-unit',units,'min="0" placeholder="未指定"'))+
    `<details ${trans?'open':''}><summary>计算指定光路的透射率</summary>
     ${check('habit-ray','按体积积分',!!trans)}
     ${hint('指定每单位合多少毫米，例如输入距离为微米时填 0.001。在晶体笛卡尔坐标系中填写两个传播方向。')}
     ${stack('入射方向',triple('in-ray',['x','y','z'],trans?.incoming||[1,0,0]))}
     ${stack('出射方向',triple('out-ray',['x','y','z'],trans?.outgoing||[0,1,0]))}
     ${field('μ / mm⁻¹',number('habit-mu',trans?.mu??'','min="0" placeholder="按组成计算"'))}
    </details>`;
   form('晶形与晶面',body,()=>{
      const nums=val('habit-input').trim().split(/\r?\n/).map(a=>a.trim()).filter(Boolean).map(a=>{
        const r=a.replace(/^FACE\s+/i,'').split(/[\s,，]+/).map(Number);
        if(r.length!==4||!r.every(Number.isFinite)||!r.slice(0,3).every(Number.isInteger)||r[3]<=0)throw Error('请按 h k l 和正面距填写，每行一个晶面');
        return r.join(' ')
      });
      if(!nums.length)throw Error('请填写晶面指数与面距');
      let line='faces '+nums.join(' ');
      if(checked('habit-sym'))line+=' -sym';
      if(checked('habit-keep'))line+=' -save';
      if(val('habit-unit'))line+=' -mm='+readN('habit-unit');
      if(checked('habit-ray')){
        if(!val('habit-unit'))throw Error('计算透射率需填写每单位合多少毫米');
        line+=' -rays='+[...numbers('in-ray',3),...numbers('out-ray',3)].join(',');
        if(val('habit-mu'))line+=' -mu='+readN('habit-mu')
      }
      return line
   },'绘制晶形','medium','box');
   return
 }
 case 'cell-edit':return cellEdit(false);
 case 'metadata':return metadata();
 case 'publication':return publication();
 case 'pub-check':return savePublication(false);
 case 'pub-download':return savePublication(true);
 case 'pub-source':{const r=U.pub.review.sources[+arg];return fetchFile('cifextract',safeBase()+'-source.zip',{source:r.file,block:r.name})}
 case 'pub-add':{const t=U.pub.review.tables[+arg];const list=el('#pub-loop-'+arg);list.insertAdjacentHTML('beforeend',publicationRow(+arg,t.fields,t.fields.map(()=>'')));return}
 case 'pub-delete':return node.closest('.pub-form-row')?.remove();
 case 'switch':case 'example':case 'restore':{
    await ev.syncCamera();const id=k==='switch'?s.projects[+arg].project:k==='restore'?U.snapshots[+arg].id:undefined;
    await ev.mutate(k,{id},{refit:true});closeDialog();return
 }
 case 'save':{
   const o=await snapshot(s.file);closeDialog();return toast('已保存 '+o.label+' · v'+o.revision+'　可在本机存档中恢复')
 }
 case 'save-named':return form('命名版本',field('名称',input('snap-name',safeBase()+' v'+s.revision,'text','autofocus required')),async()=>{await snapshot(val('snap-name'));await snapshots()},'保存');
 case 'save-as':await ev.syncCamera();await fetchFile('ariadne',safeBase()+'.ariadne');closeDialog();return;
 case 'snapshots':return snapshots();
 case 'download-snapshot':{const x=U.snapshots[+arg];return fetchFile('snapshot',x.name.replace(/\.[^.]+$/,'')+'-v'+x.revision+'.ariadne',{id:x.id})}
 case 'close-project':return form('关闭 '+s.file,check('snap-first','关闭前保存到本机存档',true),async()=>{if(checked('snap-first'))await snapshot(s.file);await ev.mutate('close',{id:s.project},{refit:true})},'关闭');
 case 'quit':return form('退出工作台',hint('当前打开 '+s.projects.length+' 个项目。退出时结束本地服务。')+check('snap-first','先保存所有项目到本机存档',true),async()=>{
   if(checked('snap-first')){
     for(const p of s.projects){if(U.s.project!==p.project)await ev.mutate('switch',{id:p.project});await snapshot(p.name)}
   }
   await api('shutdown');document.body.innerHTML='<div class="empty"><h2>工作台已退出</h2><p>可以关闭窗口。</p></div>';window.close()
 },'退出');
 case 'originals':return projectFiles();
 case 'file-item':return fileItem(arg);
 case 'parameter-csv':{
    const d=U.parameterReport;
    if(!d)return;
    const headers=['位点','Δr (Å)','x0','y0','z0','x1','y1','z1','Δx','Δy','Δz','Δ占位','ΔUeq (Å²)','‖ΔU‖ (Å²)','热运动模型'];
    const data=d.rows.map(r=>[r.label,r.distance,...r.before,...r.after,...r.after.map((v,i)=>v-r.before[i]),r.docc,r.du,r.tensor_change,r.anisotropic?'Uani':'Uiso']);
    return download(csv([headers,...data]),safeBase()+'-parameter-changes.csv','text/csv')
 }
 case 'original':return fetchFile('original',s.originals[+arg],{name:s.originals[+arg]});
 case 'restore-original':return reload();
 case 'palette':return palette();
 case 'insert':{const q=el('#command');closeDialog();q.value=exampleFor(U.suggestions[+arg]);q.focus();q.select();return}
 case 'editor':return editor(arg||'res');
 case 'download-editor':return download(val('editor'),safeBase()+'.'+val('editor-mode'),'text/plain');
 case 'site-table':return siteTable();
 case 'site-choose':closeDialog();return ev.pick(U.matchedSites);
 case 'site-apply':return siteApply();
 case 'styles':return at(node,menu(styles.map(([id,label])=>['cmd:style '+id,label,s.view.style===id?'check':'component',s.view.style===id])));
 case 'orientation-menu':return at(node,menu(['a','b','c'].map(x=>['cmd:matr '+x,'沿 '+x+' 轴','axis-3d']).concat(U.preview?[]:[['orientation','自定方向','compass'],['cmd:direction','当前方向','crosshair'],['save-camera','保存视角','save']])));
 case 'rest':return rest(arg);
 case 'rotate-adp':return rotationEditor(form,+arg);
 case 'reference':return reference();
 case 'refine-now':return ev.actOn('run:refine');
 case 'filter-ref':{
    const hkl=[0,1,2].map(i=>val('rf-'+i)===''?null:readN('rf-'+i));if(hkl.some(x=>x!=null&&!Number.isInteger(x)))throw Error('指数应为整数');
    const mode=val('rf-orbit');
    if(mode!=='exact'&&hkl.includes(null))throw Error('搜索等价反射需填完整的 h k l');
    const {merge_only,merge_friedel,shell}=U.refFilter;
    return reflections({hkl,filter:val('rf-choice'),equivalent:mode!=='exact',friedel:mode==='friedel',merge_only,merge_friedel,shell})
 }
 case 'page-ref':return reflections({...U.refFilter,start:Math.max(0,+arg)});
 case 'reset-ref':return reflections({});
 case 'edit-ref':return editRef(U.refPage.rows[+arg]);
 case 'slice':return sectionMap();
 case 'slice-png':case 'slice-csv':return U.saveSlice(k.slice(-3));
 case 'about':return about();
 case 'help':return help();
 default:return edits(k)
 }
}


export async function exceptions(job,i){
 const g=job.details.groups[i],title='消光例外 · '+g.group;
 const {payload:d}=await api('query',{project:job.project,revision:job.revision,line:'absences '+g.group});
 const single=d.violations.filter(r=>r.multiplicity===1).length;
 const header=`<div class="between"><strong>${num(d.tested)} 组消光反射</strong><span>${num(d.violations.length)} 组超 3σ · ${num(single)} 组仅测一次</span></div>`;
 const body=d.violations.slice(0,200).map((r,i)=>{
   const label=`<span class="mono">${esc(r.hkl.join('　'))}</span>`;
   return `<details ${i===0?'open':''}><summary>${label}　${fmt(r.z,2)}σ　·　${num(r.multiplicity)} 次　·　${fmt(r.d,4)} Å</summary>
    ${hint('消光操作  '+r.op.slice(0,5).join('   '))}
    ${table(['原始行','批次','h k l','I','σ','I/σ'],r.observations.map(q=>[num(q.row),num(q.batch),esc(q.hkl.join(' ')),fmt(q.i,4),fmt(q.sigma,4),fmt(q.z,2)]))}
    </details>`
 }).join('');
 openDialog(title,header+hint('按合并后的显著性排序，展开可见每次测量。'+(d.violations.length>200?'当前显示前 200 组。':''))+body,'medium',
    btn('job:'+job.id,'返回候选','arrow-left')+btn('exception-file','所有例外','download','primary'));
 U.exceptionReport=d
}


export function chemistry(){
 const f=U.s.formula.replace(/\s+/g,'');
 const body=field('主体化学式',input('chem-formula',f,'text','autofocus placeholder="Fe2(SO4)3·9H2O"'),'stack')
 +hint('支持括号、分数和结晶水。计算天然同位素峰时，请使用原子数为整数的分子式。')
 +'<div class="section">'+sub('拟合溶剂含量')
 +field('候选溶剂',input('chem-solvents','H2O C2H6O C3H7NO','text','placeholder="以空格分隔"'))
 +'<div class="grid3 mt">'+['C','H','N'].map(k=>field(k+' 质量分数 (%)',input('chem-'+k,'','number','min="0" max="100" step="any" placeholder="未测"'),'stack')).join('')+'</div>'
 +field('其他元素',input('chem-rest','','text','placeholder="如 S:11.34 Co:10.42"'))+'</div>';
 openDialog('元素分析与质谱',body,'medium',btn('chem:fitchn','拟合溶剂')+'<span class="stretch"></span>'+btn('chem:calcchn','元素分析')+btn('chem:calcmass','同位素峰','chart-spline','primary'));
}
export function chemLine(action){
 const formula=val('chem-formula').replace(/\s+/g,'');
 const valid=/^[a-zA-Z0-9.·⋅*+₀-₉()[\]{}\/]+$/;
 if(!valid.test(formula))throw Error('请输入完整的主体化学式');
 if(action!=='fitchn')return action+' "'+formula+'"';
 const solvents=val('chem-solvents').trim().split(/\s+/);
 const obs=['C','H','N'].filter(k=>val('chem-'+k)!=='').map(k=>k+':'+readN('chem-'+k));
 if(val('chem-rest').trim())obs.push(...val('chem-rest').trim().split(/\s+/));
 if(!solvents.every(s=>valid.test(s)))throw Error('请用空格分隔各个溶剂的分子式');
 if(!obs.length||!obs.every(x=>/^[A-Z][a-z]?:[\d.]+%?$/.test(x)))throw Error('请填写实测的质量百分比');
 return [action,formula,...solvents,...obs].join(' ')
}

function poseDialog(){
 if(!U.s.selection.length)throw Error('请先选择要移动的片段');
 const split=U.s.view.mode.split(/\s+/).find(x=>x==='-s'||x.startsWith('-s='));
 const fraction=Number(split?.split('=')[1]||0.5);
 form('定位片段',selection()+sub('平移 (Å)')+triple('fit-t-','XYZ',[0,0,0])+
  sub('旋转向量 (°)')+triple('fit-r-','XYZ',[0,0,0])+
  hint('绕片段形心旋转。向量方向为转轴，长度为转角。例如 0, 0, 90 表示绕 Z 轴转 90°。')+
  check('fit-create','复制为互补占位的两个取向',!!split)+
  `<div id="fit-ratios">${field('原取向比例',number('fit-original',fraction,'min="0.00001" max="0.99999" required'))}
    <div class="hint" aria-live="polite" id="fit-distribution"></div></div>`,
  ()=>['fitmove',...numbers('fit-t-',3),...numbers('fit-r-',3),checked('fit-create')?'-s='+readN('fit-original'):''].join(' '),'应用','medium','move-3d');
 function refresh(){
   const on=checked('fit-create'),f=Number(val('fit-original'));
   el('#fit-ratios').hidden=!on;
   el('#fit-original').disabled=!on;
   const values=new Set((U.s.fit_sites||U.s.selection).map(i=>U.s.atoms[i].occ));
   const occ=[...values][0];
   el('#fit-distribution').textContent=f>0&&f<1?
     (values.size===1?`占位率　原取向 ${fmt(occ*f,4)}　新取向 ${fmt(occ*(1-f),4)}`:`每个位点的原占位分为 ${pct(f)} 和 ${pct(1-f)}`)+
      `　共用 FVAR ${U.s.fvar.length+1}`:'请输入大于 0 且小于 1 的数值。'
 }
 el('#fit-create').onchange=refresh;el('#fit-original').oninput=refresh;refresh()
}
export function pasteFragment(opts){
 form('粘贴结构片段',stack('SHELX · FRAG / FEND 或 XYZ',`<textarea id="frag-text" rows="10" class="mono" placeholder="FRAG 1 1 1 1 90 90 90&#10;C1 1 0 0 0&#10;…&#10;FEND" spellcheck="false" required autofocus></textarea>`),
  async()=>{
   const text=val('frag-text').trim();
   await loadGroup([new File([text],/^FRAG\b/i.test(text)?'paste.frag':'paste.xyz')],'importfrag',null,opts)
  },'导入片段','medium','plus')
}
function fragmentDialog(index){
 const merge=index>0,source=merge?U.s.view.overlays[index-1]:null;
 const at=merge?'保持当前叠合位置':U.s.selection.length?'所选位点的形心':'晶胞中心';
 const methods=[['auto',at],['target','指定分数坐标']];
 if(!merge)methods.push(['original','使用原笛卡尔坐标']);
 const body=(source?`<div class="msg mb">${esc(source.name)}</div>`:
   field('来源',select('frag-input',[['file','本地结构文件'],['text','粘贴 FRAG 或 XYZ']],'file')))+
   field('放置位置',select('frag-origin',methods,'auto'))+
   `<div id="frag-point" hidden>${triple('frag-at-','xyz',[0.5,0.5,0.5])}</div>`+
   field('内部几何',select('frag-geometry',[['','保留输入几何'],['-d','限制 1,2 和 1,3 距离'],['-a=6','刚体 · AFIX 6'],['-a=9','可缩放刚体 · AFIX 9']]))+
   columns([stack('PART',input('frag-part','','number','step="1" placeholder="新组"')),
     stack('占位率',number('frag-occ','','min="0.0001" max="1" placeholder="原值"')),
     stack('残基号',input('frag-res','','number','step="1" placeholder="无"'))],3)+
   check('frag-invert','反演片段',false)+
   (U.s.selection.length&&U.s.selection.every(i=>U.s.atoms[i].el==='Q')?check('frag-replace','移除选中的 Q 峰',false):'')+
   hint('导入后拖动选区平移，按 Shift 拖动旋转。按 Esc 退出定位，撤销可恢复前一状态。');
 form(merge?'并入叠合片段':'导入片段',body,()=>{
    const opts=[val('frag-geometry')].filter(Boolean);
    for(const [k,f]of [['part','-p='],['occ','-o='],['res','-r=']])if(val('frag-'+k)!=='')opts.push(f+readN('frag-'+k));
    if(checked('frag-invert'))opts.push('-i');
    if(checked('frag-replace'))opts.push('-replace');
    if(val('frag-origin')==='target')opts.push('-at='+numbers('frag-at-',3).join(','));
    if(val('frag-origin')==='original')opts.push('-keep');
    if(merge)return ['mergefrag',index,...opts].join(' ');
    if(val('frag-input')==='text'){pasteFragment(opts);return}
    chooseFile('importfrag',opts)
 },merge?'并入结构':'继续','medium','arrow-right');
 el('#frag-origin').onchange=()=>{el('#frag-point').hidden=val('frag-origin')!=='target'}
}

// CIF review and source extraction are separate so edits stay reversible.
const publicationRow=(index,fields,values)=>`<div class="pub-form-row">${values.map((v,j)=>`<label>${esc(fields[j].replace(/^(audit_author|publ_author|citation)_/,''))}<textarea rows="2" aria-label="_${esc(fields[j])}">${esc(v==='?'?'':v)}</textarea></label>`).join('')}${iconButton('pub-delete','删除这一行','trash-2')}</div>`;
export async function publication(review){
 const r=review||await api('publication',guard());
 U.pub={review:r,document:guard()};
 const d=r.reflections;
 const badge=(label,active)=>`<span class="badge ${active?'ok':''}">${esc(label)} ${active?icon('check',13):'—'}</span>`;
 const header=`<div class="actions">${badge('RES',r.res)}${badge('HKL',r.hkl)}${badge('FAB',r.fab)}${badge('FCF',r.fcf)}
 <span class="stretch"></span><span class="subtle">${d?num(d.used)+' 条反射 · '+(d.format===5?'HKLF 5':d.possible_pairs?'Laue '+pct(d.laue_completeness)+' · 点群 '+pct(d.point_completeness):'完整度 '+pct(d.laue_completeness)):'暂无反射表'}</span></div>`;
 const alert=r.alerts.length?`<details class="msg warn mt" ${r.alerts.length<=3?'open':''}><summary>${r.alerts.length} 项待核对</summary>${r.alerts.map(a=>`<p><b>${esc(a.code)}</b>　${esc(a.message)}</p>`).join('')}</details>`:'';
 const filled=r.fields.filter(f=>f.value).length;
 const editor=`<div class="section">${sub('实验与精修',`<small>已填 ${filled} / ${r.fields.length}</small>`)}
 <div class="pub-grid">${r.fields.map((f,i)=>stack(f.name,f.key==='refine_special_details'?`<textarea id="pub-field-${i}" rows="3" title="_${esc(f.key)}" ${f.loop?'readonly':''}>${esc(f.value)}</textarea>`:
 input('pub-field-'+i,f.value,'text',`title="_${esc(f.key)}" ${f.loop?'readonly':''}`))).join('')}</div></div>`;
 const tables=r.tables.map((t,i)=>`<details class="section"><summary>${esc(t.fields[0].startsWith('audit_author')?'作者与机构':'_'+t.fields[0])} · ${t.rows.length} 行</summary>
 <div id="pub-loop-${i}">${t.rows.map(q=>publicationRow(i,t.fields,q)).join('')}</div>${btn('pub-add:'+i,'添加一行','plus','sm mt')}</details>`).join('');
 const sources=`<div class="section">${sub('原始 CIF',btn('attach','附加文件','plus','sm'))}${r.sources.length?table(['文件','数据块','内嵌附件',''],r.sources.map((q,i)=>[
   esc(q.file),esc(q.name),q.attachments.map(a=>`<span title="${num(a.bytes)} B" class="badge ${a.matches===true?'ok':a.matches===false?'error':''}">${esc(a.kind.toUpperCase())} ${a.matches===true?'✓':a.matches===false?'!':''}</span>`).join(' ')||'—',
   btn('pub-source:'+i,'提取','download','sm')]),'left'):hint('可附加 CIF 文件，补入实验信息，并提取其中的原始精修记录。')}</div>`;
 openDialog('CIF 归档检查 · '+r.file,header+alert+editor+tables+sources,'large',btn('close','关闭')+btn('pub-check','保存并复核','check')+btn('pub-download','导出投稿包','package','primary'));
}
async function savePublication(getFile){
 const {review:r,document:doc}=U.pub;
 if(doc.project!==U.s.project||r.revision!==U.s.revision)throw Error('模型版本已更新，请重新打开归档检查');
 const changes={};
 for(const [i,f] of r.fields.entries()){
   const t=val('pub-field-'+i).trim();
   if(!f.loop&&t!==f.value)changes[f.key]=t||null
 }
 const tables=r.tables.map((t,i)=>({fields:t.fields,rows:all('#pub-loop-'+i+' .pub-form-row').map(q=>all('textarea',q).map(a=>a.value.trim()||'?'))})).filter(t=>t.rows.length);
 if(Object.keys(changes).length||JSON.stringify(tables)!==JSON.stringify(r.tables)){
   await U.events.mutate('metadata',{fields:changes,tables});
 }
 if(getFile){await fetchFile('deposit',safeBase()+'-deposit.zip');closeDialog()}
 else await publication()
}
export function har(){
 const s=U.s,entry=U.engines.find(e=>e.id==='nosphera2');
 const files=s.originals.filter(x=>/\.(wfn|wfx|gbw|fchk|molden)$/i.test(x));
 if(s.probe!=='xray'||s.custom_sfac)throw Error('请载入标准 X 射线结构');
 if(!entry?.available){
    openDialog('Hirshfeld 原子精修',hint('在引擎设置中指定 paths.nosphera2，或通过 NOSPHERA2 提供程序路径。已有散射表可直接拖入当前结构。')+
       `<div class="actions mt">${btn('settings','引擎与扩展','plug')}${btn('attach','载入 TSC / TSCB','file-up')}</div>`);
    return
 }
 if(!s.reflections||!s.atoms.some(q=>q.el!=='Q'))throw Error('请载入完整分子与配套反射数据');
 const integral=(id,v,min,max)=>input(id,v,'number',`step="1" min="${min}" max="${max}" required`);
 const source=entry.pyscf?'pyscf':files.length?'wavefunction':'iam';
 const joint=s.reflections.format===5;
 const modes=[['pyscf','PySCF · 迭代更新波函数'+(!entry.pyscf?'（未配置）':''),!entry.pyscf],['wavefunction','外部波函数 · 固定散射表'],['iam','Slater 独立原子模型']];
 const formbody=`<div class="section">${sub('原子散射',btn('attach','附加波函数或散射表','file-up','text'))}
   ${field('来源',select('har-mode',modes,source,'波函数来源'))}
   <div id="har-scf" class="mt">
   ${columns([stack('方法',select('har-method',['HF','PBE','PBE0','B3LYP','BLYP','M06-2X','B97','WB97X-D'],'HF','波函数方法')),stack('基组',select('har-basis',['def2-svp','def2-tzvp','def2-tzvpp','def2-qzvp','cc-pvdz','cc-pvtz','aug-cc-pvdz','6-31g*','6-31g**','sto-3g'],'def2-svp','基组'))])}
   ${columns([stack('分子电荷',integral('har-charge',0,-120,120)),stack('自旋多重度',integral('har-spin',1,1,120)),stack('波函数轮数',integral('har-rounds',4,1,30))],3)}
   ${hint('按对称性补全跨晶胞的独立分子。每轮更新波函数和散射表，随后进行一组最小二乘精修。请核对分子电荷与自旋。')}</div>
   <div id="har-wfn" class="mt">${files.length?field('波函数',select('har-file',files,files[0],'波函数文件')):hint('先附加 .wfn、.wfx、.molden、.gbw 或 .fchk 文件。波函数的原子位置应与模型一致。')}</div>
   <div id="har-iam">${hint('用 NoSpherA2 生成基于 Slater 轨道的球形散射表。')}</div>
   </div>
   <div class="section">${sub('最小二乘精修')}
   ${columns([stack('氢原子',select('har-h',[['free','独立精修'],['fixed','保持固定'],['riding','随母原子']],source==='iam'?'riding':'free','氢原子参数')),stack('每轮迭代次数',integral('har-cycles',8,0,100))])}
   ${columns([stack('积分精度',select('har-accuracy',[0,1,2,3,4],2,'积分精度')),stack('计算线程',integral('har-threads',4,1,128))])}
   ${joint?check('har-same','确认各衍射畴来自同一物相'):''}
   ${hint('迭代次数设为 0 可在当前模型上生成散射表。采用结果后，可在工作台用 Rust 继续精修。')}</div>
   <details><summary>计算用坐标与高级选项</summary>
   ${columns([stack('分辨率 (Å)',number('har-dmin','','min="0.12" placeholder="按反射自动计算"')),stack('停止阈值 (Å)',number('har-threshold','0.001','min="0.000001" max="0.1" required'))])}
   ${columns([stack('PySCF 内存 (MB)',integral('har-memory',2048,256,131072)),stack('DFT 网格',integral('har-grid',2,0,6))])}
   <div class="actions mt">${btn('export:har-cif','输入 CIF','download','sm')}${btn('export:cluster-xyz','12 Å 晶体簇 XYZ','download','sm')}</div>
   </details>`;
 form('Hirshfeld 原子精修',formbody,()=>{
    const options={mode:val('har-mode'),hydrogens:val('har-h'),cycles:readN('har-cycles'),threads:readN('har-threads'),accuracy:readN('har-accuracy')};
    if(joint&&!(options.same_phase=checked('har-same')))throw Error('请确认各畴来自同一物相');
    if(val('har-dmin'))options.d_min=readN('har-dmin');
    if(options.mode==='wavefunction'){
      options.file=val('har-file');if(!options.file)throw Error('请先附加波函数文件')
    }
    if(options.mode==='pyscf')Object.assign(options,{method:val('har-method'),basis:val('har-basis'),charge:readN('har-charge'),multiplicity:readN('har-spin'),rounds:readN('har-rounds'),threshold:readN('har-threshold'),grid:readN('har-grid'),memory_mb:readN('har-memory')});
    return startJob({engine:'nosphera2',action:'har',options})
 },'开始计算','medium','play');
 const update=()=>{
   const m=val('har-mode');
   for(const [name,id]of [['pyscf','har-scf'],['wavefunction','har-wfn'],['iam','har-iam']]){
      el('#'+id).hidden=m!==name;
      for(const f of all('input,select',el('#'+id)))f.disabled=m!==name
   }
   el('#har-h').value=m==='iam'?'riding':'free';
   el('#dialog-foot [data-do="submit"]').disabled=m==='wavefunction'&&!files.length
 };
 el('#har-mode').onchange=update;update()
}

// Use stable numeric indices in the button actions. File names are user data
// and go to the structured API unchanged, never through the macro parser.
let fileList;
const bytesLabel=n=>n>=1048576?fmt(n/1048576,2)+' MiB':n>=1024?fmt(n/1024,1)+' KiB':num(n)+' B';
const fileDate=e=>e.modified!=null?date(e.modified*1000):'';
const canConvert=e=>/\.(?:res|ins|shelx|m?cif|mmcif|p4p|crs|pdb|mol2?|sdf|xyz|json|mtz|sca|fcf)$/i.test(e.name);

export function projectFiles(data=U.s.project_files){
 const {entries,cwd}=data;
 fileList={entries,cwd,...guard()};
 const info=data.extracted?hint('data_'+data.extracted.block+' · '+num(data.extracted.observations)+' 条反射。'+(data.extracted.notes||[]).join('。')):'';
 const controls=info+`<div class="file-toolbar">${input('files-query','','search','placeholder="筛选名称或格式" aria-label="筛选名称或格式"')}${btn('file-item:mkdir','新建文件夹','folder-plus','sm')}${btn('file-item:convert','从当前模型生成','plus','sm primary')}</div>`;
 const trail=`<div class="file-cwd">${icon('folder-open',15)}<span>工作目录</span><strong>${esc(cwd)}</strong>${cwd!=='/'?btn('file-item:root','回到根目录','','text'):''}${data!==U.s.project_files?btn('originals','查看全部','','text'):''}</div>`;
 openDialog('项目文件',controls+trail+'<div id="files-index"></div>','medium',
    btn('save-as','保存项目','download')+(U.s.originals.length?btn('restore-original','用原始文件打开副本','rotate-ccw'):''));
 const render=()=>{
    const q=val('files-query').toLowerCase().trim();
    const list=entries.map((entry,i)=>({...entry,i})).filter(e=>e.path.toLowerCase().includes(q));
    const block=(kind,title)=>{
       const a=list.filter(e=>e.kind===kind);
       return a.length?`<section class="section">${sub(title,`<span class="badge">${a.length} 项</span>`)}${a.map(e=>{
        const folder=kind==='folder';
        const subtitle=folder?'切换到此目录':bytesLabel(e.bytes)+(e.modified!=null?'  ·  '+fileDate(e):'');
        const label=folder?'切换到 ':'下载 ';
        return `<div class="work-file"><button class="file-entry" data-do="file-item:${folder?'chdir':'download'}:${e.i}" aria-label="${esc(label+e.path)}" title="${esc(label+e.path)}">${icon(folder?'folder':'file',18)}<span><b>${esc(e.path.slice(1))}</b><small>${esc(subtitle)}</small></span>${icon(folder?'chevron-right':'download',15)}</button>${!folder?iconButton('file-item:options:'+e.i,'更多操作 '+e.name,'ellipsis'):''}</div>`
       }).join('')}</section>`:''
    };
    el('#files-index').innerHTML=block('generated','生成文件')+block('original','原始文件 · 只读')+block('folder','文件夹')||empty('没有匹配的文件')
 };
 el('#files-query').oninput=render;render()
}

async function fileItem(arg){
 if(!fileList||fileList.project!==U.s.project||fileList.revision!==U.s.revision)return projectFiles();
 const [op,i]=arg.split(':'),item=fileList.entries[Number(i)],cwd=fileList.cwd;
 const target=name=>cwd==='/'?'/'+name:cwd+'/'+name;
 const run=async(action,source,dest)=>{
   if(fileList.project!==U.s.project||fileList.revision!==U.s.revision)throw Error('文件列表已经改变，请重新打开项目文件');
   await U.events.mutate('manage-file',{action,source,target:dest},{refit:['open','overlay','importfrag'].includes(action)});
   if(['open','overlay','attach','importfrag'].includes(action))closeDialog();
   else projectFiles()
 };
 if(op==='root')return run('chdir','/');
 if(op==='mkdir')return form('新建文件夹',field('项目路径',input('new-file',target(''),'text','autofocus required')),()=>run(op,val('new-file')),'创建');
 if(op==='download')return fetchFile('project-file',item.name,{source:item.path});
 if(op==='script')return openScript(item);
 if(op==='update'){
    const key=guard();
    if(/\.(?:m?cif|mmcif)$/i.test(item.name)){
       const bytes=await binary('project-file',{source:item.path});
       return files([new File([bytes],item.name)],'update')
    }
    return previewProjectUpdate(item.path,key,[])
 }
 if(op==='options'){
    const actions=[['download','下载','download'],['copy','创建工作副本','copy']];
    if(/\.(?:res|ins|m?cif|mmcif|json|ariadne|arx)$/i.test(item.name))actions.push(['update','导入精修参数','refresh-cw']);
    if(/\.(?:oxm|mac|ascr|olx|txt)$/i.test(item.name))actions.push(['script','在脚本编辑器中打开','terminal']);
    if(canConvert(item))actions.push(['convert','转换格式','file-code-2'],['open','作为新项目打开','folder-open'],['overlay','与当前结构叠合','layers']);
    if(/\.(?:hkl[45]?|fcf|fab|ccp4|map|mrc|[mt]?cif|mmcif|tsc[b]?|ata|p4p|crs|mtz|lst|csv|sca)$/i.test(item.name))actions.push(['attach','附加到当前结构','file-up']);
    if(item.kind==='generated')actions.push(['rename','重命名或移动','pencil'],['delete','移到撤销历史','trash-2']);
    return openDialog(item.name,hint(item.path+'  ·  '+bytesLabel(item.bytes))+actions.map(([key,label,ic])=>tile(`file-item:${key}:${i}`,ic,label)).join(''),'',btn('originals','返回项目文件','arrow-left'))
 }
 if(op==='convert'||op==='copy'||op==='rename'){
    const from=item?.path||'@',convert=op==='convert';
    const base=item?item.name.replace(/\.[^.]*$/,''):safeBase();
    const ext=item?.name.split('.').at(-1).toLowerCase();
    const suggested=convert?target(base+'-v'+U.s.revision+(ext==='cif'?'.res':'.cif')):op==='copy'?target('copy-'+item.name):item.path;
    const msg=convert?'扩展名决定输出格式。可用 .cif、.res、.ins、.pdb、.mmcif、.xyz 等。':'可在文件名前填写已有目录。';
    return form(convert?'生成结构文件':op==='copy'?'创建工作副本':'重命名或移动',row('来源',esc(from==='@'?U.s.file+' · 当前模型':from))+field('项目内的文件名',input('new-file',suggested,'text','autofocus required'))+hint(msg),()=>run(op,from,val('new-file')),'保存到项目')
 }
 return run(op,item.path)
}

async function previewProjectUpdate(path,key,options){
 const report=await api('manage-file',{...key,action:'update-preview',source:path,options});
 return parameterUpdate(report,{path,key,options})
}

function updateMetrics(d){
 const after=d.evaluation;
 if(!after)return !d.xyz_only&&haveResult(d.reported)?hint('输入文件记录了精修结果。附加当前反射后可重新计算。'):'';
 const before=d.recorded;
 const cols=[['R1','r1'],['wR2','wr2'],['GoF','gof'],['Rint','r_int'],['Rσ','r_sigma'],['Max peak','peak'],['Min hole','hole'],['RMS','residual_rms']];
 const values=(label,m)=>[label,...cols.map(([,key],i)=>{
    const v=key==='peak'?m.residual?.[1]:key==='hole'?m.residual?.[0]:m[key];
    return (key==='peak'&&v>0?'+':'')+fmt(v,i>=5||i===2?3:4)
 })];
 const rows=[
    ...(before&&haveResult(before)?[values('原记录',before)]:[]),
    ...(d.baseline?[values('当前重算',d.baseline)]:[]),values('导入后',after)
 ];
 const note=(d.baseline?'前后两版按相同反射和网格重算。':'按当前反射重算。')+(d.global.includes('WGHT')?'导入后使用文件中的新权重。':'')+'差值密度单位为 '+d.unit+'。';
 return '<div class="up-fit">'+table(['',...cols.map(c=>c[0])],rows,'q-shell up-landscape')+
    table(['指标',...rows.map(a=>a[0])],cols.map(([key],i)=>[key,...rows.map(a=>a[i+1])]),'q-shell up-portrait')+
    hint(note)+'</div>'
}

export function parameterUpdate(d,source){
 const f=(n,x=4)=>Number.isFinite(n)?(n>0?'+':'')+fmt(n,x):'—';
 const title=source?'核对精修参数 · '+d.name:'参数变化 · '+d.name;
 const before=`<div class="dv-stats"><div><strong>${num(d.count)} 个位点</strong><small>${d.xyz_only?'仅坐标':'坐标、占位与位移'}</small></div>
 <span>数值变化<b>${num(d.changed)}</b></span><span>RMSD / Å<b>${fmt(d.rms,5)}</b></span>
 <span>最大位移 / Å<b>${fmt(d.maximum,5)}</b></span>
 <span>Q 峰<b>${num(d.old_peaks)} → ${num(d.new_peaks)}</b></span></div>`;
 const newValues=d.rows.length?table(['位点','Δr / Å','Δx','Δy','Δz','Δ占位','ΔUeq / Å²','‖ΔU‖ / Å²'],
    d.rows.slice(0,300).map(r=>[esc(r.label),fmt(r.distance,5),...r.after.map((v,i)=>f(v-r.before[i],6)),
        f(r.docc,5),f(r.du,6),fmt(r.tensor_change,6)]),'q-shell dv-table'):hint('坐标、占位和位移参数一致。');
 const changed=d.global.length?row('全局参数变化',d.global.map(esc).join('　')):'';
 const summary=changed+(d.transitions?row('热运动模型变化',num(d.transitions)):'')+
    (d.covariance?hint('已按当前位点顺序关联坐标协方差。'):'')+
    hint('Δx、Δy、Δz 为分数坐标的变化量。Δr 为笛卡尔位移，‖ΔU‖ 为笛卡尔位移张量之差的 Frobenius 范数。');
 const tools='<div class="up-toolbar">'+(source?check('update-only','只更新坐标',d.xyz_only):'')+
    (d.rows.length?btn('parameter-csv','导出位移 CSV','download','text sm'):'')+'</div>';
 U.parameterReport=d;
 const body=before+updateMetrics(d)+(d.notes||[]).map(hint).join('')+tools+
    '<div class="up-values">'+newValues+(d.rows.length>300?hint('按位移从大到小列出前 300 个变化位点。'):'')+'</div>'+
    '<details class="up-details"><summary>参数说明'+(d.covariance?' · 含坐标协方差':'')+(d.global.length?' · '+d.global.map(esc).join('、'):'')+'</summary>'+
    hint('已核对晶胞、对称操作、位点名与元素。保留本项目的反射、限制和测量记录。')+summary+'</details>';
 if(!source)return openDialog(title,body,'large dv-dialog',btn('close','完成','','primary'));
 const {files,block,options,key,path}=source;
 const verify=()=>{
   if(U.s.project!==key.project||U.s.revision!==key.revision)throw Error('项目已改变，请重新选择参数文件')
 };
 form(title,body,async()=>{
    verify();
    const q=path?await rpc('manage-file',{...key,action:'update',source:path,options}):await upload(files,'update',block,options);
    U.events.consume(q);toast(q.result.message+'。可撤销。');
 },'采用参数','large dv-dialog','check');
 el('#update-only').onchange=e=>{
    const request=e.target.checked?['-xyz']:[];
    const submit=el('#dialog-foot [data-do="submit"]');
    const box=e.target;box.disabled=submit.disabled=true;
    U.events.scheduled(async()=>{
       try{
         verify();
         if(path)await previewProjectUpdate(path,key,request);
         else await loadGroup(files,'update',block,request)
       }finally{
         if(box.isConnected){box.checked=d.xyz_only;box.disabled=submit.disabled=false}
       }
    })
 }
}
