import {U,el,all,launchLink,esc,fmt,pct,num,formula,prettyGroup,icon,iconButton,btn,cmd,api,rpc,guard,binary,fetchFile,toast,showError,openDialog,closeDialog,upload,select,input,val,readN,checked,styles,colour,swatch,mod,osMac,names,mapNames} from './common.js';
import {commandBook} from './book.js';
import {measurements} from './measurements.js';
import {lookPatch,preset} from './appearance.js';
import {styleLabel,adpTable,exportAdp} from './adp.js';
import {Viewer} from './scene.js';
import {v,vec,quat,xAxis,yAxis,zAxis,key,code,pickData,basisMatrix,toCartesian,orientation,clip} from './geometry.js';
import * as Scripts from './scripts.js';
import {getQuality,inspectQuality,exportQuality,exportDiagnostics,candidateObservations,statusQuality,units,keyOf,savedQuality} from './quality.js';
import {openAgreement,agreementAction} from './agreement.js';
import {cycleAction} from './cycles.js';
import {trends,fitAction} from './trends.js';
import {areas,renderPanel,refreshList,currentEngine} from './panels.js';
import {parametersCsv} from './parameters.js';
import {startJob,refreshJobs,waitEvent,jobDialog,optionsOf,cancelJob,settings,previewJob,leavePreview,applyJob,jobFile,jobText} from './tasks.js';
import {showOutput,result,resultFile,history as showHistory,profilePlot,powderAction} from './results.js';
import * as Do from './ariadne-do.js';
import * as D from './dialogs.js';
import * as E from './capture.js';

const mobile=()=>window.innerWidth<=900;
const tabs=[['structure','box','结构'],['reciprocal','chart-scatter','倒易空间'],['density','waves','电子密度'],['powder','chart-spline','粉末衍射']];
const tools=[['select','mouse-pointer-2','选择与旋转 (V)'],['box','square-dashed-mouse-pointer','框选 (B)'],['pan','hand','平移 (G)'],['measure','ruler','测量 (M)'],['move','move-3d','移动位点'],['focus','focus','聚焦所选位点 (F)']];
const modeLabel={select:'选择',box:'框选',pan:'平移',measure:'测量',move:'移动位点',kill:'删除位点',name:'命名',fixxyz:'固定坐标',fixu:'固定位移',grow:'生长',split:'拆分',occu:'占位',pack:'配位壳',fit:'拟合',hide:'隐藏',edit:'编辑',hadd:'补氢',addbond:'添加连接',delbond:'移除连接',draw:'绘制',part:'设置 PART',fix:'固定'};
const qLine=()=>el('#command');
let viewer,previousPanel='home',selectedSuggestion=-1,suggestionItems=[],historyItem=-1,serial=Promise.resolve(),lastKey='',running=0;
const scheduled=f=>{serial=serial.then(f).catch(handleError);return serial};
function handleError(e){
 const dialog=el('#dialog');
 if(dialog.open){
   const node=el('#dialog-body');const m=el('.dialog-error',node)||document.createElement('div');
   m.className='msg error dialog-error';m.textContent=e?.message||String(e);node.prepend(m);node.scrollTop=0;
 }else showError(e)
}
function initialChrome(){
 const top=(act,name,text,cls='')=>`<button class="btn ${cls}" data-do="${act}" title="${text}" aria-label="${text}">${icon(name,17)}<span>${text}</span></button>`;
 el('#topactions').innerHTML=`<button id="palette-open" data-do="palette" aria-label="搜索命令" title="搜索命令">${icon('search',16)}<span>搜索命令</span><kbd>${mod} K</kbd></button>${top('open','folder-open','打开','ghost')}${top('save','save','保存')}${top('export','download','导出','primary')}`;
 el('#prompt').innerHTML=icon('terminal',19);el('#enter').innerHTML=icon('corner-down-left',16);
 el('#workspace-tools').innerHTML=iconButton('fullscreen','专注视图 (Shift + F)','maximize')+iconButton('inspector','显示或收起侧栏','panel-right-close');
 el('#view-zoom').innerHTML=iconButton('zoom-in','放大 (+)','plus')+iconButton('zoom-out','缩小 (−)','minus')+'<i class="bar"></i>'+iconButton('fit','适应窗口 (Home)','scan');
 if(mobile())el('#desk').classList.add('closed');
 el('#dialog .dialog-head button').innerHTML=icon('x',20);
}
function rail(){
 const active=U.panel;
 const mark=U.jobs.some(j=>j.status==='running');
 const button=([id,ic,name])=>`<button class="rail-item ${id===active?'active':''}" title="${name}" data-do="${id==='settings'||id==='help'?id:'panel:'+id}" ${id===active?'aria-current="page"':''}>${icon(ic,22)}<span>${name}</span>${id==='jobs'&&mark?'<i class="dot"></i>':''}</button>`;
 el('#modes').innerHTML=areas.map(button).join('');
 el('#utilities').innerHTML=[['jobs','activity','任务'],['help','circle-help','帮助'],['settings','settings','设置']].map(button).join('')
}
function top(){
 const s=U.s;document.title=(U.preview?'候选 · '+U.preview.job.name:s.file)+' — Ariadne Studio';
 for(const t of all('#top,#rail,#console,#status'))t.inert=!!U.preview;
 el('#app').classList.toggle('previewing',!!U.preview);
 el('#file').innerHTML=`${icon('files',17)}<span class="truncate">${esc(s.file)}</span>${s.demo?'<span class="badge">示例</span>':''}${s.projects.length>1?'<span class="badge accent">'+s.projects.length+'</span>':''}${icon('chevron-down',15)}`;
 el('#undoredo').innerHTML=iconButton('cmd:undo','撤销 '+(s.undo||'')+' ('+mod+' Z)','undo-2',false,s.undo?'':'disabled')+iconButton('cmd:redo','重做 '+(s.redo||'')+' ('+mod+' ⇧ Z)','redo-2',false,s.redo?'':'disabled');
 const visibleTabs=U.preview?tabs.filter(([k])=>k==='structure'||k==='density'&&U.preview.canMap):tabs;
 el('#tabs').innerHTML=visibleTabs.map(([id,ic,label])=>`<button data-do="tab:${id}" class="${U.tab===id?'on':''}" role="tab" aria-selected="${U.tab===id}">${icon(ic,17)}${label}</button>`).join('');
 const last=s.history[0];
 el('#last').innerHTML=`${icon('history',15)}<span class="truncate">${esc(last?.message||last?.command||'操作历史')}</span>${icon('chevron-up',13)}`;
}
function status(){
 const s=U.s,ready=U.engines.find(x=>x.id===U.defaults.refine);
 const active=U.jobs.filter(j=>['running','cancelling'].includes(j.status));
 const model=U.preview?.state||s,count=model.atoms.filter(a=>a.el!=='Q').length;
 if(U.preview){
   el('#status').innerHTML=`<span>候选预览</span><span>${esc(U.preview.job.name)}  v${U.preview.job.revision}</span><span>${num(count)} 个原子</span><span class="stretch"></span><span>Esc 返回精修结果</span>`;
   return
 }
 const extra=model.scene.temporary||0;
 const title=ready?.available?ready.title+' 已连接':'本地模式';
 el('#status').innerHTML=`<button data-do="settings"><i class="dot" ${ready?.available?'':'style="color:#8e9c9f"'}></i>${esc(title)}</button>
   <span class="bar"></span><span>${num(count)} 个原子${extra?' · '+num(extra)+' 个临时副本':''}</span>
   <button data-do="panel:atom">已选 ${s.picked.length||s.selection.length}</button>
   <span class="hide-s">${s.view.packing.mode==='asu'?'不对称单元':s.view.packing.mode==='pack'?'晶胞堆积':'对称扩展'}</span>
   ${statusQuality(s)}
   <span class="stretch"></span>
   ${running?'<span class="busy">'+icon('loader-circle',14)+' 正在处理</span>':''}
   <button data-do="panel:jobs" class="${active.length?'busy blue':''}">${icon(active.length?'loader-circle':'activity',15)}${active.length?'正在计算 '+active.length+' 项':'任务 '+U.jobs.length}</button>
   <span class="bar"></span><button data-do="snapshots">${icon('history',14)}版本 ${s.revision}</button>
   <span class="hide-s">${viewer?.renderer?'WebGL 2':'Canvas 2D'}</span>`
}
function stageChrome(){
 const s=U.preview?.state||U.s,o=s.view,rec=U.tab==='reciprocal',density=U.tab==='density',powder=U.tab==='powder';
 el('#stage').classList.toggle('has-grid',density&&!!s.grid);
 el('#preview').hidden=!U.preview;
 el('#plot').hidden=!powder;
 el('#canvas-wrap').hidden=powder;
 for(const n of ['#legend-title','#tools','#view-zoom','#elements','#scale','#viewbar'])el(n).hidden=powder;
 if(powder){el('#plot').innerHTML=U.pxrd?profilePlot(U.pxrd):'<div class="empty">正在计算粉末衍射…</div>';return}
 const count=s.atoms.filter(a=>a.el!=='Q').length;
 const title=rec?'倒易点阵':density&&s.grid?esc(mapNames[s.grid.kind]||s.grid.kind):formula(s.formula)||'空晶胞';
 const line=rec?[num(s.reflections?.rows)+' 条反射','Å⁻¹']:density&&s.grid?[s.grid.dims.join(' × '),'σ = '+fmt(s.grid.sigma,3)]:[prettyGroup(s),'Z = '+s.z,num(count)+' 个原子'];
 el('#legend-title').innerHTML=`<strong>${title}</strong><div class="desc">${line.map(x=>'<span>'+x+'</span>').join('')}</div>`;
 const txt=(c,t,l,on)=>`<button aria-label="${t}" class="iconbtn${on?' on':''}" data-cmd="${c}" title="${t}">${l}</button>`;
 el('#viewbar').innerHTML=rec?btn('panel:reciprocal','反射工具','chart-scatter','ghost sm')+iconButton('reciprocal-table','反射表','table'):`<button class="style" data-do="styles" title="显示样式">${icon('component',17)}<span>${styleLabel(s)||styles.find(q=>q[0]===o.style)?.[1]||'球棍模型'}</span>${icon('chevron-down',14)}</button><i class="bar"></i>${txt('h','显示氢原子 (H)','H',o.hydrogen)}${txt('q','显示 Q 峰 (Q)','Q',o.peaks)}${iconButton('cmd:cell','显示晶胞 (C)','box',o.cell)}${iconButton('cmd:labels','原子标签 (L)','tags',o.labels!=='off')}<i class="bar compact-hide"></i><button data-do="adp-table" class="quick-adp compact-hide" title="原子位移参数" aria-label="ADP 表">ADP</button>${iconButton('panel:view','视图设置','settings-2',U.panel==='view')}`;
 if(U.preview){
   el('#viewbar').innerHTML=select('candidate-style',styles,o.style,'预览显示样式')+'<i class="bar"></i>'+txt('h','显示氢原子 (H)','H',o.hydrogen)+iconButton('cmd:cell','显示晶胞 (C)','box',o.cell)+iconButton('cmd:labels','原子标签 (L)','tags',o.labels!=='off');
 }
 el('#tools').innerHTML=tools.filter(([k])=>!rec&&!U.preview||['pan','select','focus'].includes(k)).map(([id,ic,t],i)=>(i===3?'<i class="bar"></i>':'')+iconButton('tool:'+id,t,ic,id===U.tool)).join('')+'<i class="bar"></i>'+iconButton('orientation-menu','沿晶轴观察','axis-3d');
 const elements=[...new Set(s.atoms.map(a=>a.el))].filter(k=>k!=='Q'||o.peaks);
 const z=k=>s.elements[k]?.z??0;
 elements.sort((a,b)=>z(a)-z(b));
 el('#elements').innerHTML=rec?`<span><i class="swatch" style="background:#647d98"></i>弱</span><i style="width:105px;height:5px;border-radius:3px;background:linear-gradient(90deg,#607e9b,#789c9f,#91aa93,#c4a36f,#b56555)"></i><span>强</span>`:density&&s.grid?`<span><i class="swatch" style="background:#548d7f"></i>${s.grid.kind==='void'?'空隙':'正值'}</span>${['difference','fcf','mask'].includes(s.grid.kind)?'<span><i class="swatch" style="background:#bf7069"></i>负值</span>':''}`:
  elements.slice(0,12).map(x=>`<button data-cmd="sel $${esc(x)}" title="选择 ${esc(x)}" class="${s.selection.some(i=>s.atoms[i].el===x)?'on':''}">${swatch(x,s)}${esc(x)}</button>`).join('');
 const chip=el('#action-chip'),n=s.picked.length||s.selection.length;
 chip.hidden=U.tool==='select'&&!n||rec;
 if(!chip.hidden){
   const message=U.tool==='fit'?(s.fit_warning||(n?`定位 ${n} 个位点 · 拖动平移，Shift 旋转`:'点选片段进行定位')):U.tool==='measure'?['依次选择 2–4 个位置','再选一个位置', '距离','夹角','二面角'][n]||'测量':U.tool!=='select'?modeLabel[U.tool]:(s.picked.length?s.picked.slice(0,3).map(q=>s.keys[q.site]+(q.primary?'':'@'+code(q))):names(s).slice(0,3)).join(' · ')+(n>3?' 等 '+n+' 项':'');
   chip.innerHTML=`<span class="truncate">${esc(message)}</span>${U.tool==='fit'&&n?iconButton('fragment-pose','输入位移与转角','move-3d'):''}${n===1?iconButton('panel:atom','编辑原子','pencil'):''}${n>=2&&n<=4?iconButton('cmd:measure','标注测量','ruler')+iconButton('record-selection','保存此测量','save'):''}${iconButton('escape','结束 (Esc)','x')}`
 }
 el('#elements').inert=!!U.preview;
 if(U.preview)el('#preview').innerHTML=`<strong>候选预览</strong>${U.preview.fit?'<span>'+esc(U.preview.fit)+'</span>':''}${btn('return-preview','返回结果','arrow-left','sm')}${btn('apply-job','采用','check','sm primary',U.preview.canApply?'':'disabled')}`;
}
function redraw(options={}){
 if(!U.s)return;
 rail();top();status();stageChrome();
 if(U.tab!=='powder')viewer.update(U.preview?.state||U.s,options);
 if(!options.noPanel)renderPanel(options.fresh);
 U.book?.refresh();
}
function renderJobs(){
 rail();status();if(['jobs','home','refine','solve'].includes(U.panel))renderPanel();
}
function panel(name,keep=false){
 if(U.panel!==name)previousPanel=U.panel;
 U.panel=name;
 el('#desk').classList.remove('closed');document.body.classList.remove('focus');
 if(!keep&&name==='atom')U.selectionTab='sites';
 rail();stageChrome();renderPanel(!keep);
}
function tab(name,show=true){
 const prev=U.tab;U.tab=name;
 if(prev!==name){
  if(name!=='density')el('#inset').hidden=true;
  if(U.preview)U.preview.target=null;
  viewer.peak=null;U.tool='select';el('#hover').hidden=true;el('#output').hidden=true;
 }
 if(show&&!U.preview){
   if(!mobile())panel(name==='structure'?'home':name);
   else{U.panel=name==='structure'?'home':name;el('#desk').classList.add('closed')}
 }
 redraw();
 if(name==='powder'&&U.pxrdKey!==U.s.project+U.s.revision)scheduled(()=>execute('powder'));
}
function consume(r,options={}){
 const old=U.s;if(r.state)U.s=r.state;
 if(U.s.project!==old?.project){
    leavePreview();U.tool='select';U.selectionTab='sites';U.siteFilter='';U.pxrd=null;U.tab='structure';U.panel='home';U.refFilter={};U.results=[];U.mapKind=null;U.step=null;U.fields={};U.autoCycles=200;U.refineTab='options';
    el('#output').hidden=el('#inset').hidden=true;viewer.peak=null;
    if(mobile())el('#desk').classList.add('closed');
 }
 if(U.s.revision!==old?.revision){
    U.pxrd=null;U.pxrdKey=null;viewer.peak=null;
    if(['restraint-check','crystalline-sponge'].includes(U.output?.payload?.kind))el('#output').hidden=true
 }
 redraw(options);
 const a=r.result;if(!U.s.silent&&a?.message&&!['result','map'].includes(a.kind)&&!options.quiet&&!['视图已更新'].includes(a.message))toast(a.message);
 return a;
}
async function mutate(method,p,options={}){
 if(U.preview)throw Error('当前正在预览候选模型，请先返回结果或采用模型');
 return consume(await rpc(method,{...guard(),...p}),options)
}
async function syncCamera(){
 if(!viewer?.camera||U.preview||U.tab==='reciprocal'||!U.view?.current?.startsWith(U.s.project+'|'))return;
 await api('camera',{...guard(),orientation:viewer.capture(),zoom:viewer.zoom})
}
async function execute(line,options={}){
 line=line.trim();if(!line)return;
 if(/^save\s+(view|style|scene)/i.test(line))await syncCamera();
 if(U.preview&&['cell','labels','h','q'].includes(line)){
   const view=U.preview.state.view;
   if(line==='labels')view.labels=view.labels==='off'?'nonh':'off';
   else{const field=({cell:'cell',h:'hydrogen',q:'peaks'})[line];view[field]=!view[field]}
   redraw();return
 }
 if(U.preview&&/^(matr|rota|along|view|direction|zoom)\b/.test(line)){
   if(line==='direction')return result('观察方向',viewer.direction());
   const t=line.split(/\s+/);const i=['a','b','c'].indexOf(t[1]);if(i!==-1){viewer.orient({along:viewer.data.basis[i]});return}
 }
 const isSelect=/^(sel|select|deselect|unsel)(\s|$)/i.test(line)&&!line.includes('>>')&&!line.includes('wbox');
 running++;status();
 try{
    const before=U.s.view.mode;
    if(U.preview)throw Error('当前正在预览候选模型，请先返回结果。');
    const r=await rpc('command',{...guard(),line});
    if(U.preview)throw Error('预览期间请先返回当前模型');
    const a=r.result,p=a.payload;
    if(a.kind==='map'&&p){U.tab='density';U.panel='density';U.mapKind=p.kind==='difference'?'diff':p.kind==='void'&&p.info?.shrink!=null?'calcsolv':p.kind;
      if(p.info?.probe!=null||p.info?.void?.probe!=null)U.probe=p.info.probe??p.info.void.probe;
      if(p.info?.step||p.info?.void?.step)U.step=p.info.step||p.info.void.step;
      if(p.kind==='mask')U.maskCycles=p.info.iterations.length;viewer.peak=null}
    if(a.kind==='map'&&!p){el('#inset').hidden=true;viewer.peak=null}
    if(a.kind==='result'&&p?.profile){
       U.pxrd=p;U.pxrdKey=U.s.project+U.s.revision;U.tab='powder';U.panel='powder';
    }
    if(r.state.view.mode!==before||/^mode /.test(line))U.tool=r.state.view.mode.split(' ')[0];
    if(isSelect&&r.state.selection.length&&U.panel==='home'&&!mobile())U.panel='atom';
    if(isSelect&&!r.state.selection.length&&U.panel==='atom'&&U.selectionTab==='sites'&&!mobile())U.panel='home';
    if(isSelect&&r.state.view.labels==='selection')options.onlySelection=false;
    const selection=isSelect&&r.state.view.labels!=='selection';
    consume(r,{onlySelection:selection,quiet:isSelect,reset:/^(reset|default)$/.test(line),...options});
    switch(a.kind){
     case 'copy-result':{
       result(a.message,p);
       try{await navigator.clipboard.writeText(p.map(r=>[r.atom,r.stereo,...(r.priority||[])].join('\t')).join('\n'));toast('已复制构型与配体优先级')}
       catch{toast('请在结果区导出表格')}
       break
     }
     case 'result':if(p?.kind==='script-report')Scripts.report(p);else if(p?.kind==='parameter-update')D.parameterUpdate(p);else if(p?.kind==='refinement-residuals')await openAgreement(null,p);else if(p?.kind==='refinement-summary')inspectQuality(p);else if(p?.kind==='refinement-history')await trends(p);else if(p?.kind==='measurements')await measurements(p);else if(p?.kind==='file-index')D.projectFiles(p);else if(p?.sources&&p?.fields)D.publication(p);else if(!p?.profile&&(!p?.type||p.type!=='measurement'||p.plane_distance!=null))result(a.message,p);else if(p?.type==='measurement')toast(a.message);break;
     case 'engine':await startJob(p);break;
     case 'map':if(!p)toast('已移除电子密度');break;
     case 'client':if(p==='refresh'){consume({state:await api('state')});viewer.draw()}else await D.action(p);break;
     case 'panel':if(p==='script')await Scripts.openScript();else if(p==='editor')await D.editor();else if(p==='reflections')await D.reflections();else panel(p);break;
     case 'help':U.book.open(line.split(/\s+/).slice(1).join(' '));break;
     case 'open':if(p.mode==='reload')await D.reload();
       else if(p.mode==='importfrag'&&p.options?.includes('-c'))D.pasteFragment(p.options);
       else D.chooseFile(['overlay','attach','importfrag','update','update-preview'].includes(p.mode)?p.mode:'open',p.options);
       break;
     case 'export':await E.commandExport(p);break;
     case 'workspace':tab(p);break;
     case 'orient':viewer.orient(p);break;
     case 'rotate':viewer.rotate(v(p.axis).normalize(),p.angle*Math.PI/180);break;
     case 'direction':result('观察方向',viewer.direction());break;
     case 'frame':viewer.fit(p);break;
     case 'zoom':viewer.zoom=p;viewer.draw();break;
     case 'wait':waitEvent(p).catch(showError);break;
     case 'cancel':await cancelJob(p?.id);break;
     case 'overlay':panel('analyze');break;
    }
    if(r.state.view.tools.some(t=>t.type==='sponge')&&(/sponge\.|预览海绵|预览TPT/.test(line))){
       const g=r.state.view.tools.find(t=>t.type==='sponge');
       viewer.fit(false,true,[...g.positions,...(g.context||g.links)].map(v))
    }
    if(/^load\s+(view|style|scene)/i.test(line))viewer.restore(U.s.view.orientation);
    return a
 }finally{running--;status()}
}


function selected(){
 const s=U.s;
 if(s.picked.length)return s.picked.map(pickData);
 return s.selection.map(i=>s.scene.atoms.find(q=>q.site===i&&q.primary)||s.scene.atoms.find(q=>q.site===i)||{site:i,op:0,shift:[0,0,0]}).map(pickData);
}
async function pick(items,show=true){
 if(U.preview)return;
 const r=await rpc('select',{...guard(),items});
 if(show&&['home','atom'].includes(U.panel)&&U.tool==='select'&&!mobile()){
    if(items.length){U.panel='atom';U.selectionTab='sites'}
    else if(U.panel==='atom'&&U.selectionTab==='sites')U.panel='home'
 }
 consume(r,{onlySelection:r.state.view.labels!=='selection',quiet:true,fresh:show&&U.panel==='atom'&&U.selectionTab==='sites'})
}
function extend(data,add){
 const v=add?selected():[];
 for(const p of data){
   const i=v.findIndex(q=>key(p)===key(q));
   if(i<0)v.push(pickData(p));else if(add)v.splice(i,1)
 }
 return v
}
async function clickPoint(p,bond,add,double){
 if(U.preview)return;
 if(U.tab==='reciprocal'){
   if(p)await D.reflections({hkl:p.hkl,focus:p.row});
   return
 }
 if(!p&&!bond){await pick([]);return}
 const mode=U.tool,parts=U.s.view.mode.split(/\s+/),arg=parts.slice(1).join(' ');
 if(double&&p&&mode==='select'){await pick([pickData(p)]);panel('atom');viewer.fit(true);return}
 const items=p?[p]:bond;
 if(mode==='measure'){
   const list=extend(items,(selected().length<4&&!bond)||add);await pick(list,false);
   if(list.length>=2&&list.length<=4)await execute('measure');
   return
 }
 if(['addbond','delbond','draw'].includes(mode)){
   const list=extend(items,selected().length===1&&!bond);
   await pick(list,false);if(list.length===2){await execute(mode==='draw'?'addbond':mode);await pick([],false)}return
 }
 if(mode==='fit'){
   const list=extend(items,add);await pick(list,false);
   if(double&&p)await execute('sel frag '+U.s.keys[p.site]);
   return
 }
 const multi=add||U.refineTab==='restraints'&&U.panel==='refine'||U.panel==='analyze'&&!bond;
 await pick(extend(items,multi));
 if(['select','box','pan','move'].includes(mode))return;
 if(mode==='edit'){panel('atom');return}
 if(mode==='name'){
    const prefix=parts[1]||items[0].el,n=U.renameCount??Number(parts[2]||1);await execute('name '+prefix+n);U.renameCount=n+1;return
 }
 const line=({kill:'kill',grow:'grow',pack:'shell '+(arg||'3.5'),split:'split '+(arg||'.4'),occu:'occu '+(arg||'.5'),fix:'fix '+(arg||'xyz'),fixu:'fix u',fixxyz:'fix xyz',hadd:'hadd '+arg,part:'part '+(arg||1),hide:'hide'})[mode];
 if(line)await execute(line)
}
async function context(x,y,p,bond){
 if(U.preview)return;
 if(U.tab==='reciprocal'){if(p)await D.reflections({hkl:p.hkl,focus:p.row});return}
 if(p&&!U.s.selection.includes(p.site))await pick([pickData(p)],false);
 else if(bond)await pick(bond.map(pickData),false);
 if(p||bond){
   const title=p?U.s.keys[p.site]:bond.map(z=>U.s.keys[z.site]).join(' – ');
   D.pop(x,y,`<h4>${esc(title)}</h4>`+D.menu([['panel:atom','编辑位点','pencil'],['cmd:centre','居中','focus'],['cmd:sel frag','选择片段','network'],['cmd:grow','展开连接','boxes'],['cmd:envi 3.5','配位环境','orbit'],...(p&&!p.primary?[['cmd:adopt','采用对称副本','check']]:[]),...(bond?[['cmd:measure','标注距离','ruler'],['cmd:delbond','断开','unlink']]:[]),['cmd:hide','隐藏','eye-off'],['cmd:kill','删除所选','trash-2']]))
 }else D.pop(x,y,D.menu([['fit','适应窗口','scan'],['cmd:show all','显示全部','eye'],['cmd:pack 0 1','完整晶胞','box'],['cmd:asu','不对称单元','atom'],['panel:view','视图设置','settings-2'],['picture','导出图像','camera']]))
}
async function setTool(type){
 if(type==='focus'){viewer.fit(true);return}
 if(U.preview){U.tool=type==='pan'&&U.tool!=='pan'?'pan':'select';stageChrome();return}
 const mode=type===U.tool?'select':type;
 U.renameCount=undefined;
 if(mode==='measure'&&selected().length>=2&&selected().length<=4)await execute('measure');
 if(U.s.view.mode!=='select')await execute('mode off');
 U.tool=mode;stageChrome();status()
}
async function escape(){
 if(!el('#popover').hidden){D.closePop();return}
 if(!el('#suggestions').hidden){el('#suggestions').hidden=true;return}
 if(document.body.classList.contains('focus')){document.body.classList.remove('focus');return}
 if(U.preview){await returnPreview();return}
 if(!el('#output').hidden){el('#output').hidden=true;return}
 if(mobile()&&!el('#desk').classList.contains('closed')){el('#desk').classList.add('closed');return}
 await setTool('select');await pick([]);el('#hover').hidden=true;el('#toast').hidden=true;
}
async function returnPreview(){
 if(!U.preview)return;
 const {id,candidate,original}=U.preview;
 leavePreview(true);redraw();await jobDialog(id);
 if(el('#candidate'))el('#candidate').value=candidate;
 const box=el('#dialog-body');
 box.querySelectorAll('details').forEach((d,i)=>d.open=original.expanded[i]||false);
 box.scrollTop=original.scroll;
}
function splitter(){
 const bar=el('#splitter');
 bar.onpointerdown=e=>{
   bar.setPointerCapture(e.pointerId);document.body.classList.add('resizing');
   bar.onpointermove=q=>{const n=clip(innerWidth-q.clientX,282,Math.min(650,innerWidth*.53));el('#desk').style.setProperty('--panel-width',n+'px')};
   bar.onpointerup=bar.onpointercancel=()=>{bar.onpointermove=null;document.body.classList.remove('resizing')}
 };
 bar.ondblclick=()=>el('#desk').style.removeProperty('--panel-width');
}
let inputTimer,inputSerial=0;
function dismissSuggestions(){
 clearTimeout(inputTimer);inputSerial++;U.interpret=null;
 const node=el('#suggestions');node.hidden=true;node.classList.remove('instruction');
 selectedSuggestion=-1;suggestionItems=[];
}
function previewInput(raw,node){
 const seq=++inputSerial,guarded=guard(),serial=U.s.serial;
 const valid=()=>seq===inputSerial&&document.activeElement===qLine()&&qLine().value.trim()===raw&&U.s.serial===serial;
 inputTimer=setTimeout(async()=>{
   if(!valid())return;
   try{
     const r=await api('interpret',{...guarded,line:raw});
     if(!valid())return;
     U.interpret=r;
     const desc=r.steps.map(x=>x.action).join(' · ');
     const n=r.sites.length;
     const diff=[...r.added.map(t=>'+ '+t),...r.removed.map(t=>'− '+t)].slice(0,4);
     const extra=diff.length&&!(r.added.length===1&&!r.removed.length&&r.command.toUpperCase()===r.added[0].toUpperCase());
     node.innerHTML=`<div class="intent-head"><span class="flex"><span class="badge">${esc(r.steps[0].syntax)}</span><strong>${esc(desc)}</strong></span><small>${r.deferred?'回车后运行':'回车执行'}${r.command!==raw?' · Tab 转为指令':''}</small></div>
       <div class="intent-command"><code>${esc(r.command)}</code>${r.command!==raw?btn('rewrite','转为指令','corner-down-left','text'):''}</div>
       ${n?'<div class="intent-sites"><span>'+n+' 个位点</span><code>'+r.sites.slice(0,32).map(esc).join(' ')+(n>32?' …':'')+'</code></div>':''}
       ${extra?'<pre>'+diff.map(esc).join('\n')+'</pre>':''}`;
     node.classList.add('instruction');node.hidden=false;
   }catch(err){
     if(!valid())return;
     node.classList.add('instruction');node.innerHTML=`<div class="flex muted">${icon('circle-alert',16)}${esc(err.message)}</div>`;
     node.hidden=false;
   }
 },190);
}
function suggestion(){
 dismissSuggestions();
 const raw=qLine().value.trim(),q=raw.toLowerCase(),node=el('#suggestions');
 if(!q)return;
 if(/[\u3400-\u9fff]|[=＝]|^(?:dfix|dang|sadi|flat|eadp|exyz|simu|delu|rigu|isor|chiv|afix|hfix|wght|omit|refine|anis|isot|fix|free|occu|setval|bind|part|split|fvar|lock|unlock)(?:_\S+)?\s/i.test(raw)){
   if(raw.length<=5000)previewInput(raw,node);
   return
 }
 if(q.includes(' '))return;
 suggestionItems=D.matchCommands(q).slice(0,8);selectedSuggestion=-1;
 node.innerHTML=D.suggestions(suggestionItems,'auto');node.hidden=!suggestionItems.length
}
function complete(i){
 const a=suggestionItems[i];if(!a)return;
 qLine().value=a.usage.split(' ')[0]+' ';dismissSuggestions();qLine().focus()
}
function rewrite(){
 if(!U.interpret)return;
 qLine().value=U.interpret.command;dismissSuggestions();qLine().focus()
}
function keyboard(){
 const line=qLine();
 el('#guide').addEventListener('focusin',dismissSuggestions);
 let composing=false;
 line.oncompositionstart=()=>{composing=true;dismissSuggestions()};
 line.oncompositionend=()=>{composing=false;suggestion()};
 line.onpaste=e=>{
    const text=e.clipboardData?.getData('text/plain');
    if(!text?.includes('\n'))return;
    e.preventDefault();
    const parts=text.replace(/=[ \t]*(?:![^\r\n]*)?\r?\n[ \t]*/g,' ').split(/\r?\n/).map(v=>v.trim()).filter(Boolean);
    line.setRangeText(parts.join(' >> '),line.selectionStart,line.selectionEnd,'end');suggestion()
 };
 el('#line').onsubmit=e=>{
   e.preventDefault();if(composing)return;const q=line.value.trim();if(!q){D.palette();return}
   line.value='';dismissSuggestions();historyItem=-1;
   scheduled(async()=>{try{await execute(q)}catch(x){line.value=q;line.select();throw x}})
 };
 line.oninput=e=>{historyItem=-1;if(!composing&&!e.isComposing)suggestion()};
 line.addEventListener('keydown',e=>{
   if(e.isComposing||composing||e.keyCode===229)return;
   const menu=el('#suggestions');
   if(e.key==='Escape'){dismissSuggestions();line.blur();e.stopPropagation();return}
   if(!menu.hidden&&menu.classList.contains('instruction')&&U.interpret&&e.key==='Tab'&&!e.shiftKey){e.preventDefault();rewrite();return}
   if(!menu.hidden&&!menu.classList.contains('instruction')){
     const rows=all('button',menu);
     if(['ArrowUp','ArrowDown'].includes(e.key)){
       e.preventDefault();selectedSuggestion=(selectedSuggestion+rows.length+(e.key==='ArrowUp'?-1:1))%rows.length;
       rows.forEach((b,i)=>b.classList.toggle('on',i===selectedSuggestion));rows[selectedSuggestion]?.scrollIntoView({block:'nearest'});return
     }
     if(e.key==='Tab'||(e.key==='Enter'&&selectedSuggestion>=0)){e.preventDefault();complete(Math.max(0,selectedSuggestion));return}
   }
   if(e.key==='ArrowUp'||e.key==='ArrowDown'){
      e.preventDefault();
      const hist=U.s.history;
      historyItem=clip(historyItem+(e.key==='ArrowUp'?1:-1),-1,hist.length-1);
      dismissSuggestions();line.value=hist[historyItem]?.command||'';line.setSelectionRange(line.value.length,line.value.length)
   }
 });
 document.addEventListener('keydown',e=>{
   if(!U.s||e.isComposing||el('#dialog').open)return;
   const cmdKey=e.ctrlKey||e.metaKey,k=e.key.toLowerCase();
   const form=e.target.closest('input,textarea,select,[contenteditable]');
   if(form&&!(cmdKey&&k==='s'))return;
   if(e.altKey)return;
   if((k==='enter'||k===' ')&&e.target.matches('tr[tabindex]')){e.preventDefault();e.target.click();return}
   let act;
   if(cmdKey)act=({k:'palette',s:e.shiftKey?'save-as':'save',o:'open',z:e.shiftKey?'cmd:redo':'cmd:undo',y:'cmd:redo',a:'cmd:sel all',f:'site-table',enter:'run:refine'})[k];
   else act=({escape:'escape',v:'tool:select',g:'tool:pan',b:'tool:box',m:'tool:measure',f:e.shiftKey?'fullscreen':'tool:focus',h:'cmd:h',c:'cmd:cell',l:'cmd:labels',q:'cmd:q',home:'fit','+':'zoom-in','=':'zoom-in','-':'zoom-out','/':'palette','?':'help',':':'input',delete:'cmd:kill',backspace:'cmd:kill',f1:'help',f2:'rename',f3:'editor',f4:'refine-now',f5:'check-now'})[k];
   if(act){e.preventDefault();scheduled(()=>actOn(act));return}
   if(!cmdKey&&k.startsWith('arrow')){
     e.preventDefault();const horizontal=k==='arrowleft'||k==='arrowright';
     viewer.rotate(horizontal?yAxis:xAxis,(k==='arrowleft'||k==='arrowup'?-1:1)*(e.shiftKey?.018:.09))
   }
 });
}

function focusDensity(frac,site,label){
 const display=U.maps.range==='model'&&site?.display_frac;
 const model=viewer.data;
 const pos=toCartesian(model,display||frac);
 if(!display&&viewer.mapBounds)for(let i=0;i<3;i++){
    const lo=viewer.mapBounds[i*2],hi=viewer.mapBounds[i*2+1];
    pos.addScaledVector(v(model.basis[i]),Math.round((lo+hi)/2-frac[i]))
 }
 viewer.peak={pos,label,site};viewer.center=pos.clone();viewer.pan.set(0,0,0);viewer.draw()
}
async function actOn(act,node){
 const [k,...rest]=act.split(':'),arg=rest.join(':');
 if(U.preview&&!['cmd','tab','tool','fit','inspector','fullscreen','zoom-in','zoom-out','orientation-menu','candidate-map','candidate-stats','candidate-back','candidate-page','candidate-rows','deviation','cycle','parameters-csv','weight-copy','quality-csv','quality-tab','quality-shell','quality-orbit','return-preview','apply-job','escape','close','toast-close','quit','help'].includes(k)){
    toast('按 Esc 返回结果后可编辑项目');return
 }
 switch(k){
 case 'cmd':return execute(arg);
 case 'fit-history':return trends();
 case 'deviation':return agreementAction(arg);
 case 'cycle':return cycleAction(arg);
 case 'parameters-csv':return parametersCsv();
 case 'weight-copy':{
    const text=U.parameterView?.r[arg];
    if(text&&['suggested','weighting'].includes(arg)){
       await navigator.clipboard.writeText(text);toast('已复制完整 WGHT 指令')
    }
    return
 }
 case 'fit-parameters':case 'fit-view':case 'fit-return':case 'fit-cycles':case 'fit-csv':return fitAction(k,arg);
 case 'fit-restore':{
    if(U.fitHistory?.key!==keyOf(U.s))throw Error('项目已更新，请重新打开精修历史');
    await execute('refhistory restore '+arg,{refit:true});closeDialog();panel('home');return
 }
 case 'quality':case 'quality-calc':{
    const key=keyOf(U.s),data=await getQuality(U.s,k==='quality-calc');
    if(key===keyOf(U.s))inspectQuality(data);return
 }
 case 'job-stats-csv':return exportQuality({metrics:U.job.model.metrics,unit:U.job.details?.quality?.unit||units(U.s),file:U.job.name.replace(/\.[^.]*$/,'')+'-'+U.job.id.slice(0,8)},U.jobBefore);
 case 'candidate-stats':{
    const j=U.preview?.job||U.job;
    if(!j?.can_map||U.preview?.candidate||val('candidate'))throw Error('请选择首选精修结果');
    const p=await api('refinement-summary',{preview_id:j.id});
    Object.assign(p,{file:j.name.replace(/\.[^.]*$/,'')+'-'+j.id.slice(0,8),name:j.name,revision:j.revision,baseline:j.details?.baseline});
    return arg==='residuals'?openAgreement(p):inspectQuality(p,arg)
 }
 case 'candidate-back':if(U.preview)return closeDialog();return jobDialog(U.qualityOpen.payload.preview_id);
 case 'candidate-page':return candidateObservations(U.qualityOpen.observations,+arg);
 case 'candidate-rows':return candidateObservations(U.qualityOpen.observations,0,true);
 case 'quality-csv':return exportDiagnostics(U.qualityOpen);
 case 'quality-tab':{
    const key=keyOf(U.s),current=U.qualityOpen;
    const p=el('#dialog').open&&current?.key===key?current.payload:await getQuality(U.s);
    if(key===keyOf(U.s)&&arg==='residuals')return openAgreement(p);
    if(key===keyOf(U.s))inspectQuality(p,arg);
    return
 }
 case 'quality-shell':case 'quality-orbit':{
    if(U.qualityOpen?.key!==keyOf(U.s))throw Error('模型已更新，请重新打开精修结果');
    const t=U.qualityOpen.payload.stats,base={merge_only:true,merge_friedel:t.merge_friedel};
    const f=k==='quality-shell'?{...base,shell:+arg}:{...base,hkl:t.rint_groups[+arg].hkl,equivalent:true,friedel:t.merge_friedel};
    if(U.qualityOpen.payload.preview_id)return candidateObservations(f);
    return D.reflections(f)
 }
 case 'quality-map':case 'candidate-map':{
    const candidate=k==='candidate-map';
    let origin;
    if(candidate){
       if(!U.preview?.state.grid){
         toast('计算候选模型的 Fo−Fc 图…','busy',1500);
         await previewJob(true)
       }else if(U.tab!=='density')tab('density');
       closeDialog();
       if(arg==='view')return;
       origin=U.preview.state.metrics
    }else{
       if(U.preview)throw Error('请先返回当前模型');
       if(el('#dialog').open&&U.qualityOpen?.key!==keyOf(U.s))throw Error('模型已更新，请重新打开结果');
       const report=el('#dialog').open?U.qualityOpen.payload:savedQuality(U.s);
       origin=report?.metrics||U.s.metrics;
       const kind=report?.map_kind==='fcf'?'fcf':'difference';
       const key=keyOf(U.s);
       closeDialog();U.maps.positive=U.maps.negative=true;
       await execute(kind==='fcf'?'map fcf -result':'map diff -result');
       if(key!==keyOf(U.s)||U.s.grid?.kind!==kind)return;
    }
    const model=U.preview?.state||U.s,grid=model.grid;
    const i=arg==='peak'?1:0,source=origin.residual_sites?.[i],height=origin.residual?.[i];
    const peak=grid.peaks.find(x=>(x.value>0)===(i===1));
    if(!peak&&!source)throw Error('当前差值图未检出该极值');
    const site=source||grid.info.extrema?.[i];
    const location=site?.frac||peak.p;
    const value=source?height:peak.value;
    const name=i?'Max peak':'Min hole';
    const mark=source?origin.residual_source:(candidate?'候选模型 Fo−Fc':'当前 Fo−Fc');
    if(candidate){
       U.preview.target=arg;renderPanel();
       if(mobile())el('#desk').classList.add('closed')
    }
    const label=name+'  '+(value>0?'+':'')+fmt(value,3)+' '+units(model);
    focusDensity(location,site,label);
    toast([mark,label,site&&site.near+'  '+fmt(site.distance,3)+' Å'].filter(Boolean).join(' · '));
    return
 }
 case 'measurements':return measurements();
 case 'record-selection':{
    const response=await mutate('command',{line:'calcvars add -'},{quiet:true});
    return measurements(response.payload)
 }
 case 'tool':return setTool(arg);
 case 'panel':if(arg==='reciprocal'||arg==='density'||arg==='powder'){if(U.tab!==arg)tab(arg)}return panel(arg);
 case 'tab':
    if(U.preview&&arg==='density'&&!U.preview.state.grid)return previewJob(true);
    return tab(arg);
 case 'back':return panel(previousPanel);
 case 'site-tab':U.selectionTab=arg;return renderPanel(true);
 case 'refine-tab':U.refineTab=arg;return renderPanel(true);
 case 'inspector':{
   const close=el('#desk').classList.toggle('closed');el('#workspace-tools [data-do="inspector"]').innerHTML=icon(close?'panel-right-open':'panel-right-close');return
 }
 case 'fullscreen':document.body.classList.toggle('focus');return;
 case 'escape':return escape();
 case 'toast-close':el('#toast').hidden=true;return;
 case 'input':qLine().focus();return;
 case 'rewrite':return rewrite();
 case 'auto':complete(+arg);return;
 case 'api-schema':return download(JSON.stringify(await api('schema'),null,2),'ariadne-openapi.json','application/json');
 case 'copy-link':await navigator.clipboard.writeText(launchLink());return toast('已复制本机连接链接');
 case 'har':return D.har();
 case 'guest':return D.guest();
 case 'settings':return settings();
 case 'zoom-in':case 'zoom-out':viewer.zoom=clip(viewer.zoom*(k==='zoom-in'?1.16:1/1.16),.015,100);viewer.draw();return;
 case 'fit':viewer.fit();return;
 case 'clear-sel':return pick([]);
 case 'toggle':return execute((U.s.view.hidden.includes(+arg)?'show':'hide')+' #'+(+arg+1));
 case 'neighbour':return clickPoint(U.s.scene.atoms[+arg],null,true,false);
 case 'select-input':return execute('sel '+val('selector'));
 case 'radius':return execute(arg+' '+readN('radius'));
 case 'style-save':return mutate('appearance',{save_default:true});
 case 'style-reset':return mutate('appearance',{reset:true});
 case 'stage-tint':return mutate('appearance',{settings:{background:arg}});
 case 'palette-apply':return mutate('appearance',{settings:preset(arg)});
 case 'adp-table':return adpTable();
 case 'adp-check':closeDialog();return execute('disorder all');
 case 'adp-csv':return exportAdp();
 case 'adp-axis-toggle':{
   const o=U.s.view,settings={adp_axes:o.adp_axes==='off'?'selected':'off'};
   if(settings.adp_axes==='selected'&&!['auto','ellipsoid','ortep'].includes(o.style))settings.style='auto';
   await mutate('appearance',{settings},{noPanel:true});
   node.lastChild.textContent=settings.adp_axes==='off'?'显示主轴':'隐藏主轴';return
 }
 case 'adp-site':case 'adp-select':{
   const ids=k==='adp-site'?[+arg]:U.adpRows.map(r=>r.site);
   closeDialog();
   if(U.tab!=='structure')tab('structure',false);
   U.tool='select';U.panel='atom';U.selectionTab='sites';
   await pick(ids,true);panel('atom',true);
   if(k==='adp-site'){
     const a=U.s.atoms[+arg],o=U.s.view;
     if(o.hidden.includes(+arg))await execute('show #'+(+arg+1));
     if(['H','D'].includes(a.el)&&!o.hydrogen)await execute('h on');
     if(viewer.selected().length)viewer.fit(true);
     else toast('位点处于当前堆积或 PART 范围之外')
   }
   return
 }
 case 'plus':case 'minus':{
   const input=el('#'+arg);if(k==='plus')input.stepUp();else input.stepDown();
   input.dispatchEvent(new Event('change',{bubbles:true}));return
 }
 case 'run':{
   let action=arg;
   if(action==='symmetry')return D.symmetry();
   if(action==='absolute')return D.absolute();
   if(action==='twins')return D.twins();
   if(action==='testr')return D.partialTwins();
   if(action==='twin-solve')return D.twinSolve();
   if(U.s.reflections?.format===5&&action==='refine'){panel('refine');return}
   const engine=['solve','autosolve'].includes(action)?currentEngine('solve'):['refine','joint-refine'].includes(action)?currentEngine('refine'):'default';
   return startJob({engine,action,options:optionsOf(action)})
 }
 case 'engine':{
   const [engine,action]=rest;const entry=U.engines.find(x=>x.id===engine);
   if(!entry?.available)return settings();
   if(engine==='ariadne-do'&&entry.kind==='local')return Do.launch(action);
   if(action==='har'&&engine==='nosphera2')return D.har();
   if(action==='guest')return D.guest();
   if(action==='reference')return D.reference();
   if(entry.kind==='plugin')return D.plugin(engine,action);
   if(action==='symmetry')return D.symmetry(engine);
   if(action==='absolute')return D.absolute(engine);
   if(action==='twins')return D.twins();
   if(action==='testr')return D.partialTwins();
   if(action==='twin-solve')return D.twinSolve();
   if(['solve','autosolve','refine','joint-refine'].includes(action)){
     closeDialog();if(action.includes('solve')){U.solver=engine;if(engine==='ariadne-pro')U.proSolveMethod=action==='solve'?'solve':'studio-pro';else U.solveMethod=action;panel('solve')}else{U.refiner=engine;U.refineTab='options';panel('refine')}return
   }
   return startJob({engine,action,options:{}})
 }
 case 'partial-twins':return D.partialTwins();
 case 'make-overlap':{
   const job=U.job;
   if(job?.project!==U.s.project||job.revision!==U.s.revision||job.action!=='testr')throw Error('数据或模型已经变动，请重新筛查');
   const d=job.details,r=d.laws[+arg];
   await execute(`partialtwin ${r.fraction} ${r.matrix.flat().join(' ')} -t=${d.index_tolerance} -d=${d.tolerance}`);
   closeDialog();U.refineTab='options';panel('refine');return
 }
 case 'sg-exceptions':return D.exceptions(U.job,+arg);
 case 'exception-file':return download(new Blob([JSON.stringify(U.exceptionReport,null,2)],{type:'application/json'}),safeBase()+'-absences.json');
 case 'sg-trial':case 'law-fit':case 'law-solve':{
   const job=U.job;if(!job||job.project!==U.s.project||job.revision!==U.s.revision)throw Error('项目已经改变，请重新筛选');
   const set=(id,value)=>{const x=el('#'+id);if(!x)return;
     if(x.type==='checkbox')x.checked=value;else x.value=value;
     x.dispatchEvent(new Event('change',{bubbles:true}));x.scrollIntoView({block:'nearest'})};
   if(k==='sg-trial'){
     const g=job.details.groups[+arg];const name=g.spacegroup||g.group;
     closeDialog();U.solver=job.engine;U.proSolveMethod='studio-pro';U.solveMethod='autosolve';panel('solve');set('phase-sg',name);
     toast('试解空间群  '+name);return
   }
   const law=job.details.laws[+arg];if(k==='law-solve')return D.twinSolve(law.matrix);
   closeDialog();U.refiner=law.metric_error>1e-7||!U.engines.find(x=>x.id==='ariadne-pro')?.available?'rust':U.defaults.refine;
   if(!['rust','ariadne-pro'].includes(U.refiner))U.refiner='rust';
   U.refineTab='options';panel('refine');
   el('#twin-law').closest('details').open=true;
   set('twin-law',law.matrix.flat().join(' '));
   const part=clip(law.fraction,0.001,0.999);
   set('fractions',fmt(1-part,8)+' '+fmt(part,8));set('merge-rule','none');
   el('#twin-law').focus();return
 }
 case 'refresh-jobs':return refreshJobs();
 case 'do-start':return U.doStart();
 case 'do-pick':{const op=el('#do-op');op.value=arg;op.onchange();return}
 case 'do-level':return U.doFilter(arg);
 case 'do-table':return Do.exportTable(arg);
 case 'do-again':return Do.launch(U.job.action);
 case 'do-map':{
   await mutate('job-map',{id:U.job.id});closeDialog();
   U.mapKind=U.s.grid.kind;tab('density');return
 }
 case 'do-site':{
   if(U.job.project!==U.s.project||U.job.revision!==U.s.revision)throw Error('请先返回计算时的项目和版本');
   return actOn('adp-site:'+arg,node)
 }
 case 'job':return jobDialog(arg);
 case 'cancel':return cancelJob(arg);
 case 'job-file':return jobFile(arg);
 case 'preview-job':return previewJob();
 case 'return-preview':return returnPreview();
 case 'apply-job':return applyJob();
 case 'job-compare':case 'compare':{
   const t=await api('compare',k==='job-compare'?{id:U.job.id}:{});closeDialog();result('同名位点变化',t);return
 }
 case 'repeat-check':return renderPanel();
 case 'check-now':return panel('check');
 case 'issue':{
   const item=U.checks[+arg];await pick(item.sites,false);if(item.sites.length)viewer.fit(true);return
 }
 case 'console':el('#output').hidden||U.output?.name!=='操作历史'?showHistory():el('#output').hidden=true;return;
 case 'rerun':qLine().value=U.s.history[+arg].command;qLine().focus();return;
 case 'out-close':el('#output').hidden=true;return;
 case 'out-expand':el('#output').classList.toggle('big');return;
 case 'chemistry':return D.chemistry();
 case 'chem':{const line=D.chemLine(arg);await execute(line);closeDialog();return}
 case 'out-json':case 'out-csv':return resultFile(arg||k.slice(4));
 case 'reciprocal-table':return D.reflections();
 case 'hkl-review':case 'hkl-compare':closeDialog();return execute(k==='hkl-review'?'hklbrush':'testhklf');
 case 'types-apply':case 'types-undo':{
   const o=U.output,d=o?.payload;
   if(o?.revision!==U.s.revision||o?.project!==U.s.project||d?.kind!=='atom-types')throw Error('模型已改变，请重新检查元素');
   if(k==='types-undo'){
     if(!/^(f?ata1?)\b/i.test(U.s.undo||''))throw Error('请在操作历史中核对上一步');
     await execute('undo');el('#output').hidden=true;return
   }
   const list=all('#output-data [data-brush]:checked').map(x=>x.dataset.brush);
   if(!list.length)throw Error('请先勾选要采用的元素类型');
   return execute(d.reapply+' -sites='+list.join(','))
 }
 case 'brush-row':case 'brush-apply':case 'brush-undo':{
   const o=U.output,d=o?.payload;
   if(o?.revision!==U.s.revision||o?.project!==U.s.project||d?.kind!=='hklbrush')throw Error('当前数据已更改，请重新筛查');
   if(k==='brush-row')return D.reflections({hkl:d.candidates.find(x=>x.index===+arg).hkl,focus:+arg,start:0});
   if(k==='brush-undo'){
     if(!/^hklbrush\b/i.test(U.s.undo||''))throw Error('请在操作历史中核对上一步');
     await execute('undo');el('#output').hidden=true;return
   }
   const list=[...document.querySelectorAll('#output-data [data-brush]:checked')].map(x=>x.dataset.brush);
   if(!list.length)throw Error('请先勾选需要排除的观测');
   return execute(`hklbrush -a -r=${d.ratio_limit}${d.friedel?' -f':''} -rows=${list.join(',')}`)
 }
 case 'sponge-hide':return execute('sponge.clear',{refit:true});
 case 'sponge-refresh':return execute('sponge.analyse');
 case 'sponge-show':case 'sponge-fit':case 'sponge-accept':{
   const o=U.output,d=o?.payload;
   if(o?.revision!==U.s.revision||o?.project!==U.s.project||d?.kind!=='crystalline-sponge'||d.added!=null)throw Error('模型已变化，请重新分析晶体海绵');
   const index=Number(arg),rows=index?d.ligands.filter(x=>x.index===index):d.ligands;
   if(!rows.length)throw Error('没有匹配的配体');
   const exact=(index?' '+index:'')+' -tol='+d.tolerance+(d.use_grid?'':' -nomap');
   if(k==='sponge-show')return execute('sponge.preview'+exact);
   if(k==='sponge-accept'){
      const rule=val('sponge-rule'),hydrogen=checked('sponge-h');
      const line='sponge.fit_ligands'+exact+(rule?' '+rule:'')+(hydrogen?' -h':'');
      await execute(line);closeDialog();
      const refs=rows.flatMap(x=>x.references||[]).map(pickData);
      if(refs.length)await pick([...new Map([...selected(),...refs].map(p=>[key(p),p])).values()],false);
      viewer.fit(true);return
   }
   const partial=rows.some(v=>v.matched&&v.missing),missing=rows.reduce((s,v)=>s+v.missing,0);
   const form=`<p>将补全 ${rows.filter(v=>v.missing).length} 个 TPT 配体，新增 ${missing} 个非氢位点。</p>
       <label class="field mt"><span>几何处理</span>${select('sponge-rule',[['','保留拟合坐标'],['-r','DFIX、DANG 与 FLAT',partial],['-rc','AFIX 66 刚体环',partial]],'','几何处理')}</label>
       <label class="check mt"><input type="checkbox" id="sponge-h">为新增吡啶碳添加骑乘氢</label>
       <p class="hint mt">${partial?'部分环已有坐标，补全时保留原有位点和约束。':'可在精修后检查配体几何和残差峰谷。'}整次补全可用撤销恢复。</p>`;
   openDialog('补全 TPT 配体',form,'',btn('close','取消')+btn('sponge-accept:'+index,'加入模型','plus','primary'));
   el('#sponge-rule').onchange=()=>{const h=el('#sponge-h');h.disabled=val('sponge-rule')==='-rc';if(h.disabled)h.checked=false};
   return
 }
 case 'reflection-find':return D.reflections({hkl:arg.split(',').map(Number)});
 case 'rest-site':{
    const out=U.output;
    if(out?.project!==U.s.project||out?.revision!==U.s.revision)throw Error('模型已更改，请重新检查限制');
    const sites=out.payload.groups[+arg]?.sites;
    if(sites?.length){await pick(sites,false);viewer.fit(true)}
    return
 }
 case 'lst-find':return D.reflections({hkl:arg.split(',').map(Number),equivalent:true,friedel:U.output?.payload?.params?.friedel_merged===true});
 case 'omit':return execute('omit '+val('omit-hkl'));
 case 'map-calculate':{
    const kind=val('map-kind');U.mapKind=kind;U.step=readN('map-step');U.probe=readN('probe',U.probe??1.2);
    const command=kind==='mask'?`mask ${U.probe} ${U.step} ${readN('mask-cycles',10)}`:['void','calcsolv'].includes(kind)?`${kind} ${U.probe} ${U.step}`:`map ${kind} ${U.step}`;
    toast('计算网格…','busy',1000);return execute(command)
 }
 case 'void-peak':case 'peak':{
   if(k==='void-peak'&&(U.output?.project!==U.s.project||U.output?.revision!==U.s.revision))throw Error('模型已变化，请重新积分');
   const p=k==='peak'?U.s.grid.peaks[+arg]:{p:U.output.payload.components[+arg].peak_frac};
   focusDensity(p.p,p.rank===1?U.s.grid.info.extrema?.[p.value>0?1:0]:null);return
 }
 case 'powder':return execute('powder '+['lambda','lo','hi','step','width'].map(id=>readN('pxrd-'+id)).join(' '));
 case 'pxrd-table':case 'pxrd-csv':case 'pxrd-svg':return powderAction(k.slice(5));
 case 'picture':return E.pictureDialog();
 case 'capture':return E.picture();
 case 'export':if(arg)return E.exportFormat(arg);return E.exportDialog();
 case 'close':return closeDialog();
 default:return D.action(k,arg,node);
 }
}
function bindings(){
 matchMedia('(max-width:900px)').addEventListener('change',e=>{
   el('#desk').classList.toggle('closed',e.matches);
   if(U.preview)U.preview.original.closed=e.matches;
 });
 document.addEventListener('pointerdown',e=>{
   if(!e.target.closest('#popover'))D.closePop();
   if(!e.target.closest('#console'))dismissSuggestions();
 });
 document.addEventListener('click',e=>{
   const t=e.target.closest('[data-do],[data-cmd],[data-site]');if(!t||t.disabled)return;
   if(t.closest('#popover'))D.closePop();
   if(t.hasAttribute('data-site')){
     const i=+t.dataset.site;
     scheduled(async()=>{if(t.closest('#dialog'))closeDialog();const q=U.s.scene.atoms.find(q=>q.site===i&&q.primary);
       if(q)await pick(extend([q],e.shiftKey||e.metaKey||e.ctrlKey));else await pick([i]);});return
   }
   const id=t.dataset.do||(t.hasAttribute('data-cmd')?'cmd:'+t.dataset.cmd:null);
   if(id)scheduled(()=>actOn(id,t));
 });
 document.addEventListener('change',e=>{
   const t=e.target;
   scheduled(async()=>{
    if(t.dataset.look){
      const settings=lookPatch(t);
      if(!settings){redraw();throw Error('请输入有效范围内的数值')}
      try{await mutate('appearance',{settings},{noPanel:true})}catch(err){redraw();throw err}
      return
    }
    if(t.id==='cycles'){if(U.panel==='solve'){if(el('#phase-sg'))U.rustCycles=+t.value;else U.autoCycles=+t.value}else U.cycle=+t.value}
    if(t.id==='cycle-metric')return cycleAction('metric:'+t.value);
    if(t.id==='fit-base'||t.id==='fit-metric')return fitAction(t.id,t.value);
    if(t.id==='merge-mode'){el('#merge-rule').disabled=+t.value<2;el('#merge-warning').hidden=U.s.centrosymmetric||+t.value<3}
    if(t.id==='bond-order')return execute('bondorder '+t.value);
    if(t.id==='labels')await execute('labels '+t.value);
    if(t.id==='font-size')await execute('setfont '+t.value);
    if(t.id==='refiner'||t.id==='solver'){U[t.id]=t.value;renderPanel()}
    if(t.id==='solve-method'){if(val('solver')==='ariadne-pro')U.proSolveMethod=t.value;else U.solveMethod=t.value;renderPanel()}
    if(U.preview&&t.id==='candidate-level'){
      U.maps.level=+t.value;
      if(U.tab!=='density')tab('density');else await viewer.renderMap();
      return
    }
    if(U.preview&&t.id==='candidate-style'){U.preview.state.view.style=t.value;redraw();return}
    if(t.id==='map-kind'){U.mapKind=t.value;renderPanel()}
    if(['map-pos','map-neg','wire','opacity','map-range','iso'].includes(t.id)){
      Object.assign(U.maps,{positive:checked('map-pos'),negative:checked('map-neg'),mesh:checked('wire'),alpha:readN('opacity'),range:val('map-range'),level:readN('iso',3)});
      if(U.s.grid){await viewer.renderMap();stageChrome()}
    }
    if(t.id.startsWith('rec-')){
      const layer=val('rec-layer'),reorient=layer!==U.rec.layer;
      Object.assign(U.rec,{layer,index:readN('rec-index'),snr:readN('rec-snr',-1000),color:val('rec-color'),scale:readN('rec-size'),excluded:checked('rec-excluded')});
      if(viewer.hklData){viewer.renderHKL();if(reorient&&layer!=='all')viewer.orient({along:U.s.basis['hkl'.indexOf(layer)]});else if(reorient)viewer.fit(false,true)}
    }
    await D.changed(t)
   })
 });
 el('#dialog').addEventListener('close',()=>{delete el('#dialog').dataset.job});
 document.addEventListener('input',e=>{
   if(e.target.dataset.look&&!U.preview){
     const patch=lookPatch(e.target);if(!patch)return;
     const view={...U.s.view,...patch};
     if(patch.style)view.site_style={};
     if(patch.colors)view.colors={...U.s.view.colors,...patch.colors};
     viewer.update({...U.s,view});return
   }
   if(e.target.id==='site-filter'){U.siteFilter=e.target.value;refreshList()}
   if(e.target.id==='opacity'){U.maps.alpha=readN('opacity');for(const m of viewer.density.children)m.material.opacity=U.maps.alpha;viewer.draw()}
 });
 el('#files').onchange=()=>{const f=[...el('#files').files];el('#files').value='';if(f.length)scheduled(()=>D.files(f,U.fileMode,undefined,U.fileOptions))};
 let depth=0;
 document.addEventListener('dragenter',e=>{if(e.dataTransfer.types.includes('Files')){e.preventDefault();depth++;el('#drop').hidden=false}});
 document.addEventListener('dragover',e=>e.preventDefault());
 document.addEventListener('dragleave',()=>{if(--depth<=0){depth=0;el('#drop').hidden=true}});
 document.addEventListener('drop',e=>{e.preventDefault();depth=0;el('#drop').hidden=true;const f=[...e.dataTransfer.files];if(f.length)scheduled(()=>D.files(f,'open'))});
 keyboard();splitter()
}
// The same document may be driven from an SDK or a second local window.
// Preserve in-progress text and candidate previews. Revision guards stay active.
function watchDocument(){
 let failed=0;
 const paused=()=>document.hidden||U.preview||el('#dialog').open||running||
   document.activeElement?.matches('input,textarea,select,[contenteditable=true]')||!el('#popover').hidden;
 async function poll(){
   try{
     if(paused())return;
     const change=await api('changes');
     if(change.serial>U.s.serial&&!paused()){
       await scheduled(async()=>{
         if(paused()||change.serial<=U.s.serial)return;
         const next=await api('state');
         if(paused()||next.serial<=U.s.serial)return;
         const switched=next.project!==U.s.project;
         consume({state:next},{refit:switched,quiet:true});
         if(next.view.mode)U.tool=next.view.mode.split(' ')[0];
         if(next.grid&&U.tab==='density')redraw();
       })
     }
     if(change.latest_job&&change.latest_job!==U.jobs[0]?.id)await refreshJobs();
     failed=0
   }catch(e){
     if(++failed===2)showError(e)
   }finally{
     if(document.querySelector('#desk'))setTimeout(poll,failed?8000:document.hidden?4500:1400)
   }
 }
 setTimeout(poll,1400)
}
async function init(){
 const h=await api('hello');U.s=h.state;U.catalog=h.commands;U.application=h.application;U.defaults=h.engines.default;U.engines=h.engines.engines;
 U.events={panel,status,consume,mutate,syncCamera,execute,redraw,tab,pick,startJob,actOn,scheduled,renderJobs};
 viewer=new Viewer(el('#canvas-wrap'),{
    pick:(...a)=>scheduled(()=>clickPoint(...a)),context:(...a)=>scheduled(()=>context(...a)),command:(q,state)=>scheduled(()=>{if(state&&state!==U.s)throw Error('结构或选区已改变，请重新拖动');return execute(q)}),
    box:(picks,add)=>scheduled(()=>U.tab==='reciprocal'?result('所选反射',picks.map(p=>({hkl:p.hkl,i:p.I,sigma:p.sigma,row:p.row}))):pick(extend(picks,add)))
 });
 const symbols=document.createElement('datalist');symbols.id='symbols';document.body.append(symbols);
 api('elements').then(x=>symbols.innerHTML=Object.keys(x).map(s=>'<option>'+esc(s)+'</option>').join('')).catch(showError);
 window.addEventListener('studio-menu',event=>{
   const task=event.detail;
   if(typeof task!=='string')return;
   const editor=document.activeElement?.closest('input,textarea,[contenteditable]');
   const text={'cmd:undo':'undo','cmd:redo':'redo','cmd:sel all':'selectAll'}[task];
   if(editor&&text){
     if(text==='selectAll'&&editor.select)editor.select();else document.execCommand(text);
     return
   }
   if(task==='reload-state')return scheduled(async()=>{
     if(el('#dialog').open){toast('已打开文件。关闭对话框后切换到新项目。');return}
     leavePreview();U.tab='structure';U.panel='home';consume({state:await api('state')},{refit:true,quiet:true})
   });
   if(el('#dialog').open&&task!=='quit')return;
   scheduled(()=>actOn(task))
 });
 U.view=viewer;U.tool=U.s.view.mode.split(' ')[0];initialChrome();U.book=commandBook(h.favorites);bindings();redraw();viewer.flushFrame();el('#curtain').hidden=true;
 await refreshJobs();watchDocument()
}
init().catch(e=>{console.error(e);el('#curtain').textContent=e?.message||String(e)})
