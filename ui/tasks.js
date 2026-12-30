import {U,el,esc,fmt,num,icon,iconButton,btn,select,check,field,input,sub,hint,empty,table,row,api,rpc,metrics,guard,readN,checked,val,toast,showError,openDialog,closeDialog,fetchFile,download,safeBase} from './common.js';
import {doResults,bindResults,fitOptions} from './ariadne-do.js';
import {comparison,haveResult,units} from './quality.js';
import {diffraction,guestResults} from './diagnostics.js';
import {readout,restraintTable} from './results.js';
const actions={workflow:'计算脚本',har:'Hirshfeld 原子精修',testr:'部分重叠孪晶',guest:'N₂O 客体定位',twins:'孪晶筛查','twin-solve':'P1 孪晶求解',solve:'求解',refine:'精修','joint-refine':'联合精修',autosolve:'求解并精修',absolute:'绝对结构',symmetry:'空间群候选',inspect:'模型读入',capabilities:'计算能力',check:'验证',reference:'对照',analyze:'分析',map:'计算图',report:'报告'};
const status={running:'计算中',succeeded:'已完成',failed:'失败',cancelled:'已取消',cancelling:'停止中'};
const refinementLabels={evaluation:'仅计算',not_converged:'未收敛',rank_deficient:'参数秩不足',converged:'已收敛'};
export const fitLabel=j=>refinementLabels[j?.refinement?.state]||'';
const jobState=j=>(j.applied?'已采用'+(fitLabel(j)?' · ':''):'')+(fitLabel(j)||(j.applied?'':status[j.status]));
const fitIssue=j=>['not_converged','rank_deficient'].includes(j.refinement?.state);
const badgeClass=j=>fitIssue(j)?'warn':j.status==='failed'?'error':j.status==='succeeded'?'ok':'accent';
export const jobText=j=>{
 const entry=U.engines.find(x=>x.id===j.engine);
 return [(j.engine==='studio'?'工作台':entry?.title||j.engine),entry?.schemas?.[j.action]?.title||actions[j.action]||j.action].join(' ')
};
export function engineSelect(action,selected,id){
 return select(id,U.engines.filter(e=>e.actions.includes(action)).map(e=>{
   const incompatible=(U.s?.probe!=='xray'||U.s?.custom_sfac)&&['ariadne-pro','ariadne-do','shelxs','shelxt'].includes(e.id)||U.s?.probe==='electron'&&e.id==='shelxl';
   const intensity=U.s?.tsc&&e.id!=='rust'&&['refine','joint-refine'].includes(action);
   return [e.id,e.title+(intensity?' · 需 '+U.s.intensity_controls.join(' / '):incompatible?' · 散射模型不符':e.available?'':e.kind==='reserved'?' · 接口预留':' · 未配置'),!e.available||incompatible||Boolean(intensity)]
 }),selected,'计算引擎')
}
const numbers=q=>q.trim().split(/[\s,;，]+/).filter(Boolean).map(x=>{const n=Number(x);if(!Number.isFinite(n))throw Error('数值无效 '+x);return n});
export function optionsOf(action){
 const o={};
 if(el('#cycles')){o.cycles=readN('cycles');if(action==='autosolve'){if(el('#phase-sg'))U.rustCycles=o.cycles;else U.autoCycles=o.cycles}else U.cycle=o.cycles}
 if(['solve','autosolve'].includes(action)){
   if(val('solver')==='ariadne-pro'&&action==='autosolve')o.workflow=val('solve-method')==='studio-pro'?'studio-pro':'p1';
   if(el('#algorithm')){
      o.algorithm=val('algorithm');o.trials=readN('trials');o.iterations=readN('iterations');o.seed=readN('seed');o.expand=checked('expand-obs');
      if(el('#phase-sg')){
         const sg=val('phase-sg').trim();if(sg&&sg!=='Custom')o.spacegroup=sg;
         o.keep=readN('keep');o.adaptive=checked('adaptive');o.type_elements=checked('type-elements');delete o.expand;
         if(action==='autosolve'){o.anisotropic=checked('anisotropic');o.disorder=checked('disorder');o.mixed=o.disorder;o.add_hydrogens=checked('add-hydrogens')}
      }
      if(val('sg-candidates'))o.groups=val('sg-candidates').split(';').map(x=>x.trim()).filter(Boolean);
   }
 }else if(action==='refine'||action==='joint-refine'){
    if(val('refiner')==='ariadne-do'&&U.engines.find(e=>e.id==='ariadne-do')?.kind==='local')return {...o,...fitOptions(action==='joint-refine')};
    if(el('#xyz')){
      for(const n of ['xyz','adp','occupancy','controls','merge'])if(el('#'+n))o[n]=checked(n);
      if(el('#merge-mode'))o.merge_mode=readN('merge-mode');
      if(el('#merge-rule')&&o.merge_mode>=2)o.merge_method=val('merge-rule');
      if(el('#weights'))o.weight_cycles=readN('weights',4);o.hydrogens=val('hydrogens');
      if(el('#rotors'))o.rotors=checked('rotors');
      if(el('#rust-wght')){
         if(val('rust-wght')){o.wght=numbers(val('rust-wght'));if(!o.wght.length||o.wght.length>6)throw Error('权重支持一到六项数值，按 a b c d e f 排列')}
         o.scan_rotors=checked('scan-rotors');o.positive_adp=checked('positive-adp');if(checked('scale-esd'))o.covariance='gof';
      }
      if(val('twin-law')){
         const m=numbers(val('twin-law'));if(m.length%9!==0)throw Error('每个孪晶操作需要 9 个矩阵元素');
         o.twin_laws=[];for(let i=0;i<m.length;i+=9)o.twin_laws.push([m.slice(i,i+3),m.slice(i+3,i+6),m.slice(i+6,i+9)]);
      }
      if(val('fractions')){
        o.fractions=numbers(val('fractions'));if(Math.abs(o.fractions.reduce((a,b)=>a+b,0)-1)>1e-6)throw Error('各畴分数之和应为 1')
      }
      o.fit_fractions=checked('fit-fractions');o.same_phase=checked('same-phase');
    }
    if(action==='joint-refine'&&!o.same_phase)throw Error('请确认重叠分量属于同一物相');
    if(el('#acta')){o.acta=checked('acta');o.list=readN('list-value')}
 }else if(action==='symmetry'){
    const list=[...new Set(['P 1','P -1',...(U.s.group==='Custom'?[]:[U.s.group]),'P 21/c','P 21/n','P 21','C 2/c','P 21 21 21','P n m a','I 4/m','R -3:H','P 63/m','F m -3 m'])];
    o.groups=val('sg-list')?val('sg-list').split(';').map(x=>x.trim()).filter(Boolean):list;
 }
 return o
}
const inFlight=j=>['running','cancelling'].includes(j.status);
function pointName(j,p){
 if(p.stage==='initial')return '起始模型';
 if(p.stage==='scan')return '旋转扫描';
 if(p.stage==='weights')return '第 '+p.cycle+' 轮权重 · 起点';
 if(p.stage==='outer')return '第 '+p.cycle+' 轮权重';
 return ((j.phase?.engine||j.engine)==='ariadne-pro'&&p.cycle?'权重 '+p.cycle+' · ':'')+'第 '+p.step+' 步'
}
function liveFit(j,detail=false){
 if(j.listening===undefined)return '';
 if(!j.listening)return hint('此项目已隐藏实时指标。用 SetOlex2RefinementListener(on) 开启。');
 const p=j.progress?.latest;
 const stage=j.phase?hint('步骤 '+j.phase.index+' / '+j.phase.total+'　'+j.phase.line):'';
 if(!p)return stage||hint(j.status==='cancelling'?'正在停止精修…':'等待引擎返回第一组拟合指标…');
 const values=[['R1 (gt)',p.r1_gt,5],['wR2',p.wr2,5],['GoF',p.gof,4]].filter(t=>Number.isFinite(t[1]));
 const last=stage+`<div class="fit-now"><div class="between meta"><span>${esc(pointName(j,p))}</span><span>${p.evaluations?'求值 '+p.evaluations+' 次':'实时'}</span></div>
  <div class="metrics tight">${values.map(([name,value,d])=>`<div><span>${name}</span><strong>${fmt(value,d)}</strong></div>`).join('')}</div></div>`;
 if(!detail)return last;
 const rows=(j.progress.recent||[p]).slice(-8).reverse();
 const cols=[['r1_gt','R1 (gt)',6],['r1_all','R1 (all)',6],['wr2','wR2',6],['gof','GoF',4]].filter(([key])=>rows.some(r=>Number.isFinite(r[key])));
 return last+`<div class="section">${sub('最近的拟合记录','<small>最新在上</small>')}${table(['阶段',...cols.map(c=>c[1])],rows.map(r=>[esc(pointName(j,r)),...cols.map(([k,,d])=>fmt(r[k],d))]))}${hint('当前指标随精修更新。计算完成后可查看完整的收敛过程及差值峰谷。')}</div>`
}
export function jobsPanel(){
 const head=`<section class="thin">${sub('本次会话','<small>'+num(U.jobs.length)+' 个任务</small>')}${hint('点击任务查看输入、运行记录、候选模型和输出文件。')}</section>`;
 const cards=U.jobs.map(j=>`<section><button class="tile" data-do="job:${j.id}">
 <span class="tile-main"><strong>${esc(jobText(j))}</strong><small>${esc(j.name)}　v${j.revision}　<span data-elapsed="${j.id}">${fmt(j.elapsed,1)}</span> s</small></span>
 <span class="badge ${badgeClass(j)}">${jobState(j)}</span>${icon('chevron-right',14)}</button>
 ${inFlight(j)?`<div data-live="${j.id}">${liveFit(j)}</div>`:''}
 ${j.model?.metrics?.r1!=null?row('R1  /  wR2',fmt(j.model.metrics.r1,5)+' / '+fmt(j.model.metrics.wr2,5)):''}
 ${j.model?.metrics?.r_int!=null?row('Rint  /  Rσ',fmt(j.model.metrics.r_int,4)+' / '+fmt(j.model.metrics.r_sigma,4)):''}
 ${j.model?.metrics?.residual?.some(Number.isFinite)?row('Max peak  /  Min hole',fmt(j.model.metrics.residual[1],3)+' / '+fmt(j.model.metrics.residual[0],3)):''}
 ${j.status==='running'?btn('cancel:'+j.id,'停止','square','danger sm mt'):''}</section>`).join('');
 return ['计算任务',head+(cards||empty('暂无任务','从求解、精修或检查面板启动计算。')),btn('settings','查看引擎配置','plug','wide'),iconButton('refresh-jobs','刷新','refresh-cw')];
}
let timer=null,refreshId=0;
function replaceLive(node,job,detail){
 if(!node)return;
 const key=JSON.stringify([job.listening,job.status,job.phase,job.progress?.latest]);
 if(node.dataset.point!==key){
   const left=el('.scroll-table',node)?.scrollLeft;
   node.innerHTML=liveFit(job,detail);node.dataset.point=key;
   if(left&&el('.scroll-table',node))el('.scroll-table',node).scrollLeft=left
 }
}
export async function refreshJobs(){
 const request=++refreshId;
 clearTimeout(timer);timer=null;
 const prev=new Set(U.jobs.filter(inFlight).map(j=>j.id));
 const signature=jobs=>jobs.map(j=>j.id+'-'+j.status+String(j.applied)).join(',');
 const prior=signature(U.jobs),jobs=await api('jobs');
 if(request!==refreshId)return;
 U.jobs=jobs;
 const active=jobs.filter(inFlight);
 if(signature(jobs)!==prior)U.events.renderJobs();
 else for(const j of active){
   const box=el('[data-elapsed="'+j.id+'"]');if(box)box.textContent=fmt(j.elapsed,1);
   replaceLive(el('[data-live="'+j.id+'"]'),j,false)
 }
 const dialog=el('#dialog');
 if(active.length){
   timer=setTimeout(()=>refreshJobs().catch(showError),document.hidden?1500:450);
   const current=dialog.open&&active.find(j=>j.id===dialog.dataset.job);
   if(current){
     const j=current.listening?await api('job-progress',{id:current.id}):current;
     if(request!==refreshId)return;
     if(dialog.open&&dialog.dataset.job===j.id&&inFlight(j)){
       const badge=el('#running-status');if(badge)badge.textContent=jobState(j)+'　'+fmt(j.elapsed,1)+' s';
       const cancel=el('[data-do="cancel:'+j.id+'"]',dialog);
       if(cancel)cancel.disabled=j.status!=='running';
       replaceLive(el('#running-details'),j,true)
     }
   }
 }else if(el('#toast').classList.contains('busy'))el('#toast').hidden=true;
 for(const j of jobs){
   if(prev.has(j.id)&&!inFlight(j)){
     if(!U.preview&&((dialog.open&&dialog.dataset.job===j.id)||(j.project===U.s.project&&!dialog.open))){
       await jobDialog(j.id)
     }else toast(jobText(j)+' · '+jobState(j),j.status==='failed'?'error':'')
   }
 }
}
// The serial UI queue must stay available for Stop, document changes and
// camera interaction. A command can wait without locking those controls.
export async function waitEvent(p){
 if(p.ms!=null)return new Promise(resolve=>setTimeout(resolve,p.ms));
 if(!p.id)return new Promise(resolve=>requestAnimationFrame(()=>requestAnimationFrame(resolve)));
 for(;;){
   const j=await api('job-progress',{id:p.id});
   if(!inFlight(j)){
     await refreshJobs();
     if(j.status==='failed')throw Error(j.error||'计算失败');
     return
   }
   await new Promise(resolve=>setTimeout(resolve,450))
 }
}
export async function startJob(req){
 if(!req.engine)req.engine='default';
 const j=await api('run',{...guard(),...req});
 closeDialog();U.jobs.unshift(j);
 toast('已启动 '+jobText(j),'busy',2100);
 U.events.panel('jobs');
 await refreshJobs()
}
export async function cancelJob(id){await api('cancel',{id});await refreshJobs()}
export async function jobDialog(id){
 const j=await api('job',{id});U.job=j;
 const active=['running','cancelling'].includes(j.status);
 const own=j.project===U.s.project,canApply=own&&U.s.revision===j.revision&&!j.applied;
 const a=j.model?.metrics;
 const b=j.baseline||{};
 U.jobBefore=b;
 let body=`<div class="between"><span class="flex">${icon('file',16)}${esc(j.name)} <small>v${j.revision}</small></span><span class="badge ${badgeClass(j)}"${active?' id="running-status"':''}>${jobState(j)}　${fmt(j.elapsed,2)} s</span></div>`;
 if(active)body+=`<div id="running-details" aria-live="polite">${liveFit(j,true)}</div>`;
 if(j.error)body+=`<pre class="msg error mt">${esc(j.error)}</pre>`;
 if(j.model){
    body+=`<div class="section">${row('候选',esc(j.model.group)+'　'+num(j.model.atoms)+' 个位点')}${row('化学式',esc(j.model.formula))}</div>`;
    if(haveResult(a)){
       body+=comparison(b,a,j.details?.quality?.unit||units(U.s),j.details?.baseline,j.can_map);
       body+='<div class="actions mt">'+(j.can_map?btn('candidate-stats:metrics','全部指标','list-checks','text'):'')+(j.can_map&&a.fit_parameters?btn('candidate-stats:parameters','参数与误差','list-checks','text'):'')+(j.can_map&&a.trace?.rows?.length?btn('candidate-stats:cycles','收敛过程','chart-spline','text'):'')+btn('job-stats-csv','导出指标 CSV','download','text')+
         (own&&['refine','joint-refine','har'].includes(j.action)?btn('job-compare','比较原子位移','git-compare','text'):'')+'</div>';
    }
    const choices=(j.files||[]).filter(n=>n.match(/^candidate-\d+\.cif$/)||n.match(/^job[^.]+\.res$/));
    if(choices.length)body+=`<div class="mt">${field('模型文件',select('candidate',[['','首选结果'],...choices.map(name=>{const c=j.details?.candidates?.find?.(q=>q?.file===name);return c?[name,(c.method==='ariadne-pro'?'Pro 精修':c.method)+'  ·  R1 '+fmt(c.r1,5)+'  ·  '+name]:name})],''))}</div>`;
    if(!canApply)body+=hint(j.applied?'已采用，可用撤销返回之前的模型。':'项目或版本已改变，可导出候选模型单独查看。')
 }
 if(j.details?.ariadne_do)body+=doResults(j);
 if(j.notes?.length)body+=`<div class="msg warn mt">${j.notes.map(esc).join('<br>')}</div>`;
 if(j.details){
   if(j.refinement?.state==='rank_deficient')body+='<p class="msg warn mt">存在无法独立确定的参数组合。请检查占位、位移参数及相互依赖的约束，再评估不确定度。</p>';
   else if(j.refinement?.state==='not_converged')body+='<p class="msg warn mt">精修尚未收敛。建议比较原子位移与残差变化，检查分子几何和迭代次数。</p>';
   else if(j.details.status==='no_converged_identifiable_model')body+='<p class="msg warn mt">没有同时满足收敛和满秩判据的结果，请检查输入和参数。</p>';
   const motion=j.details.geometry_parameters,variables=j.details.shelx_variables;
   if(motion){
      const keys=[['rigid','刚体'],['copies','同构副本'],['rotors','旋转或变长组'],['riding_geometry','随邻键更新']];
      const list=keys.filter(([k])=>motion[k]).map(([k,title])=>title+' '+num(motion[k])).join('　');
      if(list)body+=hint(list)
   }
   if(variables?.length)body+='<details class="mt" open><summary>自由变量 · '+num(variables.length)+'</summary>'+
       table(['编号','精修值','标准不确定度'],variables.map(t=>['FVAR '+num(t.number),fmt(t.value,7),fmt(t.su,7)]))+'</details>';
   if(j.details.correlations?.length&&j.details.parameter_names?.length){
      const names=j.details.parameter_names;
      const rows=j.details.correlations.filter(x=>Array.isArray(x)&&names[x[0]]&&names[x[1]]&&Number.isFinite(x[2]));
      if(rows.length)body+=`<details class="mt"><summary>参数相关性 · |r| > 0.70 · ${rows.length} 对</summary>
       ${table(['参数一','参数二','相关系数'],rows.map(([i,k,v])=>[esc(names[i]),esc(names[k]),fmt(v,5)]),'q-correlations')}
       ${hint('按相关系数绝对值降序排列，最多保留 200 对。名称采用精修器的独立参数。')}</details>`
   }
   const limits=j.details.shelx_restraints;
   if(limits?.groups?.length){
      const flag=limits.max>=4,summary='限制残差 · '+limits.rows+' 行　最大 |Δ/σ| '+fmt(limits.max,2);
      body+=`<details class="mt" ${flag?'open':''}><summary>${esc(summary)}</summary>${restraintTable(limits)}</details>`
   }
   if(['refine','joint-refine'].includes(j.action)&&j.details.history?.length){
     const ws=j.engine==='ariadne-pro';
     const trace=[...(j.details.initial?[j.details.initial]:[]),...j.details.history].filter(x=>Number.isFinite(x.wr2));
     if(trace.length>1){
       const a=trace[0],b=trace.at(-1);
       const badge=[a.r1_all,b.r1_all].every(Number.isFinite)&&b.r1_all>a.r1_all&&b.wr2<a.wr2?hint('本轮 wR2 降低，全部反射的 R1 升高。建议查看弱反射、权重与位点变化。'):'';
       body+=`<details class="mt"${badge?' open':''}><summary>${ws?'权重迭代':'精修迭代'} · ${trace.length-1} 轮</summary>${table(['轮次','R1 (gt)','R1 (all)','wR2'],trace.map((x,i)=>[i?(x.outer_cycle||x.cycle||i):'初始',fmt(x.r1_gt,6),fmt(x.r1_all,6),fmt(x.wr2,6)]))}</details>${badge}`;
     }
   }
   if(j.details.har&&j.action==='har'){
     const h=j.details.har,rows=h.history,last=rows.at(-1);
     const note=h.mode==='pyscf'?(h.converged?'已收敛':h.limit===h.history.length?'已到轮数上限':'保留当前坐标'):'单轮散射表';
     body+=`<div class="section">${sub('波函数与精修',`<span class="badge">${note}</span>`)}
       ${row('计算方法',esc(h.description))}${row('散射表分辨率',fmt(h.cutoff_A,4)+' Å')}
       ${last?.scattering?.hirshfeld!=null?row('Hirshfeld 电子数',fmt(last.scattering.hirshfeld,4)):''}
       ${table(['轮次','E / Eh','R1','wR2','最大 Δr / Å','最大 ΔU / Å²'],rows.map(t=>[t.round,fmt(t.scf?.energy_Eh,6),fmt(t.R1,6),fmt(t.wR2,6),fmt(t.maximum_move_A,6),fmt(t.maximum_delta_U_A2,6)]))}
       <div class="actions mt">${btn('job-file:scatterers.tscb','散射表','download','sm')}${h.wavefunction?btn('job-file:molecule.wfn','波函数','download','sm'):''}${btn('job-file:cycles.json','迭代记录','download','sm')}</div></div>`
   }
   if(j.details.guest&&j.action==='guest')body+=guestResults(j.details.guest);
   else if(j.details.text)body+=`<pre class="msg mt">${esc(j.details.text)}</pre>`;
   else if(!j.model)body+=diffraction(j,canApply)??`<div class="section">${readout(j.details.groups||j.details)}</div>`;
   if(j.details.corrections){
     const c=j.details.corrections,p=Object.entries(c.parameters||{});
     body+='<div class="section">'+sub('精修修正项')+
       (c.coverage?c.coverage.matched.map((n,i)=>row('FAB 匹配'+(c.coverage.matched.length>1?' · 畴 '+(i+1):''),num(n)+' / '+num(c.coverage.total[i]))).join(''):'')+
       (c.wght?row('WGHT',esc(c.wght.map(x=>Number(x.toPrecision(6))).join(' '))):'')+
       (p.length?table(['参数',c.fit?'精修值':'固定值','标准不确定度'],p.map(([k,v])=>[esc(k),fmt(v,7),fmt(c.standard_uncertainties[k],7)])):'')+'</div>';
   }
   if(j.details.domain_fraction_status?.length>1){
     const d=j.details;
     body+='<div class="section">'+table(['衍射畴','分数','标准不确定度','状态'],d.domain_fraction_status.map((k,i)=>[i+1,fmt(d.domain_fraction_estimates[i],6),fmt(d.domain_fraction_standard_uncertainties?.[i],6),esc(({fixed:'固定',estimable:'可估计',unidentifiable:'不可辨识',boundary:'位于边界'})[k]||k)]))+(j.action==='joint-refine'?hint('按整组观测计算强度残差，每个重叠组计一次。'):'')+'</div>';
   }else if((j.details.twin_fractions||j.details.domain_fractions)?.length>1)body+=`<div class="section">${row('畴分数',esc((j.details.twin_fractions||j.details.domain_fractions).map(x=>fmt(x,5)).join('  ')))}</div>`;
   if(j.details.stages?.length){
     const names={ariadne_pro:'Ariadne Pro',isotropic:'各向同性',anisotropic:'各向异性',hydrogen:'加氢',disorder:'特殊位置无序',paired_disorder:'双构象',peak_reassignment:'峰占位重分配'};
     body+=sub('分阶段结果')+table(['步骤','R1','wR2','GoF'],j.details.stages.map(t=>[esc(names[t.step]||t.step),fmt(t.metrics.r1,5),fmt(t.metrics.wr2,5),fmt(t.metrics.gof,4)]));
     for(const t of j.details.stages.filter(q=>q.model?.comparison)){
       const m=t.model,c=m.comparison;
       body+=`<div class="section">${sub(esc(names[t.step]||t.step))}${m.labels?row('位点',esc(m.labels.join('  '))):''}
           ${m.occupancy!=null?row('占位',fmt(m.occupancy,4)+(m.su?' ± '+fmt(m.su,4):'')+(m.parts?' / '+fmt(1-m.occupancy,4):'')):''}
           ${m.symmetry?row('对称关系',esc(m.symmetry)):''}${m.from?row('占位调整',esc(m.from)+' → '+fmt(m.sigma,1)+'σ'):''}
           ${m.evidence?row('长轴正差值峰',m.evidence.map(e=>fmt(e.sigma,2)+'σ').join(' / ')):''}
           ${m.separations_A?row('拆分间距',m.separations_A.map(v=>fmt(v,3)).join(' / ')+' Å'):''}
           ${row('ΔBIC · 相同权重',fmt(c.delta_bic,1))}${hint('比较 '+num(c.n)+' 条独立反射。ΔBIC 小于 0 时支持候选构象。')}</div>`;
     }
   }
   if(j.details.workflow==='studio-pro'&&j.details.comparison){
     const c=j.details.comparison;
     body+=`<div class="section">${sub('同权重比较')}${row('首选精修结果',j.details.chosen_engine==='rust'?'Rust':'Ariadne Pro')}
       ${table(['独立反射','Rust · wR2','Pro · wR2'],[[num(c.observations),fmt(c.rust,6),fmt(c.ariadne_pro,6)]])}
       ${hint('固定前一阶段的权重，分别拟合两组模型的比例因子。')}</div>`;
   }
   if(j.details.audit)body+=`<div class="section">${sub('独立审查反射')}${readout(j.details.audit)}</div>`;
   if(Array.isArray(j.details.candidates)&&j.details.candidates.length)body+=`<details class="mt"><summary>候选排序</summary>${readout(j.details.candidates)}</details>`;
   body+=`<details><summary>计算记录与参数</summary><pre>${esc(JSON.stringify({options:j.options,result:j.details},null,2))}</pre></details>`
 }
 if(j.log)body+=`<details><summary>运行日志</summary><pre>${esc(j.log)}</pre></details>`;
 if(!active){
   const files=j.files||['operation.json','run.log'];
   body+=`<details><summary>工作目录与输出</summary><p class="hint mono">${esc(j.directory)}</p><div class="actions mt">${files.map(n=>btn('job-file:'+n,n,'download','sm')).join('')}</div></details>`;
 }
 const footer=active?btn('cancel:'+j.id,'停止计算','square','danger',j.status==='cancelling'?'disabled':'')+btn('close','后台运行','activity','primary'):btn('job-file:archive.zip','全部文件','archive')+
   (j.model?btn('preview-job','预览','eye')+btn('apply-job','采用候选','check','primary',canApply?'':'disabled'):btn('close','关闭','','primary'));
 openDialog(jobText(j),body,j.details?.ariadne_do||['twins','testr','symmetry','guest'].includes(j.action)?'large':'medium',footer);el('#dialog').dataset.job=id;
 if(j.details?.ariadne_do)bindResults(j);
}
export async function previewJob(difference=false){
 const prev=U.preview,job=prev?.job||U.job;
 const candidate=prev?.candidate??val('candidate');
 if(difference&&(!job.can_map||candidate))throw Error('差值图对应本轮精修的首选模型，请选择首选结果');
 const state=await api('preview',{id:job.id,candidate,difference});
 const canApply=job.project===U.s.project&&U.s.revision===job.revision&&!job.applied;
 const original=prev?.original||{tab:U.tab,maps:U.maps,tool:U.tool,panel:U.panel,peak:U.view.peak,
    inset:el('#inset').hidden,output:el('#output').hidden,closed:el('#desk').classList.contains('closed'),
    scroll:el('#dialog-body').scrollTop,expanded:[...el('#dialog-body').querySelectorAll('details')].map(d=>d.open)};
 const canMap=Boolean(job.can_map&&!candidate);
 state.project='candidate-'+job.id+'-'+candidate;
 const view=prev?.state.view||U.s.view;
 for(const key of ['style','radius','atom_scale','bond_radius','ellipsoid','background','colors','element_scale','finish','bond_color','adp_axes','adp_rings','quality','font','q_scale','labels','cell','hydrogen','peaks'])state.view[key]=view[key];
 U.preview={id:job.id,candidate,state,job,fit:fitLabel(job),canApply,canMap,original};
 U.maps={...U.maps,level:prev?U.maps.level:3,range:'model',positive:true,negative:true};
 U.view.peak=null;
 U.tab=difference?'density':'structure';U.tool='select';
 el('#desk').classList.toggle('closed',innerWidth<=900);
 closeDialog();el('#output').hidden=el('#inset').hidden=true;
 U.events.redraw({refit:!prev,fresh:!prev});
 el('#canvas-wrap').focus({preventScroll:true})
}
export function leavePreview(restore=false){
 const original=U.preview?.original;if(!original)return;
 U.preview=null;U.tab=original.tab;U.panel=original.panel;U.tool=original.tool;U.maps=original.maps;
 U.view.peak=restore?original.peak:null;
 if(restore){
   el('#inset').hidden=original.inset;el('#output').hidden=original.output;
   el('#desk').classList.toggle('closed',original.closed);
 }
}
export async function applyJob(){
 const job=U.preview||{id:U.job.id,candidate:val('candidate')};
 const r=await rpc('apply',{...guard(),id:job.id,candidate:job.candidate});
 leavePreview();U.tab='structure';U.tool='select';closeDialog();U.events.consume(r,{refit:true});U.events.panel('home');await refreshJobs()
}
export function settings(){
 const engines=U.engines.map(e=>{
   const localDo=e.id==='ariadne-do'&&e.kind==='local';
   const detail=e.path||(localDo?'将 ariadne-do 放在 ~/CrystallographyPrograms/ariadne-do/bin 下，或在 paths 里指定路径':'请配置本地可执行程序路径');
   return `<div class="section"><div class="between"><strong>${esc(e.title)}${e.id===U.defaults.refine?'　<small>默认精修</small>':e.id===U.defaults.analysis?'　<small>默认分析</small>':''}</strong><span class="badge ${e.available?'ok':''}">${e.available?'可用':e.kind==='reserved'?'预留':'未配置'}</span></div><p class="hint mono">${esc(detail)}</p>${e.runtime?.kit?hint(e.runtime.kit+'　·　'+e.runtime.kernel):''}
   <div class="actions mt">${localDo?[['check','打开 Ariadne Do'],['report','生成报告'],['doctor','引擎信息']].map(([a,title])=>btn('engine:ariadne-do:'+a,title,'','sm',e.available?'':'disabled')).join(''):e.actions.map(k=>btn('engine:'+e.id+':'+k,e.schemas?.[k]?.title||actions[k]||k,'','sm',e.available?'':'disabled')).join('')}</div></div>`
 }).join('');
 openDialog('引擎与扩展',`<div class="msg">${esc(U.application.os)} / ${esc(U.application.arch)}　${U.application.api}　${U.application.protocol}</div>${engines}`+
   `<details class="mt"><summary>开放接口</summary>${hint('使用 ariadne-studio mcp 或 stdio 启动独立会话。Python 和 JavaScript 客户端也可以用本机启动链接连接当前项目。')}${btn('api-schema','下载 OpenAPI 3.1','download','sm mt')}${btn('copy-link','复制本机连接链接','copy','sm mt')}${hint('连接链接包含当前会话的读写密钥，仅交给可信的本地程序。')}</details><details class="mt"><summary>本机配置</summary>${hint('编辑用户目录中的 .ariadne-studio/config.json 后重启。可通过 ARIADNE_STUDIO_CONFIG 指定其他文件。')}<pre class="msg mt">${esc(JSON.stringify({solve:'ariadne-pro',refine:'ariadne-pro',analysis:'ariadne-do',paths:{'ariadne-pro':'/path/to/python','ariadne-do':'/path/to/ariadne-do'},plugins:[]},null,2))}</pre></details>`,'medium',btn('about','关于','info')+btn('close','完成','','primary'));
}
export function jobFile(n){return fetchFile('job',n==='archive.zip'?safeBase()+'-'+U.job.engine+'.zip':n,{id:U.job.id,name:n})}
