// The task compares against the submitted model, even after the candidate
// has been applied or another document is opened.
import {showParameters,parameterSummary} from './parameters.js';
import {showCycles} from './cycles.js';
import {U,esc,fmt,pct,num,icon,btn,sub,hint,api,guard,table,csv,download,safeBase,openDialog} from './common.js';

export const units=s=>({neutron:'fm/Å³',electron:'Å⁻²'}[s?.probe]||'e/Å³');
const label={r1:'R1 (gt)',r1_all:'R1 (all)',wr2:'wR2',gof:'GoF',r_int:'Rint',r_sigma:'Rσ',peak:'Max peak',hole:'Min hole',residual_rms:'RMS'};
const info={
 r1:'观测反射的 R1，当前模型通常采用 I > 2σ(I)',r1_all:'全部参与精修反射的 R1',
 wr2:'基于强度的加权残差因子',gof:'拟合优度 S',r_int:'等价反射的内部一致性 Rint，需重复观测',
 r_sigma:'独立反射的 Σσ(I) / ΣI',peak:'差值图最高峰',hole:'差值图最深谷',residual_rms:'差值密度均方根'
};
const refine=['r1','wr2','gof','r_int','r_sigma','r1_all'];
const density=['peak','hole','residual_rms'];
const get=(m,k)=>!m?null:k==='peak'?m.residual?.[1]:k==='hole'?m.residual?.[0]:m[k];
const signed=(x,n)=>!Number.isFinite(x)?'—':(x>0?'+':'')+fmt(x,n);
const noData=(m,k,t)=>k==='r_int'&&t?.format!==5&&(t?.multiple===0||m.unique&&m.measured===m.unique)?'无重复':'—';
const resultKeys=[...refine,...density];
export const haveResult=m=>resultKeys.some(k=>Number.isFinite(get(m,k)))||m?.reflections!=null||m?.completeness_full!=null||m?.completeness!=null;
export const keyOf=s=>s.project+':'+s.revision;
export function savedQuality(s){
 return U.quality?.key===keyOf(s)?U.quality.value:null
}
export async function getQuality(s,calculate=false){
 const key=keyOf(s);
 if(!calculate&&savedQuality(s))return savedQuality(s);
 if(!calculate&&U.qualityRequest?.key===key)return U.qualityRequest.pending;
 const pending=api('refinement-summary',{...guard(),calculate}).then(a=>{
   if(!calculate&&keyOf(U.s)===key){
      U.quality={key,value:a};
      if(a.stats)U.stats={key,value:a.stats}
   }
   return a
 });
 if(!calculate)U.qualityRequest={pending,key};
 try{return await pending}finally{if(U.qualityRequest?.pending===pending)U.qualityRequest=null}
}
export function summary(m,u,derived=[],interactive=false,stats=null){
 const tile=k=>{
   const v=get(m,k),note=derived.includes(k)?' · 由当前 HKL 和模型重算':'';
   let x=Number.isFinite(v)?(k==='peak'?signed(v,3):fmt(v,k==='gof'||density.includes(k)?3:4)):noData(m,k,stats);
   if(x.length>9&&Number.isFinite(v))x=v.toExponential(3);
   const loc=m.residual_sites?.[k==='peak'?1:0];
   const focus=['peak','hole'].includes(k)&&interactive&&Number.isFinite(v);
   const explain=focus?(loc?' · 最近 '+loc.near+' '+fmt(loc.distance,3)+' Å':' · 在当前 Fo−Fc 图中重新搜索'):'';
   const recorded=k==='r_int'&&Number.isFinite(v)&&stats?.multiple===0;
   const source=recorded?' · 来自'+(m.data_source||'合并前记录')+'，当前反射已经合并':'';
   const title=info[k]+(density.includes(k)?' · '+u:'')+note+source+explain;
   const candidate=interactive==='candidate';
   const group=k==='r_int'&&(candidate?Number.isFinite(v):stats?.rint_groups?.length>0);
   const shell=k==='r_sigma'&&(candidate?Number.isFinite(v):stats?.merge_count>0);
   const fit=k==='wr2'&&Number.isFinite(v)&&interactive;
   const curve=k==='gof'&&m.trace?.rows?.length&&interactive;
   const action=curve?(candidate?'candidate-stats:':'quality-tab:')+'cycles':fit?(candidate?'candidate-stats:':'quality-tab:')+'residuals':focus?(candidate?'candidate-map:':'quality-map:')+k:group||shell?(candidate?'candidate-stats:':'quality-tab:')+(group?'groups':'shells'):'';
   const tag=action?'button':'div';
   const describe=curve?'查看精修收敛过程':fit?'查看 wR2 逐反射偏差':focus?'在差值图中定位'+label[k]:group?'查看 Rint 等价反射贡献':shell?'查看 Rσ 分辨率分段':'';
   return `<${tag} class="qcell q-${k}" title="${esc(title+(action?' · '+describe:''))}" ${action?'data-do="'+action+'" aria-label="'+describe+'"':''}><span>${label[k]}${note?'<sup>*</sup>':recorded?'<sup>原</sup>':''}${action?icon(focus?'crosshair':'chart-spline',12):''}</span><strong>${x}</strong></${tag}>`
 };
 return `<div class="quality-grid">${refine.map(tile).join('')}</div>
    <div class="qdivider"><span>差值密度</span><span>${esc(u)}</span></div>
    <div class="quality-grid q-density">${density.map(tile).join('')}</div>`
}
export function compact(s,p=savedQuality(s)){
 const x=p?.metrics||s.metrics;
 const loaded=haveResult(x);
 if(!loaded&&!s.reflections)return '';
 const model=s.reflections&&s.atoms.some(a=>a.el!=='Q');
 const missing=model&&!['r1','r1_all','wr2','peak','hole'].some(k=>Number.isFinite(get(x,k)));
 const needsFile=!s.reflections&&(x?.r_int==null||x?.wr2==null||!Number.isFinite(get(x,'peak'))||!Number.isFinite(get(x,'hole')));
 const actions=(s.refinement_count?btn('fit-history','历史','history','text'):'')+(missing?btn('quality-calc','计算','calculator','text'):'')+btn('quality','详情','list-checks','text');
 const content=loaded?summary(x,p?.unit||units(s),p?.derived,Boolean(s.reflections&&(model||p?.map_kind==='fcf')),p?.stats)+
    (p?.derived?.length?'<small class="qnote">* 由当前模型和反射补算</small>':missing?'<small class="qnote">点计算可查看当前模型的拟合和差值密度</small>':''):
    hint('模型已更新。运行精修或在详情中重新计算指标。');
 const attach=needsFile?`<div class="q-attach"><span>补充同名 LST、CIF 或 HKL</span>${btn('attach','添加','file-plus-2','text sm')}</div>`:'';
 return sub('精修结果',actions)+content+attach
}
export function statusQuality(s){
 const q=savedQuality(s),m=q?.metrics||s.metrics;
 if(!m)return '';
 const keys=['r1','wr2','gof','r_int','peak','hole'].filter(k=>Number.isFinite(get(m,k)));
 if(!keys.length)return '';
 const u=q?.unit||units(s);
 const item=k=>{
    const v=get(m,k),digits=k==='gof'||density.includes(k)?3:4;
    const value=k==='peak'?signed(v,digits):fmt(v,digits);
    return `<span class="qs-${k}">${label[k]}${q?.derived?.includes(k)?'*':''} <b>${value}</b></span>`
 };
 return `<button data-do="quality" class="q-status" title="查看精修结果 · 差值密度 ${esc(u)}" aria-label="打开精修详情">${keys.map(item).join('')}</button>`
}
const agreement=[
 ['r1','R1 · 观测反射',6],['r1_all','R1 · 全部反射',6],['wr2','wR2',6],['wr2_gt','wR2 · 观测反射',6],['gof','GoF',4],
 ['gof_restrained','GoF · 含限制',4],['npd','非正定位点 · NPD',0],['flack','Flack x','text'],
 ['r1_free','R1 · 独立验证集',6],['wr2_free','wR2 · 独立验证集',6]
];
const convergence=[
 ['shift','最大位移 / σ',6],['mean_shift','平均位移 / σ',6],['shift_parameter','对应参数','text'],
 ['chi_squared','衍射 χ²',3],['sigma_rmse','强度残差 / σ(I) 的 RMS',4],
 ['max_correlation','参数相关系数 · |r| 最大',5],['correlated_parameters','相关参数','text']
];
const merging=[
 ['r_int','Rint',6],['r_sigma','Rσ',6],['r_meas','Rmeas',6],['r_pim','Rpim',6],
 ['cc_half','CC½',6],['redundancy','平均重复度',3],['mean_i_sigma','平均 I / σ(I) · 原始',3],['merged_i_sigma','平均 I / σ(I) · 合并',3]
];
const resolution=[
 ['d_min','最高分辨率',4,'Å'],['d_max','最大晶面间距',4,'Å'],['theta_min','θ min',3,'°'],['theta_max','θ max',3,'°'],
 ['completeness','完整度 · θ max','%'],['theta_full','θ full',3,'°'],['completeness_full','完整度 · θ full','%'],
 ['point_completeness','完整度 · 点群','%'],['friedel_coverage','Friedel 对覆盖率','%'],['friedel_pairs','完整 Friedel 对',0]
];
const counts=[
 ['measured','观测记录',0],['unique','独立反射',0],['reflections','精修反射',0],['observed','达到阈值的反射',0],
 ['threshold','观测阈值','text'],['n_free','独立验证反射',0],['parameters','精修参数',0],['restraints','限制项',0],['ratio','数据 / 参数',2],
 ['rank','Jacobian 秩',0],['diffraction_rank','衍射数据秩',0],['dof','衍射自由度',0]
];
const extrema=u=>[['peak','Max peak · 最高峰',5,u],['hole','Min hole · 最深谷',5,u],['residual_rms','Δρ RMS',5,u]];
function sections(u){return [['精修指标',agreement],['反射与参数',counts],['数据质量',merging],['分辨率与完整度',resolution],['差值密度',extrema(u)],['收敛与相关性',convergence]]}
function read(m,k){
 if(k==='ratio')return m?.parameters>0&&m.reflections!=null?m.reflections/m.parameters:null;
 return get(m,k)
}
function text(x,d,k){
 if(x==null)return '—';
 if(d==='text')return esc(k==='threshold'?String(x).replaceAll('\\s','σ').replaceAll('sig(','σ('):x);
 if(d==='%')return pct(x,2);
 if(d===0)return num(x);
 if((k==='shift'||k==='mean_shift')&&Math.abs(x)>0&&Math.abs(x)<1e-5)return x.toExponential(3);
 return k==='peak'?signed(x,d):fmt(x,d)
}
function entries(m,u,other){
 return sections(u).map(([name,keys])=>[name,keys.filter(([k])=>read(m,k)!=null||read(other,k)!=null)])
}
function nearest(m,u,canFocus){
 const rows=[1,0].map(i=>{
   const loc=m.residual_sites?.[i],k=i?'peak':'hole';
   if(!loc)return null;
   return [label[k],loc.frac.map(v=>fmt(v,5)).join('　'),esc(loc.near),fmt(loc.distance,3),
    canFocus?btn((canFocus==='candidate'?'candidate-map:':'quality-map:')+k,'定位','crosshair','text'):'']
 }).filter(Boolean);
 return rows.length?table(['极值','分数坐标 x, y, z','最近原子','距离 / Å',''],rows):''
}
function provenance(m,extra=[]){
 return `<div class="q-sources">${[
   ['模型',m.result_source],['合并',m.data_source],['密度',m.residual_source]
 ].filter(([,v])=>v).map(([k,v])=>`<span>${k}　<b>${esc(v)}</b></span>`).join('')}</div>`+
 (extra.length?hint('* '+extra.map(x=>label[x]).join('、')+' 由当前模型和反射补算。'):'')
}
function explanations(p){
 const notes=(p.notes||[]).map(hint).join('');
 const h=p.stats?.multiple===0&&p.metrics.r_int!=null?'Rint 取自合并前记录。分辨率分段按当前已合并的反射计算。':
    p.stats?.format===5?'HKLF 5 以重叠组为观测单位。计算 Rint 需要单畴原始观测。':
    p.metrics.r_int==null?'Rint 需要含重复等价观测的反射文件。也可读取带 Rint 的 CIF 或精修日志。':'';
 return (h?hint(h):'')+notes
}
export function changes(before,m,u,record,heading,from,to){
 const rows=entries(m,u,before).flatMap(([,keys])=>keys.map(([k,name,d,unit])=>{
   const a=read(before,k),b=read(m,k),delta=Number.isFinite(a)&&Number.isFinite(b)?
     (d==='%'?signed((b-a)*100,2)+' pp':signed(b-a,d)):'—';
   return [esc(name)+(unit?' <small>'+esc(unit)+'</small>':''),text(a,d,k),text(b,d,k),delta]
 }));
 const origin=record?.calculated?'提交时的模型已按其反射和合并设置重算。':
    record?.derived?.length?'提交时的 '+record.derived.map(k=>label[k]).join('、')+' 已由模型和反射补算。':'';
 return `<details class="q-compare mt"><summary>${heading} · ${rows.length} 项</summary>${origin?hint(origin):''}
  ${table(['指标',from,to,'差值'],rows)}</details>`
}
export function comparison(before,m,u,record,canMap=false){
 return `<div class="q-job">${summary(m,u,[],canMap?'candidate':false)}${provenance(m)}${m.shift!=null?`<div class="q-step">最大位移 / σ　<b>${text(m.shift,6,'shift')}</b>${m.shift_parameter?'　'+esc(m.shift_parameter):''}</div>`:''}</div>`+
 changes(before,m,u,record,'精修前后对比','提交时','候选模型')+
 nearest(m,u,canMap?'candidate':false)
}
export function inspectQuality(p,view=p.view||'metrics'){
 const {metrics:m,unit:u,derived=[]}=p;
 const candidate=!!p.preview_id;
 const cycles=!!m.trace?.rows?.length,params=m.fit_parameters;
 if(view==='cycles'?!cycles:view==='parameters'?!params:(!p.stats?.merge_count||view==='groups'&&!p.stats.multiple))view='metrics';
 U.qualityOpen={key:keyOf(U.s),payload:p,view};
 const bag=entries(m,u).map(([title,keys])=>{
   if(!keys.length)return '';
   const list=keys.map(([k,name,d,unit])=>`<div><span>${esc(name)}${derived.includes(k)?'*':''}</span><b>${text(read(m,k),d,k)}${unit?' <small>'+esc(unit)+'</small>':''}</b></div>`);
   return `<section>${sub(title)}${list.join('')}</section>`
 });
 const enabled=!candidate&&U.s.reflections&&U.s.atoms.some(a=>a.el!=='Q');
 const original=savedQuality(U.s);
 const before=candidate?p.baseline?.metrics:p.calculated&&haveResult(U.s.metrics)?(original?.metrics||U.s.metrics):null;
 U.qualityOpen.before=before;
 const body=`<div class="q-sheet"><div>${bag[0]}${bag[4]}${bag[1]}</div><div>${bag[2]}${bag[5]}${bag[3]}</div></div>`+nearest(m,u,candidate?'candidate':enabled||p.map_kind==='fcf')+provenance(m,derived)+explanations(p)+
   (before?(candidate?changes(before,m,u,p.baseline,'精修前后对比','提交时','候选模型'):changes(before,m,u,original,'对照原始结果','原始','重算')):'')+
   `<details class="mt"><summary>计算说明</summary>${hint('Rint 反映等价观测的内部一致性，Rσ 为合并后的 Σσ(I) / ΣI。Rmeas 和 Rpim 按重复次数校正。R1 (gt) 取达到强度阈值的反射，R1 (all) 和 wR2 使用精修数据。') }${hint('最大和平均位移按最后一次接受的参数变化量与标准不确定度之比统计。参数与误差页保留独立参数的末步位移和相关系数。') }${hint('最高峰和最深谷取自对应模型的差值密度。原始精修值保留在项目中，重新计算按当前反射、模型和合并方法临时评估。')}</details>`;
 const fitting=p.stats?.used&&(candidate||enabled||p.map_kind==='fcf');
 const tabs=p.stats?.merge_count||fitting||cycles||params?[['metrics','全部指标'],...(params?[['parameters','参数与误差']]:[]),...(cycles?[['cycles','收敛过程']]:[]),...(fitting?[['residuals','拟合偏差']]:[]),...(p.stats?.merge_count?[['shells','分辨率分段']]:[]),...(p.stats?.multiple?[['groups','等价反射']]:[])]:[];
 const nav=tabs.length?`<nav aria-label="精修数据" class="q-nav">${tabs.map(([k,title])=>btn('quality-tab:'+k,title,'','text',k===view?'aria-current="page"':'')).join('')}</nav>`:'';
 const content=view==='parameters'?'<div id="parameters-body"></div>':view==='cycles'?'<div id="cycle-body"></div>':view==='shells'?resolutionView(p.stats):view==='groups'?groupView(p.stats):body;
 const back=candidate?btn('candidate-back',U.preview?'返回预览':'返回结果','arrow-left','text'):U.s.refinement_count?btn('fit-history','精修历史','history','text'):'';
 const foot=back+(view==='parameters'?btn('parameters-csv','导出参数 CSV','download'):view==='cycles'?btn('cycle:csv','导出逐步 CSV','download'):btn('quality-csv',view==='metrics'?'导出 CSV':view==='shells'?'导出分段 CSV':'导出反射组 CSV','download'))+(p.calculated?btn('quality','返回原始结果','undo-2'):enabled&&view==='metrics'?btn('quality-calc','重新计算','refresh-cw'):'')+btn('close','完成','','primary');
 const title=candidate?'候选精修结果 · '+p.name+'　v'+p.revision:(p.calculated?'按当前模型重算':'精修结果')+' · '+U.s.file;
 openDialog(title,nav+content,'large',foot);
 if(view==='cycles')showCycles(m.trace,p.file);
 if(view==='parameters')showParameters(params,before?.fit_parameters,p.calculated?'原始':'提交时',p.file)
}
export function exportQuality(p,other){
 const m=p.metrics,u=p.unit;
 const rows=entries(m,u,other).flatMap(([group,keys])=>keys.map(([k,name,d,unit])=>{
    const factor=d==='%'?100:1;
    const val=x=>{const v=read(x,k);return Number.isFinite(v)?v*factor:v??''};
    return [group,name,unit||(d==='%'?'%':''),...(other?[val(other)]:[]),val(m)]
 }));
 for(const [k,key] of [['模型','result_source'],['合并','data_source'],['密度','residual_source']]){
    if(m[key]||other?.[key])rows.push(['来源',k,'',...(other?[other[key]||'']:[]),m[key]||''])
 }
 if(p.derived?.length)rows.push(['来源','当前模型补算','',...(other?['']:[]),p.derived.map(k=>label[k]).join('、')]);
 for(const i of [1,0]){
    const x=m.residual_sites?.[i],y=other?.residual_sites?.[i];if(!x&&!y)continue;
    const prefix=i?'Max peak':'Min hole';
    for(const [name,unit,read] of [['x','',a=>a.frac[0]],['y','',a=>a.frac[1]],['z','',a=>a.frac[2]],['最近原子','',a=>a.near],['距离','Å',a=>a.distance]]){
        rows.push([prefix,name,unit,...(other?[y?read(y):'']:[]),x?read(x):''])
    }
 }
 for(const row of parameterSummary(other?.fit_parameters,m.fit_parameters)){
    if(!other)row.splice(3,1);rows.push(row)
 }
 const columns=other?(p.calculated?['原始','重算']:['提交时','候选模型']):['数值'];
 download(csv([['类别','指标','单位',...columns],...rows]),(p.file||safeBase())+'-refinement.csv','text/csv')
}

const bars=(x,scale,text)=>{
 if(!Number.isFinite(x))return '—';
 return `<span class="q-meter"><span><i style="width:${(100*Math.min(1,Math.abs(x)/scale)).toFixed(3)}%"></i></span>${text}</span>`
};
const displayMethod=t=>(t.merge_method==='shelx'?'SHELX 合并':'方差倒数合并')+' · '+(t.merge_friedel?'合并 Friedel 对':'按空间群等价关系合并');
function resolutionView(t){
 const max=Math.max(1e-12,...t.shells.map(x=>Math.abs(x.r_int||0)));
 const rows=t.shells.map((x,i)=>[
  btn('quality-shell:'+(i+1),fmt(x.d_min,3),'','text sm',`aria-label="第 ${i+1} 段的 ${x.merge_count} 条反射" ${x.merge_count?'':'disabled'}`),
  num(x.merge_count),num(x.unique),pct(x.laue_completeness,1),fmt(x.merged_i_sigma,2),
  bars(x.r_int,max,fmt(x.r_int,4)),fmt(x.r_sigma,4),fmt(x.cc_half,4)
 ]);
 rows.push({attrs:'class="q-total"',cells:['总体',num(t.merge_count),num(t.unique),pct(t.laue_completeness,1),fmt(t.merged_i_sigma,2),fmt(t.r_int,4),fmt(t.r_sigma,4),fmt(t.cc_half,4)]});
 return `<div class="q-explain">${esc(displayMethod(t))}</div>`+
  table(['d min / Å','记录','独立','完整度','I / σ(I)','Rint','Rσ','CC½'],rows,'q-shell')+
  hint('按倒易空间等体积分段。点击左列的 d min 查看对应的原始观测。完整度按 Laue 群统计，I / σ(I) 为合并后的平均值。')+
  `<details><summary>重复度与半数据集相关性</summary>${table(['d min / Å','重复度','多次观测组','I > 2σ','Rmeas','Rpim'],t.shells.map(x=>[fmt(x.d_min,3),fmt(x.redundancy,2),num(x.multiple),num(x.unique_gt),fmt(x.r_meas,5),fmt(x.r_pim,5)]))}${hint('CC½ 在各等价组内按固定种子随机等分记录，以两半强度均值计算 Pearson 相关系数。至少需要 3 个重复观测组，且每半组均值需有方差。')}</details>`
}
function groupView(t){
 const groups=t.rint_groups||[];
 if(!groups.length)return hint(t.multiple?'所有重复观测的组内偏差均为零。':'当前数据没有重复等价观测。请载入未合并的原始 HKL。');
 const rows=groups.map((g,i)=>[
  btn('quality-orbit:'+i,g.hkl.join('  '),'','text sm',`aria-label="查看 ${g.hkl.join(' ')} 的等价观测"`),
  fmt(g.d,3),num(g.n),fmt(g.low,2),fmt(g.high,2),fmt(g.mean,2),bars(g.share,groups[0].share,pct(g.share,2))
 ]);
 return `<div class="q-explain">${esc(displayMethod(t))} · Rint ${fmt(t.r_int,5)} · ${num(t.multiple)} 组重复观测</div>`+
 table(['h k l','d / Å','次数','最低 I','最高 I','组均值','贡献占比'],rows,'q-shell q-orbits')+
 hint(`按每组 Σ|I − ⟨I⟩| 占总绝对偏差的比例排序。表中 ${groups.length} 组合计 ${pct(groups.reduce((v,g)=>v+g.share,0),2)}。点 h k l 查看强度、σ、批次和原始行号。`)+
 hint('强反射也可能贡献较大。可结合每条记录的不确定度和批次检查原因。')
}
export function exportDiagnostics({view,payload:p,before}){
 if(!['shells','groups'].includes(view))return exportQuality(p,before);
 const t=p.stats;
 const rows=view==='shells'?[
  ['区间','d_max (Å)','d_min (Å)','记录','独立','超过 2σ 的独立反射','重复观测组','重复度','Laue 完整度 (%)','平均 I/σ(I) · 合并','Rint','Rσ','Rmeas','Rpim','CC½','合并方式'],
  ...t.shells.map((v,i)=>[i+1,v.d_max,v.d_min,v.merge_count,v.unique,v.unique_gt,v.multiple,v.redundancy,v.laue_completeness==null?'':100*v.laue_completeness,v.merged_i_sigma,v.r_int,v.r_sigma,v.r_meas,v.r_pim,v.cc_half,displayMethod(t)])
 ]:[
  ['h','k','l','d (Å)','次数','最低 I','最高 I','组均值','Σ|I−⟨I⟩|','贡献占比 (%)','合并方式'],
  ...t.rint_groups.map(g=>[...g.hkl,g.d,g.n,g.low,g.high,g.mean,g.deviation,100*g.share,displayMethod(t)])
 ];
 download(csv(rows),(p.file||safeBase())+'-'+(view==='groups'?'rint-groups':'resolution-shells')+'.csv','text/csv')
}

// A job retains its own HKL snapshot, even after a model edit. The editable
// reflection table is bound to the live document and must stay independent.
export async function candidateObservations(filters,start=0,save=false){
 const h=U.qualityOpen,p=h.payload;
 if(!p.preview_id||!filters)throw Error('请重新打开候选精修结果');
 const size=save?5000:120;
 const read=offset=>api('reflections',{...filters,preview_id:p.preview_id,start:offset,size});
 const page=await read(start);
 if(U.qualityOpen!==h)return;
 h.observations=filters;
 const shell=filters.shell;
 const tag=shell?'第 '+shell+' 段':filters.hkl.join(' ')+' 的等价观测';
 const header=['序号','原始行','h','k','l','I','σ','I / σ','d (Å)','批次'];
 const flat=(r,pretty=false)=>{
   const number=(v,n)=>pretty?fmt(v,n):v;
   return [r.index,r.source_row??'',...r.hkl,number(r.i,2),number(r.sigma,2),number(r.i/r.sigma,2),number(r.d,4),r.batch||(pretty?'—':'')]
 };
 if(save){
   const rows=[header];
   let current=page;
   for(;;){
     for(const r of current.rows)rows.push(flat(r));
     if(rows.length-1>=page.count)break;
     if(!current.rows.length)throw Error('未能读取完整的反射记录');
     current=await read(rows.length-1)
   }
   return download(csv(rows),p.file+'-'+(shell?'shell-'+shell:'hkl-'+filters.hkl.join('_'))+'.csv','text/csv')
 }
 const back=btn('quality-tab:'+(shell?'shells':'groups'),shell?'返回分段':'返回等价组','arrow-left','text sm');
 const step=(n,txt,off)=>btn('candidate-page:'+n,txt,'','sm',off?'disabled':'');
 const footer=back+'<small class="stretch">'+num(start+1)+' – '+num(start+page.rows.length)+' / '+num(page.count)+' 条</small>'+
  (page.count>size?step(Math.max(0,start-size),'上一页',!start)+step(start+size,'下一页',start+size>=page.count):'')+
  btn('candidate-rows','导出这组反射','download','sm');
 openDialog('候选反射 · '+tag,hint(p.stats.name+'　·　'+p.name+'　v'+p.revision+' 提交时的观测记录')+
    table(header,page.rows.map(r=>flat(r,true)),'data-list'),'extra',footer)
}
