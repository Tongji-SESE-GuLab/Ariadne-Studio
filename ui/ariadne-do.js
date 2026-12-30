// The engine owns the option schema. Only the chosen operation is sent.
import {U,el,all,esc,fmt,pct,num,icon,btn,field,select,input,hint,check,checked,val,readN,table,sub,openDialog,closeDialog,guard,download,csv,safeBase,mapNames,binary} from './common.js';
import {readout} from './results.js';

const groups=[
 ['检查与报告',['check','review','report','inspect','analyze','table']],
 ['衍射与密度',['xprep','reflections','map','patterson','powder','twin','absolute']],
 ['模型与晶胞',['geometry','coordination','void','stereo','symmetry','reduce']],
 ['计算',['prepare','refine','joint-refine','doctor']]
];
const needData=new Set(['xprep','reflections','map','patterson','twin','absolute','prepare','refine','joint-refine']);
const labels={mode:'检查范围',rules:'检查规则',map_type:'密度图',selection:'反射选择',probe:'探针半径 (Å)',grid:'网格步长 (Å)',hbond_ha:'H···A 上限 (Å)',hbond_da:'D···A 上限 (Å)',hbond_angle:'D–H···A 下限 (°)',target:'导出格式'};
const choices={model:'结构模型',experiment:'结构与实验数据',scientific:'科学计算',current:'现行约定',archive:'历史约定',auto:'自动',all:'全部反射',observed:'I > 2σ(I)',validation:'FCF 验证集',ariadnexl:'AriadneXL',shelx:'SHELX',twins:'Ariadne Pro Twins',...mapNames};
const defaults={probe:1.2,grid:0.2,hbond_ha:2.7,hbond_da:3.5,hbond_angle:120};
const descriptions={
 check:'按 A、B、C 和 G 分级检查，按问题分组查看复核建议。',
 review:'汇总重复告警、涉及的位点及建议优先核对的实验记录。',
 report:'生成可离线填写答复的 HTML 报告、告警表和 VRF 回复文件。',
 inspect:'从模型、反射和无序信息判断精修条件。',
 analyze:'检查对称性、几何、ADP、强度拟合和残差。',
 xprep:'查看 Rint、Rσ、完整度、CC½、Laue 类及系统消光。',
 map:'在当前结构上显示三维密度并导出 CCP4 文件。',
 patterson:'由观测强度计算 Patterson 图，检查原子间矢量。',
 powder:'由当前结构模拟粉末衍射图，列出峰位和相对强度。',
 table:'按当前晶胞、坐标和 ADP 生成几何表，可按表导出 CSV。',
 void:'按探针大小计算可及体积、独立孔袋和通道维度。',
 coordination:'分析金属配位数、相邻配体、配位多面体及键价。',
 geometry:'查找对称相关的键、角、扭转角、接触与氢键。',
 twin:'检查度量孪晶关系和衍射强度对孪晶模型的支持。',
 absolute:'检查 Bijvoet 对、反常信号和绝对结构。',
 reflections:'比较观测强度和计算强度，查看分壳统计和缺失反射。',
 stereo:'复核手性中心、优先级和构型。',
 symmetry:'查找额外的对称操作和度量对称性。',
 reduce:'检查约化晶胞、换基矩阵和 Bravais 晶格候选。',
 prepare:'按指定目标写出结构、实验与观测文件，保留重叠分组。',
 doctor:'查看 Ariadne Do 版本、本机计算后端和可用组件。'
};
const isFit=a=>['refine','joint-refine'].includes(a);
const engine=()=>U.engines.find(e=>e.id==='ariadne-do');
const nameOf=a=>engine()?.schemas?.[a]?.title||a;
export function launch(action='check'){
 const s=U.s,entry=engine();
 if(!entry?.available)throw Error('请在引擎设置中指定 Ariadne Do 程序');
 const joint=s.reflections?.format===5;
 const available=a=>entry.actions.includes(a)&&(!isFit(a)||(a==='joint-refine')===joint);
 const titles=groups.map(([g,items])=>`<optgroup label="${g}">${items.filter(available).map(a=>`<option value="${a}" ${a===action?'selected':''}>${esc(nameOf(a))}　·　${a}</option>`).join('')}</optgroup>`).join('');
 const info=`<div class="between do-origin"><span class="truncate">${icon('file',15)} ${esc(s.file)}　v${s.revision}</span><small>${s.reflections?num(s.reflections.rows)+' 条反射':'仅模型'}</small></div>`;
 const body=info+field('任务',`<select id="do-op" aria-label="Ariadne Do 任务">${titles}</select>`)+
   `<div class="actions do-short">${['check','report','xprep','map','void'].map(a=>btn('do-pick:'+a,nameOf(a),'','sm')).join('')}</div><div id="do-settings"></div>`;
 openDialog('Ariadne Do',body,'medium do-start',btn('close','取消')+btn('do-start','开始检查','play','primary'));
 const current={...guard(),entry};
 const op=el('#do-op');
 function change(){
    const a=op.value;
    const fields=entry.schemas[a]?.properties||{};
    const desc=descriptions[a]||'到精修面板选择权重和计算后端。';
    const needs=needData.has(a)&&!s.reflections;
    const controls=isFit(a)?[]:Object.entries(fields).map(([k,spec])=>{
        const id='do-'+k,l=labels[k]||k;
        if(k==='deep')return check(id,'深入检查对称性、几何和位移参数',true);
        if(spec.enum){
          const def=k==='mode'&&a==='report'&&s.reflections?'experiment':spec.enum[0];
          return field(l,select(id,spec.enum.map(x=>[x,choices[x]||x]),def,l));
        }
        return field(l,input(id,defaults[k],'number',`min="${spec.minimum}" max="${spec.maximum}" step="any" aria-label="${l}"`));
    });
    const text=needs?'<p class="msg warn mt">这项计算需要反射数据，请先附加 HKL 或 FCF。</p>':'';
    el('#do-settings').innerHTML=`<div class="do-desc">${esc(desc)}</div>${controls.join('')}${text}`;
    const go=el('[data-do="do-start"]');
    go.disabled=needs;
    go.innerHTML=icon('play',16)+esc(isFit(a)?'到精修面板':a==='report'?'生成报告':a==='check'?'开始检查':'运行计算');
    for(const b of all('.do-short button'))b.classList.toggle('on',b.dataset.do==='do-pick:'+a);
 }
 op.onchange=change;
 change();
 U.doStart=async()=>{
    const action=op.value;
    if(current.project!==U.s.project||current.revision!==U.s.revision)throw Error('项目已更新，请重新打开 Ariadne Do');
    if(isFit(action)){closeDialog();U.refiner='ariadne-do';U.refineTab='options';U.events.panel('refine');return}
    const options={};
    for(const [k,spec] of Object.entries(current.entry.schemas[action].properties)){
       const id='do-'+k;
       options[k]=spec.enum?val(id):spec.type==='boolean'?checked(id):readN(id);
       if(spec.type==='number'&&(options[k]<spec.minimum||options[k]>spec.maximum))throw Error(labels[k]+' 请输入 '+spec.minimum+' 到 '+spec.maximum+' 之间的数值');
    }
    await U.events.startJob({engine:'ariadne-do',action,options})
 }
}

export function fitSettings(joint){
 const backends=[['auto','自动'],['cpu','CPU'],['cpu-mixed','CPU · 混合精度']];
 if(U.application.os==='linux')backends.push(['cuda','CUDA'],['cuda-mixed','CUDA · 混合精度']);
 return sub('Ariadne Do')+
   field('计算后端',select('do-backend',backends,'auto','计算后端'))+
   field('权重方案',select('do-weights',[['auto','沿用 WGHT 或 σ'],['sigma','仅 σ'],['reported','读取 WGHT']],'auto','权重方案'))+
   field('权重循环',input('do-cycles',4,'number','min="1" max="16"'))+
   field('精修后检查',select('do-post',[['model','模型'],['experiment','模型与实验'],['none','关闭']],'model','精修后检查'))+
   (joint?field('起点',select('do-strategy',[['direct','单次精修'],['profile','分数扫描'],['multistart','多起点']],'direct','起点策略')):'')+
   '<div class="mt">'+check('do-controls','读取 SHELX 约束和限制',true)+(joint?'':check('do-reduce','按 MERG、SHEL 和 OMIT 处理反射',true))+'</div>'+
   hint('完成后可预览候选结构、下载逐反射记录及协方差。')
}
export function fitOptions(joint){
 const o={};
 if(el('#do-backend')){
    Object.assign(o,{backend:val('do-backend'),weighting:val('do-weights'),weight_cycles:readN('do-cycles'),post_check:val('do-post'),controls:checked('do-controls')});
    if(!joint)o.shelx_reduction=checked('do-reduce');
 }
 if(joint){
    if(!checked('same-phase'))throw Error('请确认各畴来自同一物相');
    o.same_phase=true;o.strategy=val('do-strategy')||'direct';o.fit_fractions=checked('fit-fractions');
    const raw=val('fractions').trim();
    if(raw){
      o.fractions=raw.split(/[,，;\s]+/).map(Number);
      if(o.fractions.some(x=>!Number.isFinite(x)||x<0||x>1)||Math.abs(o.fractions.reduce((s,v)=>s+v,0)-1)>1e-6)throw Error('各畴分数之和应为 1')
    }
 }
 return o
}

const statLabels={merge_Rint:'Rint',merge_Rsigma:'Rσ',merge_Rmeas:'Rmeas',merge_Rpim:'Rpim',merge_CC_half:'CC½',merge_CC_star:'CC*',merge_completeness:'完整度',merge_redundancy:'平均冗余度',merge_unique:'独立反射',Fc_R1_gt:'R1 (gt)',Fc_R1_all:'R1 (all)',Fc_wR2:'wR2',map_max:'Max peak',map_min:'Min hole',map_rms:'RMS',fcf_rows:'反射条数',fcf_d_min_A:'d min (Å)',negative_intensities:'负强度',operators:'对称操作',active_sites:'可精修位点',parameters:'参数',observations:'观测数',contributions:'分量数',space_group_number:'空间群编号',model_density_g_cm3:'密度 (g/cm³)',aniso_sites:'各向异性',sites_asu:'位点数',accessible_volume_A3:'可及体积 (Å³)',accessible_fraction:'可及体积分数',packing_index:'堆积系数',channel_dimension:'通道维度',probe_radius_A:'探针半径 (Å)',number_of_voids:'孔隙数',atoms_rows:'原子',bonds_rows:'键长',angles_rows:'键角',torsions_rows:'扭转角',hbonds_rows:'氢键',volume_A3:'晶胞体积 (Å³)',formula_Mr:'相对分子质量',native_alert_codes:'本地告警码',space_group_settings:'空间群设置',reference_groups:'空间群',stereocentres:'手性中心',metric_twin_candidates:'孪晶候选',symmetry_candidates_tested:'对称性候选',additional_operations:'额外操作',patterson_vectors:'矢量数',powder_lines:'衍射线',bond_precision_CC_A:'C–C 精度 (Å)'};
const tableNames={cell:'晶胞',cell_table:'晶胞参数',adp:'位移参数',atoms:'原子位点',bonds:'键长',angles:'键角',hbonds:'氢键',hydrogen_bonds:'氢键',contacts:'近接',rings:'环',torsions:'扭转角',uij:'各向异性位移参数',symm:'对称操作',validation_shells:'按分辨率分段',strong_missing:'缺失反射',additional_symmetry:'额外对称性',coordination:'金属配位环境',bond_valences:'键价',polyhedra:'配位多面体',ligands_and_guests:'配体和客体',metric_twin_laws:'度量孪晶律',twin_models:'孪晶模型',map_grid:'网格',peaks:'峰谷与附近原子',patterson_peaks:'Patterson 峰',triage:'告警概览',partial_symmetry:'局部对称性',powder_peaks:'粉末衍射峰',resolution_shells:'分辨率分段',space_group_candidates:'空间群候选',laue_tests:'Laue 检验',merge_outliers:'合并异常值',missing_hkl:'缺失反射',wilson:'Wilson 统计',decision:'数据判断',measurement_treatment:'反射处理',observation_roles:'观测用途',reflection_counts:'观测统计',shelx_translation:'SHELX 指令转换',post_check:'精修后检查',job_timing_ms:'计算耗时 (ms)',commands:'本机命令',joint_backends:'计算后端',reduction:'约化结果',bravais_candidates:'Bravais 候选',voids:'可及区域',pockets:'孔袋',mask_regions:'掩膜区域',stereocentres:'手性中心',observations:'观测',experiment:'实验记录',workload:'预计计算量'};
const files=[['report.html','离线报告'],['alerts.csv','告警 CSV'],['reply.cif','VRF 答复'],['responses.json','答复模板'],['density.ccp4','CCP4'],['fit.zip','精修数据包'],['prepared.zip','输入文件包'],['do.json','完整 JSON']];
function overview(j,d){
 if(isFit(j.action))return '';
 const m=d.metrics,keys={
    xprep:['merge_Rint','merge_Rsigma','merge_completeness','merge_Rmeas','merge_Rpim','merge_CC_half','merge_redundancy','merge_unique','fcf_d_min_A'],
    map:['map_max','map_min','map_rms'],
    patterson:['map_max','map_rms','patterson_vectors'],
    void:['accessible_volume_A3','accessible_fraction','channel_dimension','packing_index','probe_radius_A','number_of_voids'],
    table:['atoms_rows','bonds_rows','angles_rows','torsions_rows','hbonds_rows','aniso_sites'],
    doctor:['native_alert_codes','reference_groups','space_group_settings'],
    inspect:['observations','parameters','active_sites','sites_asu','aniso_sites','contributions'],
    symmetry:['operators','symmetry_candidates_tested','additional_operations'],
    twin:['metric_twin_candidates','observations','contributions'],
    stereo:['stereocentres','operators','sites_asu'],
    powder:['powder_lines','sites_asu','volume_A3']
 }[j.action]||['Fc_R1_gt','Fc_wR2','Fc_R1_all','map_max','map_min','map_rms'];
 const available=keys.filter(k=>Number.isFinite(m[k]));
 const shown=available.length?available:['sites_asu','aniso_sites','volume_A3'].filter(k=>Number.isFinite(m[k]));
 const stat=k=>{
    const x=m[k];
    if(k==='accessible_fraction'||k==='merge_completeness')return pct(x);
    if(k==='map_max'||k==='map_min'||k==='map_rms')return (x>0&&k!=='map_rms'?'+':'')+fmt(x,3);
    if(Number.isInteger(x))return num(x);
    if(k.endsWith('A3')||k.includes('redundancy'))return fmt(x,2);
    return fmt(x,5)
 };
 const metric=k=>`<div><small>${esc(statLabels[k])}</small><strong title="${esc(m[k])}">${esc(stat(k))}</strong></div>`;
 const note=shown.includes('map_max')?hint([mapNames[d.info.map_type]||d.info.map_type,d.info.map_selection,j.action==='patterson'||d.info.map_type==='patterson'?'Patterson 强度':'密度单位 e/Å³'].filter(Boolean).join('　·　')):'';
 return shown.length?`<div class="do-metrics">${shown.map(metric).join('')}</div>${note}`:''
}
function alertBlock(d){
 const count=d.finding_count||0;
 if(!count)return ['check','review','report'].includes(d.info.command)?'<div class="do-none">'+icon('circle-check',17)+'本次检查未返回告警</div>':'';
 const levels=['全部','A','B','C','G'].map((l,i)=>`<button type="button" data-do="do-level:${l}" aria-pressed="${!i}">${l}<b>${num(i?d.counts[l]:count)}</b></button>`).join('');
 return `<div class="do-review"><div class="do-toolbar"><div role="group" aria-label="筛选告警等级">${levels}</div>
 ${input('do-search','','search','aria-label="搜索告警" placeholder="代码、位点或关键词"')}</div>
 <div id="do-findings"></div></div>`
}
const siteOf=(s,subject)=>s?.keys?.findIndex(k=>k===subject)??-1;
export function bindResults(j){
 const d=j.details?.ariadne_do,box=el('#do-findings'),search=el('#do-search');
 if(!d||!box||!search)return;
 const current=j.project===U.s.project&&j.revision===U.s.revision;
 let level='全部';
 const groups=d.data.review_groups||[];
 const byCode=new Map();
 for(const g of groups)for(const code of Object.keys(g.codes||{}))if(!byCode.has(code))byCode.set(code,g);
 const alerts=d.findings.map(f=>{
   const code=f.code||f.id||'',g=byCode.get(code);
   const words=[code,f.signature,f.subject,f.message,g?.title,g?.inspect].join(' ').toLowerCase();
   const i=current?siteOf(U.s,f.subject):-1;
   return {f,code,g,words,i}
 });
 function draw(value){
    level=value||level;
    const q=search.value.toLowerCase().trim();
    const selected=alerts.filter(a=>(level==='全部'||a.f.level===level)&&(!q||a.words.includes(q)));
    for(const b of all('.do-toolbar button'))b.setAttribute('aria-pressed',String(b.dataset.do==='do-level:'+level));
    const grouped=new Map();
    for(const alert of selected){
       const name=alert.g?.title||'其他记录';
       if(!grouped.has(name))grouped.set(name,[]);
       grouped.get(name).push(alert)
    }
    const line=({f,code,i})=>`<div class="do-alert"><span class="badge ${f.level==='A'?'error':f.level==='B'?'warn':''}">${esc(f.level)}</span><code title="${esc(f.signature)}">${esc(code)}</code><span>${esc(f.message)}</span>${i>=0?btn('do-site:'+i,f.subject,'focus','sm'):''}</div>`;
    const cards=[...grouped.entries()].map(([title,items],i)=>{
       const note=items[0].g?.inspect;
       return `<details ${q||i===0||grouped.size<3?'open':''}><summary>${esc(title)} <small>${num(items.length)}</small></summary>${note?hint(note):''}${items.map(line).join('')}</details>`
    });
    box.innerHTML=cards.join('')||hint('没有符合条件的告警。');
    if(d.finding_count>d.findings.length)box.innerHTML+=hint('当前可检索前 '+num(d.findings.length)+' 项。完整记录在告警 CSV 和 JSON 中。')
 }
 U.doFilter=draw;
 search.oninput=()=>draw();
 draw()
}

function chart(values){
 if(!values?.length)return '';
 const x=values.at(-1)[0],y=Math.max(...values.map(p=>p[1]));
 if(!(x>0&&y>0))return '';
 const points=values.map(([a,b])=>fmt(12+650*a/x,2)+','+fmt(124-116*b/y,2)).join(' ');
 return `<figure class="do-line"><svg role="img" aria-label="模拟粉末衍射图" viewBox="0 0 676 155">
 <path d="M12 8V124H662" stroke="var(--line)" fill="none"/><polyline stroke="var(--blue)" stroke-width="1.4" fill="none" points="${points}"/>
 ${[0,1,2,3,4,5].map(i=>`<text x="${12+130*i}" text-anchor="middle" y="144">${fmt(i*x/5,0)}°</text>`).join('')}</svg><figcaption>2θ (°) · 相对强度</figcaption></figure>`
}

function rowsFor(k,v){
 const number=x=>Number.isFinite(x)?fmt(x,4):'—';
 if(k==='resolution_shells')return table(['d min (Å)','独立反射','完整度','Rint','Rσ','CC½','⟨I/σ⟩'],v.map(s=>[fmt(s.d_high_A,3),num(s.unique),pct(s.completeness),number(s.Rint),number(s.Rsigma),number(s.CC_half),fmt(s.mean_I_over_sigma,2)]));
 if(k==='peaks')return table(['ρ (e/Å³)','x','y','z','最近原子','距离 (Å)'],v.map(p=>[number(p.density_e_A3),...(p.fractional||[null,null,null]).map(number),esc(p.nearest),number(p.distance_A)]));
 if(k==='coordination')return v.map(c=>sub(c.atom+' · 配位数 '+c.coordination,'<small>'+num(c.ligand_instances)+' 个配体</small>')+
    table(['近邻','距离 (Å)','占位','对称操作','平移'],(c.neighbors||[]).map(n=>[esc(n.site?.atom),number(n.distance_A),number(n.occupancy),esc(n.site?.symop),esc(n.site?.translation?.join(' '))]))).join('');
 if(k==='powder_peaks')return table(['2θ (°)','d (Å)','晶面','多重性','相对面积'],v.map(p=>[number(p.two_theta_deg),number(p.d_A),esc(p.hkl.map(h=>h.join(' ')).join(' / ')),num(p.multiplicity),number(p.relative_area)]));
 if(k==='patterson_peaks')return table(['分数矢量','距离 (Å)','峰高','峰高 / RMS'],v.map(p=>[esc(p.vector_fractional?.map(number).join('　')),number(p.distance_A),number(p.height),number(p.height_over_rms)]));
 return readout(v)
}
function extraTables(j,d){
 const skip=['review_groups','triage','grid','map_grid','powder_pattern','merging'];
 const keys=Object.keys(d.data).filter(k=>!skip.includes(k));
 const priority=({table:'bonds',geometry:'bonds',patterson:'patterson_peaks',map:'peaks',xprep:'resolution_shells',coordination:'coordination',reflections:'validation_shells',void:'voids',powder:'powder_peaks',inspect:'observations',reduce:'reduction',doctor:'joint_backends',stereo:'stereocentres',symmetry:'additional_symmetry',twin:'metric_twin_laws'})[j.action];
 keys.sort((a,b)=>Number(b===priority)-Number(a===priority));
 return keys.map(k=>{
   const v=d.data[k],count=d.sizes[k],isTable=Array.isArray(v)&&v[0]&&typeof v[0]==='object'&&!Array.isArray(v[0]);
   const note=count>v.length?' · 显示前 '+num(v.length)+' 行':'';
   const save=isTable?btn('do-table:'+k,'导出整表 CSV','download','text sm'):'';
   return `<details ${priority===k?'open':''}><summary>${esc(tableNames[k]||k)} ${count?'<small>'+num(count)+note+'</small>':''}</summary>
     ${save?'<div class="actions">'+save+'</div>':''}<div class="do-table">${rowsFor(k,v)}</div></details>`
 }).join('')
}
export async function exportTable(key){
 const j=U.job;
 if(!j?.details?.ariadne_do?.data?.[key])return;
 const blob=await binary('job',{id:j.id,name:'do.json'});
 const rows=JSON.parse(new TextDecoder().decode(blob)).reports[0].data[key];
 const keys=[...new Set(rows.flatMap(r=>Object.keys(r)))];
 const flat=x=>x==null?'':typeof x==='object'?JSON.stringify(x):x;
 download(csv([keys,...rows.map(r=>keys.map(k=>flat(r[k])))]),safeBase()+'-Do-'+key+'.csv','text/csv;charset=utf-8')
}
export function doResults(j){
 const d=j.details?.ariadne_do;
 if(!d)return '';
 const a=d.info,input=d.input,canMap=d.grid&&U.s.project===j.project&&U.s.revision===j.revision;
 const meta=['Ariadne Do '+d.version,input?.source,input?.rows?num(input.rows)+' 条反射':null,choices[a.mode],choices[a.rules],j.details.numeric_backend].filter(Boolean).join('　·　');
 const downloads=files.filter(([f])=>j.files.includes(f)).map(([f,l])=>btn('job-file:'+f,l,'download','sm')).join('');
 const alternate=d.grid?btn('do-map','在结构中查看','waves','primary sm',canMap?'':'disabled title="请返回任务的原项目和版本"'):'';
 const data=isFit(j.action)?d.data.post_check?.counts:null;
 const notice=data?hint('精修后检查　'+['A','B','C','G'].map(k=>k+' '+num(data[k])).join('　')):'';
 return `<div class="section do-results"><div class="between"><small>${esc(meta)}</small>${btn('do-again','更多计算','sliders-horizontal','text sm')}</div>
  ${overview(j,d)}${chart(d.data.powder_pattern)}${notice}<div class="actions mt">${alternate}${downloads}</div>
  ${alertBlock(d)}${extraTables(j,d)}
  <details><summary>全部指标与来源</summary>${readout(d.metrics)}${readout(d.info)}</details></div>`
}
