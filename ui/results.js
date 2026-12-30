import {U,el,esc,fmt,num,pct,icon,iconButton,btn,cmd,sub,hint,empty,table,row,displayNumber,csv,download,safeBase,openDialog} from './common.js';
import {habitRows,habitView,initHabit} from './habit.js';
import {listing} from './listing.js';
const labels={inferred_orders:'推断的多重键',rule:'序列规则',spheres:'比较序列',vectors:'配体向量 (Å)',order:'键级',ring1:'环 1',ring2:'环 2',face:'环面',ring_atoms:'环位点',other_ring:'对称环',stereo:'构型',priority:'优先级 · 由高到低',volume_signed:'有向体积 (Å³)',shell:'比较层',proposed:'建议值',method:'方法',ratios:'分辨率分箱',stol:'sinθ/λ (Å⁻¹)',ratio:'ΣFo / ΣFc',fit:'拟合值',nominal:'名义质量',mass_da:'质量 (Da)',probability:'概率',isotope_peaks:'天然同位素峰',abundance:'丰度来源',cutoff_percent:'强度下限 (%)',coordination:'配位数',olex_volume:'Olex2 体积',su:'标准不确定度',plane_su:'平面距离标准不确定度',plane_distance:'到平面 (Å)',ligands:'近邻',unit:'单位',angle_sum:'键角和 (°)',distortion:'键长畸变',mean_bond:'平均键长 (Å)',C_percent:'C (%)',H_percent:'H (%)',N_percent:'N (%)',fits:'溶剂拟合',coefficients:'化学计量数',predicted:'计算值 (%)',measured_percent:'实测值 (%)',deviation_percent:'偏差范数 (百分点)',host:'主体',lengths:'轴长 (Å)',rotation:'旋转矩阵',symmetric_basis:'对称正交化基',a:'A',b:'B',c:'C',element:'元素',atom:'原子',site:'位点编号',occ:'占位',u:'Ueq',frac:'分数坐标',cart:'笛卡尔坐标',rms:'均方根',mult:'多重度',peak:'峰高',angle:'角度 (°)',length:'键长 (Å)',distance:'距离 (Å)',center:'中心',normal:'法向',shift:'平移',operation:'操作',translation:'平移',image:'对称副本',image_a:'对称 A',image_c:'对称 C',label:'名称',code:'标识',elements:'组成',bonds:'键长',angles:'键角',contacts:'接触',from:'中心',to:'相邻',gap:'间隙 (Å)',op:'对称操作',bonded:'成键',source:'来源',target:'目标',donor:'给体副本',acceptor:'受体副本',plane:'平面',rings:'环',density:'密度 (g/cm³)',mass:'式量',n_cell:'晶胞计数',n_formula:'式量计数',percent:'质量分数 (%)',formula:'化学式',volume:'体积 (Å³)',electron_count:'电子数',total:'合计',name:'名称',observed:'I > 2σ',all:'总数',used:'采用数',unique:'独立反射',possible:'理论反射',strong_absences:'强消光记录',systematic_absences:'消光记录',found:'实测',redundancy:'冗余度',completeness:'完整度',point_completeness:'点群完整度',laue_completeness:'Laue 完整度',point_counts:'点群 · 实测 / 理论',laue_counts:'Laue · 实测 / 理论',friedel_coverage:'Friedel 对覆盖率',possible_pairs:'理论 Friedel 对',r_int:'Rint',d:'d (Å)',d_min:'d min (Å)',d_max:'d max (Å)',excluded:'已排除',negative:'负强度',shells:'分辨率分壳',mean_i_sigma:'平均 I/σ',mean_i:'平均 I',count:'数量',batches:'批次',format:'HKLF',limits:'指数范围',scale:'比例',r1:'R1',r1_all:'R1 (all)',wr2:'wR2',gof:'GoF',outliers:'拟合偏差最大反射',bins:'分辨率分壳',hkl:'h k l',i:'Iobs',ic:'Icalc',sigma:'σ',z:'标准化偏差',two_theta:'2θ (°)',intensity:'相对强度',instruction:'精修指令',n:'数量',atoms:'位点',message:'说明',level:'级别',height:'高度 (Å)',slip:'滑移 (Å)',spacegroup:'空间群',score:'得分',compatible_metric:'度量匹配',n_parameters:'参数',succeeded:'已完成',status:'状态',changes:'位点变化',other:'比较模型',current:'当前模型',delta_U:'ΔUeq',delta_occ:'Δ占位',same_cell:'晶胞相同',shared_sites:'同名位点数',history:'历史',revision:'版本',command:'命令',notes:'说明'};
Object.assign(labels,{hkl_a:'晶面 A',hkl_b:'晶面 B',normal_angle:'法向夹角 (°)',plane_angle:'平面夹角 (°)',d_a:'d A (Å)',d_b:'d B (Å)',index:'序号',source_row:'原始行',other_index:'序号 B',other_row:'原始行 B',file_a:'反射表 A',file_b:'反射表 B',total_a:'记录 A',total_b:'记录 B',hkl_b:'h k l (B)',i_b:'强度 B',sigma_b:'σ (B)',reindex_a_to_b:'指标变换 A → B',index_candidates:'参与定向的观测对',index_votes:'一致的观测对',relative_difference_pct:'相对强度差 (%)',intensity_correlation:'强度相关系数',distribution_correlation:'强度分布相关系数',scale_b_to_a:'强度比例 B → A',sigma_rms:'标准化差异 RMS',profile_a:'强度分布 A',profile_b:'强度分布 B',best_sigma:'最小 σ',equivalent:'等价组',free_xyz:'自由坐标数',free_uij:'自由 Uij 数',degeneracy:'简并度',sof_multiplier:'SOF 乘数',site_operations:'位点对称操作',xyz_basis:'坐标自由方向',uij_basis:'位移自由方向',symmetry_elements:'螺旋轴与滑移面',exact:'完全匹配',matched:'匹配数',reference:'标准设置',system:'晶系',number:'国际表编号',group:'空间群',angle_deg:'锥角 (°)',half_angle_deg:'半角 (°)',limiting_H:'最外侧 H',metal:'金属中心',issue:'提示',hydrogens:'氢原子数',basis:'坐标系',H_radius_A:'氢半径 (Å)',M_P_A:'M–P (Å)',C_H_A:'C–H (Å)',apex:'锥顶',spheres:'相交的原子球',r_A:'半径 (Å)',pos:'相对位置 (Å)',occupancy:'占位',octant:'八分区',buried_pct:'埋藏体积 (%)',free_pct:'剩余体积 (%)',directions:'积分方向数',sampling_delta_pct:'采样差 (百分点)',probe_A:'球半径 (Å)',include_H:'包括氢',vdw_scale:'半径倍数',buried_A3:'埋藏体积 (Å³)'});
const title=k=>labels[k]||k.replaceAll('_',' ');
function cell(x){
 if(x===null||x===undefined)return '—';
 if(typeof x==='number')return esc(displayNumber(x));
 if(typeof x==='boolean')return x?'是':'否';
 if(Array.isArray(x))return x.map(cell).join('　');
 if(typeof x==='object')return x.code?`<span title="${esc(x.operation)}">${esc(x.code)}</span>`:esc(JSON.stringify(x));
 return esc(x)
}
export function readout(obj,depth=0){
 if(obj==null)return empty('没有数值结果');
 if(Array.isArray(obj)){
   if(!obj.length)return empty('没有符合条件的记录');
   if(typeof obj[0]!=='object'||obj[0]===null)return `<p class="long">${cell(obj)}</p>`;
   if(Array.isArray(obj[0]))return table(['#','记录'],obj.slice(0,500).map((q,i)=>[i+1,cell(q)]),'left');
   const keys=[...new Set(obj.flatMap(o=>Object.keys(o||{})))];
   const important=['site','atom','from','to','hkl','element','stereo','priority','h','k','l','angle','length','distance','occ','u','frac','cart','slip','gap','height','i','sigma','ic','d','z','mean_i_sigma','score','message'];
   keys.sort((a,b)=>(important.includes(b)?1:0)-(important.includes(a)?1:0));
   return table(keys.map(title),obj.slice(0,800).map(q=>({
      attrs:typeof q.site==='number'?`data-site="${q.site}"`:q.hkl&&q.i!=null?`data-do="reflection-find:${q.hkl.join(',')}"`:typeof q.target==='number'?`data-site="${q.target}"`:'',
      cells:keys.map(k=>cell(q[k]))
   })))+(obj.length>800?hint('显示前 800 条。可导出全部记录。'):'');
 }
 if(typeof obj!=='object')return '<pre>'+cell(obj)+'</pre>';
 let values=[],groups=[];
 for(const [k,x]of Object.entries(obj)){
    if(Array.isArray(x)&&x.length&&typeof x[0]==='object'&&!Array.isArray(x[0])||x&&!Array.isArray(x)&&typeof x==='object')groups.push([k,x]);
    else if(x!=null&&(!Array.isArray(x)||x.length))values.push([k,x])
 }
 return (values.length?`<div class="kv-list">${values.map(([k,x])=>row(title(k),k.endsWith('completeness')||k==='friedel_coverage'?pct(x):cell(x))).join('')}</div>`:'')+groups.map(([k,x],i)=>`<details ${i<2?'open':''}><summary>${esc(title(k))}${Array.isArray(x)?' ('+x.length+')':''}</summary>${depth<5?readout(x,depth+1):'<pre>'+cell(x)+'</pre>'}</details>`).join('')||empty('没有记录');
}
export function showOutput(name,html,payload=null){
 const rows=payload?.kind==='crystalline-sponge'?payload.ligands.flatMap(x=>x.atoms.map((a,i)=>({ligand:x.index,position:i+1,element:a.element,x:a.frac[0],y:a.frac[1],z:a.frac[2],match:a.source?.label,operation:a.source?.code,error_A:a.error,clash:a.clash?.[0],clash_A:a.clash?.[1],mean_density_sigma:x.mean_sigma}))):payload?.kind==='restraint-check'?payload.groups:['void-electrons','mask-info'].includes(payload?.kind)?payload.components:payload?.kind==='habit'?habitRows(payload):payload?.kind==='listing'?(payload.outliers.length?payload.outliers:payload.cycles):Array.isArray(payload)?payload:['atom-types','disorder'].includes(payload?.kind)?payload.rows:payload?.kind==='hklbrush'?payload.candidates:payload?.octant_pct?.map((n,i)=>({octant:payload.octants[i],buried_pct:n,free_pct:100-n,volume_A3:Math.PI*payload.probe_A**3*n/600}))||payload?.ratios||payload?.isotope_peaks||payload?.fits||payload?.elements;
 U.output={name,html,payload,rows};const o=el('#output');o.hidden=false;
 o.innerHTML=`<div id="out-handle"></div><div id="output-head"><strong class="truncate">${esc(name)}</strong><span class="stretch"></span>
 ${payload?iconButton('out-json','导出 JSON','braces')+(rows?iconButton('out-csv','导出 CSV','download'):''):''}${iconButton('out-expand','展开或收回','expand')}${iconButton('out-close','关闭结果','x')}</div><div id="output-data">${html}</div>`;
 const handle=el('#out-handle');
 handle.onpointerdown=e=>{handle.setPointerCapture(e.pointerId);let height=o.offsetHeight;
 handle.onpointermove=x=>o.style.setProperty('--output-height',Math.max(120,height+e.clientY-x.clientY)+'px');
 handle.onpointerup=()=>handle.onpointermove=null};
}
export function result(name,payload){
 U.results.unshift({name,payload});if(U.results.length>24)U.results.pop();
 if(payload?.kind==='mask-info'){
   const q=payload;
   const header=`<div class="habit-summary"><strong>${esc(q.program)}</strong><span>体积 <b>${fmt(q.volume,2)} Å³</b></span><span>合计 <b>${fmt(q.electrons,3)} e</b></span><span>${q.has_fab?q.active?'ABIN 已启用':'FAB 已保存':'仅空隙记录'}</span>
      ${q.has_fab?btn('export:fab','下载 FAB','download','text'):''}</div>`;
   const body=table(['编号','分数坐标 · 中心','体积 (Å³)','积分 (e)','客体归属',''],q.components.map((r,i)=>[r.region,r.centroid?.map(x=>fmt(x,4)).join('　')||'—',fmt(r.volume,3),fmt(r.electrons,3),esc(r.content||'待定'),btn('mask-edit:'+i,'填写','pencil','text')]));
   showOutput(name,header+body+(q.details?`<details><summary>方法与参数</summary>${hint(q.details)}</details>`:'')+(q.components.length<q.component_count?hint('列出前 '+q.components.length+' 个空隙，共 '+q.component_count+' 个。'):'')+hint('客体归属随报告保存。使用结构编辑或 UNIT 指令调整晶胞组成。'),payload);
   U.output.project=U.s.project;U.output.revision=U.s.revision;return
 }
 if(payload?.kind==='void-electrons'){
   const q=payload,rows=q.components;
   const title=({mask:'迭代溶剂掩膜',difference:'Fo − Fc',fcf:'Fo − Fc（FCF）',ccp4:'CCP4'})[q.source]||q.source;
   const head=`<div class="habit-summary"><strong>${esc(title)} · ${q.support==='swept'?'探针扫过区域':'探针中心可达区域'}</strong><span>体积 <b>${fmt(q.volume,2)} Å³</b></span>
    <span>正积分 <b>${fmt(q.positive,3)} e</b></span><span>负积分 <b>${fmt(q.negative,3)} e</b></span>
    <span>合计 <b>${fmt(q.electrons,3)} e</b></span>${btn('void-e','积分设置','sliders-horizontal','text')}</div>`;
   const body=rows.length?table(['区域','维数','贯通轴','体积 (Å³)','净值 (e)','正值 (e)','负值 (e)','最高 (e/Å³)','最低 (e/Å³)','中心或峰位 · 分数坐标'],rows.map((r,i)=>({
     attrs:`data-do="void-peak:${i}" title="定位正峰" tabindex="0"`,cells:[r.region,r.dimension,r.axes.map((x,k)=>x?'abc'[k]:'').join('')||'—',fmt(r.volume,3),fmt(r.electrons,3),
     fmt(r.positive,3),fmt(r.negative,3),fmt(r.peak,3),fmt(r.hole,3),(r.centroid||r.peak_frac).map(x=>fmt(x,4)).join(' ')]
   }))):empty('该半径下没有可及空隙','可在积分设置中减小探针半径。');
   const steps=q.iterations?`<details><summary>掩膜迭代 · ${q.iterations.length} 轮</summary>${table(['轮次','电子数','R1 (all)','振幅比例','相位更新系数'],q.iterations.map(r=>[r.cycle,fmt(r.electrons,4),fmt(r.r1_all,6),fmt(r.scale,5),fmt(r.phase_factor,1)]))}</details>`:'';
   const notes=q.radii?Object.entries(q.radii).map(([key,x])=>key+' '+x).join('、'):'';
   const detail=`<details><summary>网格与原子半径</summary>${hint('晶胞网格 '+q.dims.join(' × ')+'。探针半径 '+q.probe+' Å。'+(q.shrink!=null?'回缩半径 '+q.shrink+' Å。':'')+(notes?'范德华半径 (Å)　'+notes:''))}</details>`;
   showOutput(name,head+body+(q.component_count>rows.length?hint('按体积显示前 '+rows.length+' 个区域，汇总包括全部 '+q.component_count+' 个区域。'):'')+steps+detail,payload);
   U.output.project=U.s.project;U.output.revision=U.s.revision;return
 }
 if(payload?.kind==='crystalline-sponge'){
   showOutput(name,spongeTable(payload),payload);
   U.output.project=U.s.project;U.output.revision=U.s.revision;
   return
 }
 if(payload?.kind==='habit'){showOutput(name,habitView(payload),payload);return initHabit(payload)}
 if(payload?.kind==='restraint-check'){
   showOutput(name,restraintTable(payload,true),payload);
   U.output.project=U.s.project;U.output.revision=U.s.revision;
   return
 }
 if(payload?.kind==='listing')return showOutput(name,listing(payload),payload);
 if(payload?.kind==='hklbrush'||payload?.kind==='atom-types'){
   const atom=payload.kind==='atom-types';
   showOutput(name,atom?typeTable(payload):brushTable(payload),payload);
   U.output.revision=U.s.revision;U.output.project=U.s.project;
   const box=el('#output-data'),toggle=el('#brush-all'),apply=el('#brush-action');
   if(toggle&&apply){
     const checks=Array.from(box.querySelectorAll('[data-brush]'));
     const update=()=>{const n=checks.filter(c=>c.checked).length;
       toggle.checked=n===checks.length;toggle.indeterminate=!!n&&!toggle.checked;
       apply.textContent=atom?(n?'采用选中的 '+n+' 处':'采用所选'):(n?'排除选中的 '+n+' 条':'排除所选');apply.disabled=!n
     };
     toggle.onchange=()=>{checks.forEach(q=>q.checked=toggle.checked);update()};
     for(const c of checks)c.onchange=update;
     update();
   }
   return
 }
 if(payload?.kind==='disorder'){
   const list=payload.rows;
   const text=payload.note||('差值图 σ = '+fmt(payload.sigma,4)+' '+payload.units+'。正差值峰距原子 0.36–1.16 Å，与长轴方向余弦的绝对值 ≥ 0.84。');
   const html=hint(text+'　点击位点可查看 ADP。')+table(['原子','判断','PART','占位','轴比','λ₁ / Å²','λ₃ / Å²','峰高 / σ','距离 / Å','|cos θ|','邻位'],list.map(x=>({
     attrs:`data-do="adp-site:${x.site}" tabindex="0"`,cells:[esc(x.atom),'<span class="'+(x.finding==='非正定'?'danger':x.finding==='核对长轴峰'?'accent':'muted')+'">'+esc(x.finding)+'</span>',x.part,fmt(x.occ,3),fmt(x.ratio,2),fmt(x.u_max,4),fmt(x.u_min,4),fmt(x.sigma,2),fmt(x.distance,3),fmt(x.cosine,3),esc(x.linked||'—')]
   })));
   return showOutput(name,html,payload)
 }
 if(payload?.[0]?.priority&&payload?.[0]?.rule){
   const labels=payload.map((row,i)=>({attrs:`data-site="${row.site}"`,cells:[esc(row.atom),esc(row.stereo||'—'),esc(row.priority?.join(' > ')||row.message),esc(row.rule||'—'),row.shell||'—',fmt(row.volume_signed,4),esc(row.inferred_orders?.join('、')||'—')]}));
   const details=payload.some(q=>q.spheres)?payload.filter(q=>q.spheres).map(q=>{
     const cols=['配体',...Array.from({length:q.shell},(_,i)=>'第 '+(i+1)+' 层')];
     const list=q.spheres.map((p,i)=>[esc(q.priority[i]),...p.map(v=>v.map(n=>n===0?'｜':n.toFixed(3).replace(/\.?0+$/,'')).join(' ').replace(/｜$/,'')||'—')]);
     return `<details><summary>${esc(q.atom)}　${esc(q.stereo)}　优先级比较</summary>${table(cols,list,'left')}</details>`
   }).join(''):'';
   return showOutput(name,table(['中心','构型','优先级 · 由高到低','规则','层数','有向体积 / Å³','推断多重键'],labels,'left')+(details?hint('数字为原子序数，竖线分隔不同母原子的分支。规则 1b 和 2 的细节见 JSON。')+details:hint('用 rsa -d 展开各层比较。点击中心可在结构中定位。')),payload)
 }
 if(payload?.octant_pct)return showOutput(name,buriedPlot(payload),payload);
 if(payload?.[0]?.site_operations)return showOutput(name,siteTable(payload),payload);
 if(name.startsWith('Tolman')&&Array.isArray(payload))return showOutput(name,coneTable(payload),payload);
 const html=(payload?.isotope_peaks?spectrumPlot(payload.isotope_peaks):payload?.ratios?ratioPlot(payload.ratios):'')+readout(payload);showOutput(name,html,payload)
}
export function resultFile(format){
 const p=format==='json'?U.output.payload:U.output.rows;
 if(format==='json')download(JSON.stringify(p,null,2),safeBase()+'-result.json','application/json');
 else{
  let keys=[...new Set(p.flatMap(x=>x&&typeof x==='object'?Object.keys(x):['value']))];
  download(csv([keys,...p.map(x=>keys.map(k=>{
      const v=k==='value'&&typeof x!=='object'?x:x?.[k];return typeof v==='object'?JSON.stringify(v):v
  }))]),safeBase()+'-result.csv','text/csv')
 }
}
export function history(){
 let body=U.s.history.map((item,i)=>`<button class="tile" data-do="rerun:${i}"><code class="blue truncate" style="width:36%;text-align:left">${esc(item.command)}</code><span class="stretch truncate">${esc(item.message)}</span><small>v${item.revision}</small>${icon('corner-left-up',14)}</button>`).join('');
 if(!body)body=empty('尚无命令','输入 help 查看命令目录，按 ↑ 找回上一条命令。');
 showOutput('操作历史',`<div style="padding:3px 14px">${body}</div>`,U.s.history)
}
export function profilePlot(x){
 if(!x?.profile)return '';
 const w=920,h=535,X=t=>73+813*(t-x.lo)/(x.hi-x.lo),Y=i=>465-i*3.78;
 const profile=x.profile.map((v,k)=>(k?'L':'M')+X(x.lo+k*x.step).toFixed(2)+' '+Y(v).toFixed(2)).join(' ');
 let body='';
 const step=[.2,.5,1,2,5,10,15,20,30].find(z=>(x.hi-x.lo)/z<13)||30;
 const label=(x,y,str,fill='#607276',size=14)=>`<text x="${x}" y="${y}" text-anchor="middle" font-size="${size}" fill="${fill}">${esc(str)}</text>`;
 for(let v=Math.ceil(x.lo/step)*step;v<=x.hi;v+=step)body+=label(X(v),491,Number(v.toFixed(1)))+`<path d="M${X(v)} 465v6" stroke="#7c8b8e"/>`;
 for(let y=0;y<=100;y+=20)body+=label(46,Y(y)+5,y)+`<path d="M73 ${Y(y)}H886" stroke="#e3eaeb"/>`;
 body+=`<path d="M73 70V465H886" fill="none" stroke="#51656a" stroke-width="1.4"/><path d="${profile}" fill="none" stroke="#6096a2" stroke-width="1.7" stroke-linejoin="round"/>`;
 const marked=[];
 for(const p of [...x.peaks].sort((a,b)=>b.intensity-a.intensity)){
   let xx=X(p.two_theta);if(marked.length>=8||p.intensity<5||marked.some(a=>Math.abs(a-xx)<65))continue;
   marked.push(xx);const start=Math.max(0,Math.round((p.two_theta-x.lo)/x.step)-3);
   const span=Math.ceil(28*(x.hi-x.lo)/813/x.step);
   let height=0;
   for(let k=Math.max(0,start-span);k<=Math.min(x.profile.length-1,start+span+5);k++)height=Math.max(height,x.profile[k]);
   body+=label(xx,Y(height)-14,'('+p.hkl.join(' ')+')','#344447',13)
 }
 return `<svg class="plot" xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${w} ${h}" font-family="Arial, system-ui, sans-serif" role="img" aria-label="模拟粉末衍射"><rect width="100%" height="100%" fill="#ffffff"/><text x="73" y="26" font-size="17" font-weight="600" fill="#25363a">${esc(U.s.formula)}   ·   ${esc(U.s.group)}</text><text x="886" text-anchor="end" y="26" font-size="14" fill="#69797c">λ = ${x.wavelength} Å      ${x.width_model?"FWHM(2θ)":"FWHM"} = ${x.width_model?fmt(x.fwhm,4)+" × (1 + 2θ/140)":x.fwhm}°</text>${body}${label(480,526,'2θ (°)','#35474b',17)}<text text-anchor="middle" transform="translate(14 269) rotate(-90)" font-size="16" fill="#35474b">Relative intensity (%)</text></svg>`
}
export function powderAction(what){
 const x=U.pxrd;if(!x)throw Error('请先计算粉末衍射');
 if(what==='table')result('模拟衍射峰',x.peaks);
 else if(what==='svg')download(profilePlot(x),safeBase()+'-pxrd.svg','image/svg+xml');
 else download(csv([['2theta_deg','I_pct'],...x.profile.map((p,i)=>[+(x.lo+x.step*i).toFixed(6),p])]),safeBase()+'-pxrd.csv','text/csv')
}

function spectrumPlot(peaks){
 if(!peaks.length)return '';
 const lo=peaks[0].mass_da,span=Math.max(1,peaks.at(-1).mass_da-lo);
 const x=m=>55+657*((m-lo)/span),y=i=>170-1.36*i;
 const lines=[0,50,100].map(i=>`<path d="M40 ${y(i)}H727" stroke="#e4ebec"/><text x="32" y="${y(i)+4}" text-anchor="end">${i}</text>`).join('');
 const stride=Math.ceil(peaks.length/8);
 const plot=peaks.map(({mass_da:m,intensity:i},k)=>`<path d="M${x(m)} 170V${Math.min(169,y(i))}" stroke="${i===100?'#416e60':'#3d666b'}" stroke-width="${Math.max(1,Math.min(5,400/span))}"><title>${fmt(m,6)} Da · ${fmt(i,5)} %</title></path>${k%stride===0?`<text x="${x(m)}" y="192" text-anchor="middle">${fmt(m,2)}</text>`:''}`).join('');
 return `<svg role="img" aria-label="天然同位素峰图" viewBox="0 0 755 214" style="max-height:260px;display:block;margin:auto;width:100%" fill="#607276" font-size="13"><text x="15" y="15">相对强度 (%)</text>${lines}${plot}<text x="724" y="210" text-anchor="end">Da</text></svg>`
}

function ratioPlot(rows){
 if(!rows.length)return '';
 const lo=rows[0].stol,hi=rows.at(-1).stol, values=rows.flatMap(r=>[r.ratio,r.fit]);
 const rlo=Math.min(...values,1)-.005,rhi=Math.max(...values,1)+.005;
 const X=x=>65+595*(x-lo)/Math.max(hi-lo,1e-6);
 const Y=y=>161-136*(y-rlo)/(rhi-rlo);
 let svg=`<svg viewBox="0 0 690 211" role="img" aria-label="分辨率与结构因子比值" style="width:100%;max-width:790px;display:block;margin:auto" font-size="12" fill="#526467"><text x="14" y="15">ΣFo / ΣFc</text>`;
 for(let i=0;i<=4;i++){
   const x=lo+(hi-lo)*i/4,y=rlo+(rhi-rlo)*i/4;
   svg+=`<path d="M65 ${Y(y)}H660" stroke="#e1e5e4" stroke-width="1"/><text x="54" y="${Y(y)+4}" text-anchor="end">${fmt(y,3)}</text><text x="${X(x)}" y="180" text-anchor="middle">${fmt(x,3)}</text>`
 }
 svg+=`<path d="M65 ${Y(1)}H660" stroke="#8e9d9c" stroke-dasharray="5 4"/><path d="M${rows.map(r=>X(r.stol)+' '+Y(r.fit)).join('L')}" fill="none" stroke="#8d604e" stroke-width="1.6"/><text x="360" y="203" text-anchor="middle">sinθ/λ (Å⁻¹)</text>`;
 for(const r of rows)svg+=`<circle cx="${X(r.stol)}" cy="${Y(r.ratio)}" r="3.8" stroke="white" fill="#3d666b"><title>${fmt(r.stol,4)} Å⁻¹ · ${fmt(r.ratio,4)} · ${r.count} 条反射</title></circle>`;
 return svg+'<circle cx="474" cy="11" r="4" fill="#3d666b"/><text x="485" y="15">分箱比值</text><path d="M562 11h19" stroke="#8d604e" stroke-width="2"/><text x="589" y="15">拟合曲线</text></svg>'
}

function siteTable(rows){
 return table(['位点','多重度','简并度','自由坐标','自由 Uij','SOF 乘数','位点对称操作'],rows.map(q=>({
   attrs:`data-site="${q.site}"`,
   cells:[esc(q.atom),q.mult,q.degeneracy,`<span title="${esc(q.xyz_basis.map(v=>v.map(n=>fmt(n)).join(' ')).join(' / '))}">${q.free_xyz} / 3</span>`,
     `<span title="${esc(q.uij_basis.map(v=>v.map(n=>fmt(n)).join(' ')).join(' / '))}">${q.free_uij} / 6</span>`,fmt(q.sof_multiplier,4),q.site_operations.map(esc).join(' · ')]
 })))+hint('点选行查看对应原子。指向自由参数数目，可查看其允许的变化方向。');
}
function coneTable(rows){
 return table(['中心','金属','锥角','取代基','最外侧 H','半角','M–P','C–H'],rows.flatMap(q=>q.issue?[{attrs:`data-site="${q.site}"`,cells:[esc(q.atom),`<span>${esc(q.issue)}</span>`]}]:
 q.groups.map((b,i)=>({
    attrs:`data-site="${b.limiting_H.site}"`,
    cells:[i?'':esc(q.atom),i?'':esc(q.metal?.label||'虚拟'),i?'':`<b>${fmt(q.angle_deg)}°</b>`,
      esc(b.start.label),esc(b.limiting_H.label+' · '+b.limiting_H.code),fmt(b.half_angle_deg)+'°',fmt(q.M_P_A,2)+' Å',fmt(q.C_H_A,3)+' Å']
 }))))+hint('每个取代基贡献一个半角。点击行选择该取代基上决定锥角的氢原子。');
}
function buriedPlot(data){
 const {octant_pct:angles,buried_pct:total}=data;
 let svg=`<svg class="plot" viewBox="0 0 766 172" role="img" aria-label="埋藏体积与八分区" fill="#304045" font-size="12.5" xmlns="http://www.w3.org/2000/svg">
 <text x="22" y="27" font-size="14" font-weight="600">${esc(data.center)} · 埋藏体积</text>
 <text x="20" y="72" fill="#365e64" font-weight="500" font-size="36">${fmt(total,2)}%</text>
 <text x="23" y="101">${fmt(data.buried_A3,2)} Å³　／　R = ${fmt(data.probe_A,2)} Å</text>
 <text x="23" y="126" fill="#607075">${data.spheres.length} 个原子球 · 半径 × ${fmt(data.vdw_scale,2)}</text>
 <text x="23" y="150" fill="#607075">${num(data.directions)} 个方向 · 采样差 ${fmt(data.sampling_delta_pct,3)}%</text>`;
 for(let i=0;i<2;i++){
    svg+=`<g transform="translate(${369+236*i} 90)" text-anchor="middle" fill="#607075"><text x="-86" y="-48" font-weight="600">${i?'−z':'+z'}</text>
       <text y="-71">+y</text><text y="79">−y</text><text y="4" x="82">+x</text><text y="4" x="-82">−x</text>`;
    for(let k=0;k<4;k++){
      const a=4*i+k,x=k&1?-1:1,y=k&2?1:-1,n=angles[a];
      svg+=`<g><title>${esc(data.octants[a])} · ${fmt(n,3)}%</title><path transform="scale(${x} ${y})" d="M0 0H66A66 66 0 0 1 0 66Z" fill="#456e74" fill-opacity="${.07+.83*n/100}" stroke="white" stroke-width="1.3"/>
       <text x="${x*29}" y="${y*27+4}" fill="${n>70?'white':'#223639'}" font-weight="600">${fmt(n,1)}%</text></g>`;
    }
    svg+='</g>';
 }
 const {spheres,octants,octant_pct,...summary}=data;
 return svg+'</svg><details><summary>坐标系和计算参数</summary>'+readout(summary)+'</details><details><summary>相交的原子球 ('+spheres.length+')</summary>'+readout(spheres)+'</details>';
}


function brushTable(d){
 const links=d.applied?btn('brush-undo','撤销排除','undo-2','sm'):d.count?`<label class="check"><input type="checkbox" id="brush-all">全选</label><button id="brush-action" class="btn sm primary" data-do="brush-apply" disabled>排除所选</button>`:'';
 const header=`<div class="actions brush-summary"><span class="stretch">${num(d.group_count)} 组含 ≥ 4 条观测 · σ / σmin &gt; ${fmt(d.ratio_limit,2)}${d.friedel?' · 合并 Friedel 对':''}${d.applied?' · 已排除':' · 仅预览'}</span>${links}</div>`;
 if(!d.count)return header+hint('没有超过阈值的记录。');
 const shown=d.candidates.slice(0,5000);
 return header+table(['','原始行','h k l','I','σ','最小 σ','σ / σmin','组内数','d (Å)','批次'],shown.map(a=>[
    d.applied?'✓':`<input type="checkbox" aria-label="选择反射 ${a.index}" data-brush="${a.index}">`,a.source_row??a.index,
    btn('brush-row:'+a.index,a.hkl.join(' '),'','text mono'),fmt(a.i,2),fmt(a.sigma,2),fmt(a.best_sigma,2),'<b>'+fmt(a.ratio,2)+'</b>',a.group_size,fmt(a.d,4),a.batch||'—'
 ]))+(d.count>shown.length?hint('显示前 5,000 条。全选只作用于画面内的记录，CSV 包含完整候选表。'):'');
}

function typeTable(d){
 const r=d.r1_comparison;
 const state=d.accepted?(r?'R1　'+pct(r[0])+' → '+pct(r[1]):'已采用'):'仅预览';
 const links=d.accepted?btn('types-undo','撤销修改','undo-2','sm'):d.suggestions?`<label class="check"><input type="checkbox" id="brush-all">全选建议</label><button id="brush-action" class="btn sm primary" data-do="types-apply" disabled>采用所选</button>`:'';
 const evidence=d.observations?'反射 A / B　'+d.observations.map(num).join(' / '):d.library?'参考库 · '+num(d.library)+' 条':'同一模型的其他位点';
 const info=d.observations?((d.relaxed?'先在临时副本里联合估计轻原子散射强度和热位移。':'')+'A、B 列为两组反射的归一化残差降幅，正值表示改善。采用时更新元素、标签和 ΔU，保留原坐标及占位。'):'局部比较使用非氢近邻元素、键长和夹角。';
 const detail=d.map_sigma!=null?' 差值图 σ = '+fmt(d.map_sigma,4)+'。积分半径 0.5 Å。':'';
 const head=`<div class="actions brush-summary"><span class="stretch">${esc(evidence)}　·　${esc(state)}</span>${links}</div>`;
 const rows=d.rows.slice(0,5000).map(x=>{
    const pick=x.change&&!d.accepted?`<input type="checkbox" aria-label="采用 ${esc(x.atom)} 为 ${esc(x.candidate)}" data-brush="${x.site}">`:'';
    const status=x.renamed?'已采用':x.locked?'已锁定':!x.confident?'需复核':x.element===x.candidate?'一致':d.accepted?'已保留':x.change?'建议修改':'环境相近';
    return [pick,`<button class="btn text mono" data-site="${x.site}">${esc(x.renamed||x.atom)}</button>`,esc(x.element),`<span class="${x.change?'accent':''}">${esc(x.candidate)}</span>`,status,
      `<span class="${x.unusual_u?'warn':''}">${fmt(x.U_ratio,2)}</span>`,
      ...d.observations?[fmt(x.delta_u,4),fmt(x.gain?.[0],1),fmt(x.gain?.[1],1)]:[],
      ...d.map_sigma!=null?[fmt(x.peak,3),fmt(x.integral,3)]:[],
      esc(x.environment||'—'),x.neighbors??'—',x.pass]
 });
 return head+table(['','位点','原类型','候选','判定','U / 中位数',...d.observations?['ΔU / Å²','A','B']:[],...d.map_sigma!=null?['峰高','积分']:[],'近似环境','近邻','轮次'],rows)+hint(info+detail+' 点击位点可在结构中定位。'+(d.note?' '+d.note:'')+(d.count>rows.length?' 显示前 5,000 条，CSV 包含完整候选表。':''))
}

export function restraintTable(data,check=false){
 const rows=data.groups.map((q,i)=>({...q,i})).sort((a,b)=>b.final_max-a.final_max);
 const numUnit=(q,k)=>Number.isFinite(q[k])?fmt(q[k],4)+(q.unit?' '+esc(q.unit):''):'—';
 const peak=v=>v>=4?`<span class="badge warn">${fmt(v,2)}</span>`:fmt(v,2);
 const info=check?'按最大绝对偏差排序。点击指令可定位偏差最大的位点组。':'每条指令按残差分量汇总。';
 if(!rows.length)return empty('当前模型没有限制项','可加入 DFIX、SADI、RIGU 等指令后重新检查。');
 const cells=table(check?['限制指令','当前值','目标','行数','最大 |Δ/σ|','Σ(Δ/σ)²']:['限制指令','行数','初始最大值','最终最大值','最终平方和'],
   rows.slice(0,500).map(q=>{
     const text=`<span class="mono" title="${esc(q.instruction)}">${esc(q.instruction)}</span>`;
     return [check&&q.sites?.length?`<button type="button" class="btn text sm" data-do="rest-site:${q.i}">${text}</button>`:text,
       ...(check?[numUnit(q,'current'),(q.minimum?'≥ ':'')+numUnit(q,'target')]:[]),q.rows,...(check?[]:[q.rows?peak(q.initial_max):'—']),
       q.rows?peak(q.final_max):'未匹配',q.rows?fmt(q.final,3):'—']
   }));
 return cells+hint(info+' 最大值为 |Δ/σ|。4 以上着色提示复核。'+(rows.length>500?'表中显示前 500 条。':''))+(data.notes||[]).map(n=>`<p class="msg warn">${esc(n)}</p>`).join('')
}

function spongeTable(p){
 const added=p.added!=null,one=p.ligands.length===1;
 const button=(k,n,title,icon,off=false)=>btn('sponge-'+k+':'+n,title,icon,'text sm',off?'disabled':'');
 const scene=p.ligands.map(x=>{
    const conflicting=x.conflicts>0;
    const title=x.anchors.map(a=>a.label+' @ '+a.code).join('　');
    const who=`<span title="${esc(title)}">${esc(x.anchors.map(a=>a.label).join(' · '))}</span>`;
    const contact=x.distances.map(n=>fmt(n,3)).join('　');
    return [x.index,who,contact,x.matched+' / 24',fmt(x.rms,3),...(p.density?[fmt(x.mean_sigma,2)]:[]),
      conflicting?`<span class="warn">${x.conflicts} 处</span>`:'—',
      added?'':button('show',x.index,'预览','eye')+button('fit',x.index,x.missing?'补全 '+x.missing:'已齐全','plus',conflicting||!x.missing)]
 });
 const total=p.ligands.reduce((s,x)=>s+x.missing,0);
 const header=`<div class="habit-summary"><span>金属节点 <b>${p.nodes.length}</b></span><span>配位方向 <b>${p.linked} / ${p.available}</b></span>
  <span>${p.density?'按当前密度图拟合':'按配位几何拟合'}</span>
  ${added?btn('sponge-refresh','重新分析','refresh-cw','text'):p.ligands.length?btn('sponge-hide','清除预览','x','text'):''}</div>`;
 const rows=scene.length?table(['编号','锚点','M–N / Å','已有位点','RMSD / Å',...(p.density?['缺位均值 / σ']:[]),'近接',''],scene):
    empty('未找到 TPT 配体','检查空间群、金属位点和两个卤素的配位方向。');
 const node=table(['金属','两个卤素','相关副位点','连接的配体'],p.nodes.map(x=>[esc(x.label),esc(x.halides.map(a=>a.label+' @ '+a.code).join('　')),esc(x.alternates.join('、')||'—'),x.links.join('、')||'—']));
 const angles=table(['编号','金属三角形 RMSD / Å','最大角偏差 / °','三个吡啶环转角 / °','近接原子'],p.ligands.map(x=>[x.index,fmt(x.triangle_rms,3),fmt(x.max_angle,2),x.torsions.map(n=>fmt(n,1)).join('　'),esc(x.atoms.filter(a=>a.clash&&!a.source).map(a=>a.clash[0]+' '+fmt(a.clash[1],2)+' Å').join('、')||'—')]));
 const footer=added?hint('表格为操作前记录。点重新分析查看补全后的配位与偏差。'):
   `<div class="habit-summary">${!one&&p.ligands.length?button('show',0,'预览全部','layers'):''}
    ${!one&&total?button('fit',0,'补全全部 '+total+' 个位点','plus',p.ligands.some(x=>x.conflicts)):''}
    <span>RMSD 按已有的同元素位点计算。粉灰轮廓表示预测位置。</span></div>`;
 return header+rows+footer+`<details><summary>金属的对称副本与配体几何</summary>${node}${angles}</details>`
}
