import {esc,fmt,num,pct,btn,sub,hint,table,prettyGroup,row,empty} from './common.js';

const stats=values=>`<div class="metrics diag-stats">${values.map(([name,value])=>`<div><span>${esc(name)}</span><strong>${esc(value)}</strong></div>`).join('')}</div>`;
const frame=(header,body)=>`<div class="section diag">${header}${body}</div>`;
function groupResults(d,rust,canUse){
 const items=d.groups;
 const ok=items.filter(x=>x.compatible_metric!==false);
 const header=rust?stats([['度量相容设置',num(d.tested_settings)],['P1 独立反射',num(d.p1)],['Friedel 合并 R',pct(d.friedel_r)]])
 :stats([['度量相容',num(ok.length)],['已检查',num(items.length)],['最低矛盾分',fmt(ok[0]?.score,3)]]);
 const rows=items.map((g,i)=>{
   const name=prettyGroup({group:g.group||g.spacegroup});
   const score=fmt(g.score,3);
   const absence=g.tested??g.n_tested_absences, errors=g.violations??g.n_absence_violations_3sigma;
   const conflict=errors&&rust&&canUse?btn('sg-exceptions:'+i,num(errors),'','sm text warn-number','title="回查反射与采集批次"'):errors?`<span class="warn-number">${num(errors)}</span>`:num(errors);
   const trial=canUse&&g.compatible_metric!==false?btn('sg-trial:'+i,'试解','','sm text','title="将此空间群填入求解面板"'):'';
   const title=g.compatible_metric===false?esc(g.diagnostic):rust?`低角覆盖率 ${pct(g.low_angle_coverage)}，点群 ${esc(g.point_group)}`:'';
   return {attrs:`title="${title}"`,cells:[`<strong>${name}</strong>`,score,rust?fmt(g.r_sym,4):fmt(g.equivalent_reduced_chi2,3),num(absence),conflict,rust?fmt(g.mean_abs_e2_minus_1,3):num(g.n_operations),trial]}
 });
 let body=hint(rust?'综合分越高，候选与晶胞、系统消光和等价反射越相符。点击超限数回查数据。R 只统计独立的非 Friedel 等价观测。':'矛盾分越低越好。χ² 只比较有等价观测的反射。');
 if(d.equal_score?.length>1)body+=`<p class="msg mt">并列候选　${esc(d.equal_score.join('、'))}</p>`;
 body+=rows.length?table(['空间群',rust?'综合分 ↓':'矛盾分 ↑',rust?'R 对称':'χ² / ν','消光检验','超 3σ',rust?'⟨|E²−1|⟩':'操作数',''],rows,'diag-body') :empty('当前条件下没有相容的候选');
 if(rust&&ok.length){
   const top=ok[0];
   body+=`<details class="mt"><summary>${prettyGroup(top)}　消光证据</summary>`+
    table(['来源','实测','超 5σ','最大 I/σ','指数','缺测'],[['点阵',top.centering],['滑移与螺旋',top.glide_screw]].map(([key,r])=>[key,num(r?.tested),num(r?.violations_5sigma),fmt(r?.max_i_sigma,2),esc(r?.max_hkl?.join(' ')||'—'),num(r?.missing)]))+
    hint('缺测统计采用低角测试球。I/σ 和超限数基于实测反射。')+'</details>';
 }
 return frame(header,body)
}
const formatOp=matrix=>matrix.map(r=>r.map((x,j)=>!x?'':(x>0?'+':'−')+(Math.abs(x)===1?'':Math.abs(x))+['h','k','l'][j]).join('').replace(/^\+/,'')).join(', ');
function twinResults(d,canUse){
 const best=d.laws[0];
 let body=d.model?hint('固定当前结构，按 σ 加权拟合两畴强度。候选可直接填入精修面板。'):hint('载入结构后可拟合第二畴分数。目前按晶格度量列出候选，结合强度对进行 H 检验。');
 if(!d.laws.length)body+=empty('当前度量与点群下未找到额外的整格孪晶操作');
 else body+=table(['倒易空间操作','阶数','H 检验','第二畴','条件 σ','R1',''],d.laws.map((r,i)=>{
    const canFit=d.model&&r.identifiable;
    const label=canFit?'试精修':!d.model&&r.order===2&&!r.inversion?'试解':'';
    return {attrs:`title="度量偏差 ${fmt(r.metric_error,7)}，配对 ${num(r.h_test.count)}"`,cells:[`<span class="mono">${esc(formatOp(r.matrix))}</span>`,num(r.order),fmt(r.h_test.mean_abs),pct(r.fraction,3),fmt(r.sigma_conditional,5),fmt(r.r1,5),canUse&&label?btn((canFit?'law-fit:':'law-solve:')+i,label,'','sm text'):'']}
 }),'diag-body');
 const l=d.l_test;
 if(l.count)body+=`<details class="mt"><summary>局部强度分布　${num(l.count)} 对</summary>`+table(['L 检验','⟨|L|⟩','⟨L²⟩'],[['实测',fmt(l.mean_abs),fmt(l.mean_square)],['非中心单畴','0.500','0.333'],['等量双畴','0.375','0.200']])+hint('同奇偶性、相近分辨率下按强度配对。各向异性和伪平移也会改变这组统计量。')+'</details>';
 else if(l.reason)body+=hint(l.reason);
 return frame(stats([['孪晶操作',num(d.laws.length)],['单畴 R1',fmt(best?.r1_single,5)],['最小 χ² 候选 R1',fmt(best?.r1,5)]]),body)
}
function quotients(d){
 const n=d.q_calculated?.length;
 if(!n)return '';
 const x=d.q_calculated,y=d.q_observed;
 const quantile=arr=>Math.max(1e-8,[...arr].map(Math.abs).sort((a,b)=>a-b)[Math.floor((n-1)*.995)]);
 const dx=quantile(x)*1.08,dy=quantile(y)*1.08;
 const sx=z=>310+244*z/dx,sy=z=>121-90*z/dy;
 const slope=1-2*d.x;
 const marks=[];
 for(let i=0;i<n;i+=Math.ceil(n/4000)){
  if(Math.abs(x[i])>dx||Math.abs(y[i])>dy)continue;
  marks.push(`<circle cx="${fmt(sx(x[i]),2)}" cy="${fmt(sy(y[i]),2)}" r="2.15"><title>${esc(d.pair_hkl?.[i]?.join(' '))} · ${fmt(x[i],6)}, ${fmt(y[i],5)}</title></circle>`)
 }
 const t=Math.min(dx,dy/Math.max(1e-10,Math.abs(slope)));
 return `<svg class="quotients" viewBox="0 0 610 254" role="img" aria-label="Friedel 反射对的实测商与计算商">
 <path d="M66 121 H554 M310 31 V211 M66 211 H554 M66 31 V211" stroke="var(--line)" fill="none"/>
 <g fill="var(--blue)" fill-opacity=".31">${marks.join('')}</g>
 <path d="M${sx(-t)} ${sy(-slope*t)} L${sx(t)} ${sy(slope*t)}" stroke="var(--rose)" stroke-width="2"/>
 <g fill="var(--sub)" font-size="12" text-anchor="middle"><text x="66" y="230">${fmt(-dx,5)}</text><text x="554" y="230">${fmt(dx,5)}</text>
 <text x="310" y="236">Q(calc)</text><text x="64" y="17">Q(obs)</text><text x="54" y="35" text-anchor="end">${fmt(dy,3)}</text><text x="54" y="215" text-anchor="end">${fmt(-dy,3)}</text></g></svg>`
}
function absoluteResults(d){
 return frame(stats([['反演分数 x',fmt(d.x,5)],['条件标准不确定度',fmt(d.standard_uncertainty_conditional,5)],['Friedel 对',num(d.n_friedel_pairs)]]),
   quotients(d)+row('χ² / ν',fmt(d.chi_square/d.degrees_of_freedom,4))+row('拟合斜率 1 − 2x',fmt(1-2*d.x,5))+
   hint('固定当前模型，用反射对的强度商估计 x。图中直线为加权拟合，坐标显示绝对值的 99.5 分位附近。拟合使用所有通过筛选的反射对。'))
}
export function diffraction(job,canUse){
 const d=job.details;
 if(job.action==='symmetry'&&Array.isArray(d.groups))return groupResults(d,job.engine==='rust',canUse);
 if(job.action==='testr'&&Array.isArray(d.laws))return partialResults(d,canUse);
 if(job.action==='twins'&&Array.isArray(d.laws))return twinResults(d,canUse);
 if(job.action==='absolute'&&Number.isFinite(d.x))return absoluteResults(d);
 return null
}
export function guestResults(d){
 const m=d.models[d.selected],params=m.parameters;
 const choices={empty:'空主体',dual:'等占位',plus:'正向（同占位）',minus:'反向（同占位）',free:'自由比例',separate_plus:'正向（重拟合）',separate_minus:'反向（重拟合）'};
 const point=p=>'<span class="mono">'+p.map(x=>fmt(x,5)).join('　')+'</span>';
 const interval=(name,c)=>[name,fmt(c.delta_R1,6),fmt(c.ci95[0],6)+' 至 '+fmt(c.ci95[1],6),num(c.groups)];
 const title=stats([['分子占位',fmt(params.occupancy,5)],['正向比例',pct(params.plus_fraction)],['独立集 R1',fmt(m.audit.R1,5)]]);
 let body=title+row('位置来源',d.search==='work'?'工作集差值图':'给定位置')+row('中心 N',point(d.pose.centre))+row('指向 O 端',point(d.pose.axis));
 if(d.law)body+=row('第二畴分数',pct(params.twin_fraction,4));
 if(Object.keys(d.host_disorder||{}).length)body+=row('主体构象 1',pct(params.host_A,4));
 body+=sub('与空主体比较')+table(['比较','ΔR1','95% 区间','反射组'],[
    interval('独立集 · 所选 − 空主体',d.audit_selected_minus_empty),
    interval('选择集 · 等占位 − 空主体',d.selection_dual_minus_empty),
    interval('选择集 · 正向 − 反向',d.selection_plus_minus),
    interval('选择集 · 重拟合正向 − 反向',d.selection_refitted_plus_minus)
 ]);
 body+=hint('ΔR1 小于零表示前一模型的残差更低。区间按关联反射组重采样。');
 body+=sub('取向比较 · '+choices[d.selected])+table(['模型','占位','工作 R1','选择 R1','独立 R1'],
  Object.entries(choices).map(([k,n])=>{
     const q=d.models[k];
     return [k===d.selected?'<strong>'+n+'</strong>':n,fmt(q.parameters.occupancy,4),fmt(q.work.R1,5),fmt(q.selection.R1,5),fmt(q.audit?.R1,5)]
  }));
 body+=hint('工作集 '+num(d.counts.work)+'，选择集 '+num(d.counts.selection)+'，独立集 '+num(d.counts.audit)+'。各指标基于 |F| 与模型振幅。');
 if(d.search==='work')body+='<details><summary>搜索位置与拟合状态</summary>'+table(['中心分数坐标','接触 (Å)','选择 R1','收敛'],d.locations.map(x=>[point(x.pose.centre),fmt(x.nearest_host_A),fmt(x.selection.R1,5),x.converged?'是':'否']))+'</details>';
 body+='<div class="actions mt">'+btn('job-file:profile.json','拟合数据','download','sm')+btn('job-file:split.csv','反射分组','download','sm')+'</div>';
 return frame('',body)
}

function partialResults(d,canUse){
 const caption=stats([['搜索方向',num(d.directions)],['单畴 wR2 · 拟合组',fmt(d.wr2,5)],['单畴 wR2 · 留出组',fmt(d.holdout_wr2,5)]]);
 let body=hint(`拟合组 ${num(d.train)} 条，留出组 ${num(d.holdout)} 条。以 Å⁻¹ 为单位的匹配容差为 ${fmt(d.tolerance,5)}。表格按拟合组 wR2 改善量排序。`);
 if(d.laws.length){
   body+=table(['二重轴','重叠数','RMS (Å⁻¹)','BASF','拟合 wR2','留出 wR2',''],d.laws.map((r,i)=>({
    attrs:`title="${esc('留出重叠 '+r.holdout_overlaps+' 条，BASF 条件 σ = '+fmt(r.sigma_conditional,6))}"`,
    cells:[`${r.frame==='direct'?'正':'倒易'} [${r.direction.join(' ')}]`,num(r.overlaps),fmt(r.rms_A_inv,5),pct(r.fraction),fmt(r.wr2,5),
      `<span style="color:${r.positive_holdout?'var(--teal)':'var(--rose)'}">${fmt(r.holdout_wr2,5)} ${r.positive_holdout?'↓':'·'}</span>`,
      canUse?btn('make-overlap:'+i,'转 HKLF 5','','sm text'):'']
   })),'diag-body');
   body+=hint('↓ 表示留出组 wR2 下降。转入 HKLF 5 时，保留单独反射并用选定比例初始化 BASF。可在联合精修后比较模型或撤销。');
   body+='<details class="mt"><summary>旋转矩阵 · 作用于 h k l 列向量</summary>'+table(['轴','第一行','第二行','第三行'],d.laws.map(r=>[r.direction.join(' '),...r.matrix.map(t=>t.map(x=>fmt(x,6)).join(' '))]))+'</details>'
 }else body+=empty('当前容差下没有符合条件的双畴候选');
 body+=`<details class="mt"><summary>残差最大的 ${d.outliers.length} 条反射</summary>`+table(['h k l','I','σ','Ic','加权残差','分组'],d.outliers.map(r=>[r.hkl.join(' '),fmt(r.i,2),fmt(r.sigma,2),fmt(r.ic,2),fmt(r.z,2),r.holdout?'留出':'拟合']))+'</details>';
 return frame(caption,body);
}
