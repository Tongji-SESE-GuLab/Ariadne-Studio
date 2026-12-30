// Values belong to the tabulated refinement, even after additional edits.
import {U,esc,fmt,num,btn,hint,table} from './common.js';
const sections=(label,rows,head,render,open=false)=>rows?.length?
 `<details ${open?'open':''}><summary>${label} · ${num(rows.length)}</summary>${table(head,rows.map(render))}</details>`:'';
const number=x=>x==null?'—':esc(x);
const metric=(label,x)=>x==null?'':`<span>${label}<strong>${number(x)}</strong></span>`;
const pretty=x=>Array.isArray(x)?x.map(number).join('  '):number(x);
function cycleTable(p){
 const rust=p.program?.includes('Rust');
 if(rust)return [['轮次','衍射残差平方和','限制项','最大步长','强度比例','阻尼','日志行'],t=>[t.cycle,fmt(t.diffraction,5),fmt(t.restraint_loss,5),number(t.max_step),fmt(t.scale,7),number(t.damping),t.line]];
 return [['轮次开始前','wR2','GoF','GoF 含限制','变化参数','最大位移 / σ','参数','位点','日志行'],t=>[t.active===0?'最终评估':number(t.cycle),fmt(t.wr2,4),fmt(t.gof,3),fmt(t.restrained_gof,3),number(t.active),fmt(t.shift_esd,3),number(t.parameter),number(t.atom),t.line]]
}
function bins(caption,items,unit){
 return sections(caption,items,[unit,'反射数','GoF','ΣFo² / ΣFc²','R1'],t=>[number(t.from)+' – '+(t.to==null?'∞':number(t.to)),number(t.count),fmt(t.gof,3),fmt(t.ratio,3),fmt(t.r1,3)])
}
export function listing(d){
 const p=d.params,i=U.s.originals.indexOf(d.file);
 const data=(k,n=4)=>p[k]==null?null:fmt(p[k],n);
 const totals=metric('R1',data('R1'))+metric('R1 全部',data('R1all'))+metric('wR2',data('wR2'))+metric('GoF',data('S',3))+
    metric('反射数',p.ref_used)+metric('参数个数',p.param_n)+metric('限制条数',p.restraints)+metric('NPD',p.npd)+metric('Δ/σ 最大值',p['max_shift/esd']);
 const source=`<div class="between"><strong>${esc([p.program,p.version].filter(Boolean).join(' '))}</strong>${i>=0?btn('original:'+i,'下载日志','download','sm'):''}</div>`;
 const warnings=d.warnings.map(w=>`<p class="msg warning">${esc(w.message.replace(/^\*+|\*+$/g,'').trim())} <small>· 第 ${w.line} 行</small></p>`).join('');
 const abs=metric('Flack x · 经典拟合',p.flack)+metric('Parsons 商法',p.parson)+metric('商法样本数',p.quotients);
 const additional=metric('Rint',p.Rint)+metric('Rσ',p.Rsig)+metric('Δρ max · e/Å³',p.peak)+metric('Δρ min · e/Å³',p.hole)+metric('R1 傅里叶',p.R1_fourier);
 const [chead,crender]=cycleTable(p);
 const spots=d.outliers.length?`<details open><summary>偏差较大的反射 · ${num(d.outliers.length)}</summary>
  ${hint('点选一行查看等价观测。'+(p.friedel_merged?'日志已合并 Friedel 对。':'')+'星号表示 SHELXL 标记为抑制或 Rfree 的反射。')}
  ${table(['h k l','Fo²','Fc²','误差 / σ','Fc / Fc max','d (Å)','日志行'],d.outliers.map(t=>({
    attrs:'data-do="lst-find:'+t.hkl.join(',')+'" tabindex="0"',
    cells:[(t.flagged?'* ':'')+pretty(t.hkl),fmt(t.i,2),fmt(t.ic,2),fmt(t.error_esd,2),fmt(t.relative,3),fmt(t.d,2),t.line]
  })),'data-list')}</details>`:'';
 return `<div class="listing-report">${source}<div class="listing-metrics">${totals}</div>${warnings}
    ${abs?'<div class="listing-metrics">'+abs+'</div>':''}
    ${additional?'<div class="listing-metrics">'+additional+'</div>':''}
    ${d.weight.length?'<p class="hint">建议权重　<code>WGHT '+pretty(d.weight)+'</code></p>':''}
    ${sections('最小二乘循环',d.cycles,chead,crender,true)}
    ${sections('全局参数',d.globals,['名称','参数值','标准不确定度','位移 / σ','日志行'],t=>[esc(t.name),number(t.value),number(t.su),number(t.shift_esd),t.line])}
    ${sections('最后一轮列出的限制',d.restraints,['指令','实际值','目标值','误差','σ','误差 / σ','日志行'],t=>[esc(t.instruction),number(t.observed),number(t.target),number(t.error),number(t.sigma),fmt(t.z,2),t.line])}
    ${spots}
    ${bins('按分辨率分组',d.shells,'d (Å)')}
    ${bins('按振幅分组',d.amplitude,'Fc / Fc max')}
    ${sections('差值密度极值',d.extrema,['类型','e/Å³','分数坐标','日志行'],t=>[t.type==='peak'?'最高峰':'最深谷',number(t.height),pretty(t.frac),t.line])}
    ${sections('位移张量主值',d.axes,['位点','λ₁ (Å²)','λ₂ (Å²)','λ₃ (Å²)','正定性','日志行'],t=>[esc(t.atom),...t.u.map(x=>fmt(x,4)),t.npd?'NPD':'正定',t.line])}
  </div>`
}
