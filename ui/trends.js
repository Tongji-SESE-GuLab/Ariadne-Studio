// One point per adopted model. The parent revision defines a curve even
// when undo or an explicit restore starts a new refinement branch.
import {U,el,esc,fmt,num,btn,table,hint,select,openDialog,api,guard,csv,download,safeBase} from './common.js';
import {historicalParameters} from './parameters.js';
import {historicalCycles} from './cycles.js';
import {changes,keyOf} from './quality.js';

const fields=[
 ['r1','R1 (gt)',6],['r1_all','R1 (all)',6],['wr2','wR2',6],['gof','GoF',4],
 ['peak','Max peak',5],['hole','Min hole',5],['residual_rms','RMS',5],
 ['r_int','Rint',6],['r_sigma','Rσ',6],['shift','最大位移 / σ',6],['npd','NPD',0]
];
const density=k=>['peak','hole','residual_rms'].includes(k);
const value=(r,k)=>k==='peak'?r.metrics.residual?.[1]:k==='hole'?r.metrics.residual?.[0]:r.metrics[k];
const toText=(r,k,d)=>{const v=value(r,k);return (k==='peak'&&v>0?'+':'')+fmt(v,d)};
const status=r=>({input:'提交时的结果',calculated:'初始评估',converged:'已收敛',rank_deficient:'秩不足',not_converged:'未收敛',evaluation:'仅评估',unreported:'已采用'}[r.status]||r.status);
const engine=r=>r.action==='input'?(r.status==='calculated'?'初始评估':'输入模型'):U.engines.find(e=>e.id===r.engine)?.title||r.engine;
const merge=r=>({none:'逐条',individual:'标准化指数',shelx:'SHELX',variance:'方差倒数',hklf5:'重叠组'}[r.merge]||r.merge);
const describe=r=>'v'+r.revision+' · '+engine(r);
function changed(a,b){
 if(!a||!b)return [];
 const list=[];
 if(a.series!==b.series||a.data!==b.data)list.push('反射数据或筛选条件');
 if(a.group!==b.group)list.push('空间群');
 if(a.unit!==b.unit)list.push('密度单位');
 if(a.merge!==b.merge||a.merge_mode!==b.merge_mode)list.push('合并方式');
 if(a.weighting!==b.weighting)list.push('权重');
 if(a.metrics.reflections!==b.metrics.reflections)list.push('精修反射数');
 if(a.metrics.threshold&&b.metrics.threshold&&a.metrics.threshold!==b.metrics.threshold)list.push('观测阈值');
 return list
}
function chart(rows,selected,base,metric){
 const [k,name,d]=fields.find(f=>f[0]===metric);
 const data=rows.map(r=>density(k)&&r.unit!==selected.unit?null:value(r,k));
 const numbers=data.filter(Number.isFinite);
 if(!numbers.length)return hint('各版本均未记录该项。');
 const width=Math.max(270,Math.min(750,Math.floor(innerWidth*.94)-44),rows.length*47+82);
 const edge=68,x=i=>rows.length>1?edge+(width-edge-22)*i/(rows.length-1):width/2;
 const min=Math.min(...numbers),max=Math.max(...numbers);
 const ideal=Math.max((max-min)/3,10**(-d));
 const power=10**Math.floor(Math.log10(ideal));
 const step=[1,2,2.5,5,10].find(v=>power*v>=ideal-1e-14)*power;
 let lo=Math.floor(min/step),hi=Math.ceil(max/step);
 if(hi-lo<2){lo--;hi++}
 if(min>=0&&lo<0){hi-=lo;lo=0}
 if(max<0&&hi>0){lo-=hi;hi=0}
 const places=Math.min(8,Math.max(0,-Math.floor(Math.log10(step)))+(step/power===2.5?1:0));
 const tickValues=Array.from({length:hi-lo+1},(_,i)=>(hi-i)*step);
 lo*=step;hi*=step;
 const y=v=>16+111*(hi-v)/(hi-lo);
 const lines=[],points=[],text=[];
 const coords=new Map();
 const ticks=tickValues.map(v=>`<line x1="${edge-8}" y1="${y(v)}" x2="${width-10}" y2="${y(v)}" class="trend-grid"/><text x="${edge-14}" y="${y(v)+4}" text-anchor="end">${fmt(v,places).length>8?v.toExponential(2):fmt(v,places)}</text>`);
 for(const [i,r] of rows.entries()){
   const u=x(i),v=data[i],isActive=r===selected,isBase=r===base;
   text.push(`<text x="${u}" y="151" text-anchor="middle" class="${isActive?'selected':''}">v${r.revision}</text>`);
   if(!Number.isFinite(v))continue;
   const h=y(v),old=coords.get(r.parent);
   if(old){
      const diff=changed(old.r,r);
      lines.push(`<line x1="${old.u}" y1="${old.h}" x2="${u}" y2="${h}" class="trend-path${diff.length?' changed':''}"/>`)
   }
   coords.set(r.revision,{r,u,h});
   const title=describe(r)+' · '+name+' '+toText(r,k,d);
   points.push(`<g data-do="fit-view:${r.revision}" class="trend-dot${isActive?' selected':isBase?' reference':''}"><title>${esc(title)}</title><circle cx="${u}" cy="${h}" r="12" class="target"/><circle cx="${u}" cy="${h}" r="${isActive?6:isBase?5:4}"/></g>`)
 }
 return `<div class="trend-chart"><svg role="img" aria-label="${esc(name)} 随精修版本的变化" viewBox="0 0 ${width} 161" style="min-width:${width}px">${ticks.join('')}${lines.join('')}${text.join('')}${points.join('')}</svg></div>`
}

export async function trends(payload){
 const key=keyOf(U.s);
 const p=payload||await api('refinement-history',guard());
 if(key!==keyOf(U.s))return;
 const rows=p.records;
 if(!rows.length){
   openDialog('精修历史',hint('采用首个精修候选后，这里会保留提交时的数值和每次采用的结果。'),'medium',btn('close','完成','','primary'));return
 }
 const focus=rows.find(r=>r.revision===p.parent)||rows.at(-1);
 const metric=fields.find(([k])=>rows.some(r=>Number.isFinite(value(r,k))))?.[0]||'r1';
 U.fitHistory={p,key,focus,metric};
 render()
}
export function fitAction(k,arg){
 const h=U.fitHistory;
 if(h?.key!==keyOf(U.s))throw Error('项目已更新，请重新打开精修历史');
 const row=h.p.records.find(r=>r.revision===+arg);
 if(k==='fit-view'&&row){h.focus=row;if(h.compare===row)h.compare=null}
 if(k==='fit-base')h.compare=row;
 if(k==='fit-metric'&&fields.some(f=>f[0]===arg))h.metric=arg;
 if(k==='fit-csv')return exportHistory(h.p);
 if(k==='fit-parameters'){
   h.observer?.disconnect();
   const base=h.compare||h.p.records.find(r=>r.revision===h.focus.parent)||h.p.records.find(r=>r!==h.focus);
   return historicalParameters(h.focus,base)
 }
 if(k==='fit-cycles'){
   h.observer?.disconnect();
   return historicalCycles(h.focus)
 }
 if(k==='fit-return')return render();
 render(k);
}
function render(action){
 const {p,metric,focus:r,compare}=U.fitHistory;
 const rows=p.records;
 const others=rows.filter(t=>t!==r);
 const base=compare||others.find(a=>a.revision===r.parent)||others[0];
 const k=metric,unit=density(k)?r.unit:'';
 const spec=fields.find(e=>e[0]===k);
 const available=fields.filter(([key])=>rows.some(t=>Number.isFinite(value(t,key))));
 const head=`<div class="trend-toolbar"><div>${select('fit-metric',available.map(([id,title])=>[id,title]),metric,'趋势指标')}<span class="trend-value">${toText(r,k,spec[2])}</span><small>${esc(unit)}</small></div><span>${esc(describe(r))}　${esc(status(r))}</span></div>`;
 const chartView=chart(rows,r,base,k);
 const legend=`<div class="trend-legend"><span><i></i>所选版本</span><span><i></i>对照版本</span><span><i></i>条件变化</span></div>`;
 const records=table(['版本','来源','R1 (gt)','wR2','GoF','Rint','Max peak','Min hole','反射数'],
   rows.map(t=>({attrs:`data-do="fit-view:${t.revision}" class="${t===r?'sel':t===base?'vs':''}"`,cells:[
      btn('fit-view:'+t.revision,'v'+t.revision,'','text sm',`aria-label="选择版本 ${t.revision}" aria-pressed="${t===r}"`)+(p.current===t.revision?' <small>当前</small>':''),
      esc(engine(t)),...['r1','wr2','gof','r_int','peak','hole'].map(f=>toText(t,f,['gof','peak','hole'].includes(f)?3:4)),num(t.metrics.reflections)
   ]})),'q-shell trend-rows');
 const different=changed(base,r);
 const prev=base?select('fit-base',others.map(t=>[t.revision,describe(t)]),base.revision,'对照版本'):'';
 const meta=`<div class="trend-toolbar trend-info"><div><b>${esc(describe(r))}</b>${base?'对照 '+prev:''}</div><small>${esc(r.group)}　${num(r.atoms)} 个位点</small></div>`;
 const label=t=>[t.data, t.merge==='hklf5'?'HKLF 5':'MERG '+t.merge_mode+' · '+merge(t), t.weighting,t.omitted?'OMIT '+num(t.omitted)+' 组':'',t.unit].filter(Boolean).map(v=>'<span>'+esc(v)+'</span>').join('');
 const settings=`<div class="trend-settings"><span>v${r.revision}</span><span>${label(r)}</span>${base&&label(base)!==label(r)?`<span>v${base.revision}</span><span>${label(base)}</span>`:''}</div>`;
 const note=different.length?`<div class="q-caution">${esc(different.join('、'))}有变化，请结合条件比较数值。</div>`:'';
 const restore=p.available.includes(r.revision);
 const recover=r.revision===p.current?'':restore?btn('fit-restore:'+r.revision,'恢复 v'+r.revision,'undo-2'):'<small>该版本保留了指标</small>';
 const foot=(r.metrics.fit_parameters?btn('fit-parameters','参数与误差','list-checks','text'):'')+(r.metrics.trace?.rows?.length?btn('fit-cycles','查看 v'+r.revision+' 收敛过程','chart-spline','text'):'')+btn('fit-csv','导出历史 CSV','download','text')+'<div class="stretch"></div>'+recover+btn('close','完成','','primary');
 const comparePanel=base&&base.unit===r.unit?changes(base.metrics,r.metrics,r.unit,null,'逐项对照','v'+base.revision,'v'+r.revision):'';
 const expanded=action&&el('.q-compare')?.open;
 const scroll=action?el('#dialog-body').scrollTop:0;
 const listTop=action?el('.trend-rows').scrollTop:0;
 const listLeft=action?el('.trend-rows').scrollLeft:0;
 openDialog('精修历史 · '+U.s.file,head+chartView+legend+records+meta+settings+note+comparePanel,'large',foot);
 if(expanded&&el('.q-compare'))el('.q-compare').open=true;
 const tableBox=el('.trend-rows'),active=el('tr.sel',tableBox);
 tableBox.scrollTop=listTop;tableBox.scrollLeft=listLeft;
 if(active.offsetTop+active.offsetHeight>tableBox.scrollTop+tableBox.clientHeight||active.offsetTop<tableBox.scrollTop+34)tableBox.scrollTop=active.offsetTop-tableBox.clientHeight/2;
 const plot=el('.trend-chart'),point=el('.trend-dot.selected circle');
 if(plot&&point)plot.scrollLeft=+point.getAttribute('cx')-plot.clientWidth/2;
 if(!action&&globalThis.ResizeObserver){
   const observer=new ResizeObserver(()=>{
     if(!el('#dialog').open||U.fitHistory?.p!==p){observer.disconnect();return}
     const box=el('.trend-chart');
     if(!box)return;
     box.outerHTML=chart(rows,U.fitHistory.focus,U.fitHistory.compare||rows.find(x=>x.revision===U.fitHistory.focus.parent)||rows.find(x=>x!==U.fitHistory.focus),U.fitHistory.metric);
     const newBox=el('.trend-chart'),pt=el('.trend-dot.selected circle');
     if(newBox&&pt)newBox.scrollLeft=+pt.getAttribute('cx')-newBox.clientWidth/2;
   });
   U.fitHistory.observer=observer;observer.observe(el('#dialog-body'));
   el('#dialog').addEventListener('close',()=>observer.disconnect(),{once:true});
 }
 if(action==='fit-base'||action==='fit-metric')el('#'+action)?.focus({preventScroll:true});
 el('#dialog-body').scrollTop=scroll
}
function exportHistory(p){
 const labels=[...fields,['r_meas','Rmeas'],['r_pim','Rpim'],['cc_half','CC½'],['observed','观测反射'],['reflections','精修反射'],['restraints','限制项'],['parameters','参数'],['mean_shift','平均位移 / σ'],['shift_parameter','最大位移参数'],['threshold','观测阈值'],['residual_source','差值密度来源'],['data_source','数据来源']];
 const header=['版本','上游版本','采用时间 (UTC)','来源','操作','状态','反射文件','反射序列','空间群','位点数','MERG','合并方式','WGHT','OMIT 组数','密度单位',...labels.map(f=>f[1])];
 const rows=p.records.map(r=>[r.revision,r.parent,new Date(r.time*1000).toISOString(),engine(r),r.action,status(r),r.data,r.series,r.group,r.atoms,r.merge_mode,merge(r),r.weighting,r.omitted,r.unit,...labels.map(([k])=>value(r,k))]);
 download(csv([header,...rows]),safeBase()+'-refinement-history.csv','text/csv')
}
