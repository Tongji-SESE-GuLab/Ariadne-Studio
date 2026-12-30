// Fitted global quantities use their physical units. Independent shifts retain
// the solver basis (e.g. log intensity scale or a constrained coordinate mode).
import {U,el,esc,fmt,num,btn,sub,hint,table,row,select,iconButton,input,csv,download,safeBase,openDialog} from './common.js';

const stateLabels={reported:'原始记录',model:'模型输入',derived:'换算',estimable:'精修',fitted:'精修',evaluation:'评估',unidentifiable:'不可辨识',fixed:'固定',boundary:'位于边界'};
const state=t=>stateLabels[t.state]||t.state;
const name=k=>({OSF:'OSF · FVAR 1',k:'强度比例 k',EXTI:'EXTI · 消光系数','SWAT.g':'SWAT · g','SWAT.U':'SWAT · U (Å²)',DOMAIN1:'第 1 畴',Flack:'Flack x',FlackClassical:'Flack x · 全矩阵',Parsons:'Parsons x · 商法'}[k]||
  (/^BASF\d+$/.test(k)?'第 '+(+k.slice(4)+1)+' 畴 · BASF '+k.slice(4):k.replace(/^FVAR(\d+)$/,'FVAR $1')));
const precise=(x,d=7)=>!Number.isFinite(x)?'—':x!==0&&(Math.abs(x)<10**(2-d)||Math.abs(x)>1e6)?x.toExponential(4):fmt(x,d);
const signed=x=>(x>0?'+':'')+precise(x,6);
const diff=(x,y)=>Number.isFinite(x)&&Number.isFinite(y)?x-y:null;
const source=t=>t.source+(t.line?' · L'+t.line:'');
const covariance=s=>({absolute:'按绝对权重',gof:'按 GoF² 缩放',reduced_chi_square:'按约化 χ² 缩放'}[s]||s);
const settings=r=>[
 ['采用权重',r.weighting],['建议权重',r.suggested],['权重说明',r.weighting_details],
 ['孪晶操作',r.twin],['消光校正',r.extinction_method],['绝对结构',r.absolute_details],
 ['Parsons 商数',r.quotients],['协方差',covariance(r.covariance_scaling)],['Jacobian 条件数',r.jacobian_condition],
 ['归一化 Jacobian 条件数',r.scaled_jacobian_condition],['末轮最大权重相对变化',r.final_weight_relative_change]
].filter(([,v])=>v!=null&&v!=='');
const sorted=rows=>[...rows].sort((a,b)=>Math.abs(b.shift_su)-Math.abs(a.shift_su));
function terms(r,before,compare){
 if(!r.terms.length)return '';
 const hasBefore=before&&r.terms.some(t=>before.terms.some(q=>q.name===t.name));
 const hasShift=r.terms.some(t=>Number.isFinite(t.shift_su));
 const grouped=r.terms.map(t=>{
   const prior=before?.terms.find(q=>q.name===t.name);
   return [esc(name(t.name)),...(hasBefore?[precise(prior?.value)]:[]),precise(t.value),precise(t.su),
       ...(hasBefore?[signed(diff(t.value,prior?.value))]:[]),...(hasShift?[signed(t.shift_su)]:[]),
       esc(state(t)),esc(source(t))]
 });
 return sub('整体参数')+
  table(['参数',...(hasBefore?[compare]:[]),'数值','标准不确定度',...(hasBefore?['变化量']:[]),...(hasShift?['位移 / σ']:[]),'状态','来源'],grouped,'fit-terms')+
  (r.terms.some(t=>t.name==='k')?hint('振幅比例 OSF 对应 SHELX 首个 FVAR。预测强度乘以 k，k = OSF²。'):'')
}
function drawShifts(r){
 const query=el('#param-filter').value.trim().toLowerCase();
 const order=el('#param-order').value;
 let list=r.shifts.filter(p=>p.name.toLowerCase().includes(query));
 if(order==='size')list=sorted(list);
 else if(order==='name')list.sort((a,b)=>a.name.localeCompare(b.name,undefined,{numeric:true}));
 el('#param-count').textContent=num(list.length)+' / '+num(r.shifts.length);
 const max=Math.max(0,...list.slice(0,2000).map(v=>Math.abs(v.shift_su)));
 el('#param-shifts').innerHTML=list.length?table(['独立参数','末步增量','标准不确定度','位移 / σ'],list.slice(0,2000).map(t=>{
   const p=max>0?Math.min(100,100*Math.abs(t.shift_su)/max):0;
   const b=`<span class="fit-bar" style="--length:${p}%">${signed(t.shift_su)}</span>`;
   return [esc(t.name),precise(t.delta),precise(t.su),b]
 }),'fit-moves')+(list.length>2000?hint('显示前 2,000 行。输入参数名缩小结果，或导出完整 CSV。'):''):hint('没有符合条件的参数。')
}


export function showParameters(r,before,compare='提交时',file=safeBase()){
 const properties=settings(r);
 const showOption=([k,v])=>{
   if((k==='采用权重'||k==='建议权重')&&/^WGHT\s/i.test(v)){
     const short=v.split(/\s+/).map(x=>Number.isFinite(Number(x))?Number(Number(x).toPrecision(7)):x).join(' ');
     return row(k,`<span title="${esc(v)}">${esc(short)}</span>${iconButton('weight-copy:'+(k==='采用权重'?'weighting':'suggested'),'复制'+k,'copy')}`)
   }
   return row(k,esc(typeof v==='number'&&!Number.isInteger(v)?precise(v):v))
 };
 const controls=properties.length?`<section class="fit-options">${properties.map(showOption).join('')}</section>`:'';
 const moves=!r.shifts.length?'':`<section class="fit-step">
   ${sub('末步位移','<small id="param-count"></small>')}
   <div class="fit-filter">${input('param-filter','','search','aria-label="筛选独立参数" placeholder="输入原子或参数名，如 C11、FVAR"')}
   ${select('param-order',[['size','按 |位移 / σ|'],['name','按名称'],['index','按求解器顺序']],'size','参数排序')}</div>
   <div id="param-shifts"></div>
   ${hint('增量取最后一次接受的参数更新，σ 取最终协方差。参数名称沿用求解器的独立坐标。对数比例、位置模式和位移张量分解量按各自的参数定义显示。')}
 </section>`;
 const corr=!r.correlations.length?'':`<section class="fit-pairs">${sub('参数相关性','<small>'+num(r.correlations.length)+' 对</small>')}
   ${table(['参数一','参数二','相关系数'],r.correlations.map(([a,b,x])=>[esc(a),esc(b),precise(x,5)]),'q-correlations')}
   ${hint('按相关系数绝对值降序。Ariadne Pro 和 Rust 保留 |r| > 0.70 的前 200 对，SHELXL 采用日志中列出的组合。')}
 </section>`;
 U.parameterView={r,before,compare,file};
 el('#parameters-body').innerHTML=terms(r,before,compare)+controls+moves+corr;
 if(r.shifts.length){
    el('#param-filter').oninput=el('#param-order').onchange=()=>drawShifts(r);
    drawShifts(r)
 }
}

export function historicalParameters(record,base){
 openDialog('精修参数 · '+U.s.file+'　v'+record.revision,'<div id="parameters-body"></div>','large',
    btn('fit-return','返回历史','arrow-left','text')+btn('parameters-csv','导出参数 CSV','download')+btn('close','完成','','primary'));
 showParameters(record.metrics.fit_parameters,base?.metrics.fit_parameters,'v'+base?.revision,safeBase()+'-v'+record.revision)
}

export function parameterSummary(a,b){
 const rows=[];
 for(const k of new Set([...(a?.terms||[]),...(b?.terms||[])].map(t=>t.name))){
   const x=a?.terms.find(q=>q.name===k),y=b?.terms.find(q=>q.name===k);
   rows.push(['整体参数',name(k),'',x?.value??'',y?.value??'']);
   if(x?.su!=null||y?.su!=null)rows.push(['标准不确定度',name(k),'',x?.su??'',y?.su??''])
 }
 const x=new Map(a?settings(a):[]),y=new Map(b?settings(b):[]);
 for(const k of new Set([...x.keys(),...y.keys()]))rows.push(['精修设置',k,'',x.get(k)??'',y.get(k)??'']);
 return rows
}
export function parametersCsv(){
 const {r,before,compare,file}=U.parameterView;
 const rows=[['类别','参数','参数二','数值','标准不确定度','末步增量','位移 / σ','相关系数','状态','来源','行号',compare,'变化量']];
 for(const t of r.terms){
    const old=before?.terms.find(q=>q.name===t.name)?.value;
    rows.push(['整体参数',t.name,'',t.value,t.su,'',t.shift_su,'',state(t),t.source,t.line,old,diff(t.value,old)])
 }
 for(const [k,v] of settings(r))rows.push(['精修设置',k,'',v]);
 for(const t of sorted(r.shifts))rows.push(['独立参数',t.name,'','',t.su,t.delta,t.shift_su]);
 for(const [a,b,x] of r.correlations)rows.push(['参数相关性',a,b,'','','','',x]);
 for(const row of rows)while(row.length<rows[0].length)row.push('');
 download(csv(rows),file+'-refinement-parameters.csv','text/csv')
}
