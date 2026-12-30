// A point is a recorded evaluation, not an arbitrary trial of the optimizer.
import {U,el,esc,fmt,num,btn,select,table,hint,csv,download,safeBase,openDialog} from './common.js';

const metrics=[
 ['wr2','wR2',7],['r1_gt','R1 (gt)',7],['r1_all','R1 (all)',7],['gof','GoF',5],
 ['shift','最大位移 / σ',5],['mean_shift','平均位移 / σ',5],
 ['chi_squared','衍射 χ²',4],['restraint_sum','限制残差平方和',5],['max_weight_change','权重最大相对变化',6]
];
const format=(x,d=6)=>Number.isFinite(x)&&x!==0&&(Math.abs(x)<10**(1-d)||Math.abs(x)>1e6)?x.toExponential(3):fmt(x,d);
const display=(v,pro)=>v.stage==='initial'?'初始':v.stage==='weights'?'权重 '+v.cycle+' 起点':v.stage==='scan'?'旋转扫描':v.stage==='outer'?'权重 '+v.cycle:pro?v.cycle+' · '+v.step:'第 '+v.step+' 步';
const abbr=(v,pro)=>v.stage==='initial'?'初始':v.stage==='weights'?'W'+v.cycle:v.stage==='scan'?'扫描':v.stage==='outer'?'W'+v.cycle:pro?v.cycle+'.'+v.step:v.step;
const fields=engine=>engine==='SHELXL'?metrics.map(([k,t])=>[k,t,['r1_gt','r1_all','wr2'].includes(k)?4:3]):metrics;
const pageSize=48;
const pageOf=i=>Math.floor(i/pageSize);

function graph(s,visible,offset){
 const [key,name,d]=s.metric;
 const points=visible.map(v=>v[key]).filter(Number.isFinite);
 if(!points.length)return hint('这一段没有记录 '+name+'。');
 const min=Math.min(...points),max=Math.max(...points);
 const axisLog=s.log&&min>0;
 const scale=x=>axisLog?Math.log10(x):x;
 const span=scale(max)-scale(min);
 const pad=span>0?span*.08:Math.max(10**(-d),Math.abs(scale(min))*.00001);
 const lo=axisLog?scale(min)-pad:Math.max(0,scale(min)-pad),hi=scale(max)+pad;
 const left=s.width<450?78:91,width=Math.max(282,s.width,visible.length*17+left+16);
 const interval=Math.max(1,Math.ceil(32*(visible.length-1)/(width-left-24)));
 const x=i=>visible.length===1?(width+left)/2:left+(width-left-24)*i/(visible.length-1);
 const y=v=>13+129*(hi-scale(v))/(hi-lo);
 const digits=axisLog?5:Math.min(10,Math.max(1,Math.ceil(-Math.log10((hi-lo)/4))+1));
 const axes=[],paths=[],dots=[],labels=[];
 for(let i=0;i<=4;i++){
   const v=hi-i*(hi-lo)/4,u=13+129*i/4;
   const n=axisLog?10**v:v;
   let text=format(n,digits);
   if(text.length>10)text=n.toPrecision(7);
   axes.push(`<path class="trend-grid" d="M${left-7},${u}H${width-8}"/><text x="${left-13}" y="${u+4}" text-anchor="end">${text}</text>`)
 }
 let prev=null;
 for(const [i,v] of visible.entries()){
    const k=offset+i,u=x(i),value=v[key],active=s.index===k,changed=v.stage==='weights';
    if(i===visible.length-1||i%interval===0&&visible.length-i>interval)labels.push(`<text x="${u}" y="167" text-anchor="middle" class="${active?'selected':''}">${esc(abbr(v,s.pro))}</text>`);
    if(!Number.isFinite(value)){prev=null;continue}
    const h=y(value);
    if(prev)paths.push(`<path d="M${prev.u} ${prev.h}L${u} ${h}" class="trend-path${changed?' changed':''}"/>`);
    prev={u,h};
    const title=display(v,s.pro)+' · '+name+' '+format(value,d);
    dots.push(`<g class="trend-dot${active?' selected':changed?' reference':''}" data-do="cycle:row:${k}"><title>${esc(title)}</title>
     <circle class="target" cx="${u}" cy="${h}" r="13"/><circle cx="${u}" cy="${h}" r="${active?6:4}"/></g>`)
 }
 return `<div class="cycle-graph"><svg role="img" aria-label="${esc(name)} 收敛曲线" style="min-width:${width}px" viewBox="0 0 ${width} 178">${axes.join('')}${paths.join('')}${labels.join('')}${dots.join('')}</svg></div>`
}
function content(s){
 const {rows,pro,index,metric:[key,title,d]}=s;
 const v=rows[index],prior=rows[index-1];
 const start=pageOf(index)*pageSize,visible=rows.slice(start,start+pageSize);
 const present=k=>rows.some(x=>Number.isFinite(x[k]));
 const options=fields(s.engine).filter(([k])=>present(k));
 const columns=options.filter(([k])=>['r1_gt','r1_all','wr2','gof','shift'].includes(k));
 const shifted=present('shift');
 const label=pro&&v.stage==='step'?'第 '+v.cycle+' 轮 · 第 '+v.step+' 步':display(v,pro);
 const canLog=rows.every(x=>!Number.isFinite(x[key])||x[key]>0)&&rows.some(x=>x[key]>0);
 const log=canLog?btn('cycle:log','对数轴','','text sm',`aria-pressed="${s.log}"`):'';
 const delta=v[key]-prior?.[key],diff=Number.isFinite(v[key])&&Number.isFinite(prior?.[key])?
    'Δ '+(delta>0?'+':'')+format(delta,d):'';
 const steps=rows.filter(x=>x.stage==='step').length,outer=rows.filter(x=>x.stage==='outer').length;
 const count=outer?outer+' 轮权重':(pro?rows.at(-1).cycle+' 轮权重 · ':'')+steps+' 步';
 const header=`<div class="trend-toolbar"><div>${select('cycle-metric',options.map(([k,label])=>[k,label]),key,'收敛指标')}<span class="trend-value">${format(v[key],d)}</span><small>${diff}</small>${log}</div><span>${esc(s.engine)}　${esc(count)}</span></div>`;
 const graphLabel=outer?'横轴为权重轮次。':pro?'横轴标注轮次和步序。'+(rows.some(v=>v.stage==='weights')?'W 标出新一轮的起点。':''):'横轴为精修步序。';
 const detail=[label, v.shift_parameter?'位移最大　'+v.shift_parameter:'',Number.isFinite(v.mean_shift)?'平均位移 / σ　'+format(v.mean_shift,5):'',v.evaluations?'本轮求值 '+v.evaluations+' 次':'',v.line?'指标第 '+v.line+' 行':'',v.shift_line?'位移第 '+v.shift_line+' 行':''];
 const what=`<div class="cycle-focus">${detail.filter(Boolean).map(x=>' <span>'+esc(x)+'</span>').join('')}</div>`;
 const body=table(['步骤',...columns.map(x=>x[1]),...(shifted?['对应参数']:[])],visible.map((r,n)=>{
   const i=n+start,on=i===index;
   return {attrs:`data-do="cycle:row:${i}" class="${on?'sel':r.stage==='weights'?'vs':''}"`,cells:[
     btn('cycle:row:'+i,display(r,pro),'','text sm',`aria-pressed="${on}" aria-label="查看${esc(display(r,pro))}"`),
     ...columns.map(([k,,prec])=>format(r[k],prec)),...(shifted?[esc(r.shift_parameter||'—')]:[])]}
 }),'q-shell trend-rows cycle-rows');
 const page=rows.length>pageSize?`<div class="between">${btn('cycle:row:'+(start-1),'上一段','chevron-left','text sm',start?'':'disabled')}<small>${start+1}–${start+visible.length} / ${num(rows.length)}</small>${btn('cycle:row:'+(start+pageSize),'下一段','chevron-right','text sm',start+pageSize<rows.length?'':'disabled')}</div>`:'';
 const notes=s.engine==='SHELXL'?'位移按日志中该轮的标准不确定度计算，wR2 与 GoF 取该步更新后的值。':shifted?'位移以末轮标准不确定度归一化，便于比较各步。':'';
 return header+graph(s,visible,start)+what+body+page+hint(graphLabel+notes)
}
export function showCycles(trace,file){
 const rows=trace?.rows;
 if(!rows?.length)throw Error('请先运行精修或读取配套的精修日志');
 const metric=fields(trace.engine).find(([k])=>rows.some(r=>Number.isFinite(r[k])));
 if(!metric){el('#cycle-body').innerHTML=hint('没有可用的拟合指标');return}
 U.cycleOpen?.observer?.disconnect();
 U.cycleOpen={rows,file:file||safeBase(),engine:trace.engine,index:rows.length-1,metric,log:false,pro:rows.some(v=>v.evaluations!=null&&v.stage==='step')};
 draw();
 const s=U.cycleOpen,root=el('#cycle-body');
 if(globalThis.ResizeObserver){
   const observer=new ResizeObserver(()=>{
      if(!root.isConnected||s!==U.cycleOpen){observer.disconnect();return}
      if(root.clientWidth&&s.width!==root.clientWidth)draw()
   });
   s.observer=observer;observer.observe(root);
   el('#dialog').addEventListener('close',()=>observer.disconnect(),{once:true})
 }
}
function draw(focus=''){
 const root=el('#cycle-body'),s=U.cycleOpen;
 if(!root||!s)return;
 const prior=el('.cycle-rows',root),scroll=prior?.scrollTop||0,left=prior?.scrollLeft||0;
 const chartLeft=el('.cycle-graph',root)?.scrollLeft||0;
 s.width=root.clientWidth||Math.max(300,innerWidth-46);
 root.innerHTML=content(s);
 const table=el('.cycle-rows',root),row=el('tr.sel',table);
 if(table&&row){
    table.scrollTop=scroll;table.scrollLeft=left;
    if(row.offsetTop+row.offsetHeight>table.scrollTop+table.clientHeight||row.offsetTop<table.scrollTop+34)
        table.scrollTop=row.offsetTop-table.clientHeight/2
 }
 const chart=el('.cycle-graph',root),point=chart?.querySelector('.trend-dot.selected circle');
 if(chart&&point){
   chart.scrollLeft=chartLeft;
   const x=+point.getAttribute('cx');
   if(x<chartLeft+15||x>chartLeft+chart.clientWidth-15)chart.scrollLeft=x-chart.clientWidth/2
 }
 if(focus)el(focus,root)?.focus({preventScroll:true})
}
export function cycleAction(arg){
 const s=U.cycleOpen;
 if(!s||!el('#cycle-body'))return;
 const [what,value]=arg.split(':');
 if(what==='csv'){
    const list=[['引擎','记录','步骤','权重轮次','轮内步序',...metrics.map(x=>x[1]),'对应参数','本轮求值次数','拟合指标日志行','位移日志行']];
    s.rows.forEach((v,i)=>list.push([s.engine,i,display(v,s.pro),s.pro||v.stage==='outer'?v.cycle:'',v.step,...metrics.map(([k])=>v[k]),v.shift_parameter,v.evaluations,v.line,v.shift_line]));
    return download(csv(list),s.file+'-cycles.csv','text/csv')
 }
 if(what==='metric'){
    s.metric=fields(s.engine).find(x=>x[0]===value)||s.metric;s.log=false;
    return draw('#cycle-metric')
 }
 if(what==='log'){s.log=!s.log;return draw('[data-do="cycle:log"]')}
 if(what==='row'&&s.rows[+value]){
    const focus=document.activeElement?.closest('.cycle-rows');
    s.index=+value;draw(focus?'tr.sel button':'')
 }
}
export function historicalCycles(row){
 openDialog('精修收敛过程 · '+U.s.file+'　v'+row.revision,'<div id="cycle-body"></div>','large',
    btn('fit-return','返回精修历史','arrow-left','text')+btn('cycle:csv','导出逐步 CSV','download')+btn('close','完成','','primary'));
 showCycles(row.metrics.trace,safeBase()+'-v'+row.revision)
}
