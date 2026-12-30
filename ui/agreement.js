// A work observation can represent an entire merged orbit or a signed
// HKLF 5 group. Selection is always by its immutable one-based fit index.
import {U,el,api,guard,fmt,pct,esc,num,btn,hint,table,openDialog,closeDialog,csv,download,safeBase} from './common.js';
import {keyOf,inspectQuality,getQuality} from './quality.js';
const perPage=40;
const signed=(x,n=2)=>(x>0?'+':'')+fmt(x,n);
const hkl=h=>h.join('  ');
const option=(what,title,on)=>btn('deviation:'+what,title,'','text sm',`aria-pressed="${!!on}"`);
const rowLink=(index,label,attrs='')=>btn('deviation:row:'+index,label,'','text sm',attrs);
const section=(label,value)=>`<span>${label}<b>${value}</b></span>`;
const modes=[['resolution','分辨率'],['amplitude','计算振幅'],['agreement','Fo 与 Fc']];
const orders=[['weighted','加权偏差'],['sigma','按 σ'],['intensity','按强度'],['index','原序']];
const source=a=>a.exact?'精修末轮 · '+a.source:a.source;
const name=h=>h.payload.file||safeBase();
const title=h=>(h.payload.preview_id?'候选拟合偏差 · '+h.payload.name+'　v'+h.payload.revision:'拟合偏差 · '+U.s.file);
const request=(h,more={})=>api('refinement-residuals',{...(h.payload.preview_id?{preview_id:h.payload.preview_id}:guard()),calculate:!!h.payload.calculated,...h.filters,...more});
function current(h){
 if(!h||h!==U.agreementOpen||h.key!==keyOf(U.s))throw Error('模型已更新，请重新打开精修结果');
}
export async function openAgreement(payload,options={}){
 const key=keyOf(U.s);
 const p=payload||await getQuality(U.s,!!options.calculate);
 if(key!==keyOf(U.s))return;
 const h={key,payload:p,axis:'resolution',bins:false,filters:{size:perPage,order:options.order||'weighted',min_abs:options.min_abs||0,start:0}};
 U.agreementOpen=h;
 await refresh(h)
}
async function refresh(h,pageOnly=false){
 current(h);
 const a=await request(h,{points:!pageOnly});
 current(h);
 if(pageOnly)a.points=h.data.points;
 h.data=a;
 show(h)
}
function header(h){
 const a=h.data,t=a.total;
 const what=a.overlap?'重叠组':a.merged?'合并反射':'观测';
 return `<div class="dv-stats"><div><strong>${esc(source(a))}</strong><small>${num(t.n)} 条${what}</small></div>
    ${section('wR2',fmt(t.wr2,5))}${section('衍射 χ²',fmt(t.chi_squared,2))}${section('偏差 RMS',fmt(t.rms,3))}
    ${section('最大 |z|',fmt(t.max_abs,3))}${section('|z| > 3',num(t.over_3))}${section('|z| > 5',num(t.over_5))}</div>`
}
function tools(h){
 return `<div class="dv-tools"><div class="dv-options">${modes.map(([k,t])=>option('axis:'+k,t,h.axis===k)).join('')}</div>
   <div class="dv-options">${option('list','逐条',!h.bins)}${option('bins','分组统计',h.bins)}</div></div>`
}
function caption(h){
 const a=h.data,sub=a.selected;
 const s=h.filters;
 const range=s.shell?'分辨率第 '+s.shell+' 段':s.amplitude?'振幅第 '+s.amplitude+' 段':'';
 return `<div class="dv-filter"><div class="dv-options">${orders.map(([k,t])=>option('order:'+k,t,s.order===k)).join('')}</div>
   <div class="flex"><label for="dv-cut">|z| ≥</label><input id="dv-cut" type="number" step="any" min="0" value="${s.min_abs}">
   ${btn('deviation:cut','筛选','','sm')}${range||s.min_abs?btn('deviation:reset',range||'全部','x','text sm'):''}</div>
   <span class="dv-count">${num(sub.n)} 条　χ² 占比 ${pct(sub.share,2)}</span></div>`
}
function lines(a){
 if(!a.rows.length)return hint('未找到符合筛选条件的反射。可调低 |z| 下限或清除分组。');
 return table(['h k l','d / Å','Fo²','σ(Fo²)','Fc²','Δ / σ','z','χ² 占比'],a.rows.map(r=>({
   attrs:`data-fit="${r.index}"`,
   cells:[rowLink(r.index,hkl(r.hkl),`aria-label="查看 ${r.hkl.join(' ')} 的拟合与原始观测"`),fmt(r.d,4),fmt(r.i,2),fmt(r.sigma,2),fmt(r.ic,2),signed(r.standard),
     `<b class="${Math.abs(r.weighted)>3?'dv-hot':''}">${signed(r.weighted,3)}</b>`,pct(r.share,3)]
 })),'q-shell dv-table')
}
function partitions(h){
 const a=h.data,byD=h.axis==='resolution',list=byD?a.shells:a.amplitudes;
 const high=Math.max(...list.map(r=>r.rms),1e-10);
 const row=(r,i)=>{
    const range=byD?fmt(r.high,3)+' – '+fmt(r.low,3):fmt(r.low,3)+' – '+fmt(r.high,3);
    const action='deviation:'+(byD?'shell':'amplitude')+':'+r.bin;
    const label=i===-1?'总体':btn(action,range,'','text sm',`aria-label="查看第 ${r.bin} 组的 ${r.n} 条反射"`);
    const bar=`<span class="q-meter"><span><i style="width:${100*r.rms/high}%"></i></span>${fmt(r.rms,3)}</span>`;
    return {attrs:i===-1?'class="q-total"':'',cells:[label,num(r.n),fmt(r.ratio,3),fmt(r.r1_all,4),fmt(r.wr2,4),signed(r.mean,3),bar,pct(r.share,2)]}
 };
 return table([byD?'d / Å':'Fc / Fc max','计数','ΣFo² / ΣFc²','R1 (all)','wR2','平均 z','z RMS','χ² 占比'],[...list.map(row),row(a.total,-1)],'q-shell dv-bins')+
    hint((byD?'按倒易空间等体积分组。':'按相对计算振幅等宽分组。')+' 左列列出组内实际范围。点击范围可查看该组的反射。')
}
function footer(h){
 const a=h.data,f=h.filters;
 const count=a.selected.n;
 const pager=!h.bins&&count>perPage?`<span>${num(f.start+1)} – ${num(f.start+a.rows.length)} / ${num(count)}</span>`+
   btn('deviation:prev','上一页','chevron-left','sm',f.start?'':'disabled')+
   btn('deviation:next','下一页','chevron-right','sm',f.start+perPage<count?'':'disabled'):'';
 return btn('deviation:back','全部指标','arrow-left','text sm')+'<i class="stretch"></i>'+pager+
        btn('deviation:export',h.bins?'导出分组 CSV':'导出筛选 CSV','download','sm',count||h.bins?'':'disabled')+btn('close','完成','','primary sm')
}
function show(h){
 const a=h.data;
 const graph=a.points?.length?`<div class="dv-plot"><canvas id="dv-chart" height="188" role="img" aria-label="${esc(modes.find(x=>x[0]===h.axis)[1])}与反射偏差分布"></canvas><div id="dv-cursor" hidden></div></div>`:'';
 const note=a.points?.length<a.selected.n?'散点图显示 '+num(a.points.length)+' 条，表格和统计使用全部筛选记录。':'';
 const help=`<details class="dv-note"><summary>z = √w (Fo² − Fc²)　·　点选散点或 h k l 查看原始数据</summary>
 ${hint('Fo² 和 Fc² 使用同一观测尺度。Δ / σ 采用观测标准不确定度，z 使用精修权重。χ² 占比为该记录的 z² 在所有精修反射 z² 总和中所占比例。')}
 ${hint('Fo 与 Fc 图中，负强度的 Fo 按 0 绘制，计算强度残差时保留其负值。超过 |z| = 3 的点用褐色标示。')}
 ${!a.exact?hint('这里使用'+source(a)+'的数据，权重和尺度可能与先前的日志不同。'):''}</details>`;
 openDialog(title(h),header(h)+tools(h)+graph+(note?hint(note):'')+help+(h.bins?partitions(h):caption(h)+lines(a)),'extra dv-dialog',footer(h));
 if(!h.bins){
   const cut=el('#dv-cut');
   cut.onkeydown=e=>{if(e.key==='Enter'){e.preventDefault();e.stopPropagation();el('[data-do="deviation:cut"]').click()}};
 }
 if(graph)draw(h);
}


function draw(h){
 const canvas=el('#dv-chart'),tip=el('#dv-cursor'),host=canvas.parentElement;
 const ctx=canvas.getContext('2d');
 const obs=h.axis==='agreement',resolution=h.axis==='resolution',data=h.data.points;
 const labelX=resolution?'sin θ / λ  (Å⁻¹)':'Fc',labelY=obs?'Fo':'z';
 let coords=[],pick;
 function paint(){
   const width=host.clientWidth,height=host.clientHeight,ratio=window.devicePixelRatio||1;
   canvas.width=Math.round(width*ratio);canvas.height=Math.round(height*ratio);
   ctx.setTransform(ratio,0,0,ratio,0,0);
   const left=obs?57:51,right=width-19,top=12,bottom=height-34;
   const xval=p=>resolution?p[1]:Math.sqrt(p[3]);
   const yval=p=>obs?Math.sqrt(Math.max(p[2],0)):p[4];
   const ceiling=v=>{
     if(!v)return 1;
     const step=10**Math.floor(Math.log10(v));
     return Math.ceil(v/step-1e-10)*step
   };
   let ymax=ceiling(data.reduce((k,r)=>Math.max(k,Math.abs(yval(r))),obs?0:3.5));
   let xmax=ceiling(data.reduce((k,r)=>Math.max(k,xval(r)),0));
   if(obs)xmax=ymax=Math.max(ymax,xmax);
   const ymin=obs?0:-ymax;
   const x=n=>left+(right-left)*n/xmax,y=n=>bottom-(bottom-top)*(n-ymin)/(ymax-ymin);
   const line=(ax,ay,bx,by,color)=>{
     ctx.beginPath();ctx.strokeStyle=color;ctx.moveTo(ax,ay);ctx.lineTo(bx,by);ctx.stroke()
   };
   const text=(s,x,y,align='center')=>{
     ctx.textAlign=align;ctx.fillStyle='#546a6e';ctx.fillText(s,x,y)
   };
   ctx.font='12px -apple-system, BlinkMacSystemFont, Segoe UI, sans-serif';
   const maxMarks=width<580?4:8;
   const marks=Math.round(xmax/10**Math.floor(Math.log10(xmax)))===8?maxMarks:4;
   const xStep=resolution&&xmax>.35&&xmax<=1?(width<580?.2:.1):xmax/marks;
   const pretty=v=>String(Number(v.toPrecision(3)));
   for(let j=0;j*xStep<=xmax+1e-12;j++){
     const a=j*xStep,xx=x(a);
     line(xx,top,xx,bottom,'#edf0ef');text(pretty(a),xx,bottom+15)
   }
   for(let j=0;j<=4;j++){
     const b=ymin+(ymax-ymin)*j/4,yy=y(b);
     line(left,yy,right,yy,!b?'#a8babc':'#e3e9e8');text(pretty(b),left-8,yy+4,'right')
   }
   text(labelY,1,y(ymin+(ymax-ymin)*.625),'left');text(labelX,(left+right)/2,height-3);
   ctx.setLineDash([5,4]);
   if(obs)line(x(0),y(0),x(xmax),y(ymax),'#8ba09e');
   else for(const n of [-3,3])line(left,y(n),right,y(n),'#c8ac9e');
   ctx.setLineDash([]);
   coords=data.map(p=>[x(xval(p)),y(yval(p)),p]);
   // Paint the most discrepant reflections last.
   for(const hot of [false,true]){
     ctx.fillStyle=hot?'#985948':'#416a6c70';
     ctx.beginPath();
     const size=hot?3.35:data.length>2000?1.37:2.15;
     for(const [a,b,r] of coords)if((Math.abs(r[4])>3)===hot){
       ctx.moveTo(a+size,b);ctx.arc(a,b,size,0,Math.PI*2)
     }
     ctx.fill()
   }
   if(pick){
      const [a,b]=pick;
      ctx.strokeStyle='#254a51';ctx.lineWidth=1.4;ctx.beginPath();ctx.arc(a,b,5,0,Math.PI*2);ctx.stroke()
   }
 }
 function highlight(q){
   if(q===pick)return;
   pick=q;paint();
   tip.hidden=!q;
   canvas.style.cursor=q?'pointer':'crosshair';
   if(!q)return;
   const [a,b,r]=q;
   tip.textContent=`(${r[6].join(' ')})   z ${signed(r[4],3)}   d ${fmt(.5/r[1],3)} Å`;
   tip.style.left=Math.max(0,Math.min(host.clientWidth-tip.offsetWidth,a+9))+'px';
   tip.style.top=(b>36?b-32:b+7)+'px'
 }
 function find(e){
   const box=canvas.getBoundingClientRect(),x=e.clientX-box.left,y=e.clientY-box.top;
   let nearest,dist=9**2;
   for(const p of coords){
     const d=(x-p[0])**2+(y-p[1])**2;
     if(d<dist){nearest=p;dist=d}
   }
   return nearest
 }
 canvas.onpointermove=e=>{
   const q=find(e);if(q?.[2]!==pick?.[2])highlight(q)
 };
 canvas.onpointerleave=()=>highlight();
 canvas.onclick=e=>{
   delete canvas.dataset.do;
   const q=find(e);
   if(!q)return;
   canvas.dataset.do='deviation:row:'+q[2][0];
   // The delegated click handler below reads data-do as the event bubbles.
   setTimeout(()=>delete canvas.dataset.do,0)
 };
 for(const tr of el('#dialog-body').querySelectorAll('tr[data-fit]')){
    tr.onpointerenter=tr.onfocusin=()=>highlight(coords.find(p=>p[2][0]===Number(tr.dataset.fit)));
    tr.onpointerleave=tr.onfocusout=()=>highlight()
 }
 paint();
 const observer=new ResizeObserver(()=>{if(host.isConnected){pick=undefined;tip.hidden=true;paint()}else observer.disconnect()});
 observer.observe(host)
}

function showRow(h,a){
 const r=a.row;
 h.detail=a;
 const ratio=fmt(r.weight,7)==='0.0000000'?r.weight.toExponential(4):fmt(r.weight,7);
 const t=`<div class="dv-stats"><div><strong>(${esc(hkl(r.hkl))})</strong><small>d ${fmt(r.d,4)} Å</small></div>
 ${section('Fo²',fmt(r.i,4))}${section('Fc²',fmt(r.ic,4))}${section('σ(Fo²)',fmt(r.sigma,4))}
 ${section('权重 w',ratio)}${section('Δ / σ',signed(r.standard,3))}${section('z',signed(r.weighted,3))}${section('χ² 占比',pct(r.share,3))}</div>`;
 const what=a.overlap?'重叠组分量':a.merged?'等价观测':'原始观测';
 const rows=table(['原始行','h','k','l','I','σ(I)','I / σ(I)',a.overlap?'畴号':'批次'],
    a.originals.map(o=>[o.source_row??('#'+o.index),...o.hkl,fmt(o.i,4),fmt(o.sigma,4),o.sigma?fmt(o.i/o.sigma,2):'—',o.batch||'—']),'q-shell');
 const omit='OMIT '+r.omit_hkl.join(' ');
 const body=t+`<div class="dv-tools"><strong>${what} · ${num(a.originals.length)}</strong><span>${esc(a.name)}</span></div>`+rows+
   hint(a.overlap?'负畴号表示本组还有后续分量。末行给出整组的观测强度和不确定度。':a.merged?'上方显示合并后的反射，下方保留参与合并的原始观测。':'该条观测单独进入精修。')+
   hint(source(a)+'　·　Δ = Fo² − Fc²，z = √w Δ。')+
   (a.preview_id?'':`<div class="dv-stage"><code>${esc(omit)}</code>${btn('deviation:omit','填入指令栏','corner-down-left','sm')}</div>`+hint('核对强度、批次与原始衍射帧后再决定是否剔除。OMIT 按当前合并规则匹配指数。'));
 const foot=btn('deviation:listback','返回分组与反射','arrow-left','text sm')+'<i class="stretch"></i>'+btn('deviation:raw','导出原始记录','download','sm')+btn('close','完成','','primary sm');
 openDialog('反射 '+r.hkl.join('  ')+' · '+(h.payload.name||U.s.file),body,'large dv-dialog',foot)
}
function rawExport(h){
 const a=h.detail;
 const rows=[['行号','索引','h','k','l','I','sigma','批次或畴号','d (Å)'],...a.originals.map(r=>[r.source_row,r.index,...r.hkl,r.i,r.sigma,r.batch,r.d])];
 download(csv(rows),name(h)+'-raw-'+a.row.hkl.join('_')+'.csv','text/csv')
}
async function save(h){
 const a=h.data;
 if(h.bins){
   const isD=h.axis==='resolution';
   const coords=isD?'d (Å)':'Fc/Fc_max';
   const rows=[['分组',coords+' min',coords+' max','N','I > 2σ','ΣFo² / ΣFc²','R1 (all)','R1 (gt)','wR2','mean z','rms z','χ²','χ² 占比','来源'],
    ...(isD?a.shells:a.amplitudes).map(r=>[r.bin,r.low,r.high,r.n,r.gt,r.ratio,r.r1_all,r.r1,r.wr2,r.mean,r.rms,r.chi_squared,r.share,source(a)])];
   return download(csv(rows),name(h)+(isD?'-fit-resolution':'-fit-amplitude')+'.csv','text/csv')
 }
 const rows=[['序号','h','k','l','d (Å)','Fo²','σ(Fo²)','Fc²','w','Δ/σ','z','χ² 占比','分辨率组','振幅组','来源']];
 for(let i=0;i<a.selected.n;){
   current(h);
   const page=await request(h,{start:i,size:5000,points:false});
   if(!page.rows.length)throw Error('精修记录读取不完整');
   for(const r of page.rows)rows.push([r.index,...r.hkl,r.d,r.i,r.sigma,r.ic,r.weight,r.standard,r.weighted,r.share,r.shell,r.amplitude,source(page)]);
   i+=page.rows.length
 }
 download(csv(rows),name(h)+'-fit-reflections.csv','text/csv')
}

export async function agreementAction(arg){
 const h=U.agreementOpen;
 current(h);
 const [action,v]=arg.split(':'),f=h.filters;
 const reset=()=>{delete f.shell;delete f.amplitude;f.start=0;f.min_abs=0};
 switch(action){
 case 'back':return inspectQuality(h.payload,'metrics');
 case 'listback':show(h);el('.dv-table')?.scrollTo(0,h.scroll||0);el('#dialog-body').scrollTop=h.pos||0;return;
 case 'row':{
    h.scroll=el('.dv-table')?.scrollTop;h.pos=el('#dialog-body').scrollTop;
    const r=await request(h,{index:Number(v)});
    current(h);if(el('#dialog').open)showRow(h,r);return
 }
 case 'raw':return rawExport(h);
 case 'omit':{
    if(h.payload.preview_id||U.preview)throw Error('请先返回当前模型');
    const input=el('#command');
    closeDialog();input.value='OMIT '+h.detail.row.omit_hkl.join(' ');input.focus();
    input.dispatchEvent(new Event('input',{bubbles:true}));return
 }
 case 'export':return save(h);
 case 'axis':h.axis=v;show(h);return;
 case 'list':h.bins=false;show(h);return;
 case 'bins':h.bins=true;reset();break;
 case 'shell':case 'amplitude':reset();f[action]=+v;h.bins=false;break;
 case 'order':f.order=v;f.start=0;break;
 case 'cut':{
    const n=el('#dv-cut').valueAsNumber;
    if(!Number.isFinite(n)||n<0)throw Error('请填写非负数');
    f.min_abs=n;f.start=0;break
 }
 case 'reset':reset();break;
 case 'prev':f.start=Math.max(0,f.start-perPage);return refresh(h,true);
 case 'next':f.start+=perPage;return refresh(h,true);
 default:throw Error('未识别的精修诊断操作')
 }
 return refresh(h)
}
