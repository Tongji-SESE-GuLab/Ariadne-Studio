import {U,el,all,api,guard,esc,field,icon,btn,input,select,val,empty,openDialog,closeDialog,csv,download,safeBase,fetchFile,fmt,hint} from './common.js';

const quantities={distance:'距离',height:'垂距',angle:'夹角',torsion:'扭转角',shift:'横向偏移'};
const sources={cell_su_only:'仅晶胞',coordinate_covariance:'坐标协方差',marginal_su:'独立坐标误差',unavailable:'—'};
const templates={
  auto:'2–4 个位点，依次对应距离、夹角、扭转角',
  height:'第一个位点到其他位点所拟合平面的垂距',
  shift:'第一个位点在其余位点拟合面上的投影到该面形心的距离',
  center:'第一个位点到其余位点形心的距离',
  line:'第一个位点到其余位点拟合直线的距离',
  plane:'取当前视图最后两个拟合面的内角',
  normal:'取当前视图最后两个拟合面法向之间的夹角',
  raw:'使用 calcvars add 的测量类型和对象。如 distance plane.1.c plane.2'
};
const nameKey=s=>s.trim().toUpperCase();
function references(s){
 if(!s.picked?.length)return s.selection.map(i=>s.keys[i]);
 return s.picked.map(p=>s.keys[p.site]+(p.primary?'':'@'+(p.op+1)+'_'+p.shift.map(x=>x+5).join('')))
}
function list(rows){
 return rows.map((r,i)=>`<div class="gv-row" data-index="${i}">
   <button type="button" class="gv-link" data-gv="show" title="选择位点并标注" ${r.error?'disabled':''}>
      <strong class="mono truncate">${esc(r.name)}</strong>
      <span class="gv-value">${esc(quantities[r.kind]||r.kind)}<small class="truncate" title="${esc(r.sites)}">${esc(r.sites)}</small></span>
      <span class="gv-value">${r.error?'<b class="danger">'+esc(r.error)+'</b>':'<b>'+esc(r.formatted)+' '+esc(r.unit)+'</b><small>'+esc(sources[r.uncertainty])+'</small>'}</span>
   </button>
   <span class="flex">
     <button type="button" class="iconbtn" title="${r.publish?'从报告移除':'列入报告'}" aria-label="${esc(r.name)} 列入报告" aria-pressed="${r.publish}" data-gv="publish">${icon('file-text',16)}</button>
     <button type="button" class="iconbtn" title="重命名记录" aria-label="重命名 ${esc(r.name)}" data-gv="rename">${icon('pencil',15)}</button>
     <button type="button" class="iconbtn" title="移除记录" aria-label="移除 ${esc(r.name)}" data-gv="remove">${icon('trash-2',15)}</button>
   </span>
  </div>`).join('')
}
const action=(key,label,ic,disabled=false,cls='')=>`<button type="button" class="btn ${cls}" data-gv="${key}" ${disabled?'disabled':''}>${icon(ic,16)}${esc(label)}</button>`;
export async function measurements(payload){
 const s=U.s;
 if(!payload)payload=(await api('query',{...guard(),line:'calcvars'})).payload;
 if(s.project!==U.s.project||s.revision!==U.s.revision)return;
 const {rows}=payload,refs=references(s),planes=s.view.tools.filter(q=>q.type==='plane').length;
 const chosen=refs.length>0&&refs.length<=512;
 const last=s.view.lines.findLast(r=>r.sources?.length);
 const show=rows.some(q=>!q.error);
 const editor=`<div class="gv-edit">
   <div class="gv-top">
     ${field('记录名',input('gv-name','','text','placeholder="自动编号" maxlength="36"'),'stack')}
     ${field('测量方式',select('gv-kind',[['auto','距离 / 夹角 / 扭转角'],['height','点到平面'],['shift','面内偏移'],['center','点到形心'],['line','点到直线'],['plane','平面夹角',planes<2],['normal','法向夹角',planes<2],['raw','自定表达式']],'auto','测量方式'),'stack')}
     ${field('位点或表达式',input('gv-expr',chosen?refs.join(' '):'','text','placeholder="按顺序输入位点名称" spellcheck="false"'),'stack')}
     ${action('add','记录','plus',false,'primary')}
   </div>
   <div class="between"><p class="hint" id="gv-help"></p>${last?action('last','上次测量 '+last.label,'ruler',false,'text'):''}</div>
 </div>`;
 const header=`<div class="between gv-summary"><span>共 <strong>${rows.length}</strong> 项　列入报告 <strong>${rows.filter(r=>r.publish).length}</strong> 项</span>
    ${input('gv-filter','','search','placeholder="名称、位点或类型" aria-label="筛选测量"')}</div>`;
 const blank=empty('保存常用的几何量','按顺序选择位点或直接输入名称。精修后打开这里即可查看新值。');
 openDialog('测量记录',editor+'<div class="msg error" id="gv-error" hidden></div>'+header+
    `<div class="gv-list">${rows.length?list(rows):blank}<p id="gv-no-results" hidden>无匹配记录</p></div>`+
    (rows.length?hint('点击记录定位并标注。括号内为末位的标准不确定度。文档图标控制是否列入报告。'):'')+
    (payload.cif?`<details class="mt" open><summary>CIF 测量表</summary><pre class="gv-cif">${esc(payload.cif)}</pre></details>`:''),
    'extra',action('show-all','标注全部','ruler',!show)+'<span class="stretch"></span>'+action('csv','导出 CSV','download',!rows.length)+action('cif','结构与测量 CIF','file-down',!show)+btn('close','完成','','primary'));
 const help=el('#gv-help'),box=el('#gv-expr'),listRoot=el('.gv-list'),error=el('#gv-error');
 function update(){
    const k=val('gv-kind');
    help.textContent=templates[k];
    box.disabled=k==='plane'||k==='normal';
    if(box.disabled)box.value=k+'.'+(planes-1)+' '+k+'.'+planes;
    else if(/^(plane|normal)\.\d+ /.test(box.value))box.value=chosen?refs.join(' '):''
 }
 update();el('#gv-kind').onchange=update;
 el('#gv-filter').oninput=()=>{
    const q=nameKey(val('gv-filter'));
    let n=0;for(const it of all('.gv-row',listRoot)){
       it.hidden=!nameKey(it.textContent).includes(q);if(!it.hidden)n++
    }
    el('#gv-no-results').hidden=!!n||!rows.length
 };
 const ready=()=>{if(s.project!==U.s.project||s.revision!==U.s.revision)throw Error('模型已更改，请重新打开测量记录')};
 async function operate(node){
    ready();
    const key=node.dataset.gv;
    const r=rows[Number(node.closest('.gv-row')?.dataset.index)];
    if(key==='csv'){
       return download(csv([['ID','Quantity','Objects','Value','Standard uncertainty','Unit','Source','Report','Issue'],...rows.map(t=>[t.name,t.kind,t.sites,t.value,t.su,t.unit,t.uncertainty,t.publish,t.error])]),safeBase()+'-measurements.csv','text/csv')
    }
    if(key==='cif')return fetchFile('cif',safeBase()+'-measurements.cif');
    if(key==='show'||key==='show-all'){
       if(r){
          const picks=new Map(r.references.map(({site,op,shift})=>[[site,op,...shift].join('/'),{site,op,shift}]));
          await U.events.pick([...picks.values()],false)
       }
       await U.events.execute('calcvars show '+(r?r.name:'all'));
       closeDialog();
       if(U.tab!=='structure')U.events.tab('structure');
       U.view.fit(!!r);return
    }
    const change=async cmd=>{
       const pos=listRoot.scrollTop;
       const ans=await U.events.mutate('command',{line:'calcvars '+cmd},{quiet:true});
       await measurements(ans.payload);
       if(el('.gv-list'))el('.gv-list').scrollTop=key==='add'||key==='last'?1e8:pos
    };
    if(key==='remove')return change('remove '+r.name);
    if(key==='publish')return change('publish '+r.name+(r.publish?' off':' on'));
    const validateName=text=>{
       if(/^all$|^\.$/i.test(text)||key==='confirm'&&text==='-')throw Error('请选择其他名称，all、- 和 . 用于命令参数');
       if(!/^[\p{L}\p{N}_.+-]{1,36}$/u.test(text))throw Error('记录名可用字母、数字、中文和下划线');
       return text
    };
    if(key==='rename'){
       const wrap=node.closest('.gv-row'),part=el('.gv-link',wrap);
       part.outerHTML=`<div class="flex">${input('gv-new',r.name,'text','maxlength="36" aria-label="新记录名"')}${action('confirm','确定','check')}${action('cancel','取消','x')}</div>`;
       for(const b of all('[data-gv=rename]'))b.disabled=true;
       const edit=el('#gv-new');edit.focus();edit.select();
       const [yes,no]=all('[data-gv=confirm],[data-gv=cancel]');
       yes.onclick=()=>run(yes);no.onclick=()=>run(no);
       edit.onkeydown=e=>{if(e.key==='Enter'&&!e.isComposing){e.preventDefault();yes.click()}};
       return
    }
    if(key==='cancel')return measurements(payload);
    if(key==='confirm')return change('rename '+r.name+' '+validateName(val('gv-new').trim()));
    const name=validateName(val('gv-name').trim()||'-');
    if(key==='last')return change('save '+name);
    const k=val('gv-kind'),text=val('gv-expr').trim();
    if(!text||/[;<>"$\r\n\\!]/.test(text))throw Error('请输入本次测量的位点名称');
    const labels=text.split(/[\s,，、]+/);
    const group=labels.slice(1).join(',');
    if(k!=='raw'&&!labels.every(x=>/^[\p{L}\p{N}_.:+#@'-]+$/u.test(x)))throw Error('请用空格分隔位点，对称像可写成 N21@2_555');
    if(['height','shift'].includes(k)&&labels.length<4)throw Error('先给测量点，后给至少三个拟合平面的位点');
    if(k==='line'&&labels.length<3)throw Error('先给测量点，后给至少两个拟合直线的位点');
    if(k==='center'&&labels.length<2)throw Error('请在测量点后输入形心所用的位点');
    const expr={auto:labels.join(' '),raw:text,height:`height ${labels[0]} plane(${group})`,shift:`shift plane(${group}) ${labels[0]}`,
       center:`distance centroid(${group}) ${labels[0]}`,line:`distance line(${group}) ${labels[0]}`,plane:'angle '+text,normal:'angle '+text}[k];
    return change('add '+name+' '+expr)
 }
 let busy=false;
 async function run(node){
    if(busy)return;
    busy=true;error.hidden=true;
    try{await operate(node)}catch(e){error.textContent=e.message;error.hidden=false;error.scrollIntoView({block:'nearest'})}
    finally{busy=false}
 }
 for(const node of all('#dialog [data-gv]'))node.onclick=()=>run(node);
 for(const node of [box,el('#gv-name')])node.onkeydown=e=>{if(e.key==='Enter'&&!e.isComposing){e.preventDefault();el('[data-gv=add]').click()}}
}
