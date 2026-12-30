import {U,el,esc,fmt,num,pct,unit,formula,prettyGroup,icon,iconButton,btn,cmd,select,input,field,check,sub,hint,empty,table,colour,swatch,row,styles,mapNames,names,metrics,api,guard,mod} from './common.js';
import {fitSettings} from './ariadne-do.js';
import {jobsPanel,engineSelect} from './tasks.js';
import {code} from './geometry.js';
import {adpBlock} from './adp.js';
import {summary as fitSummary,compact,getQuality,haveResult,units} from './quality.js';
import {displaySettings} from './appearance.js';

export const areas=[
 ['home','box','工作台'],['atom','atom','原子'],['solve','scan-search','求解'],['refine','sliders-horizontal','精修'],
 ['analyze','chart-no-axes-combined','分析'],['check','shield-check','检查'],['report','file-text','报告']
];
const systems={triclinic:'三斜',monoclinic:'单斜',orthorhombic:'正交',tetragonal:'四方',trigonal:'三方',hexagonal:'六方',cubic:'立方'};
export const section=(content,cls='')=>`<section class="${cls}">${content}</section>`;
export const panelButton=(panel,label,ic='',cls='')=>btn('panel:'+panel,label,ic,cls);
export const tile=(action,ic,title,desc='',other='')=>`<button class="tile" data-do="${esc(action)}"><span class="tile-image">${icon(ic,18)}</span><span class="tile-main"><strong>${esc(title)}</strong>${desc?'<small>'+esc(desc)+'</small>':''}</span>${other||icon('chevron-right',15)}</button>`;
export const seg=list=>`<div class="seg">${list.map(([a,n,active])=>`<button type="button" data-do="${esc(a)}" class="${active?'on':''}">${esc(n)}</button>`).join('')}</div>`;
const grid=(list,n=2)=>`<div class="grid${n}">${list.join('')}</div>`;
const large=(act,label,ic='play',disabled=false)=>btn(act,label,ic,'primary lg wide',disabled?'disabled':'');
const stepper=(id,n,min=1,max=500)=>`<span class="stepper">${iconButton('minus:'+id,'减少','minus')}${input(id,n,'number',`min="${min}" max="${max}" step="1" aria-label="迭代次数"`)}${iconButton('plus:'+id,'增加','plus')}</span>`;
const activeEngine=(action,engine)=>U.engines.find(e=>e.available&&e.actions.includes(action)&&e.id===engine);
function metricBar(pairs,cls=''){
 return `<div class="metrics ${cls}">${pairs.map(([a,b])=>`<div><span>${a}</span><strong>${b}</strong></div>`).join('')}</div>`
}
function hintData(s,atoms=true){
 return !s.reflections?section(tile('attach','file-up','附加衍射数据','选择 HKL 或 FCF')):atoms&&!s.atoms.some(a=>a.el!=='Q')?section(tile('panel:solve','scan-search','先求解原子模型')):'';
}
export function currentEngine(mode){
 const candidate=mode==='solve'?U.solver||U.defaults.solve:U.refiner||U.defaults.refine;
 if(U.s?.tsc&&mode==='refine')return 'rust';
 if(candidate==='ariadne-pro'&&!U.engines.some(e=>e.id===candidate&&e.available))return 'rust';
 if((U.s?.probe!=='xray'||U.s?.custom_sfac)&&['ariadne-pro','ariadne-do','shelxt','shelxs'].includes(candidate))return 'rust';
 if(U.s?.probe==='electron'&&candidate==='shelxl')return 'rust';
 return candidate
}
function computeFoot(action,s){
 const active=currentEngine(action==='solve'||action==='autosolve'?'solve':'refine'),engine=activeEngine(action,active);
 if(!engine)return btn('settings','设置计算引擎','plug','wide');
 const j=U.jobs.find(x=>x.project===s.project&&['running','cancelling'].includes(x.status));
 if(j)return large('panel:jobs','查看计算进度','activity');
 const label={solve:'开始求解',autosolve:'求解并精修',refine:'运行精修','joint-refine':'联合精修'}[action];
 const missing=!s.reflections||action.includes('refine')&&!s.atoms.some(a=>a.el!=='Q');
 return large('run:'+action,label,'play',missing)
}
function compactEngine(s){
 const joint=s.reflections?.format===5,engine=currentEngine('refine'),pro=engine==='ariadne-pro';
 return `<div class="quick-engine">
  <div class="between"><span class="engine-icon">${icon('cpu',15)} 精修引擎</span>${panelButton('refine','更多参数','settings-2','text')}</div>
  <div class="between">${engineSelect(joint?'joint-refine':'refine',engine,'refiner')}<span class="flex"><small title="${pro?'每轮权重的求值次数上限':'精修迭代上限'}">${pro?'求值':'迭代'}</small>${stepper('cycles',U.cycle,['ariadne-pro','rust','shelxl'].includes(engine)?0:1)}</span></div>
 </div>`
}
function home(s){
 const met=s.metrics,r=s.reflections,n=s.atoms.filter(a=>a.el!=='Q').length;
 const show=n&&(haveResult(met)||r);
  let body=section(sub('晶体信息',btn('cell-edit','编辑','pencil','text'))+
   row('空间群',`<span class="mono">${prettyGroup(s)}</span>  ${s.number?'<small> № '+s.number+'　'+esc(systems[s.system]||s.system||'')+'</small>':''}`)+

   row('晶胞体积',unit(fmt(s.volume,2),'Å³'))+
   row('计算密度',s.density>0?unit(fmt(s.density,3),'g/cm³'):'—')+
   `<hr><div class="cellbox">${s.params.map((p,i)=>`<span><i>${'abcαβγ'[i]}</i> ${fmt(p,i<3?4:3)}${i<3?'':'°'}</span>`).join('')}</div>`+
   `<div class="flex between"><small>${{xray:'X 射线',electron:'电子',neutron:'中子'}[s.probe]||''}　λ = ${fmt(s.wavelength,5)} Å</small>${btn('cmd:lstsymm','对称操作','', 'text')}</div>`);
 body+=section(sub('衍射数据',r?btn('reciprocal-table','反射表','table-2','text'):btn('attach','载入','plus','text'))+
    (r?`<div class="reflect-line"><span class="flex truncate">${icon('file',15)}<span class="truncate name" title="${esc(r.name)}">${esc(r.name)}</span></span><span class="badge">HKLF ${r.format}</span></div>`+
      `<div id="coverage">${row('反射数',num(r.rows))}</div>`:tile('attach','file-up','添加配套数据','支持 HKL、FCF 和 CSV')));
 if(s.metadata['crs.faces'])body+=section(tile('cmd:faces','box','晶形与晶面','按 CRS 记录绘制，选择两个晶面量角'),'thin');
 if(s.tsc)body+=section(tile('panel:refine','atom','散射表 · '+s.tsc.name,num(s.tsc.bound)+' 个散射中心 · '+num(s.tsc.hkl)+' 个指标'),'thin');
 if(!n&&!s.unit.length)body+=section(tile('cell-edit','pencil','填写组成和 Z',s.sfac.length?'元素  '+s.sfac.join('、'):'指定求解所需的晶胞内容'));
 if(show)body=section(`<div id="ref-quality">${compact(s)}</div>`,'q-summary')+body;
 if(s.notes.length)body+=section(`<details><summary class="warn">${icon('circle-alert',16)}  读取提示（${s.notes.length}）</summary>${s.notes.map(hint).join('')}</details>`,'thin');
 if(!n)body+=section(tile('panel:solve','scan-search','求解结构','从晶胞、组成和反射寻找候选模型'));
 else if(!r)body+=section(tile('panel:analyze','ruler','结构分析','键长、键角、孔隙和局部配位')+tile('editor','file-code-2','编辑模型','CIF、INS、RES 或 JSON'));
 const foot=!n?large('panel:solve','设置求解任务','scan-search'):r?(r.format===5?large('panel:refine','设置联合精修'):computeFoot('refine',s)):large('attach','附加衍射数据','file-up');
 return ['结构概览',body,(n&&r?compactEngine(s):'')+foot,iconButton('metadata','实验信息','ellipsis')];
}
function atomList(s){
  const query=(U.siteFilter||'').toLowerCase(),selected=new Set(s.selection),hidden=new Set(s.view.hidden);
  const items=s.atoms.map((a,i)=>({a,i})).filter(({i,a})=>!query||s.keys[i].toLowerCase().includes(query)||a.el.toLowerCase()===query);
  const t=items.slice(0,250).map(({a,i})=>({
    attrs:`data-site="${i}" class="${selected.has(i)?'sel':''}" tabindex="0"`,
    cells:[swatch(a.el)+esc(s.keys[i]),fmt(a.occ,3),fmt(a.u,4),a.part,iconButton('toggle:'+i,hidden.has(i)?'显示':'隐藏',hidden.has(i)?'eye-off':'eye',false,'style="width:22px;height:21px"')]
  }));
  return (t.length?table(['原子','占位','Ueq','P',''],t,'atom-table'):empty('没有匹配位点'))+(items.length>250?hint('显示前 250 个位点，可输入名称、元素筛选。'):'')
}
function orderEditor(s){
 if(s.selection.length!==2||s.picked.some(p=>!p.primary))return '';
 const [a,b]=s.selection.slice().sort((i,j)=>i-j),sc=s.scene;
 const order=s.bond_orders?.find(([i,j])=>i===a&&j===b)?.[2];
 if(!sc.bonds.some(e=>{
    const x=sc.atoms[e.a],y=sc.atoms[e.b];
    return x.primary&&y.primary&&(x.site===a&&y.site===b||x.site===b&&y.site===a)
 }))return '';
 return `<div class="mt">${field('化学键级',select('bond-order',[['auto','自动'],['1','单键'],['2','双键'],['3','三键'],['ar','芳香键']],order===4?'ar':order||'auto','化学键级'))}</div>`
}
function rotationLinks(s,key){
 const rows=s.rotated_adp||[];
 if(s.adp_warning)return '<p class="msg error">'+esc(s.adp_warning)+'</p>';
 const links=rows.map((r,i)=>{
   if(key&&r.target!==key&&r.source!==key)return '';
   const value=r.xyz?'U × '+fmt(r.scale,3):fmt(r.angle,2)+'°';
   return `<div class="between mt"><span class="truncate mono">${esc(r.source)} → ${esc(r.target)}</span><small>${value}</small>${btn('rotate-adp:'+i,'编辑','pencil','text')}</div>`
 }).join('');
 return links?section(sub('旋转共享 ADP',cmd('xf.rm.GetCR()','参数','','text'))+links):''
}
function atom(s){
 let n=s.selection.length;
 const selected=names(s),i=s.selection[0],a=s.atoms[i],pick=s.picked[0];
 let body=section(seg([['site-tab:sites','位点',U.selectionTab==='sites'],['site-tab:tools','批量编辑',U.selectionTab==='tools'],['panel:view','显示',false]]),'thin');
 if(n===1&&U.selectionTab!=='tools'){
   const position=pick?.frac||a.p;
   const source=s.rotated_adp?.find(r=>r.target===s.keys[i])?.source;
   const elem=s.elements[a.el]||{};
   body+=section(`<div class="atom-head"><span class="atom-chip" style="background:${esc(/^#[a-f\d]{6}$/i.test(colour(a.el))?colour(a.el)+'20':'var(--soft)')};color:var(--ink)"><small>${elem.z??'Q'}</small>${esc(a.el)}</span><div class="stretch"><h3>${esc(s.keys[i])}</h3><small>${a.el==='Q'?fmt(a.peak)+' e/Å³':a.aniso?'各向异性':'各向同性'}${a.resi?' · '+esc(a.resi):''}</small></div>${iconButton('cmd:centre','居中','focus')}${iconButton('clear-sel','取消选择','x')}</div>`+
     (pick&&!pick.primary?`<div class="msg mb">对称副本 ${code(pick)}　${esc(s.ops[pick.op])}<br>${position.map(x=>fmt(x,5)).join('  ')} ${cmd('adopt','采用副本','','text')}</div>`:'')+
     grid([field('名称',input('site-label',a.label),'stack'),field('元素',input('site-el',a.el,'text','list="symbols"'),'stack')])+
     `<div class="grid3 mt">${a.p.map((x,k)=>field('xyz'[k],input('site-'+k,+x.toFixed(8),'number','step="0.0001"'),'stack')).join('')}</div>`+
     `<div class="grid2 mt">${field('占位',input('site-occ',+a.occ.toFixed(7),'number','min="0" max="1" step="0.01"'),'stack')}${field(a.aniso?'Ueq (Å²)':'Uiso (Å²)',input('site-u',+a.u.toFixed(7),'number',source?'readonly title="由 '+esc(source)+' 关联"':'step="0.001"'),'stack')}</div>`+
     adpBlock(s,i)+`<details class="mt"><summary>约束、PART 与残基</summary>
     <div class="grid3 mt">${['part','afix','resi'].map(f=>field(f.toUpperCase(),input('site-'+f,a[f],f==='resi'?'text':'number'),'stack')).join('')}</div>
     <div class="grid3 mt">${a.fixed.map((x,k)=>check('fixed-'+k,'固定 '+['x','y','z','占位','U'][k],x)).join('')}</div>
     ${a.sof!=null?hint('SHELX SOF '+a.sof):''}</details>`+
     `<div class="flex mt">${btn('site-apply','应用修改','check','primary stretch')}${cmd('kill','删除','trash-2','danger')}</div>`);
   body+=rotationLinks(s,s.keys[i]);
   body+=section(sub('相邻位点',cmd('envi 3.5','全部近邻','','text'))+'<div id="neighbours"></div>');
 }else if(n){
    body+=section(sub('选中 '+n+' 个位点',btn('clear-sel','取消选择','','text'))+`<p class="hint mono">${esc(selected.slice(0,16).join(' '))}${n>16?' …':''}</p>`+
     (n<=4&&n>=2?`<div id="live-measurement" class="mt"></div>`:'')+orderEditor(s)+
     `<div class="actions mt">${cmd('isolate','隔离','focus','sm')}${cmd('hide','隐藏','eye-off','sm')}${cmd('kill','删除','trash-2','sm danger')}${cmd('sel frag','片段','network','sm')}</div>`);
    if(n>=2&&n<=64&&!s.picked.some(q=>!q.primary)){
     const keys=s.selection.map(i=>s.keys[i]);
     const index=s.rotated_adp?.findIndex(r=>keys.includes(r.source)&&keys.includes(r.target))??-1;
     body+=index>=0?rotationLinks(s,s.rotated_adp[index].source):section(grid([cmd('eadp','共享 ADP'),btn('rest:RADP','旋转共享','axis-3d')]),'thin')
    }
 }
 if(U.selectionTab==='tools'){
  body+=section(sub('选择位点')+`<div class="flex">${input('selector','', 'text','placeholder="$C,N 或 near 3 Co1" class="stretch"')}${btn('select-input','选择','','primary')}</div><div class="actions mt">${[['nonh','非氢'],['$M','金属'],['$Q','Q 峰'],['npd','NPD'],['inv','反选'],['all','全部']].map(([c,l])=>cmd('sel '+c,l,'','sm')).join('')}</div>`);
  body+=section(sub('位点和连接')+grid([btn('rename','重命名','pencil'),btn('addatom','添加原子','plus'),cmd('addbond','连接','link'),cmd('delbond','断开','unlink'),cmd('anis','各向异性'),cmd('isot','各向同性'),cmd('hadd','补氢'),cmd('delh','删除氢'),cmd('fixhl','氢命名'),cmd('fixunit','更新 UNIT'),btn('translate','平移','move'),btn('sort','排序','list')]));
  body+=section(sub('无序和占位',cmd('disorder all','检查长轴峰','scan-search','text'))+grid([btn('split','拆分','split'),btn('occupancy','占位','blend'),btn('part','设置 PART'),btn('resi','设置 RESI'),cmd('fvar','链接占位'),cmd('eadp','共享 ADP'),cmd('exyz','共享坐标'),cmd('show all','显示全部')]));
 }else{
   body+=section(sub('原子列表',`<span class="flex">${btn('adp-table','ADP','','text')}${iconButton('site-table','展开表格','expand')}${iconButton('addatom','添加原子','plus')}</span>`)+
     input('site-filter',U.siteFilter||'','search','placeholder="筛选名称或元素" class="wide mb"')+`<div id="atom-list" class="mini-table">${atomList(s)}</div>`)
 }
 return ['原子编辑',body,btn('editor','编辑结构文件','file-code-2','wide'),iconButton('site-table','原子表','table-2')]
}
export function refreshList(){if(el('#atom-list'))el('#atom-list').innerHTML=atomList(U.s)}
function solve(s){
 const engine=currentEngine('solve'),pro=engine==='ariadne-pro';
 const method=pro?(U.proSolveMethod||'studio-pro'):(U.solveMethod||'autosolve');
 const pipeline=pro&&method==='studio-pro',native=engine==='rust'||pipeline;
 const action=pipeline?'autosolve':method;
 const algorithms=[['hybrid','混合相位'],['charge_flip','电荷翻转'],['atomic_projection','原子投影']];
 if(native)algorithms.push(['patterson','Patterson 重原子法'],['mixed','一般、特殊位置与半占位']);
 const model=`<div class="kv"><span>空间群</span><strong>${prettyGroup(s)}</strong></div>`+row('波长',unit(fmt(s.wavelength,5),'Å'))+row('化学式',formula(s.formula)||'—')+row('衍射数据',s.reflections?num(s.reflections.rows)+' 条':'尚未载入');
 let body=hintData(s,false)+(!s.atoms.length&&!s.unit.length?section(tile('cell-edit','pencil','填写组成和 Z',s.sfac.length?'仪器记录  '+s.sfac.join('、'):'输入元素和原子数')):'')+section(sub('晶体输入',btn('cell-edit','编辑','pencil','text'))+model)+section(sub('求解方法')+field('引擎',engineSelect('solve',engine,'solver'))+
  (pro||native?field('任务',select('solve-method',pro?[['studio-pro','对称求解与 Pro 精修'],['solve','Pro · P1 相位搜索'],['autosolve','Pro · P1 求解与独立审查']]:[['solve','对称相位搜索'],['autosolve','求解并精修']],method,'求解任务')):''));
 if(pro||native){
  if(pipeline)body+=section(hint('按空间群用 Rust 搜索并筛选构象。Ariadne Pro 精修首选模型，可对比两阶段的坐标与同权重残差。'),'thin');
  body+=section(sub('相位搜索')+field('算法',select('algorithm',algorithms,'hybrid'))+
    field(native?'试验上限':'独立试验',stepper('trials',native?(s.centrosymmetric?96:24):4,1,native?128:256))+field('迭代步数',input('iterations',native?220:350,'number',native?'min="4" max="5000"':'min="1" max="10000"'))+
    field('随机种子',input('seed',1729,'number','min="0"'))+
    (native?field('空间群',input('phase-sg',s.group))+field('候选数',stepper('keep',3,1,12))+`<div class="mt">${check('adaptive','找到低残差候选后提前停止',true)}${check('type-elements','根据散射强度校正元素',true)}</div>`:
    `<div class="mt">${check('expand-obs','将独立反射按已知对称性展开',false)}</div>`)+
    hint('使用完整晶胞的非氢原子数。候选按求解器得分排序，采用前可逐个预览。'));
  if(action==='autosolve'&&native)body+=section(sub('精修步骤')+field('每阶段迭代',stepper('cycles',U.rustCycles||12,1,250))+`<div class="mt">${check('anisotropic','各向异性位移参数',true)}${check('disorder','检验无序与互补占位',true)}${check('add-hydrogens','按几何补氢并筛选',true)}</div>`+hint('无序候选同时比较键长、参数秩和相同权重下的 ΔBIC。可在任务记录复核各阶段。'));
  if(method==='autosolve'&&pro)body+=section(sub('联合筛选')+field('精修迭代',stepper('cycles',U.autoCycles||200))+field('候选空间群',input('sg-candidates',s.group,'text','placeholder="以分号分隔"'))+hint('自动流程会保留独立的审查反射。'));
 }
 body+=section(sub('空间群与晶胞')+grid([btn('run:symmetry','空间群候选','scan-search','',s.reflections?'':'disabled'),btn('reindex','重指标','axis-3d'),cmd('lstsymm','对称操作'),cmd('hklstat','反射统计'),cmd('testsymm','坐标对称性'),cmd('niggli','原胞约化')]));
 if(s.reflections?.format===4)body+=section(sub('孪晶')+grid([btn('run:twins','孪晶筛查','scan-search'),btn('run:twin-solve','P1 孪晶求解','','',pro?'':'disabled title="请选择 Ariadne Pro"')]));
 return ['结构求解',body,computeFoot(pro||native?action:'solve',s),iconButton('panel:jobs','任务记录','history')];
}
function refine(s){
 const joint=s.reflections?.format===5,action=joint?'joint-refine':'refine',engine=currentEngine('refine'),pro=engine==='ariadne-pro',native=engine==='rust';
 const type=U.refineTab||'options';
 let body=section(seg([['refine-tab:options','精修',type==='options'],['refine-tab:restraints','约束与限制',type==='restraints'],['refine-tab:instructions','指令',type==='instructions']]),'thin');
 if(type==='options'){
   if(haveResult(s.metrics)||s.reflections)body+=section(`<div id="ref-quality">${compact(s)}</div>`,'q-summary');
   body+=hintData(s)+section(field('精修引擎',engineSelect(action,engine,'refiner'))+field(pro?'每轮求值上限':'迭代次数',stepper('cycles',U.cycle,engine==='shelxl'||native||pro?0:1))+(pro?hint('每轮权重内优化模型。收敛图只记录求解器接受的步。设为 0 只评估当前结构。'):''));
   const mode=+((s.cards.findLast(l=>/^MERG\s/i.test(l))||'MERG 2').trim().split(/\s+/)[1]);
   if(engine==='ariadne-do'&&activeEngine(action,engine)?.kind==='local')body+=section(fitSettings(joint));
   if(pro||native)body+=section(sub('精修参数')+`<div class="grid2">${check('xyz','坐标',true)}${check('adp','位移参数',true)}${check('occupancy','释放占位',false)}${check('controls','应用限制',true)}</div>`+
     `<div class="mt">${field('氢原子',select('hydrogens',[['riding','按 AFIX 骑乘'],['fixed','固定当前参数'],['free','独立精修']],native?(s.tsc&&s.metadata['studio.tsc_hydrogens']||'riding'):s.atoms.some(a=>['H','D'].includes(a.el)&&(a.afix||a.u_link))?'riding':'fixed'))}${native?field('本轮权重',input('rust-wght','','text','placeholder="沿用 WGHT" title="a [b c d e f]"')):field('权重循环',input('weights',4,'number','min="1" max="16"'))}</div>`+
     (native?`<div class="mt">${check('rotors','精修 AFIX 旋转角和可变键长',true)}${check('scan-rotors','精修前扫描氢取向',false)}${check('positive-adp','要求位移张量正定',false)}${check('scale-esd','按 GoF 缩放标准不确定度',false)}</div>`:`<div class="mt">${check('rotors','精修 AFIX 旋转角和可变键长',true)}</div>`)+
     (joint?'':`<div class="mt">${field('合并方式',select('merge-mode',[[0,'0 · 原始观测'],[1,'1 · 标准化指数'],[2,'2 · 空间群等价'],[3,'3 · 合并 Friedel 对'],[4,'4 · 合并且忽略 f″']],mode,'MERG 合并方式'))}${field('合并权重',select('merge-rule',[['variance','方差倒数加权'],['shelx','SHELX 合并']],s.metadata['studio.merge_method']||'variance','合并权重',mode<2?'disabled':''))}<small id="merge-warning" ${mode>=3&&!s.centrosymmetric?'':'hidden'}>合并 Friedel 对会丢失绝对结构信息。</small></div>`)+hint('保留已固定的原子参数。自由变量和限制的转换记录随结果保存。'));
   if(s.listing)body+=section(sub('精修日志',cmd('listing','检查记录','list-checks','text'))+'<p class="mono truncate muted" title="'+esc(s.listing)+'">'+esc(s.listing)+'</p>','thin');
   if(engine==='shelxl')body+=section(sub('SHELXL 输出')+field('LIST',select('list-value',[6,4,3,2,1],6))+`<div class="mt">${check('acta','写出 ACTA / CIF',true)}</div>`);
   const active=s.cards.findLast(l=>/^WGHT\b/i.test(l))?.trim().replace(/\s+/g,' ')||'σ² 权重';
   const proposal=s.proposed_weighting?.trim().replace(/\s+/g,' ');
   body+=section(sub('权重',!joint&&s.reflections?cmd('graphsr','分辨率曲线','chart-spline','text'):'')+
     `<div class="kv-list">${row('当前',esc(active))}${proposal?row('建议',esc(proposal)):''}</div>`+
     (!s.tsc&&s.intensity_controls?.length?hint('当前应用 '+s.intensity_controls.join('、')+' 修正。'):'')+(s.extended_weighting?hint('当前使用六参数 WGHT 计算反射权重。'):'')+
     `<div class="actions mt">${proposal?cmd('updatewght','采用建议','check','sm'):''}${s.reflections?cmd('suggestwght','估计权重','','sm'):''}${btn('rest:WGHT','编辑','','sm')}</div>`);
   if(s.probe==='xray'&&!s.custom_sfac)body+=section(sub('原子散射',btn('attach','附加文件','plus','text'))+
     (s.tsc?row('当前散射表',esc(s.tsc.name))+row('散射中心 / 指标',num(s.tsc.bound)+' / '+num(s.tsc.hkl))+
       `<div class="actions mt">${btn('export:tscb','导出 TSCB','download','sm')}${cmd('tsc off','停用散射表','','sm')}</div>`:'')+
     tile('har','atom','Hirshfeld 原子精修','波函数、散射因子与氢原子',availability('nosphera2')),'thin');
   if((pro||native)&&!joint)body+=section(tile('run:twins','scan-search','自动筛查孪晶矩阵','比较 R1 和第二畴分数'),'thin');
   if(joint||pro||native)body+=section(`<details ${joint?'open':''}><summary>${joint?'HKLF 5 联合精修':'孪晶模型'}</summary>${s.cards.some(l=>/^(TWIN|BASF)\b/i.test(l))?`<p class="msg mono mb">${s.cards.filter(l=>/^(TWIN|BASF)\b/i.test(l)).map(esc).join('<br>')}</p>`:''}${joint?check('same-phase','确认各畴来自同一物相'):field('孪晶矩阵',input('twin-law','','text','placeholder="9 个矩阵元素"'))}${field('分数',input('fractions','','text','placeholder="以空格分隔"'))}<div class="mt">${check('fit-fractions','精修畴分数',true)}</div>${hint(joint?'各分量以有符号的批次编号归组。':'分数按原畴在前、附加畴在后的顺序填写，总和为 1。')}</details>`,'thin');
   body+=section(sub('模型操作')+grid([cmd('anis','各向异性'),cmd('isot','各向同性'),cmd('hadd','补氢'),cmd('clean','清理 Q 峰'),cmd('fixunit','更新 UNIT'),btn('editor','INS / RES','file-code-2')]));
   if(s.undo)body+=section(btn('compare','比较模型版本','git-compare','wide'),'thin');
 }else if(type==='restraints'){
   body+=section(sub('当前选择',btn('site-table','选择位点','table-2','text'))+`<p class="hint mono">${esc(names(s).join(' ')||'请依次点选位点')}</p>`+
    `<div class="actions mt">${['fix xyz','free xyz','fix U','free U','fix occu','free occu'].map(c=>cmd(c,c,'','sm')).join('')}</div>`);
   for(const [title,options]of [['几何限制','DFIX DANG SADI SAME FLAT CHIV TRIA RRINGS'],['原子位移参数','SIMU DELU RIGU ISOR EADP RADP'],['约束与占位','AFIX HFIX EXYZ SUMP FVAR PART']]){
     body+=section(sub(title)+grid(options.split(' ').map(k=>btn('rest:'+k,k,'','sm')),3))
   }
   body+=section(cmd('restcheck','检查限制偏差','scan-search','wide'),'thin');
   body+=rotationLinks(s);
 }else{
  body+=section(sub('SHELX 指令',btn('addins','添加','plus','text'))+`<div class="mono">${s.cards.map((q,i)=>`<div class="flex"><span class="long stretch">${esc(q)}</span>${iconButton('cmd:delins #'+(i+1),'移除此条指令','trash-2')}</div>`).join('')}</div>`+cmd('lstins','查看全部','','text'));
  body+=section(sub('自由变量',btn('fvar','编辑','pencil','text'))+s.fvar.map((q,i)=>row((i+1)+(i===0?'  比例':''),fmt(q,6))).join('')+btn('editor','查看完整 SHELX 文件','file-code-2','wide mt'));
 }
 return ['结构精修',body,type==='options'?computeFoot(action,s):btn('refine-tab:options','返回精修设置','sliders-horizontal','wide'),iconButton('panel:jobs','任务记录','history')];
}

function analyze(s){
 let body=section(sub('几何测量',cmd('clear','清除标注','','text'))+grid([btn('tool:measure','距离与角度','ruler'),cmd('mpln','拟合平面','layers'),cmd('line','拟合直线','move-diagonal'),cmd('scalen','平面间距','between-horizontal-start'),cmd('centroid','几何中心','crosshair'),cmd('bang','键长与键角','table-2'),cmd('d2cg','到形心与平面'),cmd('calcvol','配位体积')])+hint('依次点选 2–4 个位点，可测距离、夹角和二面角。'));
 body+=section(tile('measurements','ruler','测量记录'+(s.measurement_count?' · '+s.measurement_count:''),'精修后重算，导出 CIF 或 CSV'),'thin');
 body+=section(tile('adp-table','axis-3d','原子位移参数 · ADP','Uij、等效位移、主轴和非正定检查'),'thin');
 body+=section(sub('周期几何')+field('搜索半径 (Å)',input('radius',3.5,'number','min="0.1" max="15" step="0.1"'))+
   `<div class="mt">${grid([btn('radius:contacts','接触'),btn('radius:coordination','配位环境'),btn('radius:shell','展开邻域'),cmd('hbond','氢键'),cmd('rings','成环片段'),cmd('pipi -g','π 堆积'),cmd('pisig -both -g','环面接触'),cmd('rsa','手性中心')])}</div>`);
 body+=section(sub('位点与配体')+grid([cmd('degen -all','位点对称性'),cmd('tls','TLS 刚体分析'),btn('buried','埋藏体积'),cmd('tolman','Tolman 锥角')])+hint('埋藏体积可依次选择中心、z 轴原子和 xz 平面原子。'));
 body+=section(sub('化学与空隙')+grid([cmd('formula','晶胞组成'),btn('chemistry','元素分析与质谱'),cmd('molinfo','分子体积'),cmd('lowdin','晶胞正交化'),btn('habit-edit','晶形与晶面'),cmd('sg','空间群信息'),btn('voids','空隙分析'),btn('mask','溶剂掩膜'),btn('void-e','空隙电子积分'),cmd('calcsolv 1.2 0.25','溶剂可及体积')]));
 body+=section(tile('guest','scan-search','N₂O 客体定位','搜索空腔或从所选位点给出分子轴',availability('ariadne-pro')));
 const sponge=s.view.tools.some(t=>t.type==='sponge');
 if(sponge||s.atoms.some(a=>['Cl','Br','I'].includes(a.el))&&s.atoms.some(a=>['Zn','Co','Ni','Fe','Cd','Cu','Mn'].includes(a.el))){
    body+=section(sub('晶体海绵',sponge?cmd('sponge.clear','关闭预览','x','text'):'')+
     tile('cmd:sponge.analyse','network','定位 TPT 配体','由金属卤化物预测连接方式，检查缺位和近接'));
 }
 body+=section(sub('片段定位')+grid([btn('importfrag','导入片段','file-up'),cmd('mode fit','鼠标定位','move-3d'),btn('fragment-pose','位移和转角'),cmd('mode fit -s','复制为无序组')])+hint('选中片段，拖动平移，按 Shift 旋转。双击可选整段，Esc 结束。'));
 body+=section(sub('结构比较')+grid([btn('overlay','添加叠合','layers'),cmd('match','拟合','focus'),cmd('match -i','反演拟合'),btn('compare','版本比较','git-compare','',s.undo?'':'disabled')])+
    s.view.overlays.map((x,i)=>`<div class="flex mt"><span class="stretch truncate">${esc(x.name)} ${x.rmsd!=null?fmt(x.rmsd,5)+' Å':''}</span>${iconButton('mergefrag:'+(i+1),'并入当前结构','plus')}${iconButton('cmd:ofileswap '+(i+1),'交换活动结构','arrow-right-left')}${iconButton('cmd:ofiledel '+(i+1),'移除叠合','x')}</div>`).join(''));
 body+=section(sub('结构变换')+grid([cmd('compaq','拼合片段'),cmd('wrap','归入晶胞'),btn('supercell','超胞'),cmd('p1','展开为 P1'),btn('reindex','重指标'),cmd('inv','反演结构')]));
 return ['结构分析',body,'',iconButton('cmd:info','位点信息','info')];
}
function checkPanel(s){
 const doEngine=U.engines.find(x=>x.id==='ariadne-do');
 const body=section(tile(doEngine?.available?'engine:ariadne-do:check':'settings','shield-check','Ariadne Do','告警复核、反射统计与离线报告',availability('ariadne-do'))+
   (doEngine?.available&&doEngine.kind==='local'?grid([btn('engine:ariadne-do:xprep','合并统计','','sm',s.reflections?'':'disabled'),btn('engine:ariadne-do:report','检查报告','','sm')]):''),'thin')+
 section(sub('模型检查',btn('repeat-check','更新','refresh-cw','text'))+'<div id="validation">'+hint('正在检查位点和晶体学参数…')+'</div>')+
 section(sub('元素指认')+grid([cmd('ata -1','检查元素'),cmd('fata -1','差值图复核','','',s.reflections?'':'disabled title="请先载入反射表"'),cmd('vata','局部配位环境'),cmd('initata .','建立参考库')])+hint('按选区预览，留空可检查全部非氢位点。勾选建议后可逐项采用。'))+
 section(sub('衍射与拟合')+grid([cmd('hklstat','反射统计'),cmd('calcr','结构因子'),cmd('wilson','Wilson 图'),btn('run:twins','整格孪晶'),btn('partial-twins','部分重叠孪晶','','',s.reflections?.format!==4?'disabled title="需要 HKLF 4"':''),cmd('hklbrush','反射 σ 筛查','','',s.reflections?.format!==4?'disabled title="需要 HKLF 4"':''),cmd('testsymm','坐标对称性'),btn('run:absolute','绝对结构','','',s.centrosymmetric?'disabled title="中心对称空间群没有独立的绝对结构"':'')]))+
 section(sub('检查工具')+tile('engine:platon:check','list-checks','PLATON','在运行副本中执行 -U 验证',availability('platon'))+
 tile('reference','terminal','Olex2 控制台','对照同一份模型的命令结果',availability('olex2c')));
 return ['结构检查',body,btn('export:validation','导出检查结果','download','wide')];
}
function availability(id){
 const a=U.engines.find(x=>x.id===id);
 return `<span class="badge ${a?.available?'ok':''}">${a?.available?'已就绪':a?.kind==='reserved'?'接口预留':'未配置'}</span>`
}
function reportPanel(s){
 const body=(activeEngine('report','ariadne-do')?section(tile('engine:ariadne-do:report','shield-check','Ariadne Do 检查报告','查看告警并导出 HTML、CSV 和 VRF'),'thin'):'')+
 section(sub('实验与结构信息',btn('metadata','编辑','pencil','text'))+row('标题',esc(s.title))+row('化学式',formula(s.formula))+row('空间群',prettyGroup(s)))+
 section(sub('CIF 归档')+tile('publication','shield-check','检查与填写实验记录','核对仪器、尺寸与原始附件')+grid([btn('export:full-cif','完整 CIF','file-code-2'),btn('export:deposit','投稿包','package')]))+
 section(sub('结构报告')+tile('export:docx','file-text','Word 表格','晶胞、坐标、位移和几何表')+tile('export:html','printer','可打印网页','使用浏览器打印为 PDF')+
   tile('export:tables','table-2','CSV 表格','分别导出每张表格'))+
 section(sub('结构图')+grid([btn('picture','导出图片','image'),btn('export:svg','矢量投影','shapes')])+hint('图像采用当前投影和选择的显示样式。'))+
 section(sub('资料与过程')+tile('originals','folder-open','项目文件',s.originals.join('、'))+tile('export:history','history','操作历史','按版本记录命令与结果'));
 return ['报告与导出',body,large('export:bundle','导出完整数据包','package')];
}
function viewPanel(s){
 const o=s.view;
 const toggle=(c,l,x)=>cmd(c,l,'',x?'on':'');
 let body=displaySettings(s);
 body+=section(sub('可见性')+grid([toggle('cell','晶胞',o.cell),toggle('h','氢原子',o.hydrogen),toggle('q','Q 峰',o.peaks),toggle('axes','晶轴',o.axes),toggle('bonds','化学键',o.show_bonds),toggle('hlinks','氢键',o.h_bonds),toggle('poly','多面体',o.polyhedra),toggle('pers','透视',o.perspective),toggle('stereo','立体投影',o.stereo),cmd('show all','显示全部')])+
    `<div class="mt">${field('标签',select('labels',[['off','关闭'],['all','名称'],['nonh','非氢名称'],['element','元素'],['selection','选中项'],['occu','占位'],['part','PART'],['afix','AFIX'],['u','Ueq'],['peak','峰高'],['resi','残基']],o.labels))}${field('字号',input('font-size',o.font,'number','min="7" max="48"'))}</div>`);
 body+=section(sub('晶向与堆积')+grid(['a','b','c'].map(x=>cmd('matr '+x,'沿 '+x)),3)+
   `<div class="mt">${grid([cmd('asu','不对称单元'),cmd('pack 0 1','完整晶胞'),cmd('grow','生长一层'),cmd('pack 0 1 -c','补齐片段'),btn('packing','堆积范围'),btn('orientation','自定晶向')])}</div>`);
 body+=section(sub('保存视角',btn('save-camera','保存','save','text'))+s.views.map(x=>cmd('load view "'+x+'"',x,'eye','sm')).join(' '));
 return ['视图设置',body,grid([btn('style-reset','恢复默认','rotate-ccw'),btn('style-save','设为默认','save','primary')]),iconButton('back','返回','arrow-left')]
}
function reciprocal(s){
 let body=hintData(s,false),r=U.rec;
 if(s.reflections){
  body+=section(sub('实测反射',btn('reciprocal-table','反射表','table','text'))+row('输入记录',num(s.reflections.rows))+`<div id="rec-summary"></div>`);
  body+=section(sub('倒易层切片')+field('平面',select('rec-layer',[['all','全部反射'],['h','h 常数'],['k','k 常数'],['l','l 常数']],r.layer))+
    field('层号',stepper('rec-index',r.index,-999,999))+
    field('最低 I / σ',input('rec-snr',r.snr<=-1000?'':r.snr,'number','placeholder="全部" step="0.5"'))+
    field('着色',select('rec-color',[['signal','I / σ'],['intensity','强度'],['batch','批次 / 畴']],r.color))+
    field('点尺寸',input('rec-size',r.scale,'range','min=".25" max="3" step=".05"'))+
    `<div class="mt">${check('rec-excluded','显示已排除记录',r.excluded)}</div>`+
    hint('紫红表示系统消光位置，灰色表示已排除反射。点击衍射点可查看原始数据。'));
  body+=section(sub('反射分析')+grid([cmd('hklstat','分辨率统计'),cmd('wilson','Wilson 图'),cmd('calcr','结构因子'),btn('run:symmetry','空间群候选'),btn('reindex','重指标'),btn('merge-hkl','合并反射'),btn('run:twins','孪晶筛查'),cmd('ltest','L 检验')]));
  body+=section(sub('排除反射',cmd('unomit all','恢复 OMIT','','text'))+row('单独 OMIT 的指数',num(s.omit.length))+
     `<div class="flex mt">${input('omit-hkl','','text','placeholder="h k l" class="stretch"')}${btn('omit','排除','','sm')}</div>`);
 }
 return ['倒易空间',body,s.reflections?btn('export:reflections','导出反射表','download','wide'):'',iconButton('attach','载入反射','file-up')];
}
function density(s){
 const g=s.grid,o=U.maps;
 const variants=[['diff','Fo − Fc'],['2fo-fc','2Fo − Fc'],['fo','Fo'],['fc','Fc'],['patterson','Patterson'],['fcf','Fo − Fc（FCF）',!s.has_fcf],['fcf-2fo','2Fo − Fc（FCF）',!s.has_fcf],['void','空隙 · 探针中心'],['calcsolv','溶剂可及体积'],['mask','溶剂掩膜']];
 const method=U.mapKind||(g?.kind==='difference'?'diff':g?.kind)||'diff';
 const probe=['void','calcsolv','mask'].includes(method),noData=['void','calcsolv'].includes(method);
 let body=section(sub('计算网格',btn('attach','载入','upload','text'))+field('类型',select('map-kind',variants,method))+
   field('步长 (Å)',input('map-step',U.step||.22,'number','step="any" min=".08" max="2"'))+
   (probe?field('探针半径 (Å)',input('probe',U.probe??1.2,'number','min="0" max="5" step=".1"')):'')+
   (method==='mask'?field('迭代次数',stepper('mask-cycles',U.maskCycles||10,1,50)):'')+
   btn('map-calculate',g?'更新网格':'计算网格','waves','primary wide mt',s.reflections||noData?'':'disabled')+(!s.reflections&&!noData?hint('请载入 HKL 或 FCF。'):''));
 if(g){
   const isVoid=g.kind==='void',units=g.info.units||'e/Å³';
   body+=section(sub(esc(mapNames[g.kind]||g.kind),cmd('map off','移除','x','text'))+
     (g.info.treatment?.includes('detwinning')?hint('按模型比例分离单畴强度。σ 由观测强度传播。'):'')+
     (g.info.treatment?.includes('Corrections')?row('模型修正',esc(g.info.treatment.split('Corrections: ')[1].replace(/\.$/,''))):'')+
     row('网格',g.dims.join(' × '))+
     (isVoid?row('空隙体积',unit(fmt(g.info.volume,2),'Å³'))+row('比例',pct(g.info.fraction)):row('σ',unit(fmt(g.sigma,4),esc(units)))+row('网格最小 / 最大',fmt(g.min)+' / '+fmt(g.max)))+
     (['difference','fcf'].includes(g.kind)?row('Min hole / Max peak',fmt(g.peaks.find(p=>p.value<0)?.value)+' / '+fmt(g.peaks.find(p=>p.value>0)?.value)):'')+
     (g.kind==='mask'?row('掩膜电子数',unit(fmt(g.info.electrons,2),'e')):'')+
     (['mask','difference','fcf'].includes(g.kind)&&s.probe==='xray'?cmd('voide -grid','分区积分电子数','list-checks','wide mt'):''));
   body+=section(sub('等值面',btn('slice','平面切片','layers','text'))+
    (isVoid?'':field('阈值 (σ)',input('iso',o.level,'number','step=".1" min="0.05" max="100"')))+
     field('不透明度',input('opacity',o.alpha,'range','min=".05" max="1" step=".05"'))+
     field('范围',select('map-range',[['model','模型周围'],['cell','单个晶胞']],o.range))+
     `<div class="grid3 mt">${check('map-pos','正值',o.positive)}${check('map-neg','负值',o.negative)}${check('wire','网格',o.mesh)}</div>`);
   if(g.peaks?.length)body+=section(sub('极值点',cmd('qadd 10','提取正峰','plus','text'))+table(['序号','x','y','z','值'],g.peaks.slice(0,20).map((p,i)=>({attrs:`data-do="peak:${i}"`,cells:[i+1,...p.p.map(x=>fmt(x)),`<span class="${p.value>0?'green':'danger'}">${fmt(p.value)}</span>`]}))));
   if(isVoid)body+=section(sub('周期连通区域')+table(['区域','体积 (Å³)','维数','贯通轴'],(g.info.components||[]).map((q,i)=>[i+1,fmt(q.volume,2),q.dimension,q.axes.map((x,j)=>x?'abc'[j]:'').join(' ')||'—'])));
   body+=section(sub('网格文件')+grid([btn('export:ccp4','CCP4','download'),btn('export:obj','OBJ','download'),]));
 }else if(!s.reflections)body+=hintData(s,false);
 if(s.mask||s.has_fab){
   const used=s.cards.some(x=>/^ABIN\b/i.test(x));
   body+=section(sub('溶剂修正',s.mask?cmd('maskinfo','查看与填写','list-checks','text'):'')+
     (s.mask?row('来源',esc(s.mask.program))+
       row('空隙数 / 体积',s.mask.count+' / '+unit(fmt(s.mask.volume,2),'Å³'))+row('每晶胞电子数',unit(fmt(s.mask.electrons,3),'e')):'')+
     (s.has_fab?grid([btn('export:fab','下载 FAB','download'),cmd(used?'delins ABIN':'ABIN',used?'停用 ABIN':'启用 ABIN')]):hint('已载入空隙表。附加 FAB 后可以启用 ABIN。')))
 }
 return ['电子密度',body,'',iconButton('panel:view','调整视图','settings-2')]
}
function powder(s){
 const x=U.pxrd;
 return ['粉末衍射',section(sub('模拟参数')+field('波长 (Å)',input('pxrd-lambda',x?.wavelength||(s.probe!=='xray'?s.wavelength:1.54056),'number','step=".00001"'))+field('起始 2θ (°)',input('pxrd-lo',x?.lo??3,'number'))+field('结束 2θ (°)',input('pxrd-hi',x?.hi??50,'number'))+field('步长 (°)',input('pxrd-step',x?.step??.02,'number','step=".01"'))+field('FWHM (°)',input('pxrd-width',x?.fwhm??.12,'number','step=".01"'))+btn('powder','更新衍射图','chart-spline','primary wide mt')+hint(U.s.probe==='xray'?'采用结构因子、等价多重度和 Lorentz–偏振因子，按高斯峰形展宽。最高强度归一到 100。':'使用对应散射因子与 Lorentz 因子，无 X 射线偏振修正。'))+
   (x?section(sub('主要衍射峰',btn('pxrd-table','全部','','text'))+table(['h k l','2θ (°)','d (Å)','I'],[...x.peaks].sort((a,b)=>b.intensity-a.intensity).slice(0,16).map(r=>[r.hkl.join(' '),fmt(r.two_theta),fmt(r.d,4),fmt(r.intensity,1)]))):''),x?grid([btn('pxrd-csv','数据 CSV','download'),btn('pxrd-svg','图形 SVG','image')]):'','']
}


function candidatePanel(preview){
 const {state:s,canMap,canApply,job}=preview;
 const q=s.metrics,u=units(s);
 const info=section(sub('候选模型')+row('来源',esc(job.name)+' · v'+job.revision)+row('空间群',prettyGroup(s))+row('化学式',formula(s.formula)));
 const agreement=haveResult(q)?section(sub('精修结果',canMap?btn('candidate-stats:metrics','详情','list-checks','text'):'')+fitSummary(q,u,[],canMap?'candidate':false),'q-summary'):'';
 const points=[1,0].map(i=>{
   const site=q.residual_sites?.[i]||s.grid?.info?.extrema?.[i];
   const active=preview.target===(i?'peak':'hole');
   return site?`<div class="candidate-site${active?' active':''}">${row(i?'Max peak':'Min hole',esc(site.near)+'　'+unit(fmt(site.distance,3),'Å'))}${active?'<small>'+site.frac.map(v=>fmt(v,5)).join('　')+'</small>':''}</div>`:''
 }).join('');
 const control=s.grid?field('等值面 · σ',select('candidate-level',[1,1.5,2,2.5,3,3.5,4,5,6],U.maps.level,'预览等值面')):'';
 const density=canMap?section(sub('候选差值图',s.grid?btn('tab:'+(U.tab==='density'?'structure':'density'),U.tab==='density'?'只看结构':'显示差值图','','text'):btn('candidate-map:view','计算','waves','text'))+control+points+hint('使用提交时的反射与这次精修的候选模型。点峰谷数值可定位。')):'';
 const foot=grid([btn('return-preview','返回结果','arrow-left'),btn('apply-job','采用候选','check','primary',canApply?'':'disabled')]);
 return ['候选预览',agreement+density+info,foot,'']
}
const renderers={home,atom,solve,refine,analyze,check:checkPanel,report:reportPanel,view:viewPanel,reciprocal,density,powder,jobs:jobsPanel};
let lastPanel='',sequence=0;
export function renderPanel(fresh=false){
 const s=U.s;
 const name=U.panel;
 const current=++sequence;
 const [title,body,foot,other]=U.preview?candidatePanel(U.preview):(renderers[name]||home)(s);
 const content=el('#panel-content'),scroll=lastPanel===name&&!fresh?content.scrollTop:0;lastPanel=name;
 el('#inspector').dataset.panel=U.preview?'preview':name;el('#panel-head').innerHTML=`<h2>${esc(title)}</h2><span class="flex">${other||''}${iconButton('inspector','收起侧栏','panel-right-close',false,'id="collapse-side"')}</span>`;
 content.innerHTML=body;el('#panel-foot').innerHTML=foot;content.scrollTop=scroll;
 if(U.preview)return;
 if(name==='refine'||name==='solve'){
    for(const [id,value] of Object.entries(U.fields?.[name+'-'+currentEngine(name)+(name==='solve'?'-'+(el('#solve-method')?.value||''):'')]||{})){
       const t=el('#'+id,content);if(!t)continue;
       if(t.type==='checkbox')t.checked=value;else t.value=value;
    }
    if(el('#merge-mode')){const mode=+el('#merge-mode').value;el('#merge-rule').disabled=mode<2;el('#merge-warning').hidden=s.centrosymmetric||mode<3}
 }
 const fill=(selector,html)=>{const node=el(selector);if(current===sequence&&node)node.innerHTML=html};
 if(['home','reciprocal','refine'].includes(name)&&s.reflections){
   const key=s.project+':'+s.revision;
   const stats=name==='reciprocal'?(U.stats?.key===key?Promise.resolve(U.stats.value):api('reflections',{...guard(),summary:true})):
     getQuality(s).then(p=>{fill('#ref-quality',compact(s,p));if(current===sequence)U.events.status();return p.stats});
   stats.then(t=>{
     if(current!==sequence||!t)return;U.stats={key,value:t};
     const coverage=t.possible_pairs?row('完整度 · Laue',pct(t.laue_completeness))+row('完整度 · 点群',pct(t.point_completeness)):row('完整度',pct(t.completeness));
     fill('#coverage',row(t.format===5?'记录 / 重叠组':'观测 / 独立反射',num(t.all)+' / '+num(t.unique??t.overlap_groups))+`<div class="mt">${t.completeness!=null?`<div class="coverage"><i style="width:${100*t.laue_completeness}%"></i></div>${coverage}`:''}${row('最高分辨率',unit(fmt(t.d_min,3),'Å'))}</div>`);
     fill('#rec-summary',row('独立反射',num(t.unique))+row('平均 I / σ',fmt(t.mean_i_sigma,2))+row(t.r_int==null&&s.metrics?.r_int!=null?'Rint（原始）/ Rσ':'Rint / Rσ',fmt(t.r_int??s.metrics?.r_int,4)+' / '+fmt(t.r_sigma,4))+row('Rmeas / Rpim',fmt(t.r_meas,4)+' / '+fmt(t.r_pim,4))+row('系统消光位置记录',num(t.systematic_absences))+coverage+(t.possible_pairs?row('Friedel 对',num(t.friedel_pairs)+' / '+num(t.possible_pairs)):''))
   }).catch(e=>fill(name==='home'?'#coverage':'#rec-summary',hint(e.message)))
 }
 if(name==='atom'&&s.selection.length===1){
   const pick=s.picked[0];
   const i=s.scene.atoms.findIndex(a=>a.site===s.selection[0]&&(pick?a.op===pick.op&&a.shift.every((n,k)=>n===pick.shift[k]):a.primary));
   const rows=s.scene.bonds.filter(e=>e.a===i||e.b===i).map(e=>[e.a===i?e.b:e.a,e.length]).sort((a,b)=>a[1]-b[1]);
   const valid=rows.filter(([k])=>!!s.scene.atoms[k]);
   fill('#neighbours',valid.map(([k,d])=>{
     const q=s.scene.atoms[k];return `<button class="tile" data-do="neighbour:${k}">${swatch(s.atoms[q.site].el)}<span class="stretch">${esc(s.keys[q.site])} ${esc(code(q))}</span>${fmt(d,4)} Å ${icon('ruler',15)}</button>`
   }).join('')||hint('展开配位壳可显示跨周期连接。'))
 }
 const m=s.picked.length||s.selection.length;
 if(name==='atom'&&m>=2&&m<=4&&el('#live-measurement')){
   api('query',{...guard(),line:'measure'}).then(a=>fill('#live-measurement',`<div class="msg flex between"><strong>${esc(a.message)}</strong>${cmd('measure','标注','ruler','sm')}${btn('record-selection','记录','save','sm')}</div>`)).catch(e=>fill('#live-measurement',hint(e.message)))
 }
 if(name==='check'){
    api('validate',guard()).then(rows=>{
      U.checks=rows;
      fill('#validation',rows.length?rows.map((x,i)=>`<button class="tile" data-do="issue:${i}"><span class="tile-main"><span class="flex"><span class="badge ${x.level==='error'?'error':'warn'}">${esc(x.code)}</span>${esc(x.atoms)}</span><small>${esc(x.message)}</small></span>${icon('chevron-right',14)}</button>`).join(''):`<div class="msg"><span class="flex green">${icon('circle-check')}未发现本地检查项异常</span></div>`);
    }).catch(e=>fill('#validation',hint(e.message)))
 }
}
