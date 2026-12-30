import {U,el,esc,fmt,num,btn,cmd,check,input,field,select,sub,row,hint,swatch,api,guard,table,empty,val,openDialog,download,safeBase,csv} from './common.js';
import {eigen,probability,axisColors} from './geometry.js';

const units=['U11','U22','U33','U12','U13','U23'];
const value=(u,n=5)=>Number.isFinite(u)?+u.toFixed(n):'';
const fmtU=(x,u)=>Number.isFinite(u)?fmt(x,5)+' ± '+fmt(u,5):fmt(x,5);
export function styleLabel(s){
 const mode=s.view.style,percent=s.view.ellipsoid+'%';
 if(mode==='auto')return s.atoms.some(a=>a.aniso&&!['H','D','Q'].includes(a.el))?'热椭球 '+percent:'球棍模型';
 return mode==='ellipsoid'?'热椭球 '+percent:mode==='ortep'?'ORTEP '+percent:null
}
function summary(s,i){
 const a=s.atoms[i],p=s.picked.find(q=>q.site===i)||s.scene.atoms.find(q=>q.site===i);
 const b='B'+(a.aniso?'eq':'iso')+' '+fmt(a.u*8*Math.PI**2,3)+' Å²';
 if(!a.aniso)return `<div class="between"><span class="hint">${b}</span>${cmd('anis #'+(i+1),'改为各向异性','','text')}</div>`;
 if(!p)return hint('该位点在显示范围外。ADP 表提供全部主轴数据。');
 const vals=eigen(p.u).values.sort((a,b)=>b-a),npd=vals[2]<=0;
 const lengths=vals.map(x=>x>0?Math.sqrt(x):null),k=probability(s.view.ellipsoid);
 const ratio=npd?'NPD':fmt(lengths[0]/lengths[2],2);
 const axes=lengths.map((x,j)=>`<div class="axis-row" title="λ${j+1} = ${fmt(vals[j],6)} Å²">
     <i>${j+1}</i><span class="axis-track"><i style="background:${axisColors[j]};width:${x?100*x/lengths[0]:0}%"></i></span><span>${fmt(x,4)}</span><span>${fmt(npd?null:k*x,4)}</span>
     </div>`).join('');
 return `<div class="adp-data"><div class="axis-row axis-header"><span>主轴</span><span title="最大与最小均方根振幅之比">${npd?'NPD':'比值 '+ratio}</span><span>振幅 / Å</span><span>${s.view.ellipsoid}% / Å</span></div>${axes}</div>
 ${npd?' <div class="msg error mt">位移张量非正定 · λmin = '+fmt(vals[2],6)+' Å²</div>':''}
 <div class="between mt"><small>${b}</small>${btn('adp-axis-toggle',s.view.adp_axes==='off'?'显示主轴':'隐藏主轴','axis-3d','text')}</div>`;
}
export function adpBlock(s,i){
 const a=s.atoms[i];
 if(a.el==='Q')return '';
 const link=s.rotated_adp?.find(r=>r.target===s.keys[i]);
 const cells=a.aniso?.map((x,k)=>field(units[k],input('uij-'+k,value(x,7),'number',`${link?'readonly':''} step="any" title="${fmtU(x,a.aniso_su?.[k])} Å²"`),'stack')).join('');
 return `<div class="adp-block">${sub(a.aniso?'ADP · Uij (Å²)':'ADP · Uiso (Å²)',btn('adp-table','全部位点','table-2','text'))}
 ${link?'<div class="between mb"><small>随 '+esc(link.source)+' 的位移张量更新</small>'+btn('rotate-adp:'+s.rotated_adp.indexOf(link),'调整方向','axis-3d','text')+'</div>':''}
 ${cells?'<div class="grid3 adp-inputs">'+cells+'</div>':''}${summary(s,i)}</div>`;
}
export async function adpTable(){
 const s=U.s;
 const all=(await api('query',{...guard(),line:'adpinfo all'})).payload;
 const npd=all.filter(q=>q.npd).length,count=all.filter(q=>q.Uij).length;
 const elements=[...new Set(all.map(q=>q.element))];
 const top=`<div class="flex between mb"><span>各向异性 <strong>${num(count)}</strong>　各向同性 <strong>${num(all.length-count)}</strong>　<span class="${npd?'danger':'muted'}">NPD ${npd}</span></span><small>热椭球概率 ${s.view.ellipsoid}%</small></div>
 <div class="actions mb">${input('adp-filter','','search','placeholder="筛选位点" class="stretch" aria-label="筛选位点" autofocus')}
 ${select('adp-element',[['','全部元素'],...elements],'','按元素筛选')}
 ${select('adp-type',[['all','全部位点'],['aniso','各向异性'],['iso','各向同性'],['npd','NPD'],['ratio','主轴比 > 3'],['selection','当前选择']],'all','按位移类型筛选')}
 ${select('adp-sort',[['site','结构顺序'],['u','Ueq 降序'],['ratio','主轴比降序'],['min','最小特征值升序']],'site','ADP 排序')}</div>
 <div id="adp-rows"></div>`;
 openDialog('原子位移参数',top,'extra',`<small class="stretch" id="adp-count"></small>${btn('adp-check','检查无序','scan-search')}${btn('adp-select','选择筛选结果','mouse-pointer-2')}${btn('adp-csv','导出 CSV','download','primary')}`);
 function update(){
   const q=val('adp-filter').trim().toLowerCase(),e=val('adp-element'),type=val('adp-type'),sort=val('adp-sort');
   const sites=new Set(s.selection);
   const rows=all.filter(r=>(!e||r.element===e)&&(!q||r.atom.toLowerCase().includes(q))&&({
     all:true,aniso:!!r.Uij,iso:!r.Uij,npd:r.npd,ratio:r.rms_ratio>3,selection:sites.has(r.site)
   })[type]);
   if(sort!=='site')rows.sort((a,b)=>sort==='u'?b.Ueq-a.Ueq:sort==='min'?a.eigenvalues[2]-b.eigenvalues[2]:(b.rms_ratio||0)-(a.rms_ratio||0));
   U.adpRows=rows;
   const items=rows.slice(0,2000).map(r=>({
      attrs:`data-do="adp-site:${r.site}" tabindex="0" class="${sites.has(r.site)?'sel':''}"`,
      cells:[swatch(r.element)+esc(r.atom),r.npd?'<strong class="danger">NPD</strong>':r.Uij?'Uij':'Uiso',
      fmt(r.Ueq,5),fmt(r.Beq,3),fmt(r.rms_ratio,2),...r.rms.map(v=>fmt(v,4)),...(r.Uij||Array(6).fill(null)).map(v=>fmt(v,5))]
   }));
   el('#adp-rows').innerHTML=(rows.length?table(['位点','类型','Ueq / Å²','Beq / Å²','轴比','σ₁','σ₂','σ₃',...units],items,'adp-table'):empty('没有匹配位点'))+
    hint('σ₁–σ₃ 为主轴均方根振幅 (Å)，从大到小排列。Uij 为原位点的 CIF 分量 (Å²)。点击行定位原子。');
   el('#adp-count').textContent=num(rows.length)+' 个位点'+(rows.length>2000?' · 显示前 2,000 个':'');
   for(const name of ['adp-select','adp-csv'])el('[data-do="'+name+'"]').disabled=!rows.length;
 }
 el('#adp-filter').oninput=update;
 for(const id of ['adp-type','adp-sort','adp-element'])el('#'+id).onchange=update;
 update()
}
export function exportAdp(){
 const headers=['Atom','Element','PART','ADP','Ueq_A2','su_Ueq_A2','Beq_A2','NPD','RMSmax_RMSmin',...units.map(k=>k+'_A2'),...units.map(k=>'su_'+k+'_A2'),'lambda1_A2','lambda2_A2','lambda3_A2','RMS1_A','RMS2_A','RMS3_A','Probability_pct','r1_A','r2_A','r3_A',...[1,2,3].flatMap(n=>['x','y','z'].map(k=>'Axis'+n+'_'+k))];
 const rows=U.adpRows.map(r=>[r.atom,r.element,r.part,r.Uij?'Uani':'Uiso',r.Ueq,r.Ueq_su,r.Beq,r.npd,r.rms_ratio,...(r.Uij||Array(6)),...(r.Uij_su||Array(6)),...r.eigenvalues,...r.rms,r.percent,...(r.semiaxes||Array(3)),...r.principal_axes]);
 download(csv([headers,...rows]),safeBase()+'-ADP.csv','text/csv;charset=utf-8')
}
