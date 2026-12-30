// Project scripts use the same transaction for preview and commit.
import {U,el,esc,fmt,num,icon,btn,hint,rpc,binary,guard,input,select,download,safeBase,toast,openDialog,closeDialog,mod} from './common.js';

const drafts=new Map();
const accepted='.oxm,.ascr,.mac,.olx,.txt';
function examples(){
 const s=U.s;
 const real=s.atoms.map((a,i)=>a.el==='Q'?null:s.keys[i]).filter(Boolean);
 const selected=s.selection.filter(i=>s.atoms[i].el!=='Q').map(i=>s.keys[i]);
 const [a,b]=selected.length>=2?selected:real;
 const pair=a&&b?a+' '+b:'';
 return {
    view:'# 检查非氢原子的热运动\n显示 50% 热椭球\nh off\nlabels nonh\nadpinfo',
    ...(pair?{distance:`# 选择两个位点，在图中标注距离\nsel ${pair}\nlabels selection\ndist ${pair}`}:{}),
    ...(s.reflections?{quality:'# 按当前模型检查数据质量\nrefstats -calc\nrefstats -shells\noutliers 3'}:{}),
    ...(a?{macro:`# 定义后可在命令栏直接输入 focusatom ${a}\nmacro focusatom sel $1 >> labels selection\nfocusatom ${a}`}:{}),
    export:'# 生成新文件，原始文件保留在项目中\nconvert @ model-v'+s.revision+'.res\nconvert @ model-v'+s.revision+'.cif\nlstfs'
 }
}
const exampleNames={view:'热椭球与 ADP',distance:'选择与测量',quality:'检查精修结果',macro:'定义用户宏',export:'批量导出结构'};
const localName=()=>safeBase()+'-v'+U.s.revision+'.oxm';
const guardScript=()=>({...guard(),serial:U.s.serial});
function lineText(x){return '<code>'+esc(x)+'</code>'}
function reportBody(report,done){
 const summary=`<div class="sc-summary">${icon(done?'circle-check':'list-checks',17)}<b>${done?'已执行':'预览通过'}</b><span>${num(report.lines.length)} 步</span><span>${num(report.sites)} 个原子</span></div>`;
 const lineResult=row=>{
   const q=row.metrics;
   if(q)return [['R1',q.r1],['wR2',q.wr2],['GoF',q.gof],['Rint',q.r_int],['Max peak',q.residual?.[1]],['Min hole',q.residual?.[0]]].filter(([,v])=>Number.isFinite(v)).map(([k,v])=>k+' '+fmt(v,4)).join('　')||row.message;
   if(row.selected)return num(row.selected.n)+' 条异常反射，衍射 χ² 占比 '+fmt(row.selected.share*100,2)+'%';
   return row.message||'完成'
 };
 const list=report.lines.map(row=>`<li><small>${row.number}</small><div>${lineText(row.line)}<span>${esc(lineResult(row))}</span></div></li>`).join('');
 const delta=(report.added||[]).map(c=>'<div class="sc-add">＋ '+lineText(c)+'</div>').join('')+
    (report.removed||[]).map(c=>'<div class="sc-remove">− '+lineText(c)+'</div>').join('');
 return summary+(delta?'<div class="sc-delta">'+delta+'</div>':'')+
    (report.selection?.length?'<p class="sc-select">选区　'+esc(report.selection.join('  '))+'</p>':'')+
    '<ol class="sc-report">'+list+'</ol>'
}
export function report(p){
 openDialog('脚本结果',reportBody(p,true),'medium',btn('script-editor','命令脚本','file-code-2')+btn('close','完成','','primary'))
}
export async function openScript(item){
 const id=U.s.project;
 let draft=drafts.get(id);
 if(item){
   const raw=await binary('project-file',{source:item.path});
   if(raw.byteLength>1000000)throw Error('脚本至多为 1 MB');
   draft={text:new TextDecoder('utf-8',{fatal:true}).decode(raw),name:item.name.replace(/\.[^.]+$/,'')+'-v'+U.s.revision+'.oxm'}
 }
 const presets=examples();
 const text=draft?.text??presets.view;
 const chooser=select('script-preset',[['','示例脚本'],...Object.keys(presets).map(k=>[k,exampleNames[k]])],'','选择示例脚本');
 const template=`<div class="sc-tools">${input('script-name',draft?.name||localName(),'text','aria-label="脚本文件名"')}${chooser}${btn('sc-import','读取文件','folder-open','sm')}${btn('sc-save','存到项目','save','sm')}${btn('sc-export','下载','download','sm')}
    <input hidden type="file" accept="${accepted}" id="sc-file"></div>
    <div class="sc-layout">
     <section class="sc-source"><div class="sc-heading"><b>命令</b><span id="sc-count"></span></div>
       <div class="sc-lines"><pre id="sc-numbers" aria-hidden="true"></pre><textarea id="sc-code" aria-label="命令脚本内容" wrap="off" autocapitalize="off" spellcheck="false" autocomplete="off">${esc(text)}</textarea></div>
       <label class="sc-args"><span>参数</span>${input('sc-args',draft?.args||'','text','placeholder="按空格分隔，对应 $1、$2…" aria-label="脚本参数"')}</label>
     </section>
     <section class="sc-side"><div class="sc-heading"><b>执行预览</b><span>${esc(U.s.file)}　v${U.s.revision}</span></div><div id="sc-result" role="status"></div></section>
    </div>`;
 const foot=`<span class="sc-foot">${mod} + Enter 预览</span>${btn('close','关闭')}${btn('sc-preview','预览变化','list-checks')}${btn('sc-apply','执行脚本','play','primary','disabled')}`;
 openDialog('命令脚本',template,'extra script-dialog',foot);
 const code=el('#sc-code'),numbers=el('#sc-numbers'),view=el('#sc-result'),args=el('#sc-args'),name=el('#script-name');
 const control=key=>el('[data-do="sc-'+key+'"]',el('#dialog'));
 const commit=control('apply');
 let preview=null;
 function state(){return {text:code.value,args:args.value,name:name.value}}
 function save(){if(drafts.size>=24)for(const k of drafts.keys())if(!U.s.projects.some(p=>p.project===k))drafts.delete(k);drafts.set(id,state())}
 function invalidate(){
   preview=null;commit.disabled=true;save();
   const lines=code.value.split('\n').length;
   numbers.textContent=Array.from({length:lines},(_,i)=>i+1).join('\n');
   el('#sc-count').textContent=num(lines)+' 行';
   numbers.scrollTop=code.scrollTop;
   view.innerHTML=`<div class="sc-empty">${icon('list-checks',25)}<strong>逐行查看修改</strong>${hint('预览会在当前结构的副本上执行。通过后可一次应用，使用 undo 撤销整组。')}${hint('支持中文、SHELX、宏和项目文件命令。每行一条，# 或 // 开头的行会跳过。')}</div>`
 }
 function checkProject(){
   if(!code.isConnected||id!==U.s.project)throw Error('当前项目已切换，请重新打开脚本')
 }
 code.onscroll=()=>numbers.scrollTop=code.scrollTop;
 code.oninput=args.oninput=invalidate;name.oninput=save;
 code.onkeydown=e=>{
   if(!e.isComposing&&e.key==='Enter'&&(e.metaKey||e.ctrlKey)){e.preventDefault();e.stopPropagation();control('preview').click()}
 };
 el('#script-preset').onchange=e=>{
   const key=e.target.value;if(!key)return;
   code.value=presets[key];code.scrollTop=0;args.value='';e.target.value='';name.value=localName();invalidate();code.focus()
 };
 const file=el('#sc-file');
 file.onchange=()=>U.events.scheduled(async()=>{
   const f=file.files[0];if(!f)return;
   if(f.size>1000000)throw Error('请载入 1 MB 以内的 UTF-8 脚本');
   const text=new TextDecoder('utf-8',{fatal:true}).decode(await f.arrayBuffer());
   checkProject();code.value=text;name.value=f.name;code.scrollTop=0;file.value='';invalidate()
 });
 async function run(apply){
   checkProject();
   const request={source:code.value,args:args.value.trim()?args.value.trim().split(/\s+/):[],label:name.value||'脚本'};
   if(apply&&!preview)return;
   const key=apply?preview:guardScript();preview=null;commit.disabled=true;
   const before=state();
   try{
     const res=await rpc('script',{...key,...request,dry_run:!apply});
     if(apply){
        U.events.consume(res);if(code.isConnected)closeDialog();toast(res.result.message+' · '+(res.result.payload.edited?'可撤销':'检查完成'));return
     }
     if(!code.isConnected||before.text!==code.value||before.args!==args.value)return;
     preview=key;
     view.innerHTML=reportBody(res.result.payload,false);view.scrollTop=0;commit.disabled=false
   }catch(e){
     if(!code.isConnected)throw e;
     view.innerHTML='<div class="sc-error"><b>'+(apply?'执行已回滚':'请修正脚本')+'</b><p>'+esc(e.message)+'</p></div>';
     view.scrollTop=0;
     const match=e.message.match(/第 (\d+) 行/);
     if(match){
        const lines=code.value.split('\n'),index=Number(match[1])-1;
        if(index>=0&&lines[index]!=null){
           const start=lines.slice(0,index).reduce((s,x)=>s+x.length+1,0);
           code.focus();code.setSelectionRange(start,start+lines[index].length);
           code.scrollTop=Math.max(0,index*23-46)
        }
     }
   }
 }
 U.scriptAction=async action=>{
    checkProject();
    if(action==='preview'||action==='apply')return run(action==='apply');
    if(action==='import')return file.click();
    const path=name.value.trim()||localName();
    if(action==='export')return download(code.value,path,'text/plain;charset=utf-8');
    if(action==='save'){
       const a=await U.events.mutate('save-script',{source:code.value,path});
       if(code.isConnected){invalidate();view.innerHTML=`<p class="sc-saved">${icon('circle-check',16)}${esc(a.message)}</p>`}
    }
 };
 invalidate()
}
