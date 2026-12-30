import {U,el,esc,btn,cmd,field,input,check,sub,select,styles,colour,elementColors} from './common.js';
import {colourValue} from './geometry.js';
export const palettes={
 default:{},
 mineral:{H:'#f7f7f7',C:'#acacac',N:'#8294a6',O:'#b3867b',S:'#b8a681',Co:'#928a9e',Cu:'#a58574',F:'#83a19a',Cl:'#89a08b',Ni:'#819c93',P:'#b7977b',Zn:'#799099'},
 graphite:{H:'#f6f6f6',C:'#ababab',N:'#777777',O:'#666666',F:'#999999',S:'#878787',P:'#848484'}
};
export function preset(name){
 const colors={...palettes[name]};
 if(name==='graphite')for(const k of new Set([...Object.keys(elementColors),...Object.keys(U.s.elements)]))colors[k]??='#787878';
 return {colors,bond_color:name==='graphite'?'#939393':''}
}
const opt=k=>'data-look="'+k+'"';
const slider=(label,key,v,min,max,step,factor=1)=>{
 const id='look-'+key,attrs=`${opt(key)} data-factor="${factor}" min="${min}" max="${max}" step="${step}"`;
 return `<div class="appearance-slider"><label for="${id}">${esc(label)}</label>${input(id,+((v*factor).toFixed(6)),'range',attrs)}${input(id+'-n',+((v*factor).toFixed(6)),'number',attrs.replace('step="'+step+'"','step="any"')+' aria-label="'+label+' 数值"')}</div>`;
};
const menu=(label,k,list,x)=>field(label,select('look-'+k,list,x,label,opt(k)));
const picker=(id,color,key,label)=>input(id,colourValue(color),'color',opt(key)+' aria-label="'+esc(label)+'"');
export function displaySettings(s){
 const o=s.view;
 const elements=Object.keys(s.elements).filter(k=>k!=='Q'||o.peaks).sort((a,b)=>s.elements[a]?.z-s.elements[b]?.z);
 const modes=[['satin','缎面'],['matte','哑光'],['gloss','高光'],['flat','纯色']];
 const axes=[['off','关闭'],['selected','选中位点'],['all','所有热椭球']];
 const active=['auto','ellipsoid','ortep'].includes(o.style);
 const presetRow=[['default','标准'],['mineral','淡彩'],['graphite','灰阶']].map(([id,label])=>`<button class="btn sm" data-do="palette-apply:${id}"><span class="color-strip">${['C','N','O','S'].map(k=>'<i style="background:'+(palettes[id][k]||elementColors[k])+'"></i>').join('')}</span>${label}</button>`).join('');
 return `<section>${sub('结构样式',btn('adp-table','ADP 表','table-2','text'))}
   ${menu('模型','style',styles,o.style)}
   <div class="appearance-adp mt" ${active?'':'hidden'}>
     ${slider('概率 (%)','ellipsoid',o.ellipsoid,1,99.99,1)}
     ${menu('主轴','adp_axes',axes,o.adp_axes)}
     <div class="between mt">${check('rings','主截面线',o.adp_rings,opt('adp_rings'))}${cmd('labels '+(o.labels==='u'?'off':'u'),o.labels==='u'?'隐藏 Ueq':'标注 Ueq','tags','text')}</div>
   </div>
   ${menu('表面材质','finish',modes,o.finish)}
   ${slider('原子 (%)','atom_scale',o.atom_scale,1,300,1,100)}
   ${slider('键半径 (Å)','bond_radius',o.bond_radius,.005,.26,.001)}
   <div class="between mt">${check('element-bonds','按元素分色',!o.bond_color,opt('bond_mode'))}<label class="flex"><small>统一键色</small>${picker('uniform-bond',o.bond_color||'#979797','bond_color','统一键色')}</label></div>
   </section><section>${sub('元素与背景',cmd('swapbg','切换明暗','moon','text'))}
   <div class="grid3 preset-row">${presetRow}</div>
   <div class="element-edit">
    <div class="el-heading"><span>元素</span><span>颜色</span><span>大小 (%)</span></div>
    ${elements.map(k=>`<div><label for="el-color-${esc(k)}">${esc(k)}</label>
      <span class="flex">${picker('el-color-'+k,colour(k),'colors:'+k,k+' 颜色')}<small class="mono" id="hex-${esc(k)}">${colourValue(colour(k)).toUpperCase()}</small></span>
      ${input('el-size-'+k,+((o.element_scale[k]??1)*100).toFixed(4),'number',opt('element_scale:'+k)+' min="5" max="800" step="any" aria-label="'+esc(k)+' 大小"')}</div>`).join('')}
   </div>
   <div class="between mt"><span>背景</span><div class="flex">
    ${['#ffffff','#f0f2f1','#383d3f','#161d1e'].map(c=>`<button type="button" class="bg-chip" title="${c}" aria-label="背景 ${c}" style="background:${c}" data-do="stage-tint:${c}"></button>`).join('')}
    ${picker('bg-custom',o.background.split(' ')[0],'background','自定背景')}</div></div>
   </section><section>${sub('绘制细节')}
   ${menu('精度','quality',[[1,'简洁'],[2,'标准'],[3,'高'],[4,'精细']],o.quality)}
   ${menu('球形半径','radius',[['bond','球棍'],['cov','共价'],['vdw','范德华'],['isot','等效位移'],['isoth','等效位移与氢'],['pers','自定'],['sfil','空间填充']],o.radius)}
   ${slider('Q 峰 (%)','q_scale',o.q_scale,1,400,1,100)}
   </section>`
}
export function lookPatch(t){
 const [k,symbol]=t.dataset.look.split(':');
 if(!t.checkValidity()||t.value===''&&t.type!=='checkbox')return null;
 const o=U.s.view;
 let x=t.type==='checkbox'?t.checked:t.value;
 if(symbol){
   const values=Object.fromEntries(Object.entries(o[k]).filter(([k])=>/^[A-Z][a-z]?$/.test(k)));
   if(k==='colors')el('#hex-'+symbol).textContent=x.toUpperCase();
   else x=Number(x)/100;
   return {[k]:{...values,[symbol]:x}}
 }
 if(t.dataset.factor){
   const paired=t.type==='range'?t.id+'-n':t.id.slice(0,-2);
   el('#'+paired).value=x;x=Number(x)/Number(t.dataset.factor)
 }
 if(k==='style')el('.appearance-adp').hidden=!['auto','ellipsoid','ortep'].includes(x);
 if(k==='quality')x=Number(x);
 if(k==='bond_mode')return {bond_color:x?'':el('#uniform-bond').value};
 if(k==='bond_color')el('#element-bonds').checked=false;
 return {[k]:x}
}
