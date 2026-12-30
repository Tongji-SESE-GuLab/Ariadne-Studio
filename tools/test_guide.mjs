// Exercise the same selection templates used for Shift+Enter in the guide.
// Node.js 22+ supplies navigator. No DOM is needed for these pure functions.
import assert from 'node:assert/strict'
import {execFileSync} from 'node:child_process'
globalThis.location={hash:''}
globalThis.sessionStorage={getItem(){return null}}
const {U}=await import('../ui/common.js')
const {selectionFor,findCommands}=await import('../ui/book.js')
const input=process.argv[2]||'examples/Co110.res'
const invoke=(...args)=>JSON.parse(execFileSync(process.env.ARIADNE_STUDIO_BIN||'ariadne-studio',args,{stdio:['ignore','pipe','pipe'],maxBuffer:50_000_000}))
U.s=invoke('run',input)
U.catalog=invoke('commands','--json')
const select=labels=>{
 U.s.selection=labels.map(label=>U.s.keys.indexOf(label))
 assert.ok(U.s.selection.every(id=>id>=0));U.s.picked=[]
}
for(const q of ['怎么保存测量结果','测量记录','旋转共享 ADP','怎么共用热椭球','键长','热椭球怎么显示','如何约束键长？','精修 刚性键','Uij','简写 占位','中文 坐标','怎么检查无序','xf.au.GetAtomType','bond-','hklappend','mode occu','调整碳颜色','DFIX_12 1.47 0.01 C1 C2','如何限制两个原子的距离','dfxi','关于热椭球','XF.AU.GetAtomLabel(1)','显示 ADP','C1的占位率设为50%','怎么画差值电子密度图','thermal ellipsoid','加氢命令','补水氢','隐藏 Q 峰','删除Q峰','怎么做无序','氢原子怎么加']){
 const js=findCommands(q),rust=invoke('commands',q,'--json')
 assert.ok(js[0]);assert.equal(js[0].commands,rust[0].commands,q)
}
const sets=['CO','C13 C14','C13 C14 C15','C13 C14 C15 C16','C13 C14 C15 C23 C24 C25','C14 H14','H14']
const special={vbur:'CO N11 N12',calcvol:'CO',envi:'CO',coordination:'CO',afix:'C14 H14',delh:'H14',hfix:'C14',hadd:'C14',tls:'C11 C12 C13 C14 C15 C16'}
let failures=[],checked=0
for (const r of U.catalog){
 const key=r.commands.split(' ')[0]
 for(const group of special[key]?[special[key]]:sets){
  select(group.split(' '))
  const bound=selectionFor(r)
  if(!bound)continue
  const q=bound.command
  try{
   const pre=key==='hadd'?'delh >> sel C14 >> ':''
   invoke('run',input,'-c',pre+q,'--json')
   if(key==='dfix'){
     assert.ok(+bound.target>1&&+bound.target<1.6)
     assert.ok(q.endsWith('C13 C14'))
   }
   checked++
  }catch(err){failures.push(q+' → '+(err.stderr?.toString().trim()||err.message))}
  break
 }
}
select(['CO','N21'])
U.s.picked=[{site:U.s.selection[0],primary:true},{site:U.s.selection[1],op:1,shift:[0,1,0]}]
const cv=selectionFor(findCommands('测量记录')[0])
assert.equal(cv.command,'calcvars add - CO N21@2_565')
invoke('run',input,'-c',cv.command,'--json')
assert.deepEqual(failures,[])
assert.ok(checked>50)
console.log(checked,'selection examples and command ranking')
