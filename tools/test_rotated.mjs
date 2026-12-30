// Compare the preview used by the desktop and browser with the Rust tensor
// exported from primary sites. This also checks the passive single-axis sign.
import assert from 'node:assert/strict'
import {execFileSync} from 'node:child_process'
globalThis.location={hash:''}
globalThis.sessionStorage={getItem(){return null}}
const {rotatedTensor}=await import('../ui/rotated.js')
let n=0,error=0
for(const first of [
  'radp F11 F12 @size 1.125 @xyz 20 40 -35 @s',
  'radp F11 F12',
  'radp F11 F12 @xyz 30 -90 21 @fixed',
  'radp F11 F12 @static 1 -2 3 @angles -70',
  'radp F21 F22 F23 @angles 240 120 @vary 1 0',
  'radp C13 C14 C15 C16'
]){
 for(const change of ['', ' >> inv >> reindex 0 1 0 1 0 0 0 0 1']){
   const state=JSON.parse(execFileSync(process.env.ARIADNE_STUDIO_BIN||'ariadne-studio',['run',process.argv[2]||'examples/Co110.res','-c',first+change,'-c','xf.rm.GetCR()','--json'],{maxBuffer:5_000_000,encoding:'utf8'}).trim().split('\n').at(-1))
   assert.ok(state.payload?.length)
   for(const r of state.payload){
     const u=rotatedTensor(r.u_source,r.xyz||[r.angle],r.scale??1,r.axis)
     const site={u:r.u_target}
     for(let j=0;j<6;j++){
       const err=Math.abs(site.u[j]-u[j])
       assert.ok(err<1e-10,first+change+' '+r.target+' ΔU '+err)
       error=Math.max(error,err)
     }
     n++
   }
 }
}
console.log(n,'targets, max ΔU (Å²)',error)
