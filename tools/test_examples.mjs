// Check examples against the actual label and bond tables of supplied models.
import {example} from '../ui/examples.js';
import {execFileSync} from 'node:child_process';
import assert from 'node:assert/strict';
const read=(...args)=>JSON.parse(execFileSync(process.env.ARIADNE_STUDIO_BIN||'ariadne-studio',args,{maxBuffer:45_000_000}));
const rows=read('commands','--json');
const list=['dfix','sadi','simu','rigu','flat','fix','free','adpinfo','info','dist','angle','torsion','editatom','mpln','line','measure','centroid','contact','envi','coordination','delu','dang','fvar','exyz','eadp','part','isot','setval'];
for(const file of process.argv.slice(2)){
 const state=read('run',file);
 let tested=0;
 for(const name of list){
    const row=rows.find(r=>r.commands.split(' ')[0]===name);
    const bound=example(row,state);
    if(bound.unbound)continue;
    for(const q of [bound.text,bound.alternate].filter(Boolean)){
      // Evaluate in an isolated CLI session so each command starts with the
      // original model, even if the previous example changed an occupancy.
      try{read('run',file,'-c',q,'--json');tested++}
      catch(err){throw new Error(file+' → '+q+' '+err.message)}
    }
 }
 const molecule=structuredClone(state);
 for(const [i,a]of molecule.atoms.entries())molecule.keys[i]=a.el+'X'+i;
 for(const r of rows.filter(r=>list.includes(r.commands.split(' ')[0]))){
    const e=example(r,molecule);
    if(!e.unbound)assert.doesNotMatch(e.text+' '+(e.alternate||''),/\b(?:CO|Co|C1[1-6]|N21)\b/);
 }
 console.log(state.file,tested+' numerical and natural-language examples');
}
