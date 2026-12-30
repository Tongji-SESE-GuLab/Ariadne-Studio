// Bind the built-in Co110 examples to real ASU sites. This changes example
// labels only. Numeric targets stay visible for review in the command line.
const safe=/^[A-Za-z][A-Za-z0-9_.:'\-]*$/;
const site=/\b(?:CO|C1[1-6]|C2[1-6]|N[12][12]|F[12][1-3]|H14)\b/g;
const specific=new Set(['xf.au.setatomlabel','ostr.like','macro','olex2c','tolman']);
const tensors=new Set(['setval','isor','delu','rigu','radp']);
const nonmetal=k=>!['D','H','Q'].includes(k);
const cache=new WeakMap();
function sites(s){
 const real=s.atoms.map((a,i)=>i).filter(i=>nonmetal(s.atoms[i].el)&&safe.test(s.keys[i]));
 const get=i=>s.atoms[i].el;
 const elem=e=>real.filter(i=>get(i)===e);
 const actual=new Map(s.keys.map((k,i)=>[k.toUpperCase(),i]));
 const adjacency=new Map(real.map(i=>[i,[]]));
 for(const edge of s.scene?.bonds||[]){
    const a=s.scene.atoms[edge.a],b=s.scene.atoms[edge.b];
    if(!a?.primary||!b?.primary||a.site===b.site)continue;
    if(safe.test(s.keys[b.site]))adjacency.get(a.site)?.push(b.site);
    if(safe.test(s.keys[a.site]))adjacency.get(b.site)?.push(a.site)
 }
 const bonded=i=>(adjacency.get(i)||[]).filter(j=>nonmetal(get(j)));
 const metals=real.filter(i=>s.elements[get(i)]?.metal).sort((a,b)=>bonded(b).length-bonded(a).length);
 const carbons=elem('C');
 const center=metals[0]??carbons.find(i=>bonded(i).length)??real.find(i=>bonded(i).length)??real[0];
 const rings=[];
 // Prefer bonded paths for distance, angle and torsion examples.
 function extend(path,carbonOnly){
   if(path.length>rings.length)rings.splice(0,rings.length,...path);
   if(path.length===6)return true;
   for(const j of bonded(path.at(-1)).slice(0,8)){
     if(!path.includes(j)&&(!carbonOnly||get(j)==='C')&&extend([...path,j],carbonOnly))return true
   }
   return false
 }
 for(const i of carbons.slice(0,90))if(extend([i],true))break;
 if(rings.length<3)for(const i of real.slice(0,24))if(extend([i],false))break;
 const ch=carbons.find(i=>adjacency.get(i).some(j=>['H','D'].includes(get(j))));
 const h=ch==null?null:adjacency.get(ch).find(j=>['H','D'].includes(get(j)));
 return {real,actual,elem,get,bonded,center,metals,carbons,rings,ch,h}
}
export function example(r,s){
 const k=r.commands.split(' ')[0],original={text:r.usage,alternate:r.alternate};
 const tokens=[...new Set(r.usage.match(site))];
 if(!s||!tokens.length||specific.has(k))return original;
 if(!cache.has(s))cache.set(s,sites(s));
 const {real,actual,elem,get,bonded,center,metals,carbons,rings,ch,h}=cache.get(s);
 const matches=t=>{
    const i=actual.get(t),a=s.atoms[i];
    return a&&a.el.toUpperCase()===t.replace(/\d+$/,'')&&(!tensors.has(k)||a.aniso)
 };
 // A coincidentally matching label in a second project can have an
 // isotropic U or even a different element. Validate before reusing it.
 if(tokens.every(matches)&&!['afix','hfix'].includes(k))return original;
 const unbound={...original,unbound:true};
 if(!real.length)return unbound;
 if(['vbur','calcvol','setcharge'].includes(k)&&!metals.length)return unbound;
 if(['afix','hfix','xf.rm.newafixgroup'].includes(k)&&ch==null)return unbound;
 const names=new Map(),used=new Set();
 const assign=(token,i)=>{
   if(i==null||used.has(i)||!safe.test(s.keys[i]))return false;
   names.set(token,s.keys[i]);used.add(i);return true
 };
 if(tokens.includes('CO'))assign('CO',center);
 if(tokens.includes('H14')||k==='hfix'){assign('C14',ch);assign('H14',h)}
 const chain=tokens.filter(t=>/^C\d/.test(t)&&!names.has(t));
 if(k==='dang'&&chain.length===2&&rings.length>=3){
   assign(chain[0],rings[0]);assign(chain[1],rings[2])
 }
 const near=bonded(center);
 for(const t of tokens){
   if(names.has(t))continue;
   let pool;
   if(t.startsWith('N'))pool=near;
   else if(t.startsWith('F'))pool=[...elem('F'),...carbons,...real].filter(i=>s.atoms[i].aniso);
   else if(t.startsWith('C'))pool=[...rings,...carbons,...real];
   else return unbound;
   if(tensors.has(k))pool=pool.filter(i=>s.atoms[i].aniso);
   if(!pool.some(i=>assign(t,i)))return unbound
 }
 // The translated command uses "Co" in the two natural-language examples.
 const replace=text=>text?.replace(/\b(?:Co|CO|C1[1-6]|C2[1-6]|N[12][12]|F[12][1-3]|H14)\b/g,t=>names.get(t.toUpperCase())||t);
 const alternate=replace(r.alternate);
 const short=alternate&&[...names.values()].every(t=>/^[A-Za-z][A-Za-z0-9_]*$/.test(t));
 return {text:replace(r.usage),alternate:short?alternate:'',bound:true}
}
