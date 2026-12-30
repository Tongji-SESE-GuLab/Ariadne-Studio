import {clip} from './geometry.js';

// Prioritise measurements, then selected sites, then front-facing labels.
// Store nearby geometry in screen buckets to keep rotation interactive.
export function placeLabels(view,c,labels,font,occupied=[]){
 const W=view.w,H=view.h;
 const blocks=new Map();
 const keys=(x,y,w,h,fn)=>{
    for(let i=Math.floor((x-w)/48);i<=Math.floor((x+w)/48);i++){
      for(let j=Math.floor((y-h)/48);j<=Math.floor((y+h)/48);j++)fn(i*100000+j)
    }
 };
 const index=item=>{
    const {x,y,w,h}=item;
    keys(x,y,Math.min(W,w),Math.min(H,h),i=>{
      if(!blocks.has(i))blocks.set(i,[]);
      blocks.get(i).push(item)
    })
 };
 const near=(x,y,w,h)=>{
    const res=new Set();
    keys(x,y,w,h,i=>{const a=blocks.get(i);if(a)for(const b of a)res.add(b)});
    return [...res]
 };
 const sites=labels.slice(0,3000).map(l=>({...l,...view.project(l.pos)})).filter(p=>p.z>=-1&&p.z<=1&&p.x>=0&&p.x<=W&&p.y>=0&&p.y<=H);
 const rank=p=>p.kind==='info'?0:p.kind==='selected'?1:2;
 sites.sort((a,b)=>rank(a)-rank(b)||a.z-b.z);
 if(!sites.length)return [];
 for(const a of occupied)index({...a,w:a.w/2,h:a.h/2,hard:true});
 if(view.channel!=='reciprocal'&&view.atoms.length<4000){
   for(const a of view.atoms){
     const {x,y,f}=view.project(a.pos),r=clip(a.radius*f+2,3,90);
     if(x>=-r&&x<W+r&&y>=-r&&y<H+r)index({x,y,w:r,h:r,r})
   }
   if(view.atoms.length<600)for(const a of view.bonds){
     const p=view.project(a.a),q=view.project(a.b),r=clip(p.f*a.radius+.5,1,5);
     const n=clip(Math.floor(Math.hypot(q.x-p.x,q.y-p.y)/5),1,32);
     for(let m=0;m<n;m++)index({x:p.x+(q.x-p.x)*m/n,y:p.y+(q.y-p.y)*m/n,w:r,h:r,r,bond:true})
   }
 }
 const result=[];
 for(const item of sites){
   const w=c.measureText(item.text).width/2+(item.kind?6:3),h=(font+7)/2,r=clip(item.radius*item.f,0,Math.max(W,H));
   const others=near(item.x,item.y,Math.min(300,r+2*w+40),Math.min(300,r+2*h+40));
   let best={cost:Infinity};
   function tryAt(dx,dy,penalty){
      const x=clip(item.x+dx,w+1,W-w-1),y=clip(item.y+dy,h+1,H-h-1);
      let cost=penalty+Math.abs(x-(item.x+dx))+Math.abs(y-(item.y+dy));
      for(const b of others){
        const xgap=Math.abs(b.x-x)-w,ygap=Math.abs(b.y-y)-h;
        if(xgap>b.w+2||ygap>b.h+2)continue;
        if(b.hard)cost+=400+Math.min(b.w-xgap+2,b.h-ygap+2)*15;
        else{
          const distance=Math.sqrt(Math.max(0,xgap)**2+Math.max(0,ygap)**2);
          if(distance<b.r)cost+=b.bond?2.7:12+(b.r-distance)*2.5
        }
        if(cost>=best.cost)return
      }
      if(cost<best.cost)best={x,y,cost}
   }
   const dirs=[[1,-1],[-1,-1],[1,1],[-1,1],[0,-1],[0,1],[1,0],[-1,0]];
   if(item.kind==='info')tryAt(0,0,0);
   for(const stretch of [0,10,21,33]){
     if(best.cost<1+stretch*.25)break;
     for(const [dx,dy]of dirs){
       const diagonal=dx&&dy;
       const offset=(r+stretch+(item.kind==='selected'?7:3))*(diagonal?.71:1);
       tryAt(dx*(offset+w),dy*(offset+h),stretch*.47+(!diagonal?.3:0))
     }
     if(sites.length>160)break;
   }
   if(best.cost>380&&!item.kind)continue;
   const {x,y}=best;
   index({x,y,w,h,hard:true});
   const deltaX=x-item.x,deltaY=y-item.y,length=Math.hypot(deltaX,deltaY);
   const leader=length-r>Math.hypot(w,h)+11||item.kind==='info'&&length;
   const closest={x:clip(item.x,x-w,x+w),y:clip(item.y,y-h,y+h)};
   result.push({item,x,y,w:w*2,h:h*2,leader:leader?[{x:item.x+deltaX*r/length,y:item.y+deltaY*r/length},closest]:null})
 }
 return result
}
