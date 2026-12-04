// Standalone conditional pair pilot; binary64 diagnostic, not interval certified.
function pilot(){
const add=(a,b)=>a.map((x,i)=>x+b[i]),mul=(a,s)=>a.map(x=>x*s),dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0),norm=a=>Math.sqrt(dot(a,a));
function statsZ(d,r2){
 if(r2<=0)return {log:0,ur:1/d};
 let s=r2/4,t=1,z=1,h=2/d,shift=0;
 for(let k=1;k<20000;k++){let ratio=s/(k*(k-1+d/2));t*=ratio;z+=t;h+=t/(k+d/2);if(z>1e100){z*=1e-100;t*=1e-100;h*=1e-100;shift+=100*Math.log(10)}if(ratio<1&&t<1e-17*z)return {log:Math.log(z)+shift,ur:.5*h/z}}
 throw Error("series limit");
}
function rng(seed){let s=seed>>>0;return ()=>{s^=s<<13;s^=s>>>17;s^=s<<5;return ((s>>>0)+.5)/4294967296}}
function gaussian(U){return Math.sqrt(-2*Math.log(U()))*Math.cos(2*Math.PI*U())}
function unit(n,U){let x=Array.from({length:n},()=>gaussian(U));return mul(x,1/norm(x))}
function basis(a){let e=[a];for(let i=0;i<4&&e.length<4;i++){let v=Array.from({length:4},(_,j)=>j===i?1:0);for(let w of e)v=add(v,mul(w,-dot(v,w)));if(norm(v)>1e-10)e.push(mul(v,1/norm(v)))}return e}
function vmf4(h,U){
 let r=norm(h);if(r===0)return unit(4,U);let e=basis(mul(h,1/r));
 let t;
 if(r<1){while(true){let q=unit(4,U);if(U()<Math.exp(r*(q[0]-1))){t=q[0];break}}}
 else while(true){let y=Array.from({length:3},()=>gaussian(U)**2).reduce((a,b)=>a+b,0)/(2*r);if(y<2&&U()<Math.sqrt(1-y/2)){t=1-y;break}}
 let v=unit(3,U),x=mul(e[0],t),s=Math.sqrt(Math.max(0,1-t*t));for(let j=0;j<3;j++)x=add(x,mul(e[j+1],s*v[j]));return x
}
function setup(beta,A,B){
 let b=norm(B),a0=norm(A),e1=b?mul(B,1/b):a0?mul(A,1/a0):[1,0,0,0],ap=dot(A,e1),res=add(A,mul(e1,-ap)),q=norm(res);
 let e2=q>1e-12?mul(res,1/q):basis(e1)[1];if(q<=1e-12)q=0;
 let es=[e1,e2];for(let i=0;i<4&&es.length<4;i++){let v=Array.from({length:4},(_,j)=>j===i?1:0);for(let w of es)v=add(v,mul(w,-dot(v,w)));if(norm(v)>1e-10)es.push(mul(v,1/norm(v)))}
 const calc=t=>{let v=1-t*t,r2=(b-beta)**2+2*b*beta*(1+t),s2=q*q*v,z4=statsZ(4,r2),z3=statsZ(3,s2);return {log:.5*Math.log(v)+ap*t+z4.log+z3.log,der:-t/v+ap+beta*b*z4.ur-q*q*t*z3.ur,meanX2:q*v*z3.ur,meanXY:z4.ur*(beta+b*t)}};
 const bisect=(l,r,fn)=>{for(let k=0;k<64;k++){let m=(l+r)/2;if(fn(m)>0)l=m;else r=m;}return(l+r)/2};
 let mode=bisect(-1,1,t=>calc(t).der),m=calc(mode).log;
 let left=bisect(-1,mode,t=>m-1-calc(t).log),right=bisect(mode,1,t=>calc(t).log-m+1);
 let dl=mode-left,dr=right-mode,width=dl+dr,tailL=dl/Math.E,tailR=dr/Math.E,env=width+tailL+tailR;
 function sample(U){let count=0,t,logenv;
  while(true){count++;let c=U()*env;if(c<width){t=left+width*U();logenv=0}else if(c<width+tailL){t=left+dl*Math.log(U());logenv=(t-mode)/dl}else{t=right-dr*Math.log(U());logenv=-(t-mode)/dr}
   if(t<=-1||t>=1)continue;
   let a=calc(t).log-m-logenv;if(a>1e-8)throw Error("invalid envelope "+a);
   if(Math.log(U())<=Math.min(0,a))break
  }
  let s=Math.sqrt(1-t*t),k=q*s,U0=U(),v=k===0?2*U0-1:k<300?-1+Math.log1p(U0*Math.expm1(2*k))/k:1+Math.log(U0+(1-U0)*Math.exp(-2*k))/k;
  let ang=2*Math.PI*U(),h=s*Math.sqrt(Math.max(0,1-v*v)),x=add(add(mul(es[0],t),mul(es[1],s*v)),add(mul(es[2],h*Math.cos(ang)),mul(es[3],h*Math.sin(ang))));
  return {x,count};
 }
 function quadrature(n){let total=0,values=[0,0,0,0];for(let j=1;j<n;j++){let theta=Math.PI*j/n,t=Math.cos(theta),d=calc(t),w=(j%2?4:2)*Math.exp(d.log-m)*Math.sin(theta);total+=w;[t,t*t,d.meanX2,d.meanXY].forEach((v,i)=>values[i]+=w*v)}return values.map(v=>v/total)}
 return {sample,quadrature,e1,e2,mode,left,right,beta,A,B};
}
let cases=[
[0,[0,0,0,0],[0,0,0,0]],[0,[2,1,0,0],[1,0,0,0]],
[2.299188,[0,0,0,0],[0,0,0,0]],[2.299188,[9.196752,0,0,0],[9.196752,0,0,0]],
[2.299188,[-11.49594,0,0,0],[2.299188,0,0,0]],[4,[0,20,0,0],[20,0,0,0]],
[8,[-40,0,0,0],[8,0,0,0]],[8,[-24,12,0,0],[16,0,0,0]],
[16,[0,0,0,0],[0,0,0,0]],[16,[16,16,0,0],[0,0,0,0]],
[64,[-320,0,0,0],[64,0,0,0]],[64,[0,192,0,0],[320,0,0,0]]];
const n=4096,results=[];
for(let j=0;j<cases.length;j++){let [b,A,B]=cases[j],s=setup(b,A,B),U=rng(121100+j),sum=[0,0,0,0],sum2=[0,0,0,0],proposals=0,normerr=0;
 let q1=s.quadrature(2048),q2=s.quadrature(4096);
 for(let i=0;i<n;i++){let {x,count}=s.sample(U),y=vmf4(add(B,mul(x,b)),U),t=dot(x,s.e1),v=[t,t*t,dot(x,s.e2),dot(x,y)];v.forEach((v,k)=>{sum[k]+=v;sum2[k]+=v*v});proposals+=count;normerr=Math.max(normerr,Math.abs(dot(x,x)-1),Math.abs(dot(y,y)-1))}
 let mean=sum.map(v=>v/n),se=sum2.map((v,k)=>Math.sqrt(Math.max(0,(v/n-mean[k]**2)/(n-1))));
 let z=mean.map((v,k)=>(v-q2[k])/se[k]);
 results.push({beta:b,A,B,n,proposals,proposals_per_draw:proposals/n,quadrature:q2,quadrature_mesh_max_difference:Math.max(...q1.map((v,k)=>Math.abs(v-q2[k]))),sample_mean:mean,sample_se:se,standardized_difference:z,max_norm_error:normerr});
}
return {cases:results.length,total_independent_pair_draws:n*results.length,mean_proposals:results.reduce((a,x)=>a+x.proposals_per_draw,0)/results.length,max_proposals_per_draw_case:Math.max(...results.map(x=>x.proposals_per_draw)),max_abs_standardized_difference:Math.max(...results.flatMap(x=>x.standardized_difference.map(Math.abs))),max_quadrature_mesh_difference:Math.max(...results.map(x=>x.quadrature_mesh_max_difference)),scope:"Numerical diagnostic of standalone two-slice SU(2) conditional pairs, deterministic seeded binary64, independent rejection draws within each fixed field case in ideal arithmetic. Not actual 4D Wilson equilibrium or propagated-state data, not rigorous quadrature/roundoff/statistical certification.",results};
}
console.log(JSON.stringify(pilot(),null,2));
