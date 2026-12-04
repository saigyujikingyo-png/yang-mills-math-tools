// Node >=18, binary64 diagnostic of fixed signals.
function pilot(){
 const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0),norm=a=>Math.sqrt(dot(a,a)),scale=(a,t)=>a.map(x=>x*t),mul=(a,b)=>[a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3],a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1],a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0]];
 function rng(seed){let s=seed>>>0;return()=>{s^=s<<13;s^=s>>>17;s^=s<<5;return((s>>>0)+.5)/4294967296}}
 const gauss=R=>Math.sqrt(-2*Math.log(R()))*Math.cos(2*Math.PI*R()),u=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>i===j?1:0));
 function det(A){return A[0][0]*(A[1][1]*A[2][2]-A[1][2]**2)-A[0][1]*(A[0][1]*A[2][2]-A[1][2]*A[0][2])+A[0][2]*(A[0][1]*A[1][2]-A[1][1]*A[0][2])}
 function minEigen(A){let m=(A[0][0]+A[1][1]+A[2][2])/3,p=Math.sqrt(((A[0][0]-m)**2+(A[1][1]-m)**2+(A[2][2]-m)**2+2*(A[0][1]**2+A[0][2]**2+A[1][2]**2))/6);if(!p)return m;let B=A.map((r,i)=>r.map((x,j)=>(x-(i===j?m:0))/p)),theta=Math.acos(Math.max(-1,Math.min(1,det(B)/2)))/3;return m+2*p*Math.cos(theta+2*Math.PI/3)}
 const cases=[["zero",Array.from({length:12},()=>[0,0,0,0])],["flat",Array.from({length:12},()=>scale(u[0],2))],["noncommuting",Array.from({length:12},(_,i)=>scale(u[i%4===0?1+Math.floor(i/4):0],2))],["mixed",Array.from({length:12},(_,i)=>scale(u[(i*i+3*i)%4],(i%5)/2))]];
 let rows=[],N=4096;
 for(let ci=0;ci<cases.length;ci++)for(let ti=0;ti<4;ti++){
   let t=[.01,1,8,64][ti],R=rng(20301204+100*ci+ti),values=[];
   for(let k=0;k<N;k++){let z=cases[ci][1].map(s=>s.map(x=>Math.sqrt(t)*x+gauss(R))),bs=[];
    // z is standardized by sqrt(t), hence alpha here is alpha_v(original)/t.
    for(let i=0;i<3;i++){let es=z.slice(4*i,4*i+4),rs=es.map(norm),U=es.map((x,j)=>scale(x,1/rs[j])).reduce(mul);bs.push(scale(U.slice(1),Math.min(...rs)))}
    let A=Array.from({length:3},(_,i)=>Array.from({length:3},(_,j)=>bs.reduce((s,b)=>s+(i===j?dot(b,b):0)-b[i]*b[j],0))),alpha=minEigen(A);if(!(alpha>0))throw Error("nonpositive alpha");values.push(alpha);
   }
   values.sort((a,b)=>a-b);let inv=values.map(x=>1/x);rows.push({signal:cases[ci][0],t,N,alpha_over_t_median:values[N/2],alpha_over_t_q01:values[Math.floor(.01*N)],mean_t_over_alpha:inv.reduce((a,b)=>a+b,0)/N,max_t_over_alpha:Math.max(...inv),fraction_alpha_over_t_below_0_1:values.filter(x=>x<.1).length/N});
 }
 return {rows,total_draws:rows.length*N,scope:"Fixed hidden-signal Gaussian observation diagnostics for a single 3-loop geometry; not Wilson equilibrium, not actual posterior w, no confidence or rigorous floating-point certificate. Analytic uniform bound not inferred from these samples."};
}
console.log(JSON.stringify(pilot(),null,2));
