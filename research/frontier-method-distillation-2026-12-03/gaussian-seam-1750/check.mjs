// Exact finite controls; Node >=18.
function run(){
 function gcd(a,b){if(a<0n)a=-a;while(b)[a,b]=[b,a%b];return a}
 class Q{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(d===0n)throw Error("zero denominator");if(d<0n){n=-n;d=-d}let g=gcd(n,d);this.n=n/g;this.d=d/g}a(b){return new Q(this.n*b.d+b.n*this.d,this.d*b.d)}s(b){return new Q(this.n*b.d-b.n*this.d,this.d*b.d)}m(b){return new Q(this.n*b.n,this.d*b.d)}v(b){return new Q(this.n*b.d,this.d*b.n)}p(k){return new Q(this.n**BigInt(k),this.d**BigInt(k))}le(b){return this.n*b.d<=b.n*this.d}eq(b){return this.n===b.n&&this.d===b.d}}
 const Z=new Q(0),O=new Q(1),q=n=>new Q(n),sum=a=>a.reduce((s,x)=>s.a(x),Z),counts={quaternion_split:0,gaussian_price:0,bridge_covariance:0,dual_trace:0,conditional_variance:0,collective_split:0,plaquette_ANOVA:0};function ok(k,b){if(!b)throw Error(k+" failed at "+counts[k]);counts[k]++}
 const add=(a,b)=>a.map((x,i)=>x+b[i]),dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0),bar=a=>[a[0],-a[1],-a[2],-a[3]],mul=(a,b)=>[a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3],a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1],a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0]],eqv=(a,b)=>a.every((v,i)=>v===b[i]);
 const units=Array.from({length:8},(_,i)=>Array.from({length:4},(_,j)=>j===i%4?(i<4?1:-1):0));
 for(let u of units)for(let v of units)for(let h of units){let T=mul(h,bar(v)),r=units[(units.indexOf(u)+units.indexOf(v)+units.indexOf(h))%8];ok("quaternion_split",dot(h,mul(u,v))===dot(u,T));ok("quaternion_split",dot(r,T)===dot(bar(mul(bar(h),r)),v));ok("quaternion_split",dot(add(u,T),add(u,T))===2+2*dot(u,T));ok("quaternion_split",eqv(bar(mul(u,v)),mul(bar(v),bar(u))))}
 for(let i=1;i<=64;i++){let beta=new Q(i,4).a(O),alpha=q(37).m(beta),price=O.v(O.a(alpha.v(q(4)).m(O.a(q(14).m(alpha)))));ok("gaussian_price",O.v(q(4802).m(beta.p(2))).le(price));}
 ok("gaussian_price",O.v(q(5000)).le(O.v(q(4802)).s(q(76).m(new Q(2,5).p(18)))));
 // Deterministic bridge covariance reconstruction for several precision schedules.
 for(let seed=1;seed<=32;seed++){let times=[0];for(let i=0;i<5;i++)times.push(times.at(-1)+1+(seed*(i+3))%13);let T=q(times.at(-1)+3);
   for(let i=0;i<times.length;i++)for(let j=0;j<times.length;j++){let t=q(times[i]),s=q(times[j]),bridge=q(Math.min(times[i],times[j])).s(t.m(s).v(T));ok("bridge_covariance",bridge.a(t.m(s).v(T)).eq(q(Math.min(times[i],times[j]))));ok("bridge_covariance",t.v(T).m(T).eq(t))}
 }
 const mm=(A,B)=>A.map(r=>B[0].map((_,j)=>sum(r.map((v,k)=>v.m(B[k][j]))))),eye=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?O:Z)),tr=A=>sum(A.map((r,i)=>r[i]));
 const psd2=A=>Z.le(A[0][0])&&Z.le(A[1][1])&&A[0][1].eq(A[1][0])&&A[0][1].p(2).le(A[0][0].m(A[1][1]));
 for(let seed=1;seed<=48;seed++){
   let n=2+seed%4,m=2+(seed*3)%5,j=Array.from({length:n},(_,i)=>Array.from({length:m},(_,k)=>q(1+(i*seed+k*k+3*i*k+seed)%17))),total=sum(j.flat());j=j.map(r=>r.map(x=>x.v(total)));let px=j.map(sum),pz=j[0].map((_,k)=>sum(j.map(r=>r[k])));
   let P=px.map((p,i)=>px.map((_,k)=>sum(j[i].map((v,l)=>v.m(j[k][l]).v(p.m(pz[l])))))),Ph=pz.map((p,i)=>pz.map((_,k)=>sum(px.map((v,l)=>j[l][i].m(j[l][k]).v(p.m(v))))));let a=eye(n),b=eye(m);
   for(let r=1;r<=6;r++){a=mm(a,P);b=mm(b,Ph);ok("dual_trace",tr(a).eq(tr(b)))}
   let W=px.map((_,i)=>[q((seed*i+3)%9-4),q((i*i+seed)%11-5)]),G=W[0].map((_,u)=>W[0].map((_,v)=>sum(px.map((p,i)=>p.m(W[i][u]).m(W[i][v])))));
   let M=pz.map((p,k)=>[0,1].map(u=>sum(px.map((_,i)=>j[i][k].m(W[i][u]))).v(p)));
   let D=G.map((r,u)=>r.map((x,v)=>x.s(sum(pz.map((p,k)=>p.m(M[k][u]).m(M[k][v]))))));
   let PW=mm(P,W);let exact=G.map((r,u)=>r.map((x,v)=>x.s(sum(px.map((p,i)=>p.m(W[i][u]).m(PW[i][v]))))));
   ok("conditional_variance",D.every((r,i)=>r.every((v,j)=>v.eq(exact[i][j]))));ok("conditional_variance",psd2(D));
 }
 // Original conditional-product toy: Z fixed, F has three alternatives,
 // X,Y independent given F; two physical source columns depend only on X.
 let states=Array.from({length:4},(_,i)=>[new Q(i&1?1:-1,2),new Q(i&2?1:-1,2)]);
 for(let seed=1;seed<=96;seed++){
   let pf=[q(1+seed%7),q(2+(seed*3)%11),q(1+(seed*5)%13)];let t=sum(pf);pf=pf.map(x=>x.v(t));
   const normalize=a=>{let s=sum(a);return a.map(x=>x.v(s))};
   let laws=pf.map((_,i)=>[0,1].map(j=>[0,1].map(k=>normalize([q(1+(seed*(j+1)+i*3+k*2)%13),q(1+(seed*(k+2)+i*7+j)%11)]))));
   let W=states.map((_,i)=>[q((i*seed+3)%11-5),q((i*i+seed)%9-4)]),rows=[],cm=[],lm=[],vm=[];
   for(let f=0;f<3;f++){
    let r=states.map((_,i)=>laws[f][0][0][i&1].m(laws[f][0][1][(i>>1)&1])),s=states.map((_,i)=>laws[f][1][0][i&1].m(laws[f][1][1][(i>>1)&1]));
    let ew=[0,1].map(u=>sum(r.map((p,i)=>p.m(W[i][u])))),ex=[0,1].map(k=>sum(r.map((p,i)=>p.m(states[i][k])))),ey=[0,1].map(k=>sum(s.map((p,i)=>p.m(states[i][k])))),m=ex.map((v,i)=>v.a(ey[i]));
    let V=[0,1].map(u=>[0,1].map(v=>sum(r.map((p,i)=>p.m(W[i][u].s(ew[u])).m(W[i][v].s(ew[v]))))));
    let C=[0,1].map(u=>[0,1].map(k=>sum(r.map((p,i)=>p.m(W[i][u].s(ew[u])).m(states[i][k].s(ex[k]))))));
    let G=C.map((r,u)=>C.map(s=>sum(r.map((x,k)=>x.m(s[k])))));ok("collective_split",psd2(V.map((r,i)=>r.map((x,j)=>x.v(q(4)).s(G[i][j])))));
    rows.push({r,s,ew,ex,ey,m,V,C});
   }
   let ew=[0,1].map(u=>sum(rows.map((r,i)=>pf[i].m(r.ew[u])))),em=[0,1].map(k=>sum(rows.map((r,i)=>pf[i].m(r.m[k]))));
   let Vloc=[0,1].map(u=>[0,1].map(v=>sum(rows.map((r,i)=>pf[i].m(r.V[u][v]))))),Vcol=[0,1].map(u=>[0,1].map(v=>sum(rows.map((r,i)=>pf[i].m(r.ew[u].s(ew[u])).m(r.ew[v].s(ew[v]))))));
   let covLocal=[0,1].map(u=>[0,1].map(k=>sum(rows.map((r,i)=>pf[i].m(r.C[u][k]))))),covCol=[0,1].map(u=>[0,1].map(k=>sum(rows.map((r,i)=>pf[i].m(r.ew[u].s(ew[u])).m(r.m[k].s(em[k]))))));
   let CovM=[0,1].map(u=>[0,1].map(v=>sum(rows.map((r,i)=>pf[i].m(r.m[u].s(em[u])).m(r.m[v].s(em[v]))))));
   let C=covLocal.map((r,i)=>r.map((v,j)=>v.a(covCol[i][j]))),V=Vloc.map((r,i)=>r.map((v,j)=>v.a(Vcol[i][j]))),K=tr(CovM),rate=C.map(r=>C.map(s=>sum(r.map((v,k)=>v.m(s[k])))));
   let trueC=[0,1].map(u=>[0,1].map(k=>sum(rows.flatMap((r,f)=>states.flatMap((x,i)=>states.map((y,j)=>pf[f].m(r.r[i]).m(r.s[j]).m(W[i][u].s(ew[u])).m(x[k].a(y[k]).s(em[k]))))))));
   ok("collective_split",trueC.every((r,i)=>r.every((v,j)=>v.eq(C[i][j]))));ok("collective_split",psd2(V.map((r,i)=>r.map((x,j)=>x.m(new Q(1,4).a(K)).s(rate[i][j])))));
 }
 // Exact independent finite quaternion laws; two plaquettes intersect in one edge.
 function B(v){return mul(mul(mul(v[0],v[1]),bar(v[2])),bar(v[3]))[0]}
 for(let seed=1;seed<=12;seed++){
   let ws=Array.from({length:7},(_,i)=>Array.from({length:4},(_,j)=>BigInt(1+(seed*(j+1)+i*j+i*i)%7))),norms=ws.map(r=>r.reduce((a,b)=>a+b,0n)),den=norms.reduce((a,b)=>a*b,1n),F=[0n,0n,0n],F2=[0n,0n,0n],cond=Array.from({length:3},()=>Array.from({length:7},()=>Array(4).fill(0n)));
   for(let state=0;state<4**7;state++){let ix=Array.from({length:7},(_,i)=>(state>>(2*i))&3),x=ix.map(i=>units[i]),v1=B([x[0],x[1],x[2],x[3]]),v2=B([x[0],x[4],x[5],x[6]]),fs=[BigInt(v1),BigInt(v2),BigInt(2*v1-3*v2)],p=ix.reduce((s,v,i)=>s*ws[i][v],1n);
     for(let k=0;k<3;k++){F[k]+=p*fs[k];F2[k]+=p*fs[k]*fs[k];for(let e=0;e<7;e++)cond[k][e][ix[e]]+=p*fs[k]}
   }
   let varr=F.map((m,k)=>new Q(F2[k],den).s(new Q(m,den).p(2))),first=cond.map((cs,k)=>cs.map((r,e)=>sum(r.map((v,i)=>new Q(ws[e][i],norms[e]).m(new Q(v*norms[e],den*ws[e][i]).p(2)))).s(new Q(F[k],den).p(2))));
   let expected=sum(first[2]).a(q(4).m(varr[0].s(sum(first[0])))).a(q(9).m(varr[1].s(sum(first[1]))));
   ok("plaquette_ANOVA",expected.eq(varr[2]));for(let k=0;k<3;k++)ok("plaquette_ANOVA",sum(first[k]).le(varr[k]));
 }
 return {counts,total:Object.values(counts).reduce((s,x)=>s+x,0),failures:0,scope:"Exact finite rational quaternion algebra, Gaussian bridge mean/covariance, price arithmetic, finite bipartite trace/conditional Gram, posterior product covariance split and overlapping plaquette ANOVA. Not stochastic localization analytic proof replay or Wilson continuum certification."};
}
console.log(JSON.stringify(run(),null,2));
