// Node >=18; exact arithmetic; no external dependencies.
function run(){
function gcd(a,b){a=a<0n?-a:a;while(b)[a,b]=[b,a%b];return a}
class Q{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero divisor");if(d<0n){n=-n;d=-d}let g=gcd(n,d);this.n=n/g;this.d=d/g}a(x){return new Q(this.n*x.d+x.n*this.d,this.d*x.d)}s(x){return new Q(this.n*x.d-x.n*this.d,this.d*x.d)}m(x){return new Q(this.n*x.n,this.d*x.d)}v(x){return new Q(this.n*x.d,this.d*x.n)}p(k){return k<0?new Q(this.d**BigInt(-k),this.n**BigInt(-k)):new Q(this.n**BigInt(k),this.d**BigInt(k))}neg(){return new Q(-this.n,this.d)}abs(){return this.n<0n?this.neg():this}le(x){return this.n*x.d<=x.n*this.d}eq(x){return this.n===x.n&&this.d===x.d}}
const O=new Q(1),Z=new Q(0),q=n=>new Q(n),sum=a=>a.reduce((s,x)=>s.a(x),Z),bit=(x,i)=>(x>>i)&1;
let counts={one_arm:0,coarse_amplification:0,collective_rotation:0,fisher_and_sobolev:0,negative_controls:0};
function ok(k,b){if(!b)throw Error("failed "+k+" "+counts[k]);counts[k]++}
function psd(A){let a=A.map(r=>r.slice());for(let i=0;i<a.length;i++){let p=a[i][i];if(p.n<0n)return false;if(p.n===0n){for(let j=i+1;j<a.length;j++)if(a[i][j].n!==0n)return false;continue}for(let j=i+1;j<a.length;j++)for(let k=j;k<a.length;k++){let t=a[j][k].s(a[i][j].m(a[i][k]).v(p));a[j][k]=t;a[k][j]=t}}return true}
const kfun=(r,t)=>r.m(t).v(O.a(r.s(O).m(t)));
for(let n of [1,2,3])for(let seed=0;seed<24;seed++){
 let N=2**n, t=new Q(5+seed%12,4),phi=Array.from({length:N},(_,i)=>q(1+(seed*3+i*5+i*i)%11));
 let raw=phi.map((a,i)=>phi.map((b,j)=>{let s=0;for(let e=0;e<n;e++)s+=bit(i,e)===bit(j,e)?1:-1;return a.m(b).m(t.p(s))})),total=sum(raw.flat()),R=raw.map(row=>row.map(x=>x.v(total))),pi=R.map(sum),H=R.map(row=>row.map((v,j)=>v));
 let D=pi.map((p,i)=>pi.map((_,j)=>(i===j?p:Z).s(sum(R[i].map((v,k)=>v.m(R[j][k]).v(pi[k]))))));
 ok("one_arm",psd(D));
 const c=q(4).m(t.p(2)).v(O.a(t.p(2)).p(2));
 for(let e=0;e<n;e++){
  let B=pi.map((p,i)=>pi.map((v,j)=>(i===j?p:Z).s((i&~(1<<e))===(j&~(1<<e))?p.m(v).v(pi[i].a(pi[i^(1<<e)])):Z)));
  ok("one_arm",psd(D.map((r,i)=>r.map((v,j)=>v.s(c.m(B[i][j]))))));
  // conditional kernel pair lower for the only two endpoints in the fibre.
  for(let i=0;i<N;i++)if(!bit(i,e)){let j=i^(1<<e),mg=pi[i].a(pi[j]);
    let kappa=sum(R[i].map((v,k)=>v.m(R[j][k]).m(mg).v(pi[i].m(pi[j]).m(v.a(R[j][k])))));
    ok("one_arm",c.le(kappa));
  }
 }
 // Exact binary uniform equality.
 let lam=t.p(2).s(O).v(t.p(2).a(O));ok("one_arm",O.s(lam.p(2)).eq(c));
 // Collective shifts: permutation x+ and x− are inverse cyclic shifts. General rational law.
 for(let step=1;step<N;step++){
  const plus=i=>(i+step)%N,minus=i=>(i+N-step)%N;
  // choose a rigorous (conservative) lower sqrt-density ratio η.
  let eta=O;for(let i=0;i<N;i++)for(let j=0;j<N;j++){let a=R[plus(i)][j].m(R[minus(i)][j]).v(R[i][j].p(2));if(a.le(eta))eta=a}
  // η ≤1 and η ≤ sqrt(a) by construction.
  let J=Array.from({length:N},()=>Array.from({length:N},()=>Z));
  let w=Array.from({length:N},(_,i)=>q((i*seed+3*i*i+2)%13-6));
  let L1=Z,Dw=Z;for(let i=0;i<N;i++)for(let j=0;j<N;j++)Dw=Dw.a(w[i].m(D[i][j]).m(w[j]));
  for(let i=0;i<N;i++)for(let j=0;j<N;j++){
    let p=plus(i),m=minus(i),a=R[p][j],b=R[m][j],h=q(2).m(a).m(b).v(a.a(b)).v(q(4));
    J[p][p]=J[p][p].a(h);J[m][m]=J[m][m].a(h);J[p][m]=J[p][m].s(h);J[m][p]=J[m][p].s(h);
    ok("collective_rotation",eta.p(2).m(R[i][j].p(2)).le(a.m(b)));
    L1=L1.a(R[i][j].m(w[p].s(w[m]).abs()));
  }
  ok("collective_rotation",psd(J));ok("collective_rotation",psd(D.map((r,i)=>r.map((v,j)=>v.s(J[i][j])))));
  ok("collective_rotation",L1.p(2).le(q(4).m(Dw).v(eta.p(2))));
  for(let C of [new Q(5,4),q(2),q(4),q(8)]){let bad=Z,goodvar=Z;
   for(let i=0;i<N;i++)for(let j=0;j<N;j++){let p=plus(i),m=minus(i),a=R[p][j],b=R[m][j],cosh2=a.a(b).p(2).v(q(4).m(a).m(b));if(C.p(2).le(cosh2)&&!C.p(2).eq(cosh2))bad=bad.a(R[i][j]);else goodvar=goodvar.a(R[i][j].m(w[p].s(w[m]).p(2)))}
   ok("collective_rotation",C.s(O).m(bad).le(O.v(eta).s(O)));
   ok("collective_rotation",goodvar.le(q(4).m(C).m(Dw).v(eta)));
  }
 }
}
for(let i=0;i<=64;i++)for(let b=2;b<=24;b++){let lam=new Q(i,64);ok("coarse_amplification",kfun(new Q(b,2),O.s(lam.p(2))).le(O.s(lam.p(b))))}
for(let m=1;m<=64;m++){// β ≤ c0 log b, check a rational model e^β=t=m, b=m^3
 let t=q(m),c=q(4).m(t.p(2)).v(O.a(t.p(2)).p(2)),b=q(m**3+2),r=b.v(q(2)),gamma=kfun(r,c);ok("coarse_amplification",gamma.le(O));ok("coarse_amplification",O.s(gamma).eq(O.s(c).v(O.a(r.s(O).m(c)))));
}
// Exact series enclosures of true free-link SU(2) convolution eigenvalue I_{d+1}(β)/I_1(β).
function fac(n){let f=1n;for(let i=2;i<=n;i++)f*=BigInt(i);return f}
for(let r0 of [0,1,2,4,8,12,20,32,48])for(let d=1;d<=5;d++){
 let beta=new Q(r0,4),s=beta.p(2).v(q(4)),N=64;
 function series(n){let a=new Q(1,fac(n)),v=a;for(let k=1;k<=N;k++){a=a.m(s).v(q(k*(k+n)));v=v.a(a)}let ratio=s.v(q((N+1)*(N+n+1)));return [v,v.a(a.m(ratio).v(O.s(ratio)))]}
 let U=series(d+1),V=series(1),pow=beta.v(q(2)).p(d),lo=pow.m(U[0]).v(V[1]),hi=pow.m(U[1]).v(V[0]),cas=q(d*(d+2)),B=cas.v(q(18).m(beta).a(cas));
 ok("fisher_and_sobolev",lo.le(hi)&&hi.le(O));
 ok("fisher_and_sobolev",q(2).m(hi.p(2)).m(B).le(O.s(hi.p(2))));
 for(let b=2;b<=12;b++)ok("fisher_and_sobolev",kfun(q(b),B).le(O.s(hi.p(b))));
 // direct conditional tangent Fisher for one link: Γ=β u, compare fixed unit direction bound 9β.
 if(d===1)ok("fisher_and_sobolev",beta.m(hi).le(q(9).m(beta)));
}
// Distributed soft modes: on M independent spins normalized sum, each single-coordinate projection fraction=1/M.
for(let m=2;m<=128;m++){let each=new Q(1,m);ok("negative_controls",q(m).m(each).eq(O));let lam=O.s(new Q(1,m*m)),D=O.s(lam.p(m));ok("negative_controls",D.le(new Q(1,m)))}
return {counts,total:Object.values(counts).reduce((a,b)=>a+b,0),failures:0,scope:"Exact rational finite reversible electric-channel models and PSD comparisons, rational rotation/harmonic-density controls, coarse scalar calculus, Bessel interval free-link controls; not four-dimensional interacting Wilson samples or independent proof/Lean certification."}
}
console.log(JSON.stringify(run(),null,2));

