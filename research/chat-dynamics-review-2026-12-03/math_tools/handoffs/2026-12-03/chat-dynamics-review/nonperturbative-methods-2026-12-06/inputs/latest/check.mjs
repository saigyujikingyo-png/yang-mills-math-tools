function run96(){
class R{
 constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(d===0n)throw Error("zero denominator");if(d<0n){n=-n;d=-d}let x=n<0n?-n:n,y=d;while(y){let t=x%y;x=y;y=t}this.n=n/x;this.d=d/x}
 add(b){return new R(this.n*b.d+b.n*this.d,this.d*b.d)}
 sub(b){return new R(this.n*b.d-b.n*this.d,this.d*b.d)}
 mul(b){return new R(this.n*b.n,this.d*b.d)}
 div(b){return new R(this.n*b.d,this.d*b.n)}
 abs(){return new R(this.n<0n?-this.n:this.n,this.d)}
 le(b){return this.n*b.d<=b.n*this.d}
 eq(b){return this.n===b.n&&this.d===b.d}
 sq(){return this.mul(this)}
}
const r=(n,d)=>new R(n,d),z=r(0),o=r(1),sum=a=>a.reduce((x,y)=>x.add(y),z);
let count={},witness=0,seed=273;function ck(k,t){count[k]=(count[k]||0)+1;if(!t)throw Error(k+" "+JSON.stringify(count))}
const rnd=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed};
const n=4,avg=v=>sum(v).div(r(n)),inner=(x,y)=>avg(x.map((a,i)=>a.mul(y[i]))),norm=x=>inner(x,x);
const mv=(A,x)=>A.map(row=>sum(row.map((a,i)=>a.mul(x[i]))));
const power=(A,x,k)=>{for(let j=0;j<k;j++)x=mv(A,x);return x};
const d=(A,x,k)=>norm(x).sub(inner(x,power(A,x,k)));
const ident=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?o:z));
const mp=(A,B)=>A.map(row=>Array.from({length:n},(_,j)=>sum(row.map((a,k)=>a.mul(B[k][j])))));
const matpow=(A,k)=>{let M=ident;for(let j=0;j<k;j++)M=mp(M,A);return M};
function tv(a,b){return sum(a.map((x,i)=>x.sub(b[i]).abs())).div(r(2))}
for(let t=0;t<32;t++){
 let den=t%4===0?1000000:t%4===1?10000:t%4===2?100:10;
 let eps=r(1,den),b=r(1,3).mul(o.sub(eps)),a=o.sub(eps).sub(b);
 // I, pair-block projection, constant projection commute and are PSD.
 if(t%2===0){a=o.sub(eps).sub(eps);b=eps;}
 let P=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>(i===j?a:z).add((i>>1)===(j>>1)?b.div(r(2)):z).add(eps.div(r(4)))));
 let raw=Array.from({length:n},()=>r(Number(rnd()%13)-6));let av=avg(raw),w=raw.map(x=>x.sub(av));if(norm(w).eq(z))w=[r(-1),r(-1),r(1),r(1)];
 let sorted=[...w].sort((a,b)=>a.le(b)?(a.eq(b)?0:-1):1),med=sorted[1].add(sorted[2]).div(r(2));
 let plus=w.map(x=>med.le(x)?x.sub(med):z),minus=w.map(x=>x.le(med)?med.sub(x):z),f=norm(minus).le(norm(plus))?plus:minus;
 let N=norm(f),dw=d(P,w,1).div(norm(w)),df=d(P,f,1).div(N);
 ck("median_norm",norm(w).div(r(2)).le(N));
 ck("median_affinity",avg(f).sq().le(N.div(r(2))));
 ck("median_dirichlet",df.le(r(2).mul(dw)));
 for(let ell of [1,2,5,12]){
 let g=power(P,f,ell),ng=norm(g),res=g.map((x,i)=>x.sub(mv(P,g)[i]));
 ck("smoothed_norm",N.sub(r(2*ell).mul(d(P,f,1))).le(ng));
 ck("smoothed_residual",norm(res).le(d(P,f,1).div(r(2*ell+1))));
 ck("mean_preserved",avg(g).eq(avg(f)));
 }
 for(let m of [1,2,4]){
 let M=matpow(P,m),dm=d(P,f,m).div(N),c=inner(f,power(P,f,2*m)).div(N);
 ck("normalization",r(1).sub(r(2).mul(dm)).le(c));
 let src=[],edge=[],base=[],index=[];
 for(let x=0;x<n;x++)for(let y=0;y<n;y++)for(let z0=0;z0<n;z0++){
 let p=M[x][y].mul(M[y][z0]).div(r(n));base.push(p);src.push(p.mul(f[y].sq()).div(N));edge.push(p.mul(f[x]).mul(f[z0]).div(N.mul(c)));index.push(y);
 }
 ck("probability",sum(src).eq(o)&&sum(edge).eq(o)&&sum(base).eq(o));
 let err=tv(src,edge),gap=err.sub(dm);
 ck("boundary_tv_upper",gap.le(z)||gap.sq().le(r(2).mul(dm)));
 const marginal=arr=>Array.from({length:n},(_,i)=>sum(arr.filter((_,j)=>index[j]===i)));
 let vs=tv(marginal(src),marginal(base)),ve=tv(marginal(edge),marginal(base));
 ck("label_contraction",tv(marginal(src),marginal(edge)).le(err));
 ck("source_visible",r(1,2).le(vs));
 ck("boundary_triangle",vs.le(ve.add(err)));
 // Normalization makes the conditional bridge unchanged for positive tilted endpoints.
 for(let x=0;x<n;x++)for(let z0=0;z0<n;z0++)if(!f[x].mul(f[z0]).eq(z)){
 let fac=f[x].mul(f[z0]).div(N.mul(c));for(let y=0;y<n;y++)ck("bridge_density",edge[(x*n+y)*n+z0].eq(base[(x*n+y)*n+z0].mul(fac)));
 }
 if(r(m).mul(dw).le(r(1,1024))){ck("soft_witness",r(1,8).le(ve)&&r(1,2).le(c));witness++}
 }
}
// Exact square-root residual inequality on rational perfect squares.
for(let i=1;i<=12;i++)for(let j=1;j<=12;j++){
 let h=r(i*i,16),p=r(j*j,25),root=r(i*j,20);
 ck("relative_amplitude",h.sub(root).sq().le(h.sub(p).sq()));
}
// Twisted antiperiodic discrete Poincare bound 4/N^2.
for(let L=2;L<=12;L++)for(let q=0;q<10;q++){
 let u=Array.from({length:L},()=>r(Number(rnd()%17)-8,3));
 let e=sum(u.map((v,i)=>v.sub(i+1===L?z.sub(u[0]):u[i+1]).sq()));
 ck("twisted_poincare",r(4,L*L).mul(sum(u.map(v=>v.sq()))).le(e));
}
return {status:"PASS",counts:count,assertions:Object.values(count).reduce((a,b)=>a+b,0),soft_witness_cases:witness,scope:"exact rational finite symmetric positive Markov toy models, square-root residual and antiperiodic path inequality; not Wilson production or independent theorem validation"};
}
const result=run96();console.log(JSON.stringify(result,null,2));
