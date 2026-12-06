function suite(){
class R{
 constructor(a,b=1){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero denominator");if(b<0n){a=-a;b=-b}let x=a<0n?-a:a,y=b;while(y)[x,y]=[y,x%y];this.n=a/x;this.d=b/x}
 add(v){return new R(this.n*v.d+v.n*this.d,this.d*v.d)}
 sub(v){return new R(this.n*v.d-v.n*this.d,this.d*v.d)}
 mul(v){return new R(this.n*v.n,this.d*v.d)}
 div(v){return new R(this.n*v.d,this.d*v.n)}
 neg(){return new R(-this.n,this.d)}
 pow(k){return k<0?new R(this.d**BigInt(-k),this.n**BigInt(-k)):new R(this.n**BigInt(k),this.d**BigInt(k))}
 eq(v){return this.n===v.n&&this.d===v.d}
 le(v){return this.n*v.d<=v.n*this.d}
}
const r=(a,b=1)=>new R(a,b),z=r(0),o=r(1),sum=a=>a.reduce((s,x)=>s.add(x),z),dot=(a,b)=>sum(a.map((x,i)=>x.mul(b[i]))),sq=a=>dot(a,a),sc=(a,c)=>a.map(x=>x.mul(c)),sub=(a,b)=>a.map((x,i)=>x.sub(b[i])),tr=A=>A[0].map((_,i)=>A.map(row=>row[i])),mm=(A,B)=>{const bt=tr(B);return A.map(row=>bt.map(c=>dot(row,c)))},mv=(A,b)=>A.map(row=>dot(row,b)),eye=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?o:z)),diag=a=>a.map((v,i)=>a.map((_,j)=>i===j?v:z)),outer=(a,b)=>a.map(x=>sc(b,x)),ma=(A,B)=>A.map((row,i)=>row.map((v,j)=>v.add(B[i][j]))),ms=(A,B)=>A.map((row,i)=>row.map((v,j)=>v.sub(B[i][j]))),sm=(A,k)=>A.map(row=>sc(row,k)),trace=A=>sum(A.map((row,i)=>row[i]));
function inv(A){let n=A.length,B=A.map((row,i)=>[...row,...eye(n)[i]]);for(let k=0;k<n;k++){let j=k;while(j<n&&B[j][k].eq(z))j++;if(j===n)throw Error("singular");[B[j],B[k]]=[B[k],B[j]];let d=B[k][k];B[k]=B[k].map(x=>x.div(d));for(let i=0;i<n;i++)if(i!==k){let c=B[i][k];B[i]=B[i].map((v,j)=>v.sub(c.mul(B[k][j])))}}return B.map(row=>row.slice(n))}
const counts={haar_seam_moments:0,longest_axis:0,hopf_projection:0,conductance_minimum:0,loop_geometry:0,hardy_gaussian_conjugation:0,local_clock_linear:0,local_clock_quadratic:0,logistic_flux:0,logistic_rates:0,anchor_mgf:0,anchor_tail:0,guard_budget:0};
const ck=(k,v)=>{if(!v)throw Error(k+" #"+counts[k]);counts[k]++};
let seed=871289;function rng(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%15-7}
const cross=(a,b)=>[a[1].mul(b[2]).sub(a[2].mul(b[1])),a[2].mul(b[0]).sub(a[0].mul(b[2])),a[0].mul(b[1]).sub(a[1].mul(b[0]))];
const qconj=a=>[a[0],...a.slice(1).map(x=>x.neg())],qmul=(a,b)=>{let [w,x,y,k]=a,[v,i,j,l]=b;return [w.mul(v).sub(x.mul(i)).sub(y.mul(j)).sub(k.mul(l)),w.mul(i).add(x.mul(v)).add(y.mul(l)).sub(k.mul(j)),w.mul(j).sub(x.mul(l)).add(y.mul(v)).add(k.mul(i)),w.mul(l).add(x.mul(j)).sub(y.mul(i)).add(k.mul(v))]};
function qrand(){let v=Array.from({length:3},()=>r(rng(),9)),d=o.add(sq(v));return [o.sub(sq(v)).div(d),...v.map(x=>r(2).mul(x).div(d))]}
function ad(q,a){return qmul(qmul(q,[z,...a]),qconj(q)).slice(1)}
// Actual normalized Haar second and fourth moments. Independent X,Y at z=0,t=beta.
const delta=(i,j)=>i===j?o:z;
function m4(i,j,k,l){return delta(i,j).mul(delta(k,l)).add(delta(i,k).mul(delta(j,l))).add(delta(i,l).mul(delta(j,k))).div(r(24))}
function S4(i,j,k,l){const a=[i,j,k,l];let v=r(2).mul(m4(i,j,k,l));for(let p=0;p<4;p++)for(let q=p+1;q<4;q++){let rem=a.filter((_,n)=>n!==p&&n!==q);v=v.add(delta(a[p],a[q]).mul(delta(rem[0],rem[1])).div(r(16)))}return v}
for(let i=0;i<4;i++)for(let j=0;j<4;j++){
 let T=sum(Array.from({length:4},(_,k)=>S4(k,k,i,j))).sub(delta(i,j));
 ck("haar_seam_moments",T.eq(delta(i,j).div(r(4))));
}
let varS2=sum(Array.from({length:4},(_,i)=>sum(Array.from({length:4},(_,j)=>S4(i,i,j,j))))).sub(r(4));
ck("haar_seam_moments",varS2.eq(o));ck("haar_seam_moments",varS2.div(r(4)).eq(r(1,4)));
for(let k=0;k<100;k++){
 let w=Array.from({length:3},()=>Array.from({length:3},()=>r(rng(),5)));
 let Q=qrand(),xi=ad(Q,[o,z,z]),W=w.map(v=>outer(v,v)).reduce(ma),e2=sum([sq(cross(w[0],w[1])),sq(cross(w[0],w[2])),sq(cross(w[1],w[2]))]);
 ck("longest_axis",e2.eq(trace(W).pow(2).sub(trace(mm(W,W))).div(r(2))));
 ck("longest_axis",e2.le(trace(W).mul(trace(W).sub(dot(xi,mv(W,xi))))));
 let i=0;for(let j=1;j<3;j++)if(sq(w[i]).le(sq(w[j])))i=j;
 let a=sum(w.filter((_,j)=>j!==i).map(v=>sq(cross(w[i],v))));
 ck("longest_axis",a.le(r(3).mul(sq(w[i])).mul(sum(w.map(v=>sq(cross(v,xi)))))));
 const U=qrand(),U0=qrand(),B=qrand(),A=ad(B,[o,z,z]),Ap=ad(U0,A),Wq=qmul(qconj(U0),U),im=Wq.slice(1);
 ck("hopf_projection",sq(sub(Ap,ad(U,A))).eq(r(4).mul(sq(im).sub(dot(im,A).pow(2)))));
 let radii=Array.from({length:4},()=>r(1+Math.abs(rng()),2)),mn=radii.reduce((a,b)=>a.le(b)?a:b),g=o.div(sum(radii.map(v=>o.div(v))));
 ck("conductance_minimum",o.le(r(4).mul(g).div(mn)));
}
const geometry=[];
for(const L of [4,5,6]){
 let V=L**3,N=3*V,shift=(v,d)=>{let a=[v%L,Math.floor(v/L)%L,Math.floor(v/(L*L))],i=Math.abs(d)-1;a[i]=(a[i]+Math.sign(d)+L)%L;return a[0]+L*a[1]+L*L*a[2]},edge=(v,d)=>d>0?3*v+d-1:3*shift(v,d)+(-d)-1;
 const paths=[[1,2,-1,-2],[-2,3,2,-3],[-3,-1,3,1]],countsE=Array(N).fill(0),row=Array(N).fill(0),col=Array(N).fill(0);
 for(let v=0;v<V;v++){
  let es=[];for(const ds of paths){let u=v;for(const d of ds){es.push(edge(u,d));u=shift(u,d)}ck("loop_geometry",u===v)}
  ck("loop_geometry",new Set(es).size===12);for(const e of es)countsE[e]++;
  let incident=[1,2,3,-1,-2,-3].map(d=>edge(v,d));for(const l of incident)for(const e of es){row[l]++;col[e]++}
 }
 for(let e=0;e<N;e++)ck("loop_geometry",countsE[e]===4&&row[e]===24&&col[e]===24);
 geometry.push({L,links:N,row_sum:24,column_sum:24});
}
// Conjugating the four-dimensional Hardy inequality by a shifted anisotropic
// Gaussian; exact polynomial moments in centered coordinates. The singular
// Hardy integral itself is handled analytically, not sampled here.
const bases=[1,16,256,4096],cn=c=>new Map(c.eq(z)?[]:[[0,c]]);
function padd(a,b){let m=new Map(a);for(const [k,v] of b){let x=(m.get(k)||z).add(v);if(x.eq(z))m.delete(k);else m.set(k,x)}return m}
const pscale=(a,c)=>new Map([...a].map(([k,v])=>[k,v.mul(c)]).filter(([,x])=>!x.eq(z)));
function pmul(a,b){let m=new Map;for(const [i,x] of a)for(const [j,y] of b){let k=i+j,v=(m.get(k)||z).add(x.mul(y));if(v.eq(z))m.delete(k);else m.set(k,v)}return m}
function pdiff(a,j){let m=new Map;for(const [k,v] of a){let n=Math.floor(k/bases[j])%16;if(n)m.set(k-bases[j],v.mul(r(n)))}return m}
const xp=bases.map(k=>new Map([[k,o]]));
const psq=a=>pmul(a,a);
const gm=(n,v)=>{if(n%2)return z;let q=o;for(let i=1;i<n;i+=2)q=q.mul(r(i)).mul(v);return q};
for(let test=0;test<24;test++){
 const vars=[r(1+Math.abs(rng()),3),r(2,3),r(1+Math.abs(rng()),5),r(4,5)];
 const integ=p=>sum([...p].map(([k,v])=>bases.reduce((s,b,j)=>s.mul(gm(Math.floor(k/b)%16,vars[j])),v)));
 let f=cn(r(rng(),4));for(let i=0;i<4;i++){f=padd(f,pscale(xp[i],r(rng(),5)));for(let j=i;j<4;j++)f=padd(f,pscale(pmul(xp[i],xp[j]),r(rng(),7)))}
 let L=z,A=z,M=z,N=integ(psq(f));
 for(let j=0;j<4;j++){let d=pdiff(f,j),b=pscale(pmul(f,xp[j]),o.div(r(2).mul(vars[j])));L=L.add(integ(psq(padd(d,pscale(b,r(-1))))));A=A.add(integ(psq(d)));M=M.add(integ(psq(pmul(f,xp[j]))).div(r(4).mul(vars[j].pow(2))))}
 ck("hardy_gaussian_conjugation",L.eq(A.add(N.mul(sum(vars.map(v=>o.div(r(2).mul(v)))))).sub(M)));
}
// Independent finite algebra checks of anisotropic filtering identities
// with exactly soluble Gaussian prior (not the bounded Wilson prior).
for(let test=0;test<12;test++){
 let A=Array.from({length:3},()=>Array.from({length:3},()=>r(rng(),4))),Sigma=ma(mm(A,tr(A)),eye(3)),t=Array.from({length:3},()=>r(1+Math.abs(rng()),4)),C=inv(ma(inv(Sigma),diag(t))),K=ms(Sigma,C),B0=Array.from({length:3},()=>Array.from({length:3},()=>r(rng(),5))),B=sm(ma(B0,tr(B0)),r(1,2)),a=Array.from({length:3},()=>r(rng(),5)),c=mv(C,a),T=sm(mm(mm(C,B),C),r(2)),Rmat=sm(mm(mm(mm(mm(C,B),K),B),C),r(4));
 for(let e=0;e<3;e++){
  let cp=sm(outer(C.map(row=>row[e]),C[e]),r(-1)),kp=sm(cp,r(-1)),dc=mv(cp,a);
  for(let l=0;l<3;l++){
   ck("local_clock_linear",r(2).mul(c[l]).mul(dc[l]).eq(r(-2).mul(c[l]).mul(C[l][e]).mul(c[e])));
  }
  let Rp=sm(ma(ma(mm(mm(mm(mm(cp,B),K),B),C),mm(mm(mm(mm(C,B),kp),B),C)),mm(mm(mm(mm(C,B),K),B),cp)),r(4));
  for(let l=0;l<3;l++)ck("local_clock_quadratic",Rp[l][l].eq(T[l][e].pow(2).sub(r(2).mul(C[l][e]).mul(Rmat[l][e]))));
  let v1=r(2).mul(trace(ma(mm(mm(mm(B,cp),B),C),mm(mm(mm(B,C),B),cp))));
  let v2=r(4).mul(trace(ma(mm(mm(mm(B,cp),B),K),mm(mm(mm(B,C),B),kp))));
  ck("local_clock_quadratic",v1.add(v2).eq(Rmat[e][e].neg()));
 }
}
// Logistic random precision with k=exp(u/beta); exact rational flux identity.
for(const beta of [r(1),r(3,2),r(8),r(64)])for(const k of [r(1,10),r(1,2),o,r(2),r(10)])for(let j=0;j<=20;j++){
 const x=r(j,20),D=k.add(o.sub(k).mul(x)),p=k.div(beta.mul(D.pow(2))),v=x.mul(o.sub(x)),vp=o.sub(r(2).mul(x)).div(beta),score=r(2).mul(x.div(D)).sub(o).div(beta),px=r(-2).mul(o.sub(k)).div(beta.mul(D));
 ck("logistic_flux",p.mul(vp.add(v.mul(px))).add(p.mul(score)).eq(z));
 ck("logistic_rates",v.le(r(1,4))&&r(-1).div(beta).le(vp)&&vp.le(o.div(beta))&&r(-1).div(beta).le(score)&&score.le(o.div(beta)));
 if(j>0)ck("logistic_rates",v.div(beta.mul(x)).le(o.div(beta)));
 if(j===0||j===20)ck("logistic_flux",v.mul(p).eq(z));
}
// Conditional Chernoff with actual colour counts, no assumption of equal classes.
const choose=(n,k)=>{let v=1n;for(let i=1;i<=k;i++)v=v*BigInt(n+1-i)/BigInt(i);return v};
for(const q of [2,4,8,98])for(let k=1;k<=3;k++){
 let N=4*q*k;
 for(const n of [0,1,Math.floor(N/q),Math.floor(N/3),N]){
  let a=Math.ceil(n/4+N/(4*q)),bound=r(31,16).pow(n).mul(r(1,16).pow(a));
  ck("anchor_mgf",bound.le(r(1,2).pow(N/q)));
 }
}
for(let n=1;n<=18;n++)for(let a=0;a<=n;a++){
 let tail=sum(Array.from({length:n-a+1},(_,i)=>{let j=i+a;return r(choose(n,j)).mul(r(1,16).pow(j)).mul(r(15,16).pow(n-j))}));
 ck("anchor_tail",tail.le(r(31,16).pow(n).mul(r(1,16).pow(a))));
}
ck("guard_budget",r(404,2048**3).le(r(1,20000000)));
ck("guard_budget",r(1,16).pow(2).mul(r(16)).eq(r(1,16)));
ck("guard_budget",r(16).div(r(1,16).pow(2)).eq(r(4096)));
ck("guard_budget",r(288*24).eq(r(6912)));ck("guard_budget",r(6912*5).eq(r(34560)));
return {status:"PASS",counts,total:Object.values(counts).reduce((a,b)=>a+b,0),geometry,scope:"Exact rational Haar seam moments, longest-axis/Hopf/conductance algebra, cubic local Ward incidence, Gaussian Hardy conjugation on polynomials, anisotropic Gaussian filtering derivatives, logistic flux/rates, conditional Chernoff and guard-budget arithmetic. No continuous Hardy numerical integration, new Wilson production, independent theorem audit or physical mass bound."};
}
const result=suite();if(result.total!==5163)throw Error('count mismatch');console.log(JSON.stringify(result,null,2));
