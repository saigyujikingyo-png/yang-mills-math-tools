// Rational Haar cubature constructor; floating support discovery, exact verification.
function construct(){
function gcd(a,b){a=a<0n?-a:a;while(b)[a,b]=[b,a%b];return a}
class Q{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero");if(d<0n){n=-n;d=-d}let g=gcd(n,d);this.n=n/g;this.d=d/g}a(b){return new Q(this.n*b.d+b.n*this.d,this.d*b.d)}s(b){return new Q(this.n*b.d-b.n*this.d,this.d*b.d)}m(b){return new Q(this.n*b.n,this.d*b.d)}v(b){return new Q(this.n*b.d,this.d*b.n)}p(k){return new Q(this.n**BigInt(k),this.d**BigInt(k))}val(){return Number(this.n)/Number(this.d)}str(){return this.d===1n?String(this.n):`${this.n}/${this.d}`}}
const O=new Q(1),Z=new Q(0),q=n=>new Q(n),sum=a=>a.reduce((s,x)=>s.a(x),Z);
const fact=n=>{let v=1n;for(let i=2;i<=n;i++)v*=BigInt(i);return v},df=n=>{let v=1n;for(let i=1;i<=n;i++)v*=BigInt(2*i-1);return v};
const perms=a=>a.length?a.flatMap((x,i)=>perms(a.filter((_,j)=>j!==i)).map(p=>[x,...p])):[[]],per=perms([0,1,2,3]);
let pts=[],keys=new Set();
for(let m=1;m<=10;m++)for(let a=0;a<=m;a++)for(let b=a;b<=m;b++)for(let c=b;c<=m;c++){
 let r=a*a+b*b+c*c,v=[Math.abs(m*m-r),2*a*m,2*b*m,2*c*m].sort((a,b)=>a-b),den=m*m+r,gg=v.reduce((s,x)=>Number(gcd(BigInt(s),BigInt(x))),den);v=v.map(x=>x/gg);den/=gg;let key=v.join(",")+"/"+den;
 if(!keys.has(key)){keys.add(key);pts.push({v,den,z:v.map(x=>x*x/den**2)})}
}
function parts(n,max=Infinity,k=4){if(k===0)return n===0?[[]]:[];let a=[];for(let j=Math.min(n,max);j>=0;j--)a.push(...parts(n-j,j,k-1).map(p=>[j,...p]));return a}
function mom(e){let n=e.reduce((s,v)=>s+v,0);return new Q(e.reduce((s,k)=>s*df(k),1n),2n**BigInt(n)*fact(n+1))}
function avg(p,e){return per.reduce((s,pm)=>s+pm.reduce((v,i,j)=>v*p.z[i]**e[j],1),0)/24}
function avgExact(p,e){let n=e.reduce((s,v)=>s+v,0);return new Q(per.reduce((s,pm)=>s+pm.reduce((v,i,j)=>v*BigInt(p.v[i])**BigInt(2*e[j]),1n),0n),24n*BigInt(p.den)**BigInt(2*n))}
const rules=[];
for(let D of [3,6,9]){
 let E=parts(D),r=E.length,N=pts.length,total=N+r,targets=E.map(mom),A=E.map((e,i)=>Float64Array.from([...pts.map(p=>avg(p,e)/targets[i].val()),...Array.from({length:r},(_,j)=>i===j?1:0),1]));
 let B=Array.from({length:r},(_,i)=>N+i),cost=j=>j>=N?1:0,steps=0,ok=false;
 while(steps++<2000){
  let obj=B.reduce((s,j,i)=>s+cost(j)*A[i][total],0);
  if(obj<1e-9){ok=true;break}
  let en=-1,score=1e-9;
  for(let j=0;j<total;j++){if(B.includes(j))continue;let t=-cost(j);for(let i=0;i<r;i++)t+=cost(B[i])*A[i][j];if(t>score){score=t;en=j}}
  if(en<0)break;
  let lv=-1,mn=Infinity;
  for(let i=0;i<r;i++)if(A[i][en]>1e-10){let x=A[i][total]/A[i][en];if(x<mn-1e-10||(Math.abs(x-mn)<1e-10&&(lv<0||B[i]<B[lv]))){mn=x;lv=i}}
  if(lv<0)break;
  let p=A[lv][en];for(let j=0;j<=total;j++)A[lv][j]/=p;
  for(let i=0;i<r;i++)if(i!==lv){let c=A[i][en];if(c!==0)for(let j=0;j<=total;j++)A[i][j]-=c*A[lv][j]}
  B[lv]=en;
 }
 if(!ok)throw Error("simplex failure "+D+" "+steps);
 let ids=B.filter(j=>j<N),m=ids.length,mat=E.map((e,i)=>ids.map(j=>avgExact(pts[j],e)).concat(targets[i]));let row=0;
 for(let j=0;j<m;j++){let h=mat.findIndex((v,i)=>i>=row&&v[j].n!==0n);if(h<0)throw Error("rank "+D);[mat[h],mat[row]]=[mat[row],mat[h]];let v=mat[row][j];mat[row]=mat[row].map(x=>x.v(v));for(let i=0;i<r;i++)if(i!==row){let v=mat[i][j];mat[i]=mat[i].map((x,k)=>x.s(v.m(mat[row][k])))}row++}
 if(mat.slice(m).some(r=>r[m].n!==0n))throw Error("not exact "+D);
 let weights=mat.slice(0,m).map(r=>r[m]);if(weights.some(x=>x.n<0n))throw Error("negative exact weight "+D);
 let os=ids.map((j,i)=>({p:pts[j],w:weights[i]})).filter(x=>x.w.n>0n);
 if(sum(os.map(x=>x.w)).n!==sum(os.map(x=>x.w)).d)throw Error("normalization");
 let checks=0;for(let n=0;n<=D;n++)for(let e of parts(n)){let v=sum(os.map(o=>o.w.m(avgExact(o.p,e)))),t=mom(e);if(v.n!==t.n||v.d!==t.d)throw Error("moment "+D+" "+e);checks++}
 let nodes=os.reduce((s,o)=>{let unique=new Set(per.map(pm=>pm.map(j=>o.p.v[j]).join(",")));return s+unique.size*2**o.p.v.filter(x=>x).length},0);
 rules.push({degree:2*D+1,even_degree:2*D,candidate_orbits:N,simplex_pivots:steps,orbits:os.map(o=>({numerators:o.p.v,denominator:o.p.den,weight:o.w.str()})),orbit_count:os.length,expanded_nodes:nodes,independent_even_partition_checks:checks,all_odd_moments_zero_by_sign_symmetry:true})
}
return {rules,scope:"Positive rational signed-permutation orbit cubature, exact Haar moment verification. Floating simplex only proposes supports; exact rational elimination and moment check certify final weights. Not a Wilson tensor contraction."}
}
console.log(JSON.stringify(construct(),null,2));
