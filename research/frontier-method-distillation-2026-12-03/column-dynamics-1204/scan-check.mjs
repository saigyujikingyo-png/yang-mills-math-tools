// Exact finite relative scan controls.
function run(){
 function gcd(a,b){a=a<0n?-a:a;while(b)[a,b]=[b,a%b];return a}
 class Q{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(d===0n)throw Error("zero denominator");if(d<0n){n=-n;d=-d}let g=gcd(n,d);this.n=n/g;this.d=d/g}a(b){return new Q(this.n*b.d+b.n*this.d,this.d*b.d)}s(b){return new Q(this.n*b.d-b.n*this.d,this.d*b.d)}m(b){return new Q(this.n*b.n,this.d*b.d)}v(b){return new Q(this.n*b.d,this.d*b.n)}p(k){return new Q(this.n**BigInt(k),this.d**BigInt(k))}eq(b){return this.n===b.n&&this.d===b.d}le(b){return this.n*b.d<=b.n*this.d}}
 const O=new Q(1),Z=new Q(0),q=n=>new Q(n),sum=a=>a.reduce((s,x)=>s.a(x),Z),norm=a=>{let s=sum(a);return a.map(x=>x.v(s))};
 const mm=(A,B)=>A.map(row=>B[0].map((_,j)=>sum(row.map((x,k)=>x.m(B[k][j]))))),diff=(A,B)=>A.map((r,i)=>r.map((x,j)=>x.s(B[i][j]))),scale=(A,c)=>A.map(r=>r.map(x=>x.m(c))),eye=N=>Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>i===j?O:Z));
 function psd(A){let a=A.map(r=>r.slice());for(let i=0;i<a.length;i++){let d=a[i][i];if(d.n<0n)return false;if(!d.n){for(let j=i+1;j<a.length;j++)if(a[i][j].n!==0n)return false;continue}for(let j=i+1;j<a.length;j++)for(let k=j;k<a.length;k++){let v=a[j][k].s(a[i][j].m(a[i][k]).v(d));a[j][k]=v;a[k][j]=v}}return true}
 let counts={scan_order:0,relative_trajectory:0,difference_form:0,nonstationary_negative:0};function ok(k,b){if(!b)throw Error(k+" "+counts[k]);counts[k]++}
 for(let n of [2,3])for(let seed=1;seed<=12;seed++){
  let N=2**n,pi=norm(Array.from({length:N},(_,i)=>q(1+(i*i+i*seed+seed)%13)));
  let P=[],A=[];
  for(let c=0;c<n;c++){let rows=pi.map((p,i)=>pi.map((r,j)=>(i&~(1<<c))===(j&~(1<<c))?r.v(p.a(pi[i^(1<<c)])):Z));
   let approx=rows.map((r,i)=>norm(r.map((x,j)=>x.m(new Q(9+(j+seed+c)%3,10)))));
   P.push(rows);A.push(approx);
  }
  let K=P[0].map((r,i)=>r.map((_,j)=>sum(P.map(x=>x[i][j])).v(q(n)))),L=A[0].map((r,i)=>r.map((_,j)=>sum(A.map(x=>x[i][j])).v(q(n))));
  let minRatio=new Q(9,11),maxRatio=new Q(11,9); 
  let invariant=pi.every((x,j)=>sum(pi.map((p,i)=>p.m(L[i][j]))).eq(x));if(!invariant)counts.nonstationary_negative++;
  const form=M=>{let D=Array.from({length:N},()=>Array.from({length:N},()=>Z));for(let i=0;i<N;i++)for(let j=0;j<N;j++){let v=pi[i].m(M[i][j]).v(q(2));D[i][i]=D[i][i].a(v);D[j][j]=D[j][j].a(v);D[i][j]=D[i][j].s(v);D[j][i]=D[j][i].s(v)}return D};
  let V=pi.map((p,i)=>pi.map((v,j)=>(i===j?p:Z).s(p.m(v)))),T1=form(K),Km=eye(N),Lm=eye(N),Tprev=scale(V,Z);
  for(let m=1;m<=5;m++){Km=mm(Km,K);Lm=mm(Lm,L);let T=form(Km),H=form(Lm);
    ok("scan_order",psd(diff(T,Tprev)));ok("scan_order",psd(diff(V,T)));ok("scan_order",psd(diff(scale(T1,q(m)),T)));
    ok("relative_trajectory",psd(diff(H,scale(T,minRatio.p(m)))));ok("relative_trajectory",psd(diff(scale(T,maxRatio.p(m)),H)));
    ok("difference_form",T.every((r,i)=>r.every((v,j)=>v.eq((i===j?pi[i]:Z).s(pi[i].m(Km[i][j]))))));
    Tprev=T;
  }
 }
 return {counts,total_inequality_checks:counts.scan_order+counts.relative_trajectory+counts.difference_form,nonstationary_approximant_examples:counts.nonstationary_negative,failures:0,scope:"Exact finite dependent-spin conditional scan controls, true variance recovery and relative approximate trajectory form; no interacting Wilson runs."};
}
console.log(JSON.stringify(run(),null,2));
