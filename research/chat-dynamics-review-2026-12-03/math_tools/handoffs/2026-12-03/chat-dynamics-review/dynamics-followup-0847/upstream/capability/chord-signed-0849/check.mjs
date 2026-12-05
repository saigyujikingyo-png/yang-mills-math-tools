// Node >=18; exact rational finite controls.
function run(){
  function gcd(a,b){a=a<0n?-a:a;while(b)[a,b]=[b,a%b];return a}
  class Q{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero denominator");if(d<0n){n=-n;d=-d}let g=gcd(n,d);this.n=n/g;this.d=d/g}a(b){return new Q(this.n*b.d+b.n*this.d,this.d*b.d)}s(b){return new Q(this.n*b.d-b.n*this.d,this.d*b.d)}m(b){return new Q(this.n*b.n,this.d*b.d)}v(b){return new Q(this.n*b.d,this.d*b.n)}p(k){return new Q(this.n**BigInt(k),this.d**BigInt(k))}le(b){return this.n*b.d<=b.n*this.d}eq(b){return this.n===b.n&&this.d===b.d}}
  const q=n=>new Q(n),O=q(1),Z=q(0),sum=a=>a.reduce((s,x)=>s.a(x),Z),norm=a=>{let s=sum(a);return a.map(x=>x.v(s))},fac=n=>{let a=1n;for(let i=2;i<=n;i++)a*=BigInt(i);return a},df=n=>{let a=1n;for(let i=1;i<=n;i++)a*=BigInt(2*i-1);return a},bin=(n,k)=>fac(n)/(fac(k)*fac(n-k));
  let counts={disk_moment:0,disk_psd:0,prices:0,signed_projection:0,known_subspace:0,sharpness:0,conditional_mean:0,product_chi2:0};
  function ok(k,b){if(!b)throw Error("failed "+k+" "+counts[k]);counts[k]++}
  function psd(A){let a=A.map(r=>r.slice());for(let i=0;i<a.length;i++){let v=a[i][i];if(v.n<0n)return false;if(v.n===0n){for(let j=i+1;j<a.length;j++)if(a[i][j].n!==0n)return false;continue}for(let j=i+1;j<a.length;j++)for(let k=j;k<a.length;k++){let x=a[j][k].s(a[i][j].m(a[i][k]).v(v));a[j][k]=x;a[k][j]=x}}return true}
  function moment(i,j){if(i<0||j<0)throw Error("negative degree");if(i%2||j%2)return Z;let r=i/2,s=j/2;return new Q(df(r)*df(s),2n**BigInt(r+s)*fac(r+s+1))}
  for(let i=0;i<=8;i++)for(let j=0;j<=8;j++)ok("disk_moment",moment(i+2,j).a(moment(i,j+2)).le(moment(i,j)));
  let C=new Q(648,49),mon=[];for(let i=0;i<=4;i++)for(let j=0;j<=4-i;j++)if(i+j)mon.push([i,j]);
  // Smooth log-concave weights (1+x)^k(1+y)^l; exact projected Haar moments.
  for(let k=0;k<=8;k++)for(let l=0;l<=5;l++){
    const raw=(i,j)=>sum(Array.from({length:k+1},(_,a)=>sum(Array.from({length:l+1},(_,b)=>new Q(bin(k,a)*bin(l,b)).m(moment(i+a,j+b))))));
    let z=raw(0,0),m=(i,j)=>raw(i,j).v(z),weighted=(i,j)=>m(i,j).s(m(i+2,j)).s(m(i,j+2));
    const A=mon.map(([i,j])=>mon.map(([u,v])=>m(i+u,j+v).s(m(i,j).m(m(u,v)))));
    const D=mon.map(([i,j])=>mon.map(([u,v])=>(i*u?q(i*u).m(weighted(i+u-2,j+v)):Z).a(j*v?q(j*v).m(weighted(i+u,j+v-2)):Z)));
    ok("disk_psd",psd(A));ok("disk_psd",psd(D));ok("disk_psd",psd(D.map((r,i)=>r.map((x,j)=>C.m(x).s(A[i][j])))));
  }
  for(let n=0;n<=128;n++){let b=new Q(n,8),newp=O.v(O.a(new Q(162,49).m(b.p(2)))),oldp=O.v(O.a(q(72).m(b.p(2)).m(O.a(q(5).m(b)).a(new Q(5,4).m(b.p(2))))));ok("prices",oldp.le(newp)&&newp.le(O))}
  for(let seed=1;seed<=128;seed++){
    let p=norm(Array.from({length:8},(_,i)=>q(1+(i*seed+3)%13))),f=p.map((_,i)=>q((seed*i+i*i)%17-8)),k=p.map((_,i)=>q((seed+3*i*i)%19-9));
    const ip=(a,b)=>sum(p.map((x,i)=>x.m(a[i]).m(b[i]))),proj=(x,labels)=>x.map((_,i)=>{let j=labels[i];return sum(p.map((v,l)=>labels[l]===j?v.m(x[l]):Z)).v(sum(p.filter((_,l)=>labels[l]===j)))});
    const a=ip(f,f),b=ip(k,k),u=ip(f,k),Pi=Array.from({length:8},(_,i)=>i%4),L=Pi.map(i=>i%2),Pk=proj(k,Pi),pf=proj(f,Pi),U=ip(f,Pk),expr=q(2).m(U).s(u);
    ok("signed_projection",expr.p(2).le(a.m(b)));ok("signed_projection",U.p(2).le(a.m(b)));
    let lf=proj(f,L),lk=proj(k,L),base=ip(lf,lk),ff=f.map((x,i)=>x.s(lf[i])),kk=k.map((x,i)=>x.s(lk[i])),uu=ip(ff,kk);
    ok("known_subspace",U.s(base).eq(ip(ff,proj(kk,Pi))));ok("known_subspace",q(2).m(U.s(base)).s(uu).p(2).le(ip(ff,ff).m(ip(kk,kk))));
  }
  // Real Householder reflection sends one unit vector to another; bound attained exactly.
  for(let n=1;n<=48;n++){let t=new Q(n,16),den=O.a(t.p(2)),k=[O,Z],f=[O.s(t.p(2)).v(den),q(2).m(t).v(den)],v=k.map((x,i)=>x.s(f[i])),vv=sum(v.map(x=>x.p(2))),R=k.map((x,i)=>x.s(q(2).m(v[i]).m(v[0]).v(vv))),P=k.map((x,i)=>x.a(R[i]).v(q(2)));ok("sharpness",R.every((x,i)=>x.eq(f[i])));ok("sharpness",q(2).m(sum(f.map((x,i)=>x.m(P[i])))).eq(O.a(f[0])))}
  for(let seed=1;seed<=96;seed++){
    let nu=norm(Array.from({length:5},(_,i)=>q(1+(seed+2*i)%7))),mu=norm(nu.map((x,i)=>x.m(new Q(7+(seed*i)%5,9)))),r=mu.map((x,i)=>x.v(nu[i])),min=r.reduce((a,b)=>a.le(b)?a:b),max=r.reduce((a,b)=>a.le(b)?b:a),chi=sum(nu.map((x,i)=>x.m(r[i].s(O).p(2)))),F=nu.map((_,i)=>q((i*seed+3)%11-5)),m=sum(nu.map((x,i)=>x.m(F[i]))),v=sum(nu.map((x,i)=>x.m(F[i].s(m).p(2)))),delta=sum(mu.map((x,i)=>x.m(F[i]))).s(m);
    ok("conditional_mean",chi.le(max.s(O).m(O.s(min))));ok("conditional_mean",delta.p(2).le(chi.m(v)));
    let n2=norm(nu.map((x,i)=>x.m(q(i+1)))),m2=norm(mu.map((x,i)=>x.m(q(i+1)))),chi2=sum(n2.map((x,i)=>x.m(m2[i].v(x).s(O).p(2)))),prod=sum(nu.flatMap((x,i)=>n2.map((y,j)=>x.m(y).m(r[i].m(m2[j].v(y)).s(O).p(2)))));
    ok("product_chi2",O.a(prod).eq(O.a(chi).m(O.a(chi2))));
    let del2=sum(m2.map((x,i)=>x.m(F[i]))).s(sum(n2.map((x,i)=>x.m(F[i])))),mean2=sum(n2.map((x,i)=>x.m(F[i]))),v2=sum(n2.map((x,i)=>x.m(F[i].s(mean2).p(2))));
    ok("product_chi2",delta.a(del2).p(2).le(chi.a(chi2).m(v.a(v2))));
  }
  return {counts,total:Object.values(counts).reduce((s,x)=>s+x,0),failures:0,scope:"Exact finite projected-Haar log-concave polynomial test forms, rational price comparisons, projection reflection and sharpness, conditional chi-square and product bounds. Not an independent analytic proof check, no Wilson chain, no Lean."};
}
console.log(JSON.stringify(run(),null,2));

