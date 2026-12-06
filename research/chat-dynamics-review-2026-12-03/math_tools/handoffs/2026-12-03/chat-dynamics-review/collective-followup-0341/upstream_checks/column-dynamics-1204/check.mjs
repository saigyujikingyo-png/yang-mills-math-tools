// Node >=18; exact arithmetic; no external dependencies.
function run(){
  function gcd(a,b){if(a<0n)a=-a;while(b)[a,b]=[b,a%b];return a}
  class Q{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error("division by zero");if(d<0n){n=-n;d=-d}let g=gcd(n,d);this.n=n/g;this.d=d/g}
  a(b){return new Q(this.n*b.d+b.n*this.d,this.d*b.d)}s(b){return new Q(this.n*b.d-b.n*this.d,this.d*b.d)}m(b){return new Q(this.n*b.n,this.d*b.d)}v(b){return new Q(this.n*b.d,this.d*b.n)}p(k){return k>=0?new Q(this.n**BigInt(k),this.d**BigInt(k)):new Q(this.d**BigInt(-k),this.n**BigInt(-k))}
  abs(){return this.n<0n?new Q(-this.n,this.d):this}le(b){return this.n*b.d<=b.n*this.d}eq(b){return this.n===b.n&&this.d===b.d}}
  const O=new Q(1),Z=new Q(0),q=n=>new Q(n),sum=a=>a.reduce((s,x)=>s.a(x),Z),max=a=>a.reduce((x,y)=>x.le(y)?y:x),min=a=>a.reduce((x,y)=>x.le(y)?x:y);
  const counts={channel:0,time_composition:0,tensorization:0,projective:0,relative_gram:0,bessel_concavity:0,sphere_geometry:0,haar_design:0,polynomial_transfer:0,taylor_tail:0,negative_controls:0};
  function ok(k,b){if(!b)throw Error("failed "+k+" "+counts[k]);counts[k]++}
  function psd(A){let a=A.map(r=>r.slice());for(let i=0;i<a.length;i++){let p=a[i][i];if(p.n<0n)return false;if(!p.n){for(let j=i+1;j<a.length;j++)if(a[i][j].n!==0n)return false;continue}for(let j=i+1;j<a.length;j++)for(let k=j;k<a.length;k++){let t=a[j][k].s(a[i][j].m(a[i][k]).v(p));a[j][k]=t;a[k][j]=t}}return true}
  const matmul=(a,b)=>a.map(r=>b[0].map((_,j)=>sum(r.map((v,i)=>v.m(b[i][j]))))),matvec=(a,x)=>a.map(r=>sum(r.map((v,i)=>v.m(x[i])))),norm=x=>{let s=sum(x);return x.map(v=>v.v(s))};
  function compare(R,rho2,key){
    let pi=R.map(sum),nu=R[0].map((_,j)=>sum(R.map(r=>r[j]))),N=pi.length;
    let A=pi.map((p,i)=>pi.map((u,j)=>(i===j?p:Z).m(rho2).a(O.s(rho2).m(p).m(u)).s(sum(R[i].map((v,k)=>v.m(R[j][k]).v(nu[k]))))));
    ok(key,psd(A));
  }
  function kron(A,B){return A.flatMap(r=>B.map(s=>r.flatMap(x=>s.map(y=>x.m(y)))))}
  for(let N of [2,4])for(let seed=0;seed<12;seed++){
    const t=seed%2?new Q(3,2):q(2),theta=t.p(2).s(O).v(t.p(2).a(O));
    const K=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>t.p(i===j?1:(i^1)===j?-1:0)));
    let fields=Array.from({length:6},(_,i)=>Array.from({length:N},(_,j)=>q(1+(seed*3+i*7+j*5+i*j)%11)));
    let future=fields[5],P=[];
    for(let k=4;k>=0;k--){let A=K.map(r=>norm(r.map((v,i)=>v.m(future[i]))));P.unshift(A);future=matvec(K,future).map((v,i)=>v.m(fields[k][i]));
      for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)ok("channel",sum(A[i].map((v,l)=>v.s(A[j][l]).abs())).v(q(2)).le(theta));
    }
    let pi=norm(fields[0].map((v,i)=>v.m(K[0][i]))),E=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>i===j?O:Z));
    for(let s=1;s<=4;s++){E=matmul(E,P[s-1]);let R=E.map((r,i)=>r.map(v=>v.m(pi[i])));compare(R,theta.p(2*s),"time_composition");if(N===2&&s<=3){let R2=kron(R,R);compare(R2,theta.p(2*s),"tensorization");if(seed<4)compare(kron(R2,R),theta.p(2*s),"tensorization")}}
    // Verify projective contraction exactly: (output max/min)^den <= (input max/min)^num.
    let f=fields[0],g=fields[1];
    for(let k=0;k<4;k++){
      let R=f.map((v,i)=>v.v(g[i])),ratio=max(R).v(min(R)),F=matvec(K,f),G=matvec(K,g),S=F.map((v,i)=>v.v(G[i])),r2=max(S).v(min(S));
      ok("projective",r2.p(Number(theta.d)).le(ratio.p(Number(theta.n))));
      f=F.map((v,i)=>v.m(fields[k+1][i]));g=G.map((v,i)=>v.m(fields[k+1][i]));
    }
  }
  // Relative probability comparison on complete target covariance matrix.
  for(let seed=1;seed<=48;seed++){
    let p=norm(Array.from({length:8},(_,i)=>q(1+(seed+i*3)%11))),r=norm(p.map((v,i)=>v.m(new Q(8+(seed+i*5)%7,11))));
    let ratios=r.map((v,i)=>v.v(p[i])),lo=min(ratios),hi=max(ratios);
    let F=Array.from({length:8},(_,i)=>[q((i*seed+3)%11-5),q((i*i+seed)%13-6),new Q((i*7+seed)%9-4,10000)]);
    let C=mu=>{let m=F[0].map((_,j)=>sum(F.map((x,i)=>mu[i].m(x[j]))));return m.map((v,j)=>m.map((u,k)=>sum(F.map((x,i)=>mu[i].m(x[j].s(v)).m(x[k].s(u))))))};
    let A=C(p),B=C(r);ok("relative_gram",psd(B.map((row,i)=>row.map((x,j)=>x.s(lo.m(A[i][j]))))));ok("relative_gram",psd(A.map((row,i)=>row.map((x,j)=>hi.m(x).s(B[i][j])))));
  }
  // Exact Bessel positive-series enclosures of u(r)/r, and negative covariance in finite truncations.
  let prev=null;
  for(let s0 of [0,1,2,4,8,12,16,24,32,48,64,96,128]){
    let s=new Q(s0,2),term=O,ws=[term];for(let k=1;k<=80;k++){term=term.m(s).v(q(k*(k+1)));ws.push(term)}
    let W=sum(ws),U=sum(ws.map((v,i)=>v.v(q(i+2)))),EK=sum(ws.map((v,i)=>v.m(q(i)))),EKU=sum(ws.map((v,i)=>v.m(q(i)).v(q(i+2))));
    ok("bessel_concavity",EKU.m(W).le(EK.m(U)));
    let ratio=s.v(q(81*82)),tail=term.m(ratio).v(O.s(ratio)),lo=U.v(q(2).m(W.a(tail))),hi=U.a(tail.v(q(83))).v(q(2).m(W));
    ok("bessel_concavity",lo.le(hi)&&hi.le(new Q(1,4)));
    if(prev)ok("bessel_concavity",hi.le(prev));prev=lo;
  }
  for(let i=-5;i<=5;i++)for(let j=-5;j<=5;j++){
    let x=new Q(i,8),y=new Q(j,8),r=O.s(x.p(2)).s(y.p(2));if(!Z.le(r)||r.eq(Z))continue;
    let z=[x,y],M=z.map((u,i)=>z.map((v,j)=>(i===j?O:Z).a(u.m(v).v(r)))),Inv=z.map((u,i)=>z.map((v,j)=>(i===j?O:Z).s(u.m(v))));
    let prod=matmul(M,Inv);ok("sphere_geometry",prod.every((row,i)=>row.every((v,j)=>v.eq(i===j?O:Z))));
    ok("sphere_geometry",psd(Inv.map((row,i)=>row.map((v,j)=>v.s(i===j?r:Z)))));
  }
  // 24-cell design: 8 axes + 16 half-coordinate vertices, exact Haar through degree 5.
  let pts=Array.from({length:8},(_,i)=>Array.from({length:4},(_,j)=>q(j===Math.floor(i/2)?i%2?-1:1:0)));
  for(let i=0;i<16;i++)pts.push(Array.from({length:4},(_,j)=>new Q((i>>j)&1?1:-1,2)));
  const fac=n=>{let a=1n;for(let k=2;k<=n;k++)a*=BigInt(k);return a},df=n=>{let a=1n;for(let k=1;k<=n;k++)a*=BigInt(2*k-1);return a};
  function moment(e){if(e.some(k=>k%2))return Z;let r=e.map(k=>k/2),R=r.reduce((a,b)=>a+b,0);return new Q(r.reduce((a,b)=>a*df(b),1n),2n**BigInt(R)*fac(R+1))}
  for(let i=0;i<=5;i++)for(let j=0;j<=5-i;j++)for(let k=0;k<=5-i-j;k++)for(let l=0;l<=5-i-j-k;l++){let e=[i,j,k,l],v=sum(pts.map(p=>p.reduce((s,x,n)=>s.m(x.p(e[n])),O))).v(q(24));ok("haar_design",v.eq(moment(e)))}
  const dot=(a,b)=>sum(a.map((v,i)=>v.m(b[i])));
  // Degree-one positive polynomial transfer: continuous exact Haar moment recursion
  // versus independent 24-cell exact-quadrature transfer for the same chain.
  for(let seed=1;seed<=10;seed++){
    let beta=new Q(seed,5),B0=O.a(beta),len=3;
    let fs=Array.from({length:len},(_,i)=>[O.a(q(4).m(beta)),...Array.from({length:4},(_,j)=>beta.m(new Q((seed+i*3+j*5)%7-3,4)))]);
    let left=pts[seed%24],right=pts[(seed*7)%24],l=[B0,...left.map(v=>beta.m(v))],r=[B0,...right.map(v=>beta.m(v))];
    let step=(m,f)=>[B0.m(m[0].m(f[0]).a(dot(m.slice(1),f.slice(1)).v(q(4)))),...m.slice(1).map((v,i)=>beta.m(m[0].m(f[i+1]).a(f[0].m(v))).v(q(4)))];
    l=step(l,fs[0]);r=step(r,fs[2]);let evalL=(f,x)=>f[0].a(dot(f.slice(1),x)),density=pts.map(x=>evalL(l,x).m(evalL(r,x)).m(evalL(fs[1],x)));
    const kb=(x,y)=>B0.a(beta.m(dot(x,y)));
    let ll=pts.map(x=>kb(left,x)),rr=pts.map(x=>kb(right,x));
    function dstep(m,f){return pts.map(x=>sum(pts.map((y,j)=>m[j].m(evalL(f,y)).m(kb(y,x)))).v(q(24)))}
    ll=dstep(ll,fs[0]);rr=dstep(rr,fs[2]);
    let dd=pts.map((x,i)=>ll[i].m(rr[i]).m(evalL(fs[1],x)));
    ok("polynomial_transfer",density.every((v,i)=>v.eq(dd[i])));ok("polynomial_transfer",density.every(v=>Z.le(v)&&!v.eq(Z)));
    // Independently contract the unnormalized marginal polynomial by its coefficients.
    let terms=[[0,0,0,0,O]];
    for(let f of [l,r,fs[1]]){
      let next=[];for(let e of terms)for(let j=0;j<5;j++){let p=e.slice(0,4);if(j)p[j-1]++;next.push([...p,e[4].m(f[j])])}terms=next;
    }
    for(let e of [[0,0,0,0],[1,0,0,0],[0,2,0,0],[1,1,0,0]]){
      let a=sum(terms.map(v=>v[4].m(moment(v.slice(0,4).map((x,i)=>x+e[i]))))),b=sum(pts.map((p,i)=>density[i].m(p.reduce((s,x,j)=>s.m(x.p(e[j])),O)))).v(q(24));ok("polynomial_transfer",a.eq(b));
    }
  }
  function Taylor(x,n){let a=O,S=O;for(let j=1;j<=n;j++){a=a.m(x).v(q(j));S=S.a(a)}return [S,a]}
  for(let bn=0;bn<=8;bn++)for(let j=0;j<=8;j++){
    let beta=new Q(bn,4),u=beta.m(q(j)),K=4*bn+12,L=100,[s,last]=Taylor(u,L),tail=last.m(u).v(q(L+1)).v(O.s(u.v(q(L+2)))),upper=s.a(tail),[p]=Taylor(u,K),delta=new Q(1,8192);
    ok("taylor_tail",O.s(delta).m(upper).le(p));
  }
  for(let n=2;n<=64;n++){
    // Strong redundancy: fixed one-coordinate residual fraction tends to zero.
    let eps=new Q(1,n*n),lambda=O.s(q(2).m(eps)),cond=O.s(lambda.p(2));ok("negative_controls",cond.le(q(4).m(eps)));
    let physical=O.s(O.s(eps).p(n));ok("negative_controls",physical.le(new Q(1,n)));
  }
  return {counts,total:Object.values(counts).reduce((a,b)=>a+b,0),failures:0,scope:"Exact finite nonstationary channel PSD, independent tensor products, projective ratio contraction, relative Gram, Bessel series, disk metric, exact Haar design and polynomial column transfer controls. No four-dimensional Wilson chain, no continuous sampler, no Lean or uniform physical gap."};
}
console.log(JSON.stringify(run(),null,2));
