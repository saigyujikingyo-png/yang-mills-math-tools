// Exact finite controls, Node >=18.
function run(){
 function gcd(a,b){a=a<0n?-a:a;while(b)[a,b]=[b,a%b];return a}
 class Q{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero");if(d<0n){n=-n;d=-d}let g=gcd(n,d);this.n=n/g;this.d=d/g}a(b){return new Q(this.n*b.d+b.n*this.d,this.d*b.d)}s(b){return new Q(this.n*b.d-b.n*this.d,this.d*b.d)}m(b){return new Q(this.n*b.n,this.d*b.d)}v(b){return new Q(this.n*b.d,this.d*b.n)}p(k){return new Q(this.n**BigInt(k),this.d**BigInt(k))}eq(b){return this.n===b.n&&this.d===b.d}le(b){return this.n*b.d<=b.n*this.d}}
 const Z=new Q(0),O=new Q(1),q=n=>new Q(n),sum=a=>a.reduce((s,x)=>s.a(x),Z),dot=(a,b)=>sum(a.map((x,i)=>x.m(b[i]))),norm2=a=>dot(a,a),outer=(a,b)=>a.map(x=>b.map(y=>x.m(y))),matadd=(a,b)=>a.map((r,i)=>r.map((x,j)=>x.a(b[i][j]))),sub=(a,b)=>a.map((r,i)=>r.map((x,j)=>x.s(b[i][j]))),scale=(a,b)=>a.map(r=>r.map(x=>x.m(b))),mnorm=A=>sum(A.flat().map(x=>x.p(2))),mean=(p,x)=>sum(p.map((v,i)=>v.m(x[i]))),normalize=a=>{let s=sum(a);return a.map(x=>x.v(s))},Evec=(p,v)=>v[0].map((_,j)=>mean(p,v.map(x=>x[j]))),minus=(a,b)=>a.map((x,i)=>x.s(b[i])),plus=(a,b)=>a.map((x,i)=>x.a(b[i])),EMat=(p,v)=>v[0].map((r,j)=>r.map((_,k)=>mean(p,v.map(x=>x[j][k]))));
 const counts={local_product:0,tower_variance:0,third_tensor:0,negative_drift:0,hermite:0,precision_step:0,weighted_bad:0,spectator_constants:0};
 function ok(k,b){if(!b)throw Error("fail "+k+" "+counts[k]);counts[k]++}
 const eqmat=(a,b)=>a.every((r,i)=>r.every((x,j)=>x.eq(b[i][j])));
 // Bounded two-coordinate product toy, with a three-valued terminal augmentation.
 // X,Y coordinates ±1/2 (variance<=1/4), independent given H. The early observation
 // is an arbitrary randomized garbling of H; it need not be a Gaussian channel.
 const states=Array.from({length:4},(_,i)=>[new Q(i&1?1:-1,2),new Q(i&2?1:-1,2)]);
 for(let seed=1;seed<=64;seed++){
  let pH=normalize([q(seed%11+1),q((seed*3)%13+1),q((seed*7)%17+1)]),rows=[];
  for(let h=0;h<3;h++){
   let p=Array.from({length:4},(_,k)=>normalize([q(1+(seed*(k+1)+h*3)%11),q(1+(seed*(h+2)+k*5)%13)]));
   let lawX=states.map((_,i)=>p[0][i&1].m(p[1][(i>>1)&1])),lawY=states.map((_,i)=>p[2][i&1].m(p[3][(i>>1)&1]));
   let W=states.map((_,i)=>q((seed*i+3*i*i)%13-6)),u=mean(lawX,W),v=mean(lawX,W.map(x=>x.s(u).p(2))),mx=Evec(lawX,states),my=Evec(lawY,states),m=plus(mx,my),pairs=[];
   for(let i=0;i<4;i++)for(let j=0;j<4;j++)pairs.push({p:lawX[i].m(lawY[j]),w:W[i],S:plus(states[i],states[j])});
   const probs=pairs.map(x=>x.p),C=EMat(probs,pairs.map(x=>outer(minus(x.S,m),minus(x.S,m)))),c=Evec(probs,pairs.map(x=>minus(x.S,m).map(y=>y.m(x.w.s(u))))),T=EMat(probs,pairs.map(x=>scale(outer(minus(x.S,m),minus(x.S,m)),x.w.s(u))));
   ok("local_product",norm2(c).le(v.v(q(4))));ok("local_product",mnorm(T).le(v));rows.push({u,v,m,C,c,T,pairs});
  }
  let ell=mean(pH,rows.map(r=>r.v));
  let pObs=Array.from({length:3},(_,h)=>normalize([q(1+(seed+h)%7),q(1+(seed*h+3)%11)]));
  let V=Z,R=Z,Cloc=Z,ElocTensor=Z;
  for(let obs=0;obs<2;obs++){
   let pz=sum(pH.map((p,h)=>p.m(pObs[h][obs]))),pi=pH.map((p,h)=>p.m(pObs[h][obs]).v(pz)),w0=mean(pi,rows.map(r=>r.u)),m0=Evec(pi,rows.map(r=>r.m));
   let direct=rows.flatMap((r,h)=>r.pairs.map(x=>({p:pi[h].m(x.p),w:x.w,S:x.S}))),pp=direct.map(x=>x.p);
   let v=mean(pp,direct.map(x=>x.w.s(w0).p(2))),c=Evec(pp,direct.map(x=>minus(x.S,m0).map(y=>y.m(x.w.s(w0))))),C=EMat(pp,direct.map(x=>outer(minus(x.S,m0),minus(x.S,m0)))),T=EMat(pp,direct.map(x=>scale(outer(minus(x.S,m0),minus(x.S,m0)),x.w.s(w0))));
   let vl=mean(pi,rows.map(x=>x.v)),vc=mean(pi,rows.map(x=>x.u.s(w0).p(2))),cl=Evec(pi,rows.map(x=>x.c)),cc=Evec(pi,rows.map(x=>minus(x.m,m0).map(y=>y.m(x.u.s(w0))))),tl=EMat(pi,rows.map(x=>x.T)),tc=EMat(pi,rows.map(x=>{let d=minus(x.m,m0);return matadd(scale(matadd(x.C,outer(d,d)),x.u.s(w0)),matadd(outer(x.c,d),outer(d,x.c)))}));
   ok("tower_variance",v.eq(vl.a(vc)));ok("tower_variance",plus(cl,cc).every((x,i)=>x.eq(c[i])));ok("third_tensor",eqmat(matadd(tl,tc),T));
   let cv=dot(c,C.map(r=>dot(r,c)));ok("negative_drift",norm2(c).p(2).le(v.m(cv)));
   V=V.a(pz.m(v));R=R.a(pz.m(norm2(c)));Cloc=Cloc.a(pz.m(norm2(cl)));ElocTensor=ElocTensor.a(pz.m(mnorm(tl)));
   // Variance-bias event inequality at the actual observation.
   let N=mean(pp,direct.map(x=>x.w.p(2)));ok("weighted_bad",v.le(N));
  }
  let fullU=mean(pH,rows.map(x=>x.u)),fullV=ell.a(mean(pH,rows.map(x=>x.u.s(fullU).p(2))));ok("tower_variance",ell.le(V)&&V.le(fullV));ok("local_product",Cloc.le(ell.v(q(4))));ok("local_product",ElocTensor.le(ell));
 }
 const fac=n=>{let v=1n;for(let i=2;i<=n;i++)v*=BigInt(i);return v},bin=(n,k)=>new Q(fac(n),fac(k)*fac(n-k)),mom=n=>{if(n%2)return Z;let v=1n;for(let j=1;j<n;j+=2)v*=BigInt(j);return q(v)};
 function conv(a,b){let c=Array.from({length:a.length+b.length-1},()=>Z);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]=c[i+j].a(a[i].m(b[j]));return c}
 const ip=(a,b)=>sum(conv(a,b).map((v,i)=>v.m(mom(i))));
 let H=[[O],[Z,O]];for(let k=1;k<8;k++){let p=[Z,...H[k]];for(let j=0;j<H[k-1].length;j++)p[j]=p[j].s(q(k).m(H[k-1][j]));H.push(p)}
 for(let j=0;j<=8;j++)for(let k=0;k<=8;k++)ok("hermite",ip(H[j],H[k]).eq(j===k?q(fac(k)):Z));
 for(let seed=1;seed<=64;seed++)for(let B of [1,2,3]){
   let beta=q(B*B),s=new Q((seed%17)-8,5),h=Array.from({length:9},(_,i)=>new Q((seed*(i+1)+i*i)%13-6,i+1));
   let p=Array.from({length:9},(_,k)=>sum(h.slice(k).map((x,j)=>x.m(bin(k+j,k)).m(q(B).m(s).p(j)))));
   let m=ip(p,[O]),v=ip(p,p).s(m.p(2)),her=Z;
   for(let k=1;k<=8;k++){
    let coef=ip(p,H[k]),der=sum(h.slice(k).map((x,j)=>x.m(q(fac(k+j)/fac(j))).m(q(B).p(k+j)).m(s.p(j)).m(mom(0)))); // independent derivative of the Gaussian-convolved polynomial below
    let realder=sum(h.map((x,j)=>j<k?Z:sum(Array.from({length:j-k+1},(_,g)=>x.m(bin(j,g)).m(q(fac(j-g)/fac(j-g-k))).m(q(B).p(j-g)).m(s.p(j-g-k)).m(mom(g))))));
    ok("hermite",realder.eq(q(B).p(k).m(coef)));
    her=her.a(realder.p(2).v(beta.p(k).m(q(fac(k)))));
   }
   ok("hermite",her.eq(v));
   let w=new Q(seed%9-4,3);
   let diff=p.slice();diff[0]=diff[0].s(w);
   ok("hermite",ip(diff,diff).eq(w.s(m).p(2).a(her)));
 }
 // Exact quadratic likelihood decomposition, including non-diagonal deterministic caps.
 let vecs=Array.from({length:16},(_,i)=>[new Q((i%4)-2,3),new Q(Math.floor(i/4)-2,5)]),mv=(A,x)=>A.map(r=>dot(r,x));
 for(let beta0=1;beta0<=8;beta0++)for(let seed=0;seed<=8;seed++){
   let beta=q(beta0),d0=new Q(seed,8).m(beta),d1=new Q(8-seed,16).m(beta),R=[[new Q(3,5),new Q(-4,5)],[new Q(4,5),new Q(3,5)]];
   let B=R.map((r,i)=>R.map((s,j)=>r[0].m(s[0]).m(d0).a(r[1].m(s[1]).m(d1))));
   for(let i=0;i<16;i++)for(let j=0;j<16;j++){let x=vecs[i],y=vecs[j],S=plus(x,y),orig=beta.m(dot(x,y)).s(dot(S,mv(B,S)).v(q(2))),split=beta.m(dot(x,y)).s(dot(x,mv(B,y))).s(dot(x,mv(B,x)).a(dot(y,mv(B,y))).v(q(2)));ok("precision_step",orig.eq(split))}
 }
 // Analytic constants used for spectator lower bound, not proof by simulation.
 ok("spectator_constants",q(7).le(sum(Array.from({length:6},(_,k)=>q(2).p(k).v(q(fac(k)))))));
 ok("spectator_constants",q(7).v(q(2)).m(new Q(3,5)).eq(new Q(21,10)));
 ok("spectator_constants",q(2).le(new Q(21,10)));
 return {counts,total:Object.values(counts).reduce((s,v)=>s+v,0),failures:0,scope:"Executed finite rational checks of fixed-augmentation towers, centered tensor decomposition, Riccati negative drift algebra, Gaussian polynomial Hermite Parseval and precision likelihood algebra. Not an adaptive filtering SDE proof replay, interacting Wilson data, or uniform physical estimate."};
}
console.log(JSON.stringify(run(),null,2));
