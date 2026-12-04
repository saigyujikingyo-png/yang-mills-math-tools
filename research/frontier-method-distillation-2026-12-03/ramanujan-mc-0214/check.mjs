// Node >=18; exact arithmetic, no external dependencies.
function run(){
 function gcd(a,b){if(a<0n)a=-a;while(b)[a,b]=[b,a%b];return a}
 class Q{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero denominator");if(d<0n){n=-n;d=-d}let g=gcd(n,d);this.n=n/g;this.d=d/g}
 a(x){return new Q(this.n*x.d+x.n*this.d,this.d*x.d)} s(x){return new Q(this.n*x.d-x.n*this.d,this.d*x.d)} m(x){return new Q(this.n*x.n,this.d*x.d)} v(x){return new Q(this.n*x.d,this.d*x.n)}
 p(k){return new Q(this.n**BigInt(k),this.d**BigInt(k))} neg(){return new Q(-this.n,this.d)} abs(){return this.n<0n?this.neg():this} eq(x){return this.n===x.n&&this.d===x.d} le(x){return this.n*x.d<=x.n*this.d}}
 const Z=new Q(0),O=new Q(1),B=new Q(2),q=x=>new Q(x),sum=a=>a.reduce((s,x)=>s.a(x),Z),fact=n=>{let x=1n;for(let j=2;j<=n;j++)x*=BigInt(j);return x},bit=(x,i)=>(x>>i)&1;
 const counts={reference:0,positive_tensor:0,haar:0,pfaffian:0,layer_resolvent:0,block_degree:0,block_measurement:0};function ok(k,b){if(!b)throw Error(k+" "+counts[k]);counts[k]++}
 const pf=w=>bit(w,0)*bit(w,5)^bit(w,1)*bit(w,4)^bit(w,2)*bit(w,3),par=(a,b)=>{let s=0;for(let j=0;j<6;j++)s^=bit(a,j)*bit(b,j);return s};
 for(let h=0;h<64;h++){let x=0;for(let w=0;w<64;w++)x+=(-1)**(pf(w)^par(w,h));ok("pfaffian",x===8*(-1)**pf(h))}
 // Positive mixtures of products provide explicit positive twists and a bounded paired sign.
 for(let t=0;t<30;t++){
   let zs=Array.from({length:64},(_,w)=>q([0,1,2].reduce((acc,s)=>{let f=1;for(let i=0;i<6;i++)f*=bit(w,i)?1+(t+3*i+s)%3:4+(t+3*i+s)%3;return acc+f},0)));
   let W=sum(zs),R=sum(zs.map((x,w)=>pf(w)?x.neg():x));ok("reference",W.le(q(8).m(R)));
   for(let j=0;j<6;j++){
     let e=zs.map((_,w)=>new Q((3*w+t+j)%11-5,2000));
     let delta=sum(zs.map((x,w)=>x.m(e[w].abs()))).v(W),diff=sum(zs.map((x,w)=>x.m(e[w]).m(q(pf(w)?-1:1)))).abs().v(R);
     ok("reference",diff.le(q(8).m(delta)));ok("reference",q(8).m(delta).le(new Q(1,2)));
   }
 }
 // Exact polynomial weights and positive character coefficients, χ1 χ_l=χ_(l+1)+χ_(l−1).
 const P=(x,M)=>{let a=O,s=O;for(let j=1;j<=M;j++){a=a.m(x).v(q(j));s=s.a(a)}return s};
 for(let bn=0;bn<=8;bn++)for(let M=0;M<=9;M++){
   const beta=new Q(bn,2);
   let bs=Array.from({length:M+1},(_,k)=>beta.p(k).v(new Q(fact(k))).m(P(beta,M-k)));
   let cp=[O],cs=Array.from({length:M+1},()=>Z);
   for(let k=0;k<=M;k++){
     for(let l=0;l<cp.length;l++)cs[l]=cs[l].a(bs[k].m(cp[l]).v(B.p(k)));
     let cn=Array.from({length:cp.length+1},()=>Z);cp.forEach((x,i)=>{cn[i+1]=cn[i+1].a(x);if(i>0)cn[i-1]=cn[i-1].a(x)});cp=cn;
   }
   ok("positive_tensor",cs.every(x=>Z.le(x)));
   ok("positive_tensor",sum(cs.map((x,l)=>x.m(q(l+1)))).eq(P(beta.m(B),M)));
   ok("positive_tensor",sum(cs.map((x,l)=>x.m(q((l+1)*(-1)**l)))).eq(O));
   ok("positive_tensor",sum(cs.map((x,l)=>l%2?Z:x.m(q((-1)**(l/2))))).eq(P(beta,M)));
   ok("positive_tensor",sum(bs).eq(P(beta.m(B),M)));
 }
 // Bound exp(x) above by a rational Taylor+geometric remainder, test the rational Poisson-tail cutoff.
 for(let bn=0;bn<=10;bn++)for(let j=0;j<=8;j++){
   let beta=new Q(bn,2),x=beta.m(new Q(j,4)),M=2*bn+8,L=60;
   let upper=P(x,L).a(x.p(L+1).v(new Q(fact(L+1))).v(O.s(x.v(q(L+2)))));
   let delta=new Q(1,2n**9n); // M+1−2ceil(2β)=9.
   ok("positive_tensor",O.s(delta).m(upper).le(P(x,M)));
 }
 function df(k){let x=1n;for(let j=1;j<=k;j++)x*=BigInt(2*j-1);return x}
 function moment(rs){let K=rs.reduce((a,b)=>a+b,0);return new Q(rs.reduce((a,b)=>a*df(b),1n),2n**BigInt(K)*fact(K+1))}
 for(let a=0;a<=6;a++)for(let b=0;b<=4;b++)for(let c=0;c<=3;c++)for(let d=0;d<=2;d++){let r=[a,b,c,d];ok("haar",sum(r.map((_,i)=>moment(r.map((x,j)=>x+(j===i?1:0))))).eq(moment(r)))}
 for(let k=0;k<=12;k++){let catalan=new Q(fact(2*k),fact(k)*fact(k+1));ok("haar",moment([k,0,0,0]).eq(catalan.v(q(4).p(k))))}
 // Scalar resolvent optimum and finite geometric polynomial cost.
 for(let i=0;i<=64;i++)for(let j=1;j<=12;j++){
   let t=new Q(i,64),eps=new Q(j,12),p=O.v(O.s(O.s(eps).m(t))),energy=O.s(O.s(t).m(p)).p(2).a(eps.m(t).m(O.s(t)).m(p.p(2))),target=eps.m(t).v(O.s(O.s(eps).m(t)));
   ok("layer_resolvent",energy.eq(target));let u=p.a(new Q(j-6,5)),e=O.s(O.s(t).m(u)).p(2).a(eps.m(t).m(O.s(t)).m(u.p(2)));ok("layer_resolvent",target.le(e));
   let pn=sum(Array.from({length:j},(_,k)=>t.p(k)));ok("layer_resolvent",t.m(O.s(t)).m(pn.p(2)).le(q(j)));ok("layer_resolvent",O.s(O.s(t).m(pn)).eq(t.p(j)));
 }
 // Correlated 3-spin cyclic example. Same static target, exact middle-layer correction.
 for(let r=0;r<10;r++){
   let rho=new Q(r,10),xs=Array.from({length:8},(_,i)=>[0,1,2].map(k=>bit(i,k)?1:-1)),weights=xs.map(x=>O.a(rho.m(q(x[0]*x[1]+x[1]*x[2]+x[2]*x[0]))).v(q(8)));
   let g=xs.map(x=>q(x[0]+2*x[1]+x[0]*x[2]).s(rho)),m=xs.map(x=>q(x[0]+x[1]+x[2]+x[0]*x[1]+x[1]*x[2]+x[2]*x[0]).s(q(3).m(rho)));
   const ip=(a,b)=>sum(weights.map((w,i)=>w.m(a[i]).m(b[i]))),E=a=>xs.map(x=>sum(xs.map((y,i)=>y[0]===x[0]?weights[i].m(a[i]):Z)).m(B));
   const S=a=>xs.map((x,i)=>a[i].m(B).a(a[xs.findIndex(y=>y[0]===x[1]&&y[1]===x[2]&&y[2]===x[0])]).a(a[xs.findIndex(y=>y[0]===x[2]&&y[1]===x[0]&&y[2]===x[1])]).v(q(4)));
   let old=E(g),t=O.a(rho).v(B);
   for(let e=1;e<=5;e++){let eps=new Q(e,5),w=old.map(x=>x.v(O.s(O.s(eps).m(t)))),gw=g.map((x,i)=>x.a(S(w)[i]).s(w[i])),Ew=E(gw),cor=S(w).map((x,i)=>x.s(E(S(w))[i])),bound=ip(old,old).m(eps.m(t).v(O.s(O.s(eps).m(t))));
     ok("layer_resolvent",ip(m,g).eq(ip(m,gw)));ok("layer_resolvent",ip(Ew,Ew).a(eps.m(ip(cor,cor))).le(bound));
   }
 }
 // Walsh diagonalization of commuting conditional block projections, two target columns.
 const mul=(a,b)=>[[a[0][0].m(b[0][0]).a(a[0][1].m(b[1][0])),a[0][0].m(b[0][1]).a(a[0][1].m(b[1][1]))],[a[1][0].m(b[0][0]).a(a[1][1].m(b[1][0])),a[1][0].m(b[0][1]).a(a[1][1].m(b[1][1]))]],sub=(a,b)=>a.map((r,i)=>r.map((x,j)=>x.s(b[i][j]))),scale=(a,t)=>a.map(r=>r.map(x=>x.m(t))),det=a=>a[0][0].m(a[1][1]).s(a[0][1].m(a[1][0])),psd=a=>Z.le(a[0][0])&&Z.le(a[1][1])&&Z.le(det(a))&&a[0][1].eq(a[1][0]),inv=a=>scale([[a[1][1],a[0][1].neg()],[a[1][0].neg(),a[0][0]]],O.v(det(a)));
 const pop=x=>{let c=0;while(x){c+=x&1;x>>=1}return c};
 for(let n=2;n<=6;n++)for(let seed=1;seed<=24;seed++){
   let coeff=Array.from({length:2**n},(_,s)=>[q((s*3+seed)%7-3),q((s*seed+5)%11-5)]);
   const G=f=>[0,1].map(i=>[0,1].map(j=>sum(coeff.map((r,s)=>r[i].m(r[j]).m(f(pop(s)))))));
   let V=G(k=>q(k?1:0)),A1=G(k=>q(k)),A2=G(k=>q(k*k));ok("block_degree",psd(sub(V,scale(A1,new Q(1,n)))));ok("block_degree",psd(sub(scale(A1,q(n)),A2)));
   if(det(A2).n>0n)ok("block_degree",psd(sub(V,mul(mul(A1,inv(A2)),A1))));
   for(let j=1;j<=8;j++){let p=new Q(j,8),N=G(k=>O.s(O.s(p).p(k)));ok("block_degree",psd(sub(V,N)));ok("block_degree",psd(sub(N,sub(scale(A1,p),scale(sub(A2,A1),p.p(2).v(B))))));}
 }
 // Exact double-difference readout for two independent fair blocks, with all other bits fixed.
 for(let n=2;n<=5;n++)for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
   let coeff=Array.from({length:2**n},(_,s)=>q((s*7+3)%11-5)),F=x=>sum(coeff.map((c,s)=>c.m(q((-1)**par(x,s))))),values=[];
   for(let x=0;x<2**n;x++)for(let a=0;a<2;a++)for(let b=0;b<2;b++){
     let xa=(x&~(1<<i))|(a<<i),xb=(x&~(1<<j))|(b<<j),xab=(xa&~(1<<j))|(b<<j);
     values.push(F(x).s(F(xa)).s(F(xb)).a(F(xab)).p(2))
   }
   let expected=sum(coeff.filter((_,s)=>bit(s,i)&&bit(s,j)).map(c=>c.p(2))).m(q(4));
   ok("block_measurement",sum(values).v(q(values.length)).eq(expected));
 }
 return {counts,total:Object.values(counts).reduce((a,b)=>a+b,0),failures:0,scope:"Exact finite algebra, rational cutoff/character/moment/Fourier checks, finite translation and product conditional examples; not 4D Wilson sampling, tensor contraction, Lean replay, or physical gap proof."};
}
console.log(JSON.stringify(run(),null,2));
