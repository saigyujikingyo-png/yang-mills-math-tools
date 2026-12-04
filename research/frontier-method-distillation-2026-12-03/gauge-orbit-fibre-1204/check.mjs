// Exact finite controls, Node>=18. Not a complete proof checker.
function check(){
const counts={orbit:0,orbit_overlap:0,ward:0,ward_geometry:0,hardy:0,local_likelihood:0,free_spectrum:0,free_pointwise:0,sum_fibre:0,riccati_barrier:0};
function ok(k,v){if(!v)throw Error(k+" "+counts[k]);counts[k]++}
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0n),add=(a,b)=>a.map((x,i)=>x+b[i]),bar=a=>[a[0],-a[1],-a[2],-a[3]],mul=(a,b)=>[a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3],a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1],a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0]],eq=(a,b)=>a.every((x,i)=>x===b[i]),units=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>BigInt(i===j))),mm=(A,B)=>A.map(r=>B[0].map((_,j)=>dot(r,B.map(s=>s[j])))),tr=A=>A[0].map((_,j)=>A.map(r=>r[j])),flatEq=(A,B)=>eq(A.flat(),B.flat());
const L=s=>tr(units.map(a=>s.flatMap(x=>mul(a,x)))),gram=s=>mm(L(s),tr(L(s)));
for(let seed=1;seed<=64;seed++){
 let s=Array.from({length:6},(_,i)=>Array.from({length:4},(_,j)=>BigInt((seed*(i+1)+3*j*j+i*j)%11-5))),p=Array.from({length:6},(_,i)=>Array.from({length:4},(_,j)=>BigInt((seed*(j+1)+2*i*i+i*j)%13-6))),C=gram(s),D=gram(p),LS=L(s),LP=L(p),r=s.reduce((a,x)=>a+dot(x,x),0n);
 let G=mm(tr(LS),LS);ok("orbit",G.every((row,i)=>row.every((v,j)=>v===(i===j?r:0n))));
 for(let a of units.concat(units.map(a=>a.map(v=>-v)))){
  ok("orbit",flatEq(C,gram(s.map(x=>mul(a,x)))));
  let q=s.map(x=>mul(a,x));for(let e=0;e<6;e++)for(let f=0;f<6;f++)ok("orbit",eq(mul(bar(s[f]),s[e]),mul(bar(q[f]),q[e])));
 }
 let A=mm(tr(LS),LP),q=s.reduce((v,x,i)=>add(v,mul(p[i],bar(x))),[0n,0n,0n,0n]),norm=dot(q,q);
 ok("orbit_overlap",flatEq(A,tr(units.map(x=>mul(x,q)))));
 ok("orbit_overlap",dot(A.flat(),A.flat())===4n*norm);
 ok("orbit_overlap",mm(C,D).reduce((s,r,i)=>s+r[i],0n)===4n*norm);
 ok("orbit_overlap",norm<=r*p.reduce((a,x)=>a+dot(x,x),0n));
}
// Ward identity on coupled gauge-invariant quartic polynomials of two stars.
const d=48,mat0=()=>Array.from({length:d},()=>Array(d).fill(0n));
let Bs=[];for(let v=0;v<2;v++)for(let e=0;e<6;e++)for(let f=e;f<6;f++){let B=mat0();for(let j=0;j<4;j++){let a=24*v+4*e+j,b=24*v+4*f+j;B[a][b]+=1n;if(a!==b)B[b][a]+=1n}Bs.push(B)}
for(let seed=1;seed<=12;seed++){
 let z=Array.from({length:d},(_,i)=>BigInt((i*i+seed*(i+1))%17-8)),c=Array(d).fill(0n),T=mat0();
 for(let k=0;k<10;k++){
 let B=Bs[(seed*7+k*11)%Bs.length],D=Bs[(seed*5+k*17+1)%Bs.length],b=B.map(r=>dot(r,z)),a=D.map(r=>dot(r,z)),q=dot(z,b),r=dot(z,a),coef=BigInt((seed+k)%5-2);
 for(let i=0;i<d;i++){c[i]+=2n*coef*(r*b[i]+q*a[i]);for(let j=0;j<d;j++)T[i][j]+=coef*(2n*r*B[i][j]+2n*q*D[i][j]+4n*(b[i]*a[j]+a[i]*b[j]));}
 }
 const applyA=(z,v,j)=>z.map((x,i)=>Math.floor(i/24)!==v?0n:mul(units[j],z.slice(i-i%4,i-i%4+4))[i%4]);
 for(let v=0;v<2;v++){
 let rv=dot(z.slice(24*v,24*v+24),z.slice(24*v,24*v+24)),cv=dot(c.slice(24*v,24*v+24),c.slice(24*v,24*v+24)),vecs=[1,2,3].map(j=>applyA(z,v,j));
 for(let j=1;j<=3;j++){let a=vecs[j-1],b=applyA(c,v,j),ta=T.map(r=>dot(r,a));ok("ward",dot(c,a)===0n);ok("ward",eq(ta,b));ok("ward_geometry",dot(ta,ta)===cv);ok("ward_geometry",dot(a,a)===rv);for(let k=0;k<j-1;k++)ok("ward_geometry",dot(a,vecs[k])===0n);}
 }
}
function gcd(a,b){a=a<0n?-a:a;while(b)[a,b]=[b,a%b];return a}
class Q{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero");if(d<0n){n=-n;d=-d}let g=gcd(n,d);this.n=n/g;this.d=d/g}a(x){return new Q(this.n*x.d+x.n*this.d,this.d*x.d)}s(x){return new Q(this.n*x.d-x.n*this.d,this.d*x.d)}m(x){return new Q(this.n*x.n,this.d*x.d)}v(x){return new Q(this.n*x.d,this.d*x.n)}p(k){return new Q(this.n**BigInt(k),this.d**BigInt(k))}le(x){return this.n*x.d<=x.n*this.d}eq(x){return this.n===x.n&&this.d===x.d}}
const q=n=>new Q(n),O=q(1),Z=q(0),sum=a=>a.reduce((s,x)=>s.a(x),Z),fact=n=>{let x=1n;for(let i=1;i<=n;i++)x*=BigInt(i);return x},bin=(n,k)=>new Q(fact(n),fact(k)*fact(n-k));
// Exact moments under shifted Gaussian (even mixture has same radial moments).
for(let ti=1;ti<=5;ti++)for(let mi=0;mi<=8;mi++){
 let t=new Q(ti,3),mu2=new Q(mi,4),mom=[O];
 for(let k=1;k<=16;k++)mom.push(sum(Array.from({length:k},(_,j)=>{let h=j+1,kap=q(2).p(j).m(q(fact(j))).m(q(24).m(t.p(h)).a(q(h).m(mu2).m(t.p(h-1))));return bin(k-1,j).m(kap).m(mom[k-h])})));
 for(let k=1;k<=8;k++){let I=q(4*k*k).m(mom[2*k-2]),J=q((2*k-1)**2).m(I),R=q(4*k*k).m(mom[2*k-1]);ok("hardy",q(3).m(I).le(J.m(new Q(3,121)).a(R.m(new Q(3,11)).v(t))))}
}
ok("local_likelihood",new Q(4,3).m(new Q(1,31)).eq(new Q(4,93)));
ok("local_likelihood",O.s(new Q(4,93)).eq(new Q(89,93)));
for(let k=0;k<=64;k++)ok("local_likelihood",2n**BigInt(k)<=fact(k+1));
// U_l polynomials and exact Haar axial moment at beta=0.
const mulP=(a,b)=>{let c=Array.from({length:a.length+b.length-1},()=>Z);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]=c[i+j].a(a[i].m(b[j]));return c},evalP=(a,x)=>a.slice().reverse().reduce((s,y)=>s.m(x).a(y),Z);
let U=[[O],[Z,q(2)]];
for(let l=1;l<32;l++){let p=[Z,...U[l].map(x=>q(2).m(x))];for(let i=0;i<U[l-1].length;i++)p[i]=p[i].s(U[l-1][i]);U.push(p)}
function axial(k){if(k%2)return Z;let r=k/2;return new Q(fact(2*r),4n**BigInt(r)*fact(r)*fact(r+1))}
for(let l=1;l<=32;l++){
 let sq=mulP(U[l],U[l]).map(x=>x.v(q((l+1)**2)));
 let moment=Z;
 for(let i=0;i<sq.length;i++){if(i%2){ok("free_spectrum",sq[i].eq(Z));continue}let k=i/2;let v=sum(Array.from({length:k+1},(_,j)=>bin(k,j).m(axial(j)))).v(q(2).p(k));moment=moment.a(sq[i].m(v));}
 ok("free_spectrum",moment.eq(new Q(2,(l+1)**2)));
 for(let j=0;j<=64;j++){let x=new Q(j,64),r=evalP(U[l],x).v(q(l+1));ok("free_pointwise",O.s(x.p(2)).m(new Q(2,3)).le(O.s(r.p(2))))}
}
// Rational sum-fibre controls: construct rational orthogonal s/2 and rho v.
for(let i=1;i<=20;i++){let t=new Q(i,21),r=O.s(t.p(2)).v(O.a(t.p(2))),rho=q(2).m(t).v(O.a(t.p(2))),x=[r,rho,Z,Z],y=[r,rho.m(q(-1)),Z,Z],xp=[r,Z,rho,Z],yp=[r,Z,rho.m(q(-1)),Z];ok("sum_fibre",sum(x.map(z=>z.p(2))).eq(O));ok("sum_fibre",sum(y.map(z=>z.p(2))).eq(O));ok("sum_fibre",sum(xp.map(z=>z.p(2))).eq(O));ok("sum_fibre",sum(yp.map(z=>z.p(2))).eq(O));ok("sum_fibre",x.every((v,j)=>v.a(y[j]).eq(xp[j].a(yp[j]))));ok("sum_fibre",sum(x.map((v,j)=>v.m(y[j]))).eq(sum(xp.map((v,j)=>v.m(yp[j])))));}
let p=new Q(3,11);
for(let a=1;a<=16;a++)for(let j=1;j<=32;j++){let A=new Q(a,8),t=q(j).v(A),h=A.a(O.v(t)),hp=Z.s(O.v(t.p(2)));ok("riccati_barrier",A.p(2).le(hp.a(h.p(2)).s(p.m(h).v(t))))}
return {counts,total:Object.values(counts).reduce((a,b)=>a+b,0),failures:0,scope:"Exact finite algebra, Ward invariant polynomial derivatives, radial Gaussian moments, local likelihood constants, free-link beta=0 spectrum and pointwise phase bound, sum preservation and Riccati barrier. Not a full analytic proof or Wilson continuum certification."}
}
console.log(JSON.stringify(check(),null,2));
