// Exact finite controls, Node>=18.
function run(){
function gcd(a,b){a=a<0n?-a:a;while(b)[a,b]=[b,a%b];return a}
class Q{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero denominator");if(d<0n){n=-n;d=-d}let g=gcd(n,d);this.n=n/g;this.d=d/g}
a(b){return new Q(this.n*b.d+b.n*this.d,this.d*b.d)}s(b){return new Q(this.n*b.d-b.n*this.d,this.d*b.d)}m(b){return new Q(this.n*b.n,this.d*b.d)}v(b){return new Q(this.n*b.d,this.d*b.n)}p(k){return k>=0?new Q(this.n**BigInt(k),this.d**BigInt(k)):new Q(this.d**BigInt(-k),this.n**BigInt(-k))}le(b){return this.n*b.d<=b.n*this.d}eq(b){return this.n===b.n&&this.d===b.d}}
const O=new Q(1),Z=new Q(0),q=n=>new Q(n),sum=a=>a.reduce((s,v)=>s.a(v),Z);
const counts={bessel:0,gaussian:0,heterogeneous:0,strong_field:0};
function ok(k,b){if(!b)throw Error(k+" "+counts[k]);counts[k]++}
const fac=n=>{let f=1n;for(let i=2;i<=n;i++)f*=BigInt(i);return f};
for(let r0 of [1,2,4,8,12,16,24,32,40,48,64,96,128,192,240]){
 let r=new Q(r0,4),s=r.p(2).v(q(4)),N=112;
 function series(n){let a=new Q(1,fac(n)),v=a;for(let i=1;i<=N;i++){a=a.m(s).v(q(i*(i+n)));v=v.a(a)}let ratio=s.v(q((N+1)*(N+n+1)));return [v,v.a(a.m(ratio).v(O.s(ratio)))]}
 let b=series(1),v=series(2),lo=r.v(q(2)).m(v[0]).v(b[1]),hi=r.v(q(2)).m(v[1]).v(b[0]);
 ok("bessel",O.s(q(2).v(r)).le(lo));ok("bessel",hi.le(O));
 let derivLo=O.s(hi.p(2)).s(q(3).m(hi).v(r)),derivHi=O.s(lo.p(2)).s(q(3).m(lo).v(r));
 ok("bessel",Z.le(derivLo));ok("bessel",derivHi.le(lo.v(r)));ok("bessel",hi.v(r).le(O.v(r)));
 let oldLo=lo,oldHi=hi;
 for(let l=2;l<=5;l++){let u=series(l+1),a=r.v(q(2)).p(l).m(u[0]).v(b[1]),c=r.v(q(2)).p(l).m(u[1]).v(b[0]);ok("bessel",Z.le(a)&&a.le(c)&&c.le(oldLo));oldLo=a;oldHi=c}
}
const mm=(A,B)=>A.map(r=>B[0].map((_,j)=>sum(r.map((v,k)=>v.m(B[k][j]))))),eye=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?O:Z)),sub=(A,B)=>A.map((r,i)=>r.map((v,j)=>v.s(B[i][j]))),scale=(A,c)=>A.map(r=>r.map(x=>x.m(c)));
function inv(A){let n=A.length,a=A.map((r,i)=>r.concat(eye(n)[i]));for(let i=0;i<n;i++){let h=a.findIndex((r,k)=>k>=i&&r[i].n!==0n);if(h<0)throw Error("singular");[a[i],a[h]]=[a[h],a[i]];let v=a[i][i];a[i]=a[i].map(x=>x.v(v));for(let k=0;k<n;k++)if(k!==i){let v=a[k][i];a[k]=a[k].map((x,j)=>x.s(v.m(a[i][j])));}}return a.map(r=>r.slice(n))}
for(let R=2;R<=4;R++)for(let d=1;d<=3;d++)for(let n of [2,4,8]){
 let l=new Q(n,n+1),mu=O.s(l).p(2).v(l),N=2*R-1,mid=R-1;
 let A=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>i===j?q(2).a(mu):Math.abs(i-j)===1?q(-1):Z));
 let D=A.map((r,i)=>r.map((v,j)=>i===j?v.a(q(2*d)):v)),Ai=inv(A),Di=inv(D),K=sub(eye(N),scale(mm(A,Di),new Q(1,2))),G=l.v(O.s(l.p(2))),V=Ai[mid][mid].v(G);
 ok("gaussian",V.eq(O.s(l.p(2*R)).v(O.a(l.p(2*R)))));
 let T1=Di[mid][mid].v(q(2).m(G));ok("gaussian",T1.eq(mm(Ai,sub(eye(N),K))[mid][mid].v(G)));
 let L=l.p(-1).s(l).v(q(2));
 ok("gaussian",L.v(q(2*d+4).a(mu)).le(T1));ok("gaussian",T1.le(L.v(q(2*d).a(mu))));
 let Kp=eye(N),last=Z;
 for(let m=1;m<=8;m++){Kp=mm(Kp,K);let T=mm(Ai,sub(eye(N),Kp))[mid][mid].v(G);ok("gaussian",last.le(T)&&T.le(V));ok("gaussian",T.le(q(m).m(T1)));ok("gaussian",T.p(2).le(L.p(2).m(new Q(4*m,d))));last=T;}
}
for(let seed=0;seed<64;seed++){
 let n=6,cs=Array.from({length:n},(_,i)=>new Q(1+(seed+3*i)%9,10)),ls=cs.map((c,i)=>O.s(c).m(new Q(1+(seed*i+3)%5,5)));
 for(let mask=0;mask<2**n;mask++){let p=O,t=O;for(let i=0;i<n;i++)if(mask>>i&1){p=p.m(O.s(cs[i]));t=t.m(ls[i])}ok("heterogeneous",t.le(p));}
}
for(let a=4;a<=10;a++)for(let b=4;b<=10;b++){let c=O.s(new Q(4,(a-1)*(b-1)));ok("strong_field",new Q(5,9).le(c));}
return {counts,total:Object.values(counts).reduce((s,x)=>s+x,0),failures:0,scope:"Exact rational Bessel ratio/variance enclosures at stated r, Gaussian time precision matrix identities and bounds, heterogeneous product spectral coefficients and strong-field constants. Not full mathematical proof review or Wilson Monte Carlo."};
}
console.log(JSON.stringify(run(),null,2));
