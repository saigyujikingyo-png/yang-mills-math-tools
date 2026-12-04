// Finite exact controls; Node >=18.
function run(){
function gcd(a,b){a=a<0n?-a:a;while(b)[a,b]=[b,a%b];return a}
class Q{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero denominator");if(d<0n){n=-n;d=-d}let g=gcd(n,d);this.n=n/g;this.d=d/g}a(b){return new Q(this.n*b.d+b.n*this.d,this.d*b.d)}s(b){return new Q(this.n*b.d-b.n*this.d,this.d*b.d)}m(b){return new Q(this.n*b.n,this.d*b.d)}v(b){return new Q(this.n*b.d,this.d*b.n)}p(k){return new Q(this.n**BigInt(k),this.d**BigInt(k))}le(b){return this.n*b.d<=b.n*this.d}eq(b){return this.n===b.n&&this.d===b.d}val(){return Number(this.n)/Number(this.d)}}
const O=new Q(1),Z=new Q(0),q=n=>new Q(n),sum=a=>a.reduce((s,x)=>s.a(x),Z),dot=(a,b)=>sum(a.map((v,i)=>v.m(b[i])));let counts={chord_geometry:0,field_weight:0,beta_integral:0,thermal_arc:0,coarse_convexity:0};function ok(k,b){if(!b)throw Error(k+" check "+counts[k]);counts[k]++}
let points=[];for(let i=-4;i<=4;i++)for(let j=-4;j<=4;j++)if(i*i+j*j<25)points.push([new Q(i,5),new Q(j,5)]);
for(let i=0;i<points.length;i+=2)for(let j=0;j<points.length;j+=3)for(let k=1;k<8;k++){let x=points[i],y=points[j],t=new Q(k,8),v=O.s(t),tau=t.m(v),z=x.map((a,l)=>v.m(a).a(t.m(y[l]))),d=y.map((a,l)=>a.s(x[l])),A=O.s(dot(x,x)),B=O.s(dot(y,y)),C=dot(d,d),u=O.a(z[0]),D=C.a(dot(z,d).p(2).v(O.s(dot(z,z)))),cap=A.v(q(4).m(v)).a(B.v(q(4).m(t))).a(C.v(q(4).m(tau)));
ok("chord_geometry",D.le(cap));ok("chord_geometry",tau.m(cap).le(O));ok("chord_geometry",tau.p(2).m(cap).le(u));ok("chord_geometry",D.p(2).m(tau.p(3)).le(u));
}
for(let i=0;i<=40;i++)for(let j=0;j<=40;j++){let s=new Q(i,8),u=new Q(j,20),r=s.s(O).p(2).a(q(2).m(s).m(u));ok("field_weight",u.v(q(2)).le(r))}
let r1=new Q(840897,1000000),r3=new Q(594604,1000000);
ok("beta_integral",O.v(q(2)).le(r1.p(4)));ok("beta_integral",O.v(q(8)).le(r3.p(4)));
function integ(a){let coef=O,ss=Z;for(let k=0;k<=20;k++){ss=ss.a(coef.v(q(2).p(k)).v(q(k).a(a)));coef=coef.m(q(k).a(O.s(a))).v(q(k+1));}return ss.a(O.v(q(2).p(20)).v(q(21).a(a)));}
let I=q(2).m(r1).m(integ(new Q(1,4))).a(q(4).m(r3).m(integ(new Q(3,4))));
let rootHalfUpper=new Q(707107,1000000);
ok("beta_integral",O.v(q(2)).le(rootHalfUpper.p(2)));ok("beta_integral",I.p(2).m(rootHalfUpper).le(q(83)));ok("beta_integral",I.le(new Q(10806,1000)));
function psd(A){return Z.le(A[0][0])&&Z.le(A[1][1])&&A[0][1].eq(A[1][0])&&A[0][1].p(2).le(A[0][0].m(A[1][1]))}
const add=(a,b)=>a.map((r,i)=>r.map((x,j)=>x.a(b[i][j]))),scale=(a,c)=>a.map(r=>r.map(x=>x.m(c))),sub=(a,b)=>a.map((r,i)=>r.map((x,j)=>x.s(b[i][j]))),outer=x=>x.map(a=>x.map(b=>a.m(b))),zero=[[Z,Z],[Z,Z]];
for(let seed=1;seed<=40;seed++){
 let ls=[O,new Q(3,4),new Q(1,2),new Q(1,4)],cap=new Q(3,4),coefs=Array.from({length:4},(_,r)=>Array.from({length:4},(_,k)=>[q((seed+3*r+k)%7-3),q((seed*r+2*k)%9-4)]));
 const F=(s,m)=>{let out=zero;for(let r=0;r<4;r++)for(let k=0;k<4;k++)out=add(out,scale(outer(coefs[r][k]),ls[r].p(s).m(ls[k].p(m))));return out};
 const G=m=>coefs[0].reduce((z,x,k)=>add(z,scale(outer(x),ls[k].p(m))),zero);
 for(let s=1;s<=3;s++)for(let t=1;t<=3;t++){let m=seed%5,short=F(s,m),long=F(s+t,m),g=G(m),p=cap.p(t),lower=scale(sub(long,scale(short,p)),O.v(O.s(p)));
 ok("thermal_arc",psd(sub(long,g)));ok("thermal_arc",psd(sub(g,lower)));
 let ds=sub(F(s,m),F(s,m+2)),dl=sub(F(s+t,m),F(s+t,m+2)),dg=sub(G(m),G(m+2)),low=scale(sub(dl,scale(ds,p)),O.v(O.s(p)));
 ok("thermal_arc",psd(ds));ok("thermal_arc",psd(sub(dl,dg)));ok("thermal_arc",psd(sub(dg,low)));}
 const m=j=>sum(ls.slice(1).map((l,i)=>q(1+(seed+i*3)%7).m(l.p(2*j))));
 for(let N=1;N<=4;N++)for(let b=1;b<=3;b++){let ratio=m(N+b).v(m(N));for(let s=0;s<=N;s++)for(let j=1;j<=N+b-s;j++)ok("coarse_convexity",m(s+j).v(m(s)).p(b).le(ratio.p(j)))}
}
return {counts,total:Object.values(counts).reduce((s,v)=>s+v,0),failures:0,I0_upper:I.val(),C_upper:I.p(2).m(rootHalfUpper).val(),scope:"Exact rational disk chord geometry/field weights, beta integral interval, thermal positive matrix extraction and coarse scalar convexity. Does not verify all analytic proof or real 4D data."};
}
console.log(JSON.stringify(run(),null,2));
