// Node >=18; exact arithmetic.
function run(){
 function gcd(a,b){if(a<0n)a=-a;while(b)[a,b]=[b,a%b];return a}
 class Q{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error("division by zero");if(d<0n){n=-n;d=-d}let g=gcd(n,d);this.n=n/g;this.d=d/g}a(b){return new Q(this.n*b.d+b.n*this.d,this.d*b.d)}s(b){return new Q(this.n*b.d-b.n*this.d,this.d*b.d)}m(b){return new Q(this.n*b.n,this.d*b.d)}v(b){return new Q(this.n*b.d,this.d*b.n)}p(k){return new Q(this.n**BigInt(k),this.d**BigInt(k))}eq(b){return this.n===b.n&&this.d===b.d}le(b){return this.n*b.d<=b.n*this.d}}
 const O=new Q(1),Z=new Q(0),q=n=>new Q(n),sum=a=>a.reduce((s,x)=>s.a(x),Z);
 let counts={tilt_variance:0,relative_tensor:0,centered_projection:0,derivative_scalar_budget:0};function ok(k,b){if(!b)throw Error("failed "+k+" "+counts[k]);counts[k]++}
 for(let rr of [1,2,3,4,6,8,12,16,24,32,40,48,64,96,128,192,240]){
   let r=new Q(rr,4),x=r.p(2).v(q(4)),a=O,b=r.v(q(4)),z=a,m=b;
   for(let k=1;k<=112;k++){a=a.m(x).v(q(k*(k+1)));b=b.m(x).v(q(k*(k+2)));z=z.a(a);m=m.a(b)}
   let ra=x.v(q(113*114)),rb=x.v(q(113*115)),zu=z.a(a.m(ra).v(O.s(ra))),mu=m.a(b.m(rb).v(O.s(rb))),lo=m.v(zu),hi=mu.v(z);
   let E2lo=O.s(q(3).m(hi).v(r)),E2hi=O.s(q(3).m(lo).v(r)),varlo=E2lo.s(hi.p(2)),c=O.v(q(131072).m(O.a(r).p(2)));
   ok("tilt_variance",c.le(varlo));ok("tilt_variance",hi.p(2).v(E2lo).le(O.s(c)));ok("tilt_variance",lo.p(2).v(E2hi).le(hi.p(2).v(E2lo)));
 }
 // Finite exact independent-coordinate models: tensor constant-projection norm is the product.
 // Each discrete link lies on +/- coordinate axes in S^3, with asymmetric weights only along q0.
 for(let seed=1;seed<=24;seed++){
   let states=Array.from({length:8},(_,i)=>Array.from({length:4},(_,j)=>q(j===Math.floor(i/2)?(i%2?-1:1):0)));
   let laws=[0,1,2].map(e=>{let ws=states.map((_,i)=>q(i<2?1+((seed+e*2+i*3)%13):1+e));let s=sum(ws);return ws.map(w=>w.v(s))});
   const means=laws.map(l=>sum(l.map((p,i)=>p.m(states[i][0])))),mom2=laws.map(l=>sum(l.map((p,i)=>p.m(states[i][0].p(2))))),alpha=means.reduce((s,u,e)=>s.m(u.p(2).v(mom2[e])),O);
   let gmean=Z,g2=Z;
   let coeff=Array.from({length:64},(_,i)=>q((seed*7+i*3)%17-8));
   function g(a,b,c){let x=Z;for(let i=0;i<4;i++)for(let j=0;j<4;j++)for(let k=0;k<4;k++)x=x.a(coeff[16*i+4*j+k].m(a[i]).m(b[j]).m(c[k]));return x}
   for(let i=0;i<8;i++)for(let j=0;j<8;j++)for(let k=0;k<8;k++){let v=g(states[i],states[j],states[k]),p=laws[0][i].m(laws[1][j]).m(laws[2][k]);gmean=gmean.a(p.m(v));g2=g2.a(p.m(v.p(2)))}
   ok("relative_tensor",gmean.p(2).le(alpha.m(g2)));
   let vmean=means.reduce((a,b)=>a.m(b),O),v2=mom2.reduce((a,b)=>a.m(b),O);
   ok("relative_tensor",vmean.p(2).eq(alpha.m(v2)));
 }
 // Centering contraction: if ||P g||²≤A||g||² and same mean, centering preserves A.
 for(let ai=1;ai<=32;ai++)for(let gi=1;gi<=16;gi++)for(let mi=0;mi<=4;mi++){
   let A=new Q(ai,32),g=q(gi),m=A.m(g).m(new Q(mi,4)),p=A.m(g);ok("centered_projection",p.s(m).le(A.m(g.s(m))))
 }
 // For true scalar eigenstate P w=lambda w, the link gradient loss budget obtained from (S) is exact algebra.
 for(let i=1;i<=32;i++){let l=new Q(i,32);ok("derivative_scalar_budget",O.s(l.p(2)).v(l.p(2)).eq(O.v(l.p(2)).s(O)))}
 return {counts,total:Object.values(counts).reduce((a,b)=>a+b,0),failures:0,scope:"Rigorous Bessel ratio/variance interval controls at stated r, exact independent finite quaternion tensor models and scalar centering algebra. Not new Wilson simulation or full proof verification."};
}
console.log(JSON.stringify(run(),null,2));

