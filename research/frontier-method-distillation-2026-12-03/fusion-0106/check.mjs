// Node.js >=18; exact rational and F2 tests; no Wilson chains or Lean.
function gcd(a,b){if(a<0n)a=-a;while(b){[a,b]=[b,a%b]}return a}
class Q{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero denominator");if(d<0n){n=-n;d=-d}let g=gcd(n,d);this.n=n/g;this.d=d/g}
add(x){return new Q(this.n*x.d+x.n*this.d,this.d*x.d)}
sub(x){return new Q(this.n*x.d-x.n*this.d,this.d*x.d)}
mul(x){return new Q(this.n*x.n,this.d*x.d)}
div(x){return new Q(this.n*x.d,this.d*x.n)}
pow(k){return new Q(this.n**BigInt(k),this.d**BigInt(k))}
le(x){return this.n*x.d<=x.n*this.d}
lt(x){return this.n*x.d<x.n*this.d}
eq(x){return this.n===x.n&&this.d===x.d}
}
function run(){
let counts={corner:0,permutation:0,character_projection:0,selector_classification:0,gaussian_bridge:0,other:0};
function test(key,b){if(!b)throw Error("failed "+key+" after "+counts[key]);counts[key]++}
const one=new Q(1),two=new Q(2),f=u=>u.pow(2).div(two.mul(one.sub(u).pow(2))),g=u=>two.mul(u).sub(u.pow(2).div(two)),F=u=>f(g(g(g(u))));
for(const [d,C] of [[64,40],[48,43]]){
 const u0=new Q(1,d);
 test("corner",F(u0).lt(new Q(C).mul(u0.pow(2))));
 test("corner",new Q(C).mul(u0).lt(one));
 test("corner",new Q(15,C).div(one.sub(new Q(15).mul(u0))).lt(one));
 for(let k=1;k<=512;k++){
  let u=new Q(k,512*d),a=u;
  for(let j=0;j<3;j++){
   test("corner",one.sub(one.sub(a).pow(2).mul(one.sub(f(a)))).eq(g(a)));
   a=g(a);
  }
  test("corner",a.eq(two.mul(one.sub(one.sub(u.div(two)).pow(8)))));
  test("corner",F(u).le(new Q(C).mul(u.pow(2))));
 }
}
const edges=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
const ei=(a,b)=>edges.findIndex(([x,y])=>x===Math.min(a,b)&&y===Math.max(a,b));
const bit=(w,i)=>(w>>i)&1;
const pf=w=>(bit(w,0)*bit(w,5)^bit(w,1)*bit(w,4)^bit(w,2)*bit(w,3));
const perm=a=>a.length===0?[[]]:a.flatMap((x,i)=>perm(a.filter((_,j)=>i!==j)).map(p=>[x,...p]));
const perms=perm([0,1,2,3]);
const rotate=(w,p)=>edges.reduce((s,[a,b],i)=>s|(bit(w,i)<<ei(p[a],p[b])),0);
for(const p of perms)for(let w=0;w<64;w++)test("permutation",pf(w)===pf(rotate(w,p)));
function pack(i,k,m){let out=0,others=[0,1,2,3].filter(j=>i!==j);others.forEach((j,l)=>{let c=others.filter(a=>a!==j);out|=bit(k,l)<<ei(i,j);out|=bit(m,l)<<ei(c[0],c[1]);});return out}
const dot=(k,m)=>bit(k,0)*bit(m,0)^bit(k,1)*bit(m,1)^bit(k,2)*bit(m,2);
for(let i=0;i<4;i++)for(let m=0;m<8;m++)for(let q=0;q<8;q++)for(let eps=0;eps<2;eps++){
 let z=0;
 for(let k=0;k<8;k++)z+=(-1)**(eps*pf(pack(i,k,m))^dot(k,q));
 test("character_projection",z===(q===(eps?m:0)?8:0));
}
let symmetric=[];
for(let coeff=0;coeff<8;coeff++){
 const phase=w=>(bit(coeff,0)*bit(w,0)*bit(w,5)^bit(coeff,1)*bit(w,1)*bit(w,4)^bit(coeff,2)*bit(w,2)*bit(w,3));
 let inv=true; for(let w=0;w<64;w++)for(const p of perms)if(phase(w)!==phase(rotate(w,p)))inv=false;
 if(inv)symmetric.push(coeff);
 for(let i=0;i<4;i++)for(let k=0;k<8;k++)test("selector_classification",phase(pack(i,k,0))===0);
}
test("selector_classification",JSON.stringify(symmetric)==="[0,7]");
test("other",Array.from({length:64},(_,w)=>(-1)**pf(w)).reduce((a,b)=>a+b,0)===8);
const Fb=(b,t)=>new Q(b).mul(t).div(one.add(new Q(b-1).mul(t)));
for(let j=0;j<16;j++){
 let lam=new Q(j,16),l2=lam.pow(2),p2=two.mul(l2).div(one.add(l2));
 for(let k=1;k<=5;k++){
  let t=one.sub(p2.pow(k));
  for(let b=2;b<=12;b++)test("gaussian_bridge",Fb(b,t).le(one.sub(lam.pow(k*b))));
  if(k===1)test("gaussian_bridge",Fb(2,t).eq(one.sub(l2)));
 }
}
for(let b=2;b<=100;b++){
 const x=new Q(1,b);
 test("other",x.lt(Fb(b,x))); // compression counterexample, E F(T)=x, F(E T)>x
 const t=x,s=x;
 test("other",new Q(b).mul(t.pow(2)).div(t.add(new Q(b-1).mul(s))).eq(x));
}
// Exact 2-world innovation toy: F=fair sign h, X and X' independent fair signs.
// Wall state has m=2h+x. Each future reading U=m+independent fair noise.
// Enumerate h,x,x',four noises; product difference/2 expectation =1.
let total=0,num=0;
for(let mask=0;mask<128;mask++){
 const vals=Array.from({length:7},(_,i)=>2*bit(mask,i)-1);
 const [h,x,xp,e1,e2,ep1,ep2]=vals,m=2*h+x,mp=2*h+xp;
 total+=(m+e1-mp-ep1)*(m+e2-mp-ep2);num++;
}
test("other",total===2*num);
return {counts,total_checks:Object.values(counts).reduce((a,b)=>a+b,0),failures:0,scope:"Exact rational/F2 controls, not actual Wilson data or Lean; algebraic proofs separate. No physical seed or uniform bridge estimate."};
}

console.log(JSON.stringify(run(),null,2));
