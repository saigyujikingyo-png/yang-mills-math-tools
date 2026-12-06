// Node >=18; rational shifted Gaussian controls.
function run(){
function gcd(a,b){if(a<0n)a=-a;while(b)[a,b]=[b,a%b];return a}
class Q{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero");if(d<0n){n=-n;d=-d}let g=gcd(n,d);this.n=n/g;this.d=d/g}a(x){return new Q(this.n*x.d+x.n*this.d,this.d*x.d)}s(x){return new Q(this.n*x.d-x.n*this.d,this.d*x.d)}m(x){return new Q(this.n*x.n,this.d*x.d)}v(x){return new Q(this.n*x.d,this.d*x.n)}p(k){return new Q(this.n**BigInt(k),this.d**BigInt(k))}eq(x){return this.n===x.n&&this.d===x.d}le(x){return this.n*x.d<=x.n*this.d}}
const q=x=>new Q(x),Z=q(0),O=q(1),sum=x=>x.reduce((a,b)=>a.a(b),Z);let counts={shifted_gaussian:0,private_incidence:0,hardy_constants:0};
function ok(k,b){if(!b)throw Error(k+" "+counts[k]);counts[k]++}
function conv(a,b){let r=Array.from({length:a.length+b.length-1},()=>Z);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)r[i+j]=r[i+j].a(a[i].m(b[j]));return r}
function der(a){return a.slice(1).map((v,i)=>v.m(q(i+1)))}
for(let seed=1;seed<=48;seed++){
 let t=new Q(1+seed%7,3),mean=Array.from({length:4},(_,j)=>new Q((seed*(j+1)+j*j)%19-9,4)),norms=[],grads=[],squares=[],cross=[];
 for(let j=0;j<4;j++){
  let mu=mean[j],mom=[O,mu];for(let k=2;k<=12;k++)mom.push(mu.m(mom[k-1]).a(q(k-1).m(t).m(mom[k-2])));
  let p=Array.from({length:5},(_,i)=>new Q((seed*(i+1)+j*i+i*i)%11-5,i+1)),dp=der(p),xmu=[Z.s(mu),O],pd=conv(p,xmu),corr=pd.map(v=>v.v(q(2).m(t))),g=Array.from({length:Math.max(dp.length,corr.length)},(_,i)=>(dp[i]||Z).s(corr[i]||Z)),ex=a=>sum(a.map((v,i)=>v.m(mom[i])));
  norms.push(ex(conv(p,p)));grads.push(ex(conv(dp,dp)));squares.push(ex(conv(pd,pd)));cross.push(ex(conv(g,g)));
 }
 let prodExcept=j=>norms.reduce((s,v,i)=>s.m(i===j?O:v),O),F=norms.reduce((s,v)=>s.m(v),O),L=sum(cross.map((v,j)=>v.m(prodExcept(j)))),grad=sum(grads.map((v,j)=>v.m(prodExcept(j)))),shift=sum(squares.map((v,j)=>v.m(prodExcept(j))));
 ok("shifted_gaussian",L.eq(grad.a(q(2).m(F).v(t)).s(shift.v(q(4).m(t.p(2))))));ok("shifted_gaussian",L.le(grad.a(q(2).m(F).v(t))));
}
let edgeCount=Array(12).fill(0),regions=0;
for(let i=0;i<3;i++){let js=[0,1,2].filter(j=>j!==i);for(let a=0;a<4;a++)for(let b=0;b<4;b++){edgeCount[js[0]*4+a]++;edgeCount[js[1]*4+b]++;regions++}}
ok("private_incidence",regions===48);for(let n of edgeCount)ok("private_incidence",n===8);
ok("hardy_constants",4*8===32);ok("hardy_constants",4*48*2===384);ok("hardy_constants",6*32*2===384);ok("hardy_constants",6*384*2===4608);
return {counts,total:Object.values(counts).reduce((s,x)=>s+x,0),failures:0,scope:"Exact shifted Gaussian polynomial square-root density identities, counting and Hardy arithmetic. Not a full Hardy or conditional disintegration proof checker."};
}
console.log(JSON.stringify(run(),null,2));
