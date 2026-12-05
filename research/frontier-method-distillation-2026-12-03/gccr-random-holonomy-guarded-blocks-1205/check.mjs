function suite(){
class R{
constructor(a,b=1){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero");if(b<0n){a=-a;b=-b}let x=a<0n?-a:a,y=b;while(y)[x,y]=[y,x%y];this.n=a/x;this.d=b/x}
add(v){return new R(this.n*v.d+v.n*this.d,this.d*v.d)}
sub(v){return new R(this.n*v.d-v.n*this.d,this.d*v.d)}
mul(v){return new R(this.n*v.n,this.d*v.d)}
div(v){return new R(this.n*v.d,this.d*v.n)}
pow(k){return new R(this.n**BigInt(k),this.d**BigInt(k))}
eq(v){return this.n===v.n&&this.d===v.d}
le(v){return this.n*v.d<=v.n*this.d}
}
const r=(a,b=1)=>new R(a,b),z=r(0),o=r(1);
const sum=a=>a.reduce((s,v)=>s.add(v),z),dot=(a,b)=>sum(a.map((v,i)=>v.mul(b[i]))),sq=a=>dot(a,a),sc=(a,b)=>a.map(v=>v.mul(b)),tr=A=>A[0].map((_,i)=>A.map(row=>row[i]));
const mm=(A,B)=>{let C=tr(B);return A.map(row=>C.map(c=>dot(row,c)))};
const eye=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?o:z));
const ms=(A,B)=>A.map((row,i)=>row.map((v,j)=>v.sub(B[i][j]))),ma=(A,B)=>A.map((row,i)=>row.map((v,j)=>v.add(B[i][j]))),sm=(A,v)=>A.map(row=>sc(row,v)),diag=p=>p.map((v,i)=>p.map((_,j)=>i===j?v:z)),outer=(a,b)=>a.map(x=>sc(b,x)),eq=(A,B)=>A.every((row,i)=>row.every((v,j)=>v.eq(B[i][j])));
function psd(A){if(!eq(A,tr(A)))return false;let B=A.map(row=>row.slice());for(let k=0;k<B.length;k++){if(!z.le(B[k][k]))return false;if(B[k][k].eq(z)){if(B[k].slice(k).some(v=>!v.eq(z)))return false;continue}for(let i=k+1;i<B.length;i++)for(let j=k+1;j<B.length;j++)B[i][j]=B[i][j].sub(B[i][k].mul(B[k][j]).div(B[k][k]));}return true}
const C={two_axis_tube:0,actual_private_edges:0,colour_exterior:0,loop_incidence:0,scalar_block_anchor:0,chart_constants:0,riccati:0,mask_support:0,mask_guard:0,mask_reversal:0,conditional_covariance:0,all_source_loss:0,cap_geometry_arithmetic:0};
const ck=(k,v)=>{if(!v)throw Error(k+" #"+C[k]);C[k]++};let seed=841286;function rnd(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%21-10}
const cross=(a,b)=>[a[1].mul(b[2]).sub(a[2].mul(b[1])),a[2].mul(b[0]).sub(a[0].mul(b[2])),a[0].mul(b[1]).sub(a[1].mul(b[0]))];
for(let k=0;k<400;k++){
 let a=Array.from({length:3},()=>r(rnd(),10)),b=Array.from({length:3},()=>r(rnd(),10)),x=r(rnd(),5),y=r(rnd(),5),den=o.add(x.pow(2)).add(y.pow(2));
 let u=[o.sub(x.pow(2)).sub(y.pow(2)).div(den),r(2).mul(x).div(den),r(2).mul(y).div(den)];
 if(sq(a).le(sq(b)))[a,b]=[b,a];
 ck("two_axis_tube",sq(u).eq(o));
 let rhs=r(2).mul(sq(a)).mul(sq(cross(a,u)).add(sq(cross(b,u))));
 ck("two_axis_tube",sq(cross(a,b)).le(rhs));
}
const geometry=[];
for(const L of [4,5,6,8,10]){
 const N=L*L,idx=(x,y)=>((y+L)%L)*L+(x+L)%L,shift=(v,d)=>idx(v%L+(d===1?1:d===-1?-1:0),Math.floor(v/L)+(d===2?1:d===-2?-1:0)),edge=(v,d)=>d>0?2*v+d-1:2*shift(v,d)+(-d)-1;
 const loops=[],privateE=[],cnt=Array(2*N).fill(0),adj=Array.from({length:2*N},()=>new Set);
 for(let v=0;v<N;v++){
   let paths=[[1,2,-1,-2],[-1,-2,1,2]].map(ds=>{let a=[],cur=v;for(let d of ds){a.push(edge(cur,d));cur=shift(cur,d)}ck("loop_incidence",cur===v);return a});
   loops.push(paths.flat());privateE.push([paths[0][2],paths[1][2]]);for(let e of paths.flat())cnt[e]++;
   for(let i of paths[0])for(let j of paths[0])if(i!==j)adj[i].add(j);
 }
 const dist=(v,w)=>{let x=Math.abs(v%L-w%L),y=Math.abs(Math.floor(v/L)-Math.floor(w/L));return Math.max(Math.min(x,L-x),Math.min(y,L-y))},col=[];
 for(let v=0;v<N;v++){
   let used=new Set;for(let w=0;w<v;w++)if(dist(v,w)<=3)used.add(col[w]);let c=0;while(used.has(c))c++;col.push(c);
   ck("actual_private_edges",privateE[v][0]!==privateE[v][1]&&!adj[privateE[v][0]].has(privateE[v][1]));ck("actual_private_edges",col[v]<49);
 }
 for(let v=0;v<N;v++)for(let w=v+1;w<N;w++)if(col[v]===col[w]){
   for(let a of privateE[v])for(let b of privateE[w])ck("colour_exterior",a!==b&&!adj[a].has(b));
   ck("colour_exterior",privateE[v].every(e=>!loops[w].includes(e))&&privateE[w].every(e=>!loops[v].includes(e)));
 }
 ck("loop_incidence",cnt.every(x=>x===4));geometry.push({L,spatial_colours:1+Math.max(...col),time_parity_bound:98});
}
for(let B=2;B<=10;B++)for(let j=0;j<15;j++){
 let n=B*B,v=Array.from({length:n},()=>r(rnd(),3)),mean=sum(v).div(r(n)),good=Array.from({length:n},(_,i)=>i).filter((_,i)=>(i+j)%2===0);
 if(good.length<n/2)good.push(Array.from({length:n},(_,i)=>i).find(i=>!good.includes(i)));
 let var0=sum(v.map(x=>x.sub(mean).pow(2))),G=sum(good.map(i=>v[i].pow(2))),E=z;
 for(let x=0;x<B;x++)for(let y=0;y<B;y++){let i=x+B*y;if(x+1<B)E=E.add(v[i].sub(v[i+1]).pow(2));if(y+1<B)E=E.add(v[i].sub(v[i+B]).pow(2));}
 ck("scalar_block_anchor",sq(v).le(r(5).mul(var0).add(r(4).mul(G))));
 ck("scalar_block_anchor",var0.mul(r(4,B*B)).le(E));
 ck("scalar_block_anchor",sq(v).le(r(5*B*B,4).mul(E).add(r(4).mul(G))));
}
for(let k=1;k<=60;k++){
 let rt=r(1,k),mu=rt.pow(2),radius=rt.div(r(16)),m=mu.div(r(4)),c=o.sub(mu.div(r(128))),l=rt.div(r(4));
 ck("chart_constants",m.le(mu.div(r(2)).sub(r(20).mul(radius.pow(2)))));
 ck("riccati",o.le(c.sub(l).mul(m.add(c).add(l))));
 ck("riccati",o.add(l).le(m.add(c).add(l)));ck("riccati",r(4*k).mul(l).eq(o));
}
ck("cap_geometry_arithmetic",r(243,16).le(r(16)));ck("cap_geometry_arithmetic",r(16).mul(r(1,8).pow(2)).eq(r(1,4)));ck("cap_geometry_arithmetic",r(1,8).pow(3).div(r(1536)).eq(r(1,786432)));
const P=ma(sm(eye(3),r(1,4)),Array.from({length:3},()=>Array(3).fill(r(1,4))));
const pi=Array(3).fill(r(1,3)),paths=[];
for(let k=0;k<3**5;k++){
 let a=[],v=k;for(let t=0;t<5;t++){a.push(v%3);v=Math.floor(v/3)}
 let p=pi[a[0]];for(let t=0;t<4;t++)p=p.mul(P[a[t]][a[t+1]]);
 let flags=a.map(v=>v!==2),free=flags.map((v,t)=>t>0&&t<4&&v&&flags[t-1]&&flags[t+1]);
 let key=JSON.stringify([flags,a.map((v,t)=>free[t]?null:v)]);paths.push({a,p,free,key,flags});
 ck("mask_guard",free.every((v,t)=>!v||flags[t-1]&&flags[t]&&flags[t+1]));
}
let groups=new Map;for(let p of paths){if(!groups.has(p.key))groups.set(p.key,[]);groups.get(p.key).push(p)}
let Gram=sm(eye(3),z),Gram2=sm(eye(3),z);
for(let rows of groups.values()){
 let first=rows[0],nf=first.free.filter(Boolean).length;
 ck("mask_support",rows.length===2**nf&&rows.every(v=>v.free.every((b,t)=>b===first.free[t])));
 let mass=sum(rows.map(v=>v.p));
 let joint=Array.from({length:3},(_,i)=>Array.from({length:3},(_,j)=>sum(rows.filter(v=>v.a[1]===i&&v.a[3]===j).map(v=>v.p)).div(mass)));
 let px=joint.map(sum),py=tr(joint).map(sum),invpy=diag(py.map(v=>v.eq(z)?z:o.div(v)));
 let cov=ms(mm(mm(joint,invpy),tr(joint)),outer(px,px)),varx=ms(diag(px),outer(px,px));
 ck("conditional_covariance",psd(ms(sm(varx,r(1,4)),cov)));
 Gram=ma(Gram,sm(outer(px,px),mass));Gram2=ma(Gram2,sm(outer(py,py),mass));
}
ck("mask_reversal",eq(Gram,Gram2));
let phys=sm(mm(diag(pi),ms(eye(3),mm(P,P))),r(2));ck("all_source_loss",psd(ms(phys,ms(diag(pi),Gram))));
return {status:"PASS",counts:C,total:Object.values(C).reduce((a,b)=>a+b,0),geometry,finite_mask_labels:groups.size,scope:"Exact rational two-axis tube algebra, actual plane private edge and conflict geometry, scalar block anchor, Hessian/recurrence scalar constants, finite adaptive-guard observation support and full Gram comparison. No verification of continuous tilted Haar integrals, analytic exponential chart derivatives, Wilson vacuum data, or uniform physical gap."};
}
const result=suite();if(result.total!==4108)throw Error('count mismatch');console.log(JSON.stringify(result,null,2));
