// Node >=18; exact arithmetic.
function run(){
 function gcd(a,b){a=a<0n?-a:a;while(b)[a,b]=[b,a%b];return a}
 class Q{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero denominator");if(d<0n){n=-n;d=-d}let g=gcd(n,d);this.n=n/g;this.d=d/g}
 a(x){return new Q(this.n*x.d+x.n*this.d,this.d*x.d)} s(x){return new Q(this.n*x.d-x.n*this.d,this.d*x.d)} m(x){return new Q(this.n*x.n,this.d*x.d)} v(x){return new Q(this.n*x.d,this.d*x.n)} p(k){return new Q(this.n**BigInt(k),this.d**BigInt(k))} neg(){return new Q(-this.n,this.d)} abs(){return this.n<0n?this.neg():this} le(x){return this.n*x.d<=x.n*this.d} eq(x){return this.n===x.n&&this.d===x.d}}
 const Z=new Q(0),O=new Q(1),q=n=>new Q(n),sum=a=>a.reduce((s,x)=>s.a(x),Z);
 let counts={one_link:0,bernstein_matrix:0,degree_aggregation:0,quaternion_product:0,geometry:0,physical_scalar:0};
 function ok(k,b){if(!b)throw Error("failed "+k+" "+counts[k]);counts[k]++}
 // rigorous positive-series ratio enclosure for S^3 vMF mean u.
 for(let rr of [1,2,3,4,6,8,12,16,24,32,40,48,64,96,128,192,240]){
  let r=new Q(rr,4),x=r.p(2).v(q(4)),a=O,b=r.v(q(4)),z=a,m=b;
  for(let k=1;k<=112;k++){a=a.m(x).v(q(k*(k+1)));b=b.m(x).v(q(k*(k+2)));z=z.a(a);m=m.a(b)}
  let ra=x.v(q(113*114)),rb=x.v(q(113*115));
  let zu=z.a(a.m(ra).v(O.s(ra))),mu=m.a(b.m(rb).v(O.s(rb)));
  let lo=m.v(zu),hi=mu.v(z);
  ok("one_link",r.v(r.a(q(4))).le(lo));ok("one_link",hi.p(2).le(O.s(q(3).v(r.a(q(4))))));
  ok("one_link",hi.le(r.v(q(4))));
  ok("one_link",O.s(q(4).m(lo).v(r)).le(r.v(r.a(q(4)))));
 }
 // exact interval arithmetic for true e^(rx) weighted Jacobi moment matrices.
 const I=x=>[x,x],ia=(a,b)=>[a[0].a(b[0]),a[1].a(b[1])],is=(a,b)=>[a[0].s(b[1]),a[1].s(b[0])],imin=a=>a.reduce((x,y)=>x.le(y)?x:y),imax=a=>a.reduce((x,y)=>x.le(y)?y:x),
 im=(a,b)=>{let v=[a[0].m(b[0]),a[0].m(b[1]),a[1].m(b[0]),a[1].m(b[1])];return[imin(v),imax(v)]},id=(a,b)=>{if(b[0].n<=0n)throw Error("nonpositive interval");return im(a,[O.v(b[1]),O.v(b[0])])};
 function psd(A){let a=A.map(r=>r.slice());for(let i=0;i<a.length;i++){let p=a[i][i];if(p.n<0n)return false;if(p.n===0n){for(let j=i+1;j<a.length;j++)if(a[i][j].n!==0n)return false;continue}for(let j=i+1;j<a.length;j++)for(let k=j;k<a.length;k++){let t=a[j][k].s(a[i][j].m(a[i][k]).v(p));a[j][k]=t;a[k][j]=t}}return true}
 for(let rr of [0,1,4,16,48])for(let l=0;l<=4;l++){
  let r=new Q(rr,4),N=64,max=N+12,hm=Array.from({length:max+1},()=>Z);hm[0]=O;
  for(let j=2;j<=max;j+=2)hm[j]=hm[j-2].m(new Q(j-1,2*l+j+2));
  // E_{r=0} x^{2k}=(1/2)_k/(l+2)_k, recurrence denominator 2l+2k+2.
  let exp=[O];for(let j=1;j<=N+1;j++)exp.push(exp[j-1].m(r).v(q(j)));
  let tail=exp[N+1].v(O.s(r.v(q(N+2))));
  let moments=Array.from({length:11},(_,k)=>{let m=sum(Array.from({length:N+1},(_,n)=>exp[n].m(hm[k+n])));return[m,m.a(tail)]});
  for(let D=Math.max(1,l);D<=4;D++){
   let indices=Array.from({length:D-l+1},(_,n)=>n).filter(n=>l>0||n>0),BD=q(D*(D+2)).a(q(4*D).m(r));if(!indices.length)continue;
   let mat=indices.map(i=>indices.map(j=>{
    let norm=moments[i+j];
    if(l===0)norm=is(norm,id(im(moments[i],moments[j]),moments[0]));
    let en=ia(i*j?im(I(q(i*j)),is(moments[i+j-2],moments[i+j])):I(Z),ia(im(I(q(l*(l+2))),moments[i+j]),im(I(r.m(q(l))),moments[i+j+1])));
    return is(im(I(BD),norm),en);
   }));
   let center=mat.map(row=>row.map(x=>x[0].a(x[1]).v(q(2)))),err=imax(mat.map(row=>sum(row.map(x=>x[1].s(x[0]).v(q(2))))));
   for(let j=0;j<center.length;j++)center[j][j]=center[j][j].s(err);
   ok("bernstein_matrix",psd(center));
  }
 }
 // degree-resolved tensor budget independent of number of zero-degree coordinates.
 for(let m=1;m<=5;m++)for(let seed=0;seed<256;seed++){
  let ds=Array.from({length:m},(_,i)=>(seed>>(2*i))&3),D=ds.reduce((a,b)=>a+b,0),r=seed%19;
  ok("degree_aggregation",ds.reduce((a,b)=>a+b*(b+2)+4*r*b,0)<=D*(D+2)+4*r*D);
 }
 // rational quaternion product expectation and adjoint/character identity on independent finite laws.
 const quat=(a,b,c,d)=>[q(a),q(b),q(c),q(d)],mul=(a,b)=>[
  a[0].m(b[0]).s(a[1].m(b[1])).s(a[2].m(b[2])).s(a[3].m(b[3])),
  a[0].m(b[1]).a(a[1].m(b[0])).a(a[2].m(b[3])).s(a[3].m(b[2])),
  a[0].m(b[2]).s(a[1].m(b[3])).a(a[2].m(b[0])).a(a[3].m(b[1])),
  a[0].m(b[3]).a(a[1].m(b[2])).s(a[2].m(b[1])).a(a[3].m(b[0]))],conj=a=>[a[0],a[1].neg(),a[2].neg(),a[3].neg()];
 const states=[quat(1,0,0,0),quat(0,1,0,0),quat(0,0,1,0),[new Q(3,5),new Q(4,5),Z,Z]];
 const matmul=(A,B)=>A.map(r=>B[0].map((_,j)=>sum(r.map((x,k)=>x.m(B[k][j])))));
 const ad=a=>[1,2,3].map(i=>[1,2,3].map(j=>mul(mul(a,Array.from({length:4},(_,k)=>q(k===j?1:0))),conj(a))[i]));
 for(let seed=1;seed<=12;seed++){
  let weights=[0,1,2].map(j=>states.map((_,i)=>q(1+(seed+i*3+j*5)%7))).map(ws=>{let t=sum(ws);return ws.map(x=>x.v(t))});
  let means=weights.map(w=>[0,1,2,3].map(i=>sum(states.map((a,k)=>a[i].m(w[k]))))),am=weights.map(w=>[0,1,2].map(i=>[0,1,2].map(j=>sum(states.map((a,k)=>ad(a)[i][j].m(w[k]))))));
  let first=Z,second=Z;
  for(let i=0;i<4;i++)for(let j=0;j<4;j++)for(let k=0;k<4;k++){let b=mul(mul(states[i],states[j]),states[k])[0],w=weights[0][i].m(weights[1][j]).m(weights[2][k]);first=first.a(b.m(w));second=second.a(b.p(2).m(w))}
  ok("quaternion_product",first.eq(mul(mul(means[0],means[1]),means[2])[0]));
  let A=matmul(matmul(am[0],am[1]),am[2]);ok("quaternion_product",q(4).m(second).eq(O.a(sum(A.map((r,i)=>r[i])))));
 }
 // exact central link conflict graph, rectangular loop independent set.
 for(let L of [6,8,10]){
  const pt=x=>x.map(t=>(t%L+L)%L),key=(x,i)=>pt(x).join(",")+":"+i,step=(x,i,s=1)=>pt(x.map((v,j)=>v+(i===j?s:0)));
  let graph=new Map();const link=(x,i)=>{let k=key(x,i);if(!graph.has(k))graph.set(k,new Set());return k};
  for(let x=0;x<L;x++)for(let y=0;y<L;y++)for(let z=0;z<L;z++)for(let i=0;i<3;i++)for(let j=i+1;j<3;j++){let p=[x,y,z],edges=[link(p,i),link(step(p,i),j),link(step(p,j),i),link(p,j)];edges.forEach(a=>edges.forEach(b=>{if(a!==b)graph.get(a).add(b)}))}
  for(let ns of graph.values())ok("geometry",ns.size<=12);
  for(let n=2;n<=L-3;n++)for(let m=2;m<=L-3;m++){let p=[0,0,0],loop=[];for(let [axis,s,k] of [[0,1,n],[1,1,m],[0,-1,n],[1,-1,m]])for(let j=0;j<k;j++){let a=s===1?p:step(p,axis,-1);loop.push(link(a,axis));p=step(p,axis,s)}let I=[];for(let e of loop)if(I.every(v=>!graph.get(e).has(v)))I.push(e);ok("geometry",I.length>=loop.length-4);ok("geometry",I.length>=Math.ceil(loop.length/13))}
 }
 // scalar two-wall comparison and coarse derivative budget controls.
 for(let n=0;n<=64;n++){
  let x=new Q(n,64),t=O.s(x.p(2)).v(O.a(x.p(2)));
  ok("physical_scalar",q(2).m(t).v(O.a(t)).eq(O.s(x.p(2))));
  for(let b=2;b<=12;b++)ok("physical_scalar",q(b).m(t).v(O.a(q(b-1).m(t))).le(O.s(x.p(b))));
 }
 return {counts,total:Object.values(counts).reduce((a,b)=>a+b,0),failures:0,scope:"Exact one-link vMF series and interval Jacobi matrix controls, rational quaternion products, graph/degree/scalar identities. Not Wilson Monte Carlo, full Lean or uniform physical mass certification."};
}
console.log(JSON.stringify(run(),null,2));

