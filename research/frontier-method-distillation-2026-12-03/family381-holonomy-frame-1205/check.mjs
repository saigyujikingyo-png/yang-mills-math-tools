function suite(){
 class R{constructor(a,b=1){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero");if(b<0n){a=-a;b=-b}let u=a<0n?-a:a,v=b;while(v)[u,v]=[v,u%v];this.n=a/u;this.d=b/u}add(x){return new R(this.n*x.d+x.n*this.d,this.d*x.d)}sub(x){return new R(this.n*x.d-x.n*this.d,this.d*x.d)}mul(x){return new R(this.n*x.n,this.d*x.d)}div(x){return new R(this.n*x.d,this.d*x.n)}neg(){return new R(-this.n,this.d)}pow(k){return new R(this.n**BigInt(k),this.d**BigInt(k))}eq(x){return this.n*x.d===x.n*this.d}le(x){return this.n*x.d<=x.n*this.d}}
 const r=(a,b=1)=>new R(a,b),z=r(0),o=r(1),sum=a=>a.reduce((v,x)=>v.add(x),z),dot=(a,b)=>sum(a.map((v,i)=>v.mul(b[i]))),sq=a=>dot(a,a),add=(a,b)=>a.map((x,i)=>x.add(b[i])),sub=(a,b)=>a.map((x,i)=>x.sub(b[i])),sc=(a,k)=>a.map(v=>v.mul(k)),conj=a=>[a[0],...a.slice(1).map(v=>v.neg())],unit=[o,z,z,z];
 function mul(a,b){let [w,x,y,k]=a,[v,i,j,l]=b;return [w.mul(v).sub(x.mul(i)).sub(y.mul(j)).sub(k.mul(l)),w.mul(i).add(x.mul(v)).add(y.mul(l)).sub(k.mul(j)),w.mul(j).sub(x.mul(l)).add(y.mul(v)).add(k.mul(i)),w.mul(l).add(x.mul(j)).sub(y.mul(i)).add(k.mul(v))]}
 const C={loop_incidence:0,private_colour:0,quaternion_transport:0,local_weighted_gram:0,global_multiplicity:0,global_form:0,rank_countercontrol:0,tail_constants:0,partial_trace_identity:0,filtration_control:0};
 const ck=(k,b)=>{if(!b)throw Error(k+" #"+C[k]);C[k]++};let seed=3811205;function rng(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed}const ri=(a,b)=>a+(rng()>>>8)%(b-a+1);
 function q(){let v=Array.from({length:3},()=>r(ri(-3,3),4)),d=o.add(sq(v));return [o.sub(sq(v)).div(d),...v.map(a=>r(2).mul(a).div(d))]}
 const patterns=[[1,2,-1,-2],[-2,3,2,-3],[-3,-1,3,1]];
 let geom=[];
 for(const L of [4,5,6]){
  const n=L**3,shift=(v,d)=>{let x=[v%L,Math.floor(v/L)%L,Math.floor(v/(L*L))],i=Math.abs(d)-1;x[i]=(x[i]+Math.sign(d)+L)%L;return x[0]+L*x[1]+L*L*x[2]},edge=(v,d)=>d>0?3*v+d-1:3*shift(v,d)+(-d)-1;
  function walk(v,ds){let u=v,steps=[];for(let d of ds){let w=shift(u,d);steps.push({e:edge(u,d),from:u,to:w,sign:Math.sign(d)});u=w}ck("loop_incidence",u===v);return steps}
  const adj=Array.from({length:3*n},()=>new Set),plaques=[];
  for(let v=0;v<n;v++)for(let i=1;i<=3;i++)for(let j=i+1;j<=3;j++){let e=walk(v,[i,j,-i,-j]).map(x=>x.e);plaques.push(e);for(const a of e)for(const b of e)if(a!==b)adj[a].add(b)}
  let count=Array(3*n).fill(0),loops=[];
  for(let v=0;v<n;v++){let ls=patterns.map(ds=>walk(v,ds)),all=ls.flat().map(s=>s.e);ck("loop_incidence",new Set(all).size===12);
   // Private edges: A is its third step (y -> x+y in reverse),
   // B is its second step, C is its second step (-z -> -z-x).
   const priv=[ls[0][2].e,ls[1][1].e,ls[2][1].e];
   for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)ck("private_colour",priv[i]!==priv[j]&&!adj[priv[i]].has(priv[j]));
   for(let e of all)count[e]++;loops.push(ls)
  }
  for(let x of count)ck("global_multiplicity",x===4);
  for(let rep=0;rep<2;rep++){
   let U=Array.from({length:3*n},q),rad=U.map(()=>r(ri(1,6),3)),xi=Array.from({length:n},()=>[z,r(ri(-3,3),3),r(ri(-3,3),3),r(ri(-3,3),3)]),energy=U.map((u,e)=>{const v=Math.floor(e/3),w=shift(v,e%3+1);return sq(sub(mul(xi[v],u),mul(u,xi[w]))).mul(rad[e].pow(2))});
   let total=z;
   for(let v=0;v<n;v++)for(let ls of loops[v]){
    let P=unit,terms=[z,z,z,z];
    for(let s of ls){let u=s.sign>0?U[s.e]:conj(U[s.e]);let rel=sub(xi[s.from],mul(mul(u,xi[s.to]),conj(u)));terms=add(terms,mul(mul(P,rel),conj(P)));P=mul(P,u)}
    let difference=sub(xi[v],mul(mul(P,xi[v]),conj(P)));ck("quaternion_transport",sq(sub(terms,difference)).eq(z));
    let g=o.div(sum(ls.map(s=>o.div(rad[s.e].pow(2))))),lhs=g.mul(sq(difference));ck("local_weighted_gram",lhs.le(sum(ls.map(s=>energy[s.e]))));total=total.add(lhs);
   }
   ck("global_form",total.le(r(4).mul(sum(energy))));
  }
  geom.push({L,vertices:n,max_occurrences:Math.max(...count),private_conflict_checks:3*n});
 }
 // Nonzero radii do not rule out a common axis; even opposite
 // nontrivial rotations can have an identical stabilizer.
 const x=[z,o,z,z],y=[z,z,o,z],zz=[z,z,z,o];
 for(const H of [unit,x,conj(x),[r(3,5),r(4,5),z,z]])ck("rank_countercontrol",sq(sub(x,mul(mul(H,x),conj(H)))).eq(z));
 for(const a of [x,y,zz]){let v=sum([x,y,zz].map(H=>sq(sub(a,mul(mul(H,a),conj(H))))));ck("rank_countercontrol",v.eq(r(8)))}
 // Exact scalar arithmetic in the cap and net bound:
 // 3 independent loop directions cost t^3; sphere epsilon-net costs 192/t.
 for(let k=1;k<=60;k++){let u=r(k,60),net=r(192).div(u),fixed=r(4).mul(u).pow(3);ck("tail_constants",net.mul(fixed).eq(r(12288).mul(u.pow(2))));ck("tail_constants",u.le(o))}
 // Pure bipartite states have equal reduced purities by cyclic trace.
 // Integer matrix controls (not the full spinor moment proof).
 const tr=A=>A[0].map((_,j)=>A.map(row=>row[j])),mm=(A,B)=>A.map(row=>tr(B).map(col=>dot(row,col)));
 for(let t=0;t<30;t++){let A=Array.from({length:4},()=>Array.from({length:3},()=>r(ri(-4,4)))),L=mm(A,tr(A)),Rr=mm(tr(A),A),pur=M=>sum(M.flat().map(v=>v.pow(2)));ck("partial_trace_identity",pur(L).eq(pur(Rr)))}
 // Finite filtration obstruction: a genuinely nilpotent operator cannot
 // have a lower singular bound on a nonzero invariant subspace.
 // Verify the telescoped lower price for a concrete bidiagonal family.
 for(let n=2;n<=8;n++){let a=r(1,2),N=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j+1?a:z)),I=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?o:z));let P=I;for(let j=0;j<n;j++)P=mm(P,N);ck("filtration_control",P.flat().every(v=>v.eq(z)))}
 return {status:"PASS",counts:C,total:Object.values(C).reduce((a,b)=>a+b,0),geometry:geom,scope:"Exact rational checks of actual cubic loop incidence and conditional-private geometry, quaternion telescoping, weighted local/global forms, commuting-axis countercontrols and scalar/finite-matrix algebra. Not a verification of posterior angular densities, Haar measure tails, continuous proof or weak-coupling collective margin; no Wilson production or Lean."};
}
const result=suite(); if(result.total!==10295) throw Error('count mismatch'); console.log(JSON.stringify(result,null,2));
