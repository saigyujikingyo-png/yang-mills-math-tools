function suite(){
  function gcd(a,b){if(a<0n)a=-a;while(b){[a,b]=[b,a%b]}return a||1n}
  class R{constructor(a,b=1){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero");if(b<0n){a=-a;b=-b}let g=gcd(a,b);this.n=a/g;this.d=b/g}add(x){return new R(this.n*x.d+x.n*this.d,this.d*x.d)}sub(x){return new R(this.n*x.d-x.n*this.d,this.d*x.d)}mul(x){return new R(this.n*x.n,this.d*x.d)}div(x){return new R(this.n*x.d,this.d*x.n)}pow(k){return new R(this.n**BigInt(k),this.d**BigInt(k))}eq(x){return this.n===x.n&&this.d===x.d}le(x){return this.n*x.d<=x.n*this.d}neg(){return new R(-this.n,this.d)}abs(){return this.n<0n?this.neg():this}}
  const r=(a,b=1)=>new R(a,b),z=r(0),o=r(1),sum=xs=>xs.reduce((s,x)=>s.add(x),z),mx=xs=>xs.reduce((s,x)=>s.le(x)?x:s,z),sgn=(x,i)=>x&(1<<i)?-1:1;
  const counts={coordinate_identity:0,even_expansion_and_angular_score:0,hidden_support_orthogonality:0,conditional_covariance_envelope:0,source_bessel:0,conditional_tower_and_swap:0,radial_series:0,incidence_and_constants:0,toron_countercontrol:0};
  function ck(k,v){if(!v)throw Error(k+" failed #"+counts[k]);counts[k]++}
  let seed=12051236;function rng(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed}
  const ri=(a,b)=>a+rng()%(b-a+1);
  const add=(a,b)=>a.map((v,i)=>v.add(b[i])),sub=(a,b)=>a.map((v,i)=>v.sub(b[i])),scale=(a,s)=>a.map(v=>v.mul(s)),dot=(a,b)=>sum(a.map((v,i)=>v.mul(b[i]))),conj=a=>[a[0],a[1].neg(),a[2].neg(),a[3].neg()];
  function mul(a,b){let [w,x,y,u]=a,[t,j,k,l]=b;return [w.mul(t).sub(x.mul(j)).sub(y.mul(k)).sub(u.mul(l)),w.mul(j).add(x.mul(t)).add(y.mul(l)).sub(u.mul(k)),w.mul(k).sub(x.mul(l)).add(y.mul(t)).add(u.mul(j)),w.mul(l).add(x.mul(k)).sub(y.mul(j)).add(u.mul(t))]}
  const id=[o,z,z,z],basis=[1,2,3].map(i=>id.map((_,j)=>i===j?o:z)),eqv=(a,b)=>a.every((v,i)=>v.eq(b[i])),prod=xs=>xs.reduce(mul,id);
  function unit(){let v=Array.from({length:3},()=>r(ri(-5,5),7)),q=dot(v,v),d=o.add(q);return [o.sub(q).div(d),...v.map(a=>r(2).mul(a).div(d))]}
  function circle(t){let t2=t.pow(2),q=o.add(t2);return [o.sub(t2).div(q),r(2).mul(t).div(q)]}
  const masks=Array.from({length:16},(_,i)=>i),pc=x=>{let n=0;while(x){x&=x-1;n++}return n};
  for(let trial=0;trial<32;trial++){
    const u=Array.from({length:4},unit),v=u.map(x=>mul(x,scale(basis[rng()%3],r(ri(0,1)?1:-1)))),cr=u.map(()=>circle(r(ri(1,6),8))),m=u.map((x,i)=>scale(x,cr[i][0])),d=v.map((x,i)=>scale(x,cr[i][1])),X=m.map((x,i)=>add(x,d[i])),Y=m.map((x,i)=>sub(x,d[i])),rev=rng()%16;
    for(let i=0;i<4;i++){
      ck("coordinate_identity",dot(u[i],v[i]).eq(z));ck("coordinate_identity",dot(v[i],v[i]).eq(o));ck("coordinate_identity",dot(X[i],X[i]).eq(o));ck("coordinate_identity",dot(Y[i],Y[i]).eq(o));ck("coordinate_identity",dot(X[i],Y[i]).eq(o.sub(r(2).mul(cr[i][1].pow(2)))));ck("coordinate_identity",eqv(add(X[i],Y[i]),scale(m[i],r(2))));
    }
    const F=qs=>prod(qs.map((q,i)=>rev&(1<<i)?conj(q):q))[0];
    const Q=a=>m.map((q,i)=>a&(1<<i)?d[i]:q);
    const even=masks.filter(a=>pc(a)%2===0);
    ck("even_expansion_and_angular_score",F(X).add(F(Y)).eq(r(2).mul(sum(even.map(a=>F(Q(a)))))));
    for(let i=0;i<4;i++)for(let a=0;a<3;a++){
      const D=qs=>F(qs.map((q,j)=>j===i?mul(basis[a],q):q));
      ck("even_expansion_and_angular_score",D(X).add(D(Y)).eq(r(2).mul(sum(even.map(k=>D(Q(k)))))));
      for(let j=0;j<4;j++){
        const E=qs=>D(qs.map((q,k)=>k===j?mul(basis[(a+1)%3],q):q));
        ck("even_expansion_and_angular_score",E(X).add(E(Y)).eq(r(2).mul(sum(even.map(k=>E(Q(k)))))));
        for(const k of even.filter(k=>k!==0)){
          const h=Q(k).reduce((s,_,l)=>s.mul(cr[l][k&(1<<l)?1:0]),o);
          ck("even_expansion_and_angular_score",E(Q(k)).abs().le(h));ck("even_expansion_and_angular_score",D(Q(k)).abs().le(h));
        }
      }
    }
  }
  // Uniform six-axis quadrature integrates each coordinate's degree <=2 exactly.
  // Signed support, including two labelled factors on the same hidden support.
  const axes=basis.flatMap(b=>[b,scale(b,r(-1))]);
  const tuples=Array.from({length:6**4},(_,j)=>Array.from({length:4},(_,k)=>axes[Math.floor(j/6**k)%6]));
  const terms=[{J:[0],a:[0],c:2},{J:[0,1],a:[0,1],c:3},{J:[0,1],a:[0,1],c:-2},{J:[0,1],a:[1,1],c:5},{J:[1,2],a:[2,2],c:-4},{J:[0,1,2,3],a:[0,1,2,0],c:7}];
  const val=(t,ns)=>t.J.reduce((s,j,i)=>s*Number(ns[j][1+t.a[i]].n),t.c);
  const vv=terms.map(t=>tuples.map(ns=>val(t,ns)));
  for(let i=0;i<terms.length;i++){
    ck("hidden_support_orthogonality",vv[i].reduce((s,x)=>s+x,0)===0);
    for(let j=0;j<terms.length;j++){
      const a=terms[i],b=terms[j],same=JSON.stringify(a.J)===JSON.stringify(b.J)&&JSON.stringify(a.a)===JSON.stringify(b.a);
      const v=vv[i].reduce((s,x,k)=>s+x*vv[j][k],0);
      ck("hidden_support_orthogonality",v===(same?a.c*b.c*tuples.length/3**a.J.length:0));
    }
  }
  // Finite Gibbs controls with small signed rational factor weights. These
  // check the covariance envelope algebra, not the continuous Wilson theorem.
  const N=4,all=Array.from({length:16},(_,i)=>i),flip=(x,j)=>x^(1<<j),par=(x,J)=>J.reduce((s,i)=>s*sgn(x,i),1),mat=(n,m)=>Array.from({length:n},()=>Array(m).fill(z));
  function inverse(A){const n=A.length;let B=A.map((row,i)=>[...row,...Array.from({length:n},(_,j)=>i===j?o:z)]);for(let j=0;j<n;j++){let k=j;while(k<n&&B[k][j].eq(z))k++;if(k===n)throw Error("singular");[B[j],B[k]]=[B[k],B[j]];let p=B[j][j];B[j]=B[j].map(x=>x.div(p));for(let i=0;i<n;i++)if(i!==j){let p=B[i][j];B[i]=B[i].map((x,k)=>x.sub(p.mul(B[j][k])));}}return B.map(row=>row.slice(n))}
  for(let tr=0;tr<20;tr++){
    const fac=[[0,1],[1,2],[2,3],[3,0],[0,1,2,3],[0],[2]].map(J=>({J,s:ri(0,1)?1:-1,q:r(ri(101,106),100)}));
    const wt=all.map(x=>fac.reduce((w,f)=>w.mul(par(x,f.J)===f.s?f.q:o),o)),Z=sum(wt),p=wt.map(w=>w.div(Z));
    const C=mat(N,N);
    function prob(x,i){let a=x&~(1<<i),b=a|(1<<i);return wt[a].div(wt[a].add(wt[b]))}
    for(let i=0;i<N;i++)for(let j=0;j<N;j++)if(i!==j)C[i][j]=mx(all.map(x=>prob(x,i).sub(prob(flip(x,j),i)).abs()));
    for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){let h=mx([C[i][j],C[j][i]]);C[i][j]=h;C[j][i]=h}
    const kappa=mx(C.map(sum));ck("incidence_and_constants",kappa.le(r(1,4)));
    const Rm=inverse(C.map((row,i)=>row.map((v,j)=>(i===j?o:z).sub(v))));
    for(let i=0;i<N;i++)ck("incidence_and_constants",sum(Rm[i]).le(o.div(o.sub(kappa))));
    const t=Array.from({length:5},(_,i)=>fac.filter(()=>ri(0,2)>0).map(f=>({J:f.J,c:r(ri(-4,4))})));
    const scores=t.map(ts=>all.map(x=>sum(ts.map(a=>a.c.mul(r(par(x,a.J)))))));
    const L=t.map(ts=>Array.from({length:N},(_,i)=>sum(ts.filter(a=>a.J.includes(i)).map(a=>a.c.abs()))));
    const E=f=>sum(f.map((v,x)=>v.mul(p[x]))),cov=(f,g)=>E(f.map((v,x)=>v.mul(g[x]))).sub(E(f).mul(E(g)));
    const osc=f=>Array.from({length:N},(_,i)=>mx(all.map(x=>f[x].sub(f[flip(x,i)]).abs())));
    const env=(a,b)=>sum(a.map((x,i)=>x.mul(sum(b.map((y,j)=>Rm[i][j].mul(y))))));
    for(let i=0;i<scores.length;i++)for(let j=0;j<scores.length;j++){
      let cv=cov(scores[i],scores[j]).abs();
      ck("conditional_covariance_envelope",cv.le(env(osc(scores[i]),osc(scores[j])).mul(r(1,4))));
      ck("conditional_covariance_envelope",cv.le(env(L[i],L[j])));
    }
    const f=all.map(()=>r(ri(-5,5))),K=mx(L.map(a=>sum(L.map(b=>env(a,b)))));
    ck("source_bessel",sum(scores.map(s=>cov(f,s).pow(2))).le(K.mul(cov(f,f))));
  }
  // A symmetric pair with additional oriented labels: pay W_+ variance exactly,
  // then split total covariance into within-label and residual pieces.
  for(let tr=0;tr<30;tr++){
    const w=Array.from({length:4},()=>r(ri(-7,7))),rows=[];
    let weight=Array.from({length:4},()=>Array.from({length:4},()=>ri(1,9)));
    for(let i=0;i<4;i++)for(let j=0;j<4;j++)for(let a=0;a<2;a++)rows.push({i,j,s:i+j,b0:(i+j)*2+a,b1:((i+j)*2+a)*4+i,p:r(weight[i][j]+weight[j][i]),f:w[i].add(w[j]).mul(r(1,2)),odd:w[i].sub(w[j]).mul(r(1,2)),w:w[i],score:r(ri(-8,8))});
    let Z=sum(rows.map(q=>q.p));for(const q of rows)q.p=q.p.div(Z);
    const E=f=>sum(rows.map(q=>q.p.mul(f(q))));
    function cond(key,f){let m=new Map;for(const x of rows){let k=x[key],a=m.get(k)||[z,z];a[0]=a[0].add(x.p);a[1]=a[1].add(x.p.mul(f(x)));m.set(k,a)}return x=>m.get(x[key])[1].div(m.get(x[key])[0])}
    function varc(key,f){let a=cond(key,f);return E(x=>f(x).sub(a(x)).pow(2))}
    const ell=varc("s",x=>x.w),odd=E(x=>x.odd.pow(2)),vp=varc("s",x=>x.f);
    ck("conditional_tower_and_swap",ell.eq(vp.add(odd)));
    ck("conditional_tower_and_swap",varc("b1",x=>x.f).le(vp));
    const a=cond("b1",x=>x.f),b=cond("b1",x=>x.score),a0=cond("b0",x=>x.f),b0=cond("b0",x=>x.score);
    const total=cond("b0",x=>x.f.sub(a0(x)).mul(x.score.sub(b0(x))));
    const within=cond("b0",x=>x.f.sub(a(x)).mul(x.score.sub(b(x))));
    const residual=cond("b0",x=>a(x).sub(a0(x)).mul(b(x).sub(b0(x))));
    for(const x of rows)ck("conditional_tower_and_swap",total(x).eq(within(x).add(residual(x))));
  }
  for(let k=0;k<120;k++){let q=r(1,2*(2*k+3)),next=r(1,2*(2*k+5));ck("radial_series",q.le(r(1,6)));ck("radial_series",next.le(q));}
  for(let beta=1;beta<=32;beta++){
    let r2=r(1,96*beta),k=r(24*beta).mul(r2),ang=r(48*58*34).mul(r(beta*beta)).mul(r2).div(o.sub(k)),rad=r(16*58*34*beta*beta).div(o.sub(k)).div(r(beta));
    ck("incidence_and_constants",k.eq(r(1,4)));ck("incidence_and_constants",ang.le(r(1315*beta)));ck("incidence_and_constants",rad.le(r(42070*beta)));ck("incidence_and_constants",ang.add(rad).le(r(43385*beta)));
  }
  // Actual periodic flat commuting toron: all spatial plaquettes equal identity,
  // but an uncontractible loop varies. No pointwise bare angular coercivity.
  for(const L of [4,6,8])for(const t of [r(1,5),r(1,3),r(1,2)]){
    const [c,s]=circle(t),U=[c,s,z,z],links=[U,id,id];
    for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)ck("toron_countercontrol",eqv(prod([links[i],links[j],conj(links[i]),conj(links[j])]),id));
    let loop=prod(Array(L).fill(U));
    ck("toron_countercontrol",!loop[0].eq(o));
  }
  return {status:"PASS",counts,total:Object.values(counts).reduce((a,b)=>a+b,0),scope:"Exact finite rational/integer algebra and discrete conditional controls. No new SU(2) Wilson production, full continuous proof audit, Lean or uniform mass gap."}
}
const result=suite(); if(result.total!==26810) throw Error('count mismatch'); console.log(JSON.stringify(result,null,2));
