function suite(){
  function gcd(a,b){if(a<0n)a=-a;while(b){[a,b]=[b,a%b]}return a||1n}
  class R{constructor(a,b=1){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero");if(b<0n){a=-a;b=-b}let g=gcd(a,b);this.n=a/g;this.d=b/g}add(x){return new R(this.n*x.d+x.n*this.d,this.d*x.d)}sub(x){return new R(this.n*x.d-x.n*this.d,this.d*x.d)}mul(x){return new R(this.n*x.n,this.d*x.d)}div(x){return new R(this.n*x.d,this.d*x.n)}pow(k){return new R(this.n**BigInt(k),this.d**BigInt(k))}neg(){return new R(-this.n,this.d)}eq(x){return this.n===x.n&&this.d===x.d}le(x){return this.n*x.d<=x.n*this.d}num(){return Number(this.n)/Number(this.d)}str(){return this.n+"/"+this.d}}
  const r=(a,b=1)=>new R(a,b),z=r(0),o=r(1),sum=xs=>xs.reduce((a,b)=>a.add(b),z),dot=(a,b)=>sum(a.map((v,i)=>v.mul(b[i]))),tr=A=>A[0].map((_,j)=>A.map(row=>row[j])),mm=(A,B)=>A.map(row=>tr(B).map(col=>dot(row,col))),norm=A=>sum(A.flat().map(v=>v.pow(2))),kron=(A,B)=>A.flatMap(row=>B.map(b=>row.flatMap(v=>b.map(u=>u.mul(v))))),outer=(a,b)=>a.map(x=>b.map(y=>x.mul(y))),sub=(A,B)=>A.map((row,i)=>row.map((v,j)=>v.sub(B[i][j]))),trace=A=>sum(A.map((row,i)=>row[i])),eye=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?o:z));
  const C={kernel_normalization:0,wall_marginal:0,swap_purity:0,conditional_affinity:0,isometric_lift:0,defect_transport:0,ratio_transport:0,KL_factorization:0,coarse_blind_countermodel:0,marginal_score:0,two_arm_fisher:0,conditional_controls:0,projection_telescope:0,reference_seed_arithmetic:0,massive_product:0};
  function ck(k,x){if(!x)throw Error(k+" failed "+C[k]);C[k]++}
  let seed=12055456;function rng(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed}const ri=(a,b)=>a+rng()%(b-a+1);
  function kernel(t){let a=o.sub(t.pow(2)).div(o.add(t.pow(2))),b=r(2).mul(t).div(o.add(t.pow(2)));let u=a.add(b).div(r(2)),v=a.sub(b).div(r(2));return {K:[[u,v],[v,u]],a,b}}
  function prob(K){return K.map(row=>row.map(v=>v.pow(2)))}
  function purity(K){let A=mm(K,tr(K));return trace(mm(A,A))}
  function swapValue(K){let q=z,n=K.length;for(let x=0;x<n;x++)for(let y=0;y<n;y++)for(let u=0;u<n;u++)for(let v=0;v<n;v++)q=q.add(K[x][y].mul(K[u][v]).mul(K[u][y]).mul(K[x][v]));return q}
  function absSqrtBound(a,b,c){let left=a.add(b).sub(c);return left.le(z)||left.pow(2).le(r(4).mul(a).mul(b))}
  const blind=[];
  for(let i=1;i<=8;i++)for(let j=1;j<=8;j++){
    let ca=kernel(r(i,21)),hi=kernel(r(j,21)),fine=kron(ca.K,hi.K),u=[r(3,5),r(4,5)],U=kron(eye(2),u.map(x=>[x])),lift=mm(U,mm(ca.K,tr(U))),delta=norm(sub(fine,lift)),qf=purity(fine),qc=purity(ca.K),p=prob(fine),pc=prob(ca.K);
    ck("kernel_normalization",norm(ca.K).eq(o)&&norm(fine).eq(o));ck("kernel_normalization",sum(p.flat()).eq(o));ck("swap_purity",swapValue(fine).eq(qf));ck("swap_purity",qf.eq(qc.mul(purity(hi.K))));
    for(let x=0;x<2;x++)for(let y=0;y<2;y++){let q=z;for(let a=0;a<2;a++)for(let b=0;b<2;b++)q=q.add(p[2*x+a][2*y+b]);ck("wall_marginal",q.eq(pc[x][y]))}
    let marg=p.map(sum);
    let fidSum=z;
    for(let x=0;x<4;x++)for(let y=0;y<4;y++){
      const gram=dot(fine[x],fine[y]);const fid2=gram.pow(2).div(marg[x].mul(marg[y]));
      ck("conditional_affinity",fid2.le(o));fidSum=fidSum.add(marg[x].mul(marg[y]).mul(fid2));
    }
    ck("conditional_affinity",fidSum.eq(qf));
    ck("isometric_lift",norm(sub(mm(tr(U),U),eye(2))).eq(z));ck("isometric_lift",purity(lift).eq(qc));
    ck("defect_transport",absSqrtBound(o.sub(qf),o.sub(qc),r(4).mul(delta)));
    const af=ca.a.mul(hi.a),bf=ca.b.mul(hi.a).le(ca.a.mul(hi.b))?ca.a.mul(hi.b):ca.b.mul(hi.a);
    ck("ratio_transport",absSqrtBound(af.pow(2),ca.a.pow(2),delta));
    ck("ratio_transport",absSqrtBound(bf.pow(2),ca.b.pow(2),delta));
    // exact chain likelihood factorization: p / lifted coarse with own fine marginal conditionals
    const ref=prob(lift),cm=pc.map(sum),conditional=marg.map((x,i)=>x.div(cm[Math.floor(i/2)]));
    for(let x=0;x<4;x++)for(let y=0;y<4;y++){
      let c=Math.floor(x/2),d=Math.floor(y/2),own=pc[c][d].mul(conditional[x]).mul(conditional[y]);
      let left=p[x][y].div(own);
      let right=p[x][y].div(marg[x].mul(marg[y])).div(pc[c][d].div(cm[c].mul(cm[d])));
      ck("KL_factorization",left.eq(right));
      ck("KL_factorization",p[x][y].div(ref[x][y]).eq(left.mul(own.div(ref[x][y]))));
    }
    ck("coarse_blind_countermodel",qf.le(qc));
  }
  for(const t of [r(1,20),r(1,5),r(2,5)]){
    let h=kernel(t),q=purity(h.K),rat=h.b.pow(2).div(h.a.pow(2));
    blind.push({hidden_parameter:t.str(),coarse_purity:1,fine_purity:q.num(),excited_transfer_ratio:rat.num()});
    ck("coarse_blind_countermodel",q.le(o)&&r(1,2).le(q));
  }
  // Two identical conditionally independent half paths; wall pair label c,
  // 4 interior states per half. Positive rational affine path family.
  for(let rep=0;rep<24;rep++){
    const n=3,L=4,w=Array.from({length:n},()=>Array.from({length:L},()=>r(ri(2,20)))),v=w.map(row=>row.map(()=>r(ri(-1,1),10))),t=r(1,3);
    const a=w.map((row,c)=>row.map((x,j)=>x.mul(o.add(t.mul(v[c][j]))))),da=w.map((row,c)=>row.map((x,j)=>x.mul(v[c][j]))),K=a.map(sum),dK=da.map(sum),Z=sum(K.map(x=>x.pow(2))),dZ=r(2).mul(dot(K,dK)),p=K.map(x=>x.pow(2).div(Z)),cond=a.map((row,c)=>row.map(x=>x.div(K[c]))),Rhalf=a.map((row,c)=>row.map((x,j)=>da[c][j].div(x))),m=Rhalf.map((row,c)=>dot(row,cond[c])),M=dot(p,m),varm=sum(m.map((x,c)=>p[c].mul(x.sub(M).pow(2))));
    let dP=K.map((x,c)=>r(2).mul(x).mul(dK[c]).div(Z).sub(x.pow(2).mul(dZ).div(Z.pow(2))));
    for(let c=0;c<n;c++){ck("marginal_score",dP[c].eq(r(2).mul(p[c]).mul(m[c].sub(M))));ck("marginal_score",m[c].eq(dK[c].div(K[c])))}
    ck("marginal_score",sum(dP).eq(z));
    let vr=z,vd=z,cov=z;
    for(let c=0;c<n;c++)for(let j=0;j<L;j++)for(let k=0;k<L;k++){
      let wt=p[c].mul(cond[c][j]).mul(cond[c][k]),x=Rhalf[c][j],y=Rhalf[c][k];vr=vr.add(wt.mul(x.add(y).sub(r(2).mul(M)).pow(2)));vd=vd.add(wt.mul(x.sub(y).pow(2)));cov=cov.add(wt.mul(x.sub(M)).mul(y.sub(M)));
    }
    ck("two_arm_fisher",vr.sub(vd).eq(r(4).mul(varm)));ck("two_arm_fisher",cov.eq(varm));ck("two_arm_fisher",sum(dP.map((x,c)=>x.pow(2).div(p[c]))).eq(r(4).mul(varm)));
    // One-half conditional projections fixing walls and one of two interior bits.
    function Q(f,mask){return f.map((row,c)=>row.map((_,j)=>{let inds=[0,1,2,3].filter(k=>(k&mask)===(j&mask));return sum(inds.map(k=>cond[c][k].mul(row[k]))).div(sum(inds.map(k=>cond[c][k])))}))}
    const vnorm=f=>sum(f.map((row,c)=>p[c].mul(sum(row.map((x,j)=>cond[c][j].mul(x.pow(2)))))));
    let f=Rhalf.map(row=>row.map(x=>x.sub(M))),energy=vnorm(f),paid=z;
    for(const mask of [1,2,1,2]){
      let q=Q(f,mask),res=sub(f,q),er=vnorm(res);
      for(let c=0;c<n;c++)ck("conditional_controls",dot(res[c],cond[c]).eq(z));
      ck("projection_telescope",vnorm(f).eq(vnorm(q).add(er)));
      paid=paid.add(er);f=q;
      ck("projection_telescope",energy.eq(vnorm(f).add(paid)));ck("conditional_controls",varm.le(vnorm(f)));
    }
  }
  const archived=[];
  for(const [L,h,a,b] of [[4,8,r(420,1000),r(898,1000)],[6,6,r(256,1000),r(797,1000)]]){
    for(const n of [24,32,48,96]){
      let S=a.pow(Math.floor(n/h)).mul(b.pow(n%h)),q=o.div(o.add(S).pow(2));ck("reference_seed_arithmetic",q.mul(o.add(S).pow(2)).eq(o));ck("reference_seed_arithmetic",z.le(q)&&q.le(o));
      // q>=63/64 is tested as a purely fixed-box long-time check, NOT corner geometry.
      archived.push({L,time_steps:n,excited_trace_upper:S.num(),purity_lower:q.num(),above_63_over_64:r(63,64).le(q),scope:"Inherited fixed-box trace bound; not a matched corner seed."})
    }
  }
  let one=kernel(r(1,5)),q=purity(one.K),singleRatio=one.b.pow(2).div(one.a.pow(2)),last=o,products=[];
  for(const n of [1,2,4,8,16,32,64]){let p=q.pow(n);ck("massive_product",p.le(last));ck("massive_product",singleRatio.le(o));last=p;products.push({copies:n,purity:p.num(),same_largest_excited_to_vacuum_ratio:singleRatio.num()})}
  return {status:"PASS",counts:C,total:Object.values(C).reduce((a,b)=>a+b,0),blind_controls:blind,independent_massive_products:products,archived_fixed_box:archived,scope:"Exact rational finite positive kernels, isometric lifts, conditional affinity, swap, conditional likelihood and score identities, projection controls and inherited trace arithmetic. No actual RG refinement bound, new Wilson production, independent cold proof review or Lean."}
}
const result=suite(); if(result.total!==4881) throw Error('count mismatch'); console.log(JSON.stringify(result,null,2));
