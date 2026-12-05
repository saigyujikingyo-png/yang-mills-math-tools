function suite(){
  function gcd(a,b){if(a<0n)a=-a;while(b){[a,b]=[b,a%b]}return a||1n}
  class R{constructor(a,b=1){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero denominator");if(b<0n){a=-a;b=-b}let g=gcd(a,b);this.n=a/g;this.d=b/g}add(x){return new R(this.n*x.d+x.n*this.d,this.d*x.d)}sub(x){return new R(this.n*x.d-x.n*this.d,this.d*x.d)}mul(x){return new R(this.n*x.n,this.d*x.d)}div(x){return new R(this.n*x.d,this.d*x.n)}neg(){return new R(-this.n,this.d)}abs(){return this.n<0n?this.neg():this}pow(k){return new R(this.n**BigInt(k),this.d**BigInt(k))}le(x){return this.n*x.d<=x.n*this.d}eq(x){return this.n===x.n&&this.d===x.d}num(){return Number(this.n)/Number(this.d)}str(){return this.n+"/"+this.d}}
  const r=(a,b=1)=>new R(a,b),z=r(0),o=r(1),sum=a=>a.reduce((s,x)=>s.add(x),z),max=(a,b)=>a.le(b)?b:a,min=(a,b)=>a.le(b)?a:b, dot=(a,b)=>sum(a.map((v,i)=>v.mul(b[i]))),choose=(n,k)=>{let v=1n;for(let j=1;j<=k;j++)v=v*BigInt(n-j+1)/BigInt(j);return r(v)};
  const counts={filter_coefficients:0,filter_order:0,pointwise_localizer:0,spectral_weight:0,full_gram_localizer:0,thermal_exterior_trace:0,thermal_count_gate:0,thermal_power_control:0,arm_kernel_mean:0,hoeffding_decomposition:0,conditional_variance:0,old_Wilson_interval_arithmetic:0,moment_indistinguishability:0};
  function ck(k,b){if(!b)throw Error(k+" #"+counts[k]);counts[k]++}
  let seed=12055153;function rng(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed}const ri=(a,b)=>a+rng()%(b-a+1);
  function poly(m,k){let a=Array(m+1).fill(z);for(let j=k;j<=m;j++)for(let l=0;l<=m-j;l++)a[j+l]=a[j+l].add(choose(m,j).mul(choose(m-j,l)).mul(r(l%2?-1:1)));return a}
  const evalp=(p,x)=>p.reduceRight((v,a)=>v.mul(x).add(a),z);
  const tail=(m,k,x)=>sum(Array.from({length:m-k+1},(_,i)=>{let j=k+i;return choose(m,j).mul(x.pow(j)).mul(o.sub(x).pow(m-j))}));
  const prod=(a,b)=>Array.from({length:a.length+b.length-1},(_,i)=>sum(a.map((v,j)=>i-j>=0&&i-j<b.length?v.mul(b[i-j]):z)));
  const configs=[];
  for(const [lo,hi] of [[r(1,3),r(2,3)],[r(1,2),r(3,4)],[r(3,4),r(9,10)]])for(const m of [2,5,12,24]){
    const mid=lo.add(hi).div(r(2)),k=Number((mid.n*BigInt(m)+mid.d-1n)/mid.d),p=poly(m,k),pr=evalp(p,lo),ps=evalp(p,hi),c=hi.sub(lo).mul(ps.pow(2)),l=lo.mul(pr.pow(2));
    ck("filter_coefficients",p[0].eq(z)&&evalp(p,o).eq(o));ck("filter_coefficients",sum(p.map(x=>x.abs())).le(r(3).pow(m)));
    let prev=z;
    for(let j=0;j<=40;j++){
      let x=r(j,40),v=evalp(p,x);ck("filter_coefficients",v.eq(tail(m,k,x)));ck("filter_order",prev.le(v)&&v.le(o));prev=v;
      let hiBand=hi.le(x),g=x.sub(lo).mul(v.pow(2)),bound=hiBand?c:l.neg();ck("pointwise_localizer",bound.le(g));
      if(hiBand)ck("pointwise_localizer",ps.pow(2).le(v.pow(2)));
    }
    configs.push({lo,hi,m,k,p,pr,ps,c,l});
    for(let t=0;t<12;t++){
      let x=Array.from({length:7},()=>r(ri(0,20),20)),raw=Array.from({length:7},()=>r(ri(1,13))),w=raw.map(v=>v.div(sum(raw))),p2=prod(p,p),mom=Array.from({length:2*m+2},(_,j)=>sum(x.map((v,i)=>w[i].mul(v.pow(j))))),G=dot(p2,mom.slice(0,p2.length)),q=dot(p2,mom.slice(1,p2.length+1)),d=G.sub(q),signed=q.sub(lo.mul(G)),mass=sum(w.filter((_,i)=>hi.le(x[i]))),eps=max(z,signed);
      ck("spectral_weight",G.eq(sum(x.map((v,i)=>w[i].mul(evalp(p,v).pow(2))))));
      ck("spectral_weight",o.sub(lo).mul(G).sub(d).eq(signed));
      ck("spectral_weight",mass.mul(c.add(l)).le(eps.add(l)));
      ck("spectral_weight",mass.mul(ps.pow(2)).le(G));
      // Full Gram: rank-one positive matrix measure, including signed cross entries.
      let vv=x.map(()=>[r(ri(-3,3)),r(ri(-3,3))]),mat=f=>[0,1].map(i=>[0,1].map(j=>sum(x.map((v,k)=>w[k].mul(vv[k][i]).mul(vv[k][j]).mul(f(v))))));
      let G0=mat(()=>o),Gs=mat(v=>hi.le(v)?o:z),J=mat(v=>v.sub(lo).mul(evalp(p,v).pow(2))),M=J.map((row,i)=>row.map((v,j)=>v.add(l.mul(G0[i][j])).sub(c.add(l).mul(Gs[i][j]))));
      ck("full_gram_localizer",z.le(M[0][0])&&z.le(M[1][1])&&M[0][1].eq(M[1][0])&&M[0][1].pow(2).le(M[0][0].mul(M[1][1])));
    }
  }
  const wedgeExamples=[];
  for(let t=0;t<36;t++){
    let raw=Array.from({length:ri(2,7)},()=>r(ri(1,30))).sort((a,b)=>a.le(b)?1:-1),p=raw.map(v=>v.div(sum(raw))),pur=sum(p.map(v=>v.pow(2))),eig=[];for(let i=0;i<p.length;i++)for(let j=i+1;j<p.length;j++)eig.push(p[i].mul(p[j]));let top=p[0].mul(p[1]),ratio=p[1].div(p[0]),T=sum(eig);
    ck("thermal_exterior_trace",T.eq(o.sub(pur).div(r(2))));ck("thermal_exterior_trace",T.le(r(1,2))&&pur.le(p[0])&&pur.pow(2).mul(ratio).le(top));
    for(let j=1;j<=8;j++){
      let t1=sum(eig.map(v=>v.pow(j))),q1=sum(p.map(v=>v.pow(j))),q2=sum(p.map(v=>v.pow(2*j)));
      ck("thermal_exterior_trace",t1.eq(q1.pow(2).sub(q2).div(r(2))));
      ck("thermal_power_control",pur.pow(2*j).mul(ratio.pow(j)).le(t1));
      ck("thermal_power_control",sum(p.map(v=>v.pow(j+1))).div(q1).le(p[0]));
    }
    for(const sf of [r(1,3),r(2,3),r(9,10)]){
      let hi=pur.pow(2).mul(sf),lo=hi.mul(r(2,3)),m=10,k=Number((lo.add(hi).mul(r(m,2)).n+lo.add(hi).mul(r(m,2)).d-1n)/lo.add(hi).mul(r(m,2)).d),p0=poly(m,k),pr=evalp(p0,lo),ps=evalp(p0,hi),c=hi.sub(lo).mul(ps.pow(2)),l=lo.mul(pr.pow(2)),S=sum(eig.map(v=>v.mul(v.sub(lo)).mul(evalp(p0,v).pow(2)))),eps=max(z,S),mass=sum(eig.filter(v=>hi.le(v))),norm=sum(eig.map(v=>v.mul(evalp(p0,v).pow(2))));
      ck("thermal_count_gate",mass.mul(c.add(l)).le(eps.add(l.mul(T))));
      ck("thermal_count_gate",mass.mul(ps.pow(2)).le(norm));
      if(sf.le(ratio)){ck("thermal_count_gate",hi.le(mass));ck("thermal_count_gate",hi.mul(c.add(l)).le(eps.add(l.mul(T))));ck("thermal_count_gate",hi.mul(ps.pow(2)).le(norm))}
    }
  }
  for(const raw of [[100,2,1],[100,15,5],[10,9,8,7,6]]){
    let p=raw.map(v=>r(v,raw.reduce((a,b)=>a+b,0))),pur=sum(p.map(v=>v.pow(2))),sf=r(1,2),s=pur.pow(2).mul(sf),eig=[];for(let i=0;i<p.length;i++)for(let j=i+1;j<p.length;j++)eig.push(p[i].mul(p[j]));let first=null;for(let j=1;j<=32;j++)if(sum(eig.map(x=>x.pow(j))).le(s.pow(j))&&!sum(eig.map(x=>x.pow(j))).eq(s.pow(j))){first=j;break}
    wedgeExamples.push({weights:raw,purity:pur.num(),actual_ratio:p[1].div(p[0]).num(),target_ratio:0.5,first_power_strictly_passing:first});
  }
  // Frozen scalar directional certificate: conditional iid arms of (W,B),
  // B=S_arm R. Exact conditional variance by Hoeffding decomposition.
  for(let trial=0;trial<24;trial++){
    const raw=Array.from({length:3},()=>r(ri(1,7))),p=raw.map(v=>v.div(sum(raw))),v=p.map(()=>[r(ri(-4,4),2),r(ri(-4,4),3)]),b=ri(2,9),rho=r(ri(1,7),10),c=r(1,4*b),a=r(1).sub(r(1,2*b)).neg(),A=[ [rho.neg(),o],[o,a] ],inner=(x,y)=>dot(x,A.map(row=>dot(row,y))),mu=[0,1].map(j=>sum(v.map((x,i)=>p[i].mul(x[j])))),eb2=sum(v.map((x,i)=>p[i].mul(x[1].pow(2)))),K=(x,y)=>inner(x,y).sub(c.mul(x[1].pow(2).add(y[1].pow(2)))),mean=inner(mu,mu).sub(r(2).mul(c).mul(eb2)),cent=v.map(x=>x.map((y,i)=>y.sub(mu[i]))),h1=v.map((x,i)=>inner(cent[i],mu).sub(c.mul(x[1].pow(2).sub(eb2)))),h2=(i,j)=>inner(cent[i],cent[j]),marg=sum(v.map((x,i)=>sum(v.map((y,j)=>p[i].mul(p[j]).mul(K(x,y))))));
    ck("arm_kernel_mean",mean.eq(marg));ck("arm_kernel_mean",sum(h1.map((x,i)=>x.mul(p[i]))).eq(z));
    let h1v=sum(h1.map((x,i)=>p[i].mul(x.pow(2)))),h2v=z;for(let i=0;i<3;i++)for(let j=0;j<3;j++){
      ck("hoeffding_decomposition",K(v[i],v[j]).eq(mean.add(h1[i]).add(h1[j]).add(h2(i,j))));
      h2v=h2v.add(p[i].mul(p[j]).mul(h2(i,j).pow(2)));
    }
    for(let i=0;i<3;i++)ck("hoeffding_decomposition",sum(p.map((w,j)=>w.mul(h2(i,j)))).eq(z));
    for(let m=2;m<=4;m++){
      let e=z,e2=z;
      for(let code=0;code<3**m;code++){let inds=Array.from({length:m},(_,i)=>Math.floor(code/3**i)%3),wt=inds.reduce((a,j)=>a.mul(p[j]),o),u=z;for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)u=u.add(K(v[inds[i]],v[inds[j]]));u=u.div(r(m*(m-1),2));e=e.add(wt.mul(u));e2=e2.add(wt.mul(u.pow(2)))}
      ck("conditional_variance",e.eq(mean));ck("conditional_variance",e2.sub(e.pow(2)).eq(r(4,m).mul(h1v).add(r(2,m*(m-1)).mul(h2v))));
    }
  }
  // Finite moments cannot certify zero mass above a threshold in general.
  for(let m=1;m<=8;m++){
    let x=Array.from({length:m+1},(_,i)=>r(i+1,2*(m+2))),y=r(9,10),L=x.map((v,i)=>x.reduce((p,u,j)=>j===i?p:p.mul(y.sub(u)).div(v.sub(u)),o)),eps=r(1,2*(m+1)).div(L.reduce((s,v)=>s.add(v.abs()),o)),w=x.map((_,i)=>r(1,m+1).sub(eps.mul(L[i])));
    ck("moment_indistinguishability",w.every(v=>z.le(v)));
    for(let k=0;k<=m;k++)ck("moment_indistinguishability",sum(x.map((v,i)=>w[i].mul(v.pow(k)))).add(eps.mul(y.pow(k))).eq(sum(x.map(v=>v.pow(k))).div(r(m+1))));
  }
  // Exact conservative decimal envelopes from the archived zero-mode-strip report.
  // The upper A12 and A22 and upper/lower A11 are widened to integer / 1e9.
  const oldInputs=[{L:4,lo:252565,hi:266567,cross:6802,A22:4172},{L:6,lo:233408,hi:247858,cross:4967,A22:5652}];
  const oldBounds=[];
  for(const d of oldInputs){
    let l=r(d.lo,1e9),u=r(d.hi,1e9),b=r(d.cross,1e9),c=r(d.A22,1e9);
    for(const s of [r(1,2),r(3,5),r(13,20)]){
      let g=s.pow(2).sub(r(11,64).mul(s)).add(r(1,256)),den=u.mul(g).sub(b),shift=z;
      if(z.le(c.sub(b.mul(g)))&&!den.eq(z)&&z.le(den))shift=c.sub(b.mul(g)).div(den);
      const raw=c.div(l.mul(g.pow(2))),improved=c.add(r(2).mul(shift).mul(b)).add(shift.pow(2).mul(u)).div(l.mul(g.add(shift).pow(2)));
      ck("old_Wilson_interval_arithmetic",z.le(shift)&&z.le(g)&&improved.le(raw));
      for(let j=0;j<=12;j++){let x=s.add(o.sub(s).mul(r(j,12))),gx=x.pow(2).sub(r(11,64).mul(x)).add(r(1,256));ck("old_Wilson_interval_arithmetic",g.add(shift).pow(2).le(gx.add(shift).pow(2)))}
      oldBounds.push({L:d.L,threshold:s.num(),shift:shift.num(),plain_upper:raw.num(),optimized_upper:improved.num(),exact_upper:improved.str(),rounded_percent_upper:Math.ceil(10000*Math.min(1,improved.num()))/100});
    }
  }
  return {status:"PASS",counts,total:Object.values(counts).reduce((a,b)=>a+b,0),archived_Wilson_input:{commit:"7b6558105da05c056bff754ca4f0b37ba556dd24",file:"research/zero-mode-strip-2026-12-04/math_tools/handoffs/2026-12-04/zero-mode-strip/report.json",widened_intervals_1e9:oldInputs,scope:"Retrospective arithmetic of inherited nominal working-event source Gram intervals; not a new chain or independent event."},archived_Wilson_bounds:oldBounds,wedge_controls:wedgeExamples,scope:"Exact finite rational polynomial, spectral matrix, exterior-square trace, iid arm U-statistic, moment ambiguity and archived-interval arithmetic controls. No new Wilson production, independent continuous audit or Lean."}
}
const result=suite(); if(result.total!==4312) throw Error('count mismatch'); console.log(JSON.stringify(result,null,2));
