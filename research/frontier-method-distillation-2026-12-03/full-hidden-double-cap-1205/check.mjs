function suite(){
  function gcd(a,b){if(a<0n)a=-a;while(b){[a,b]=[b,a%b]}return a||1n}
  class R{constructor(a,b=1){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero");if(b<0n){a=-a;b=-b}const g=gcd(a,b);this.n=a/g;this.d=b/g}add(x){return new R(this.n*x.d+x.n*this.d,this.d*x.d)}sub(x){return new R(this.n*x.d-x.n*this.d,this.d*x.d)}mul(x){return new R(this.n*x.n,this.d*x.d)}div(x){return new R(this.n*x.d,this.d*x.n)}neg(){return new R(-this.n,this.d)}abs(){return this.n<0n?this.neg():this}pow(k){return new R(this.n**BigInt(k),this.d**BigInt(k))}eq(x){return this.n===x.n&&this.d===x.d}le(x){return this.n*x.d<=x.n*this.d}}
  const r=(a,b=1)=>new R(a,b),z=r(0),o=r(1),sum=xs=>xs.reduce((s,x)=>s.add(x),z);
  const counts={actual_lattice_incidence:0,actual_colour_independence:0,finite_conditional_dirichlet:0,finite_spectral_filter:0,finite_source_response:0,replica_bilinear:0,weighted_sphere_divergence:0,weighted_sphere_upper:0,radial_base_hessian:0,double_cut_and_countercontrols:0,hidden_mixture_divergence:0};
  function ck(k,v){if(!v)throw Error(k+" failed #"+counts[k]);counts[k]++}
  let seed=12053941;function rng(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed}const ri=(a,b)=>a+rng()%(b-a+1);
  for(const L of [4,6,8])for(const arm of [0,1,3]){
    const V=L**3,n=3*V,N=n*(1+2*arm),sites=Array.from({length:V},(_,i)=>i);
    const shift=(x,k)=>{let p=[x%L,Math.floor(x/L)%L,Math.floor(x/L**2)];p[k]=(p[k]+1)%L;return p[0]+L*p[1]+L**2*p[2]};
    const edge=(x,k)=>3*x+k,sp=[];
    for(const x of sites)for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)sp.push([edge(x,i),edge(shift(x,i),j),edge(shift(x,j),i),edge(x,j)]);
    let factors=[];
    for(let side=0;side<2;side++)for(let k=0;k<=arm;k++){
      const b=k===0?0:n*(1+side*arm+k-1);
      for(const p of sp)factors.push({h:p.map(i=>b+i),v:k===0?p:[]});
      if(k<arm){const bb=n*(1+side*arm+k);for(let i=0;i<n;i++)factors.push({h:[b+i,bb+i],v:k===0?[i]:[]})}
    }
    const adj=Array.from({length:N},()=>new Set),row=Array(n).fill(0),col=Array(N).fill(0);
    for(const f of factors){
      ck("actual_lattice_incidence",new Set(f.h).size===f.h.length);
      for(let i of f.h)for(let j of f.h)if(i!==j)adj[i].add(j);
      for(let i of f.v){row[i]+=f.h.length;for(let j of f.h)col[j]++}
    }
    const colors=Array(N).fill(-1);
    for(let i=0;i<N;i++){
      ck("actual_lattice_incidence",adj[i].size<=14);
      ck("actual_lattice_incidence",col[i]<=(i<n?34:1));
      const used=new Set([...adj[i]].map(j=>colors[j]));let c=0;while(used.has(c))c++;colors[i]=c;ck("actual_colour_independence",c<15);
    }
    for(const x of row)ck("actual_lattice_incidence",x<=36);
    for(const f of factors)ck("actual_colour_independence",new Set(f.h.map(i=>colors[i])).size===f.h.length);
  }
  const n=4,N=16,all=Array.from({length:N},(_,i)=>i),par=(x,J)=>J.reduce((s,i)=>s*(x&(1<<i)?-1:1),1);
  const factors=[[0,1],[1,2],[2,3],[3,0],[0],[1],[2],[3]],cols=[[0,2],[1,3]],q=2;
  for(let t=0;t<18;t++){
    const weights=factors.map(()=>r(ri(1,20),ri(1,10))),sign=factors.map(()=>ri(0,1)?1:-1);
    const wt=all.map(x=>factors.reduce((p,J,i)=>p.mul(par(x,J)===sign[i]?weights[i]:o),o)),Z=sum(wt),p=wt.map(w=>w.div(Z));
    const E=f=>sum(f.map((v,i)=>v.mul(p[i]))),inner=(f,g)=>E(f.map((v,i)=>v.mul(g[i]))),norm=f=>inner(f,f);
    const center=f=>{let a=E(f);return f.map(v=>v.sub(a))};
    const Q=cols.map(J=>{const mask=J.reduce((s,j)=>s|1<<j,0);return f=>{const den=new Map,num=new Map;for(const x of all){const k=x&~mask;den.set(k,(den.get(k)||z).add(wt[x]));num.set(k,(num.get(k)||z).add(wt[x].mul(f[x])))}return all.map(x=>num.get(x&~mask).div(den.get(x&~mask)))}});
    const Rm=f=>{const qq=Q.map(a=>a(f));return all.map(x=>sum(qq.map(v=>v[x])).div(r(q)))};
    const sub=(a,b)=>a.map((v,i)=>v.sub(b[i]));
    const scores=Array.from({length:4},()=>factors.map(()=>r(ri(-3,3))));
    const S=scores.map(cs=>center(all.map(x=>sum(factors.map((J,i)=>cs[i].mul(r(par(x,J))))))));
    const A=scores.map(cs=>Array.from({length:n},(_,j)=>sum(cs.filter((_,i)=>factors[i].includes(j)).map(c=>c.abs()))));
    const max=xs=>xs.reduce((a,b)=>a.le(b)?b:a,z),K=max(A.map(sum)).mul(max(Array.from({length:n},(_,j)=>sum(A.map(a=>a[j]))))).div(r(q));
    const h=center(all.map(()=>r(ri(-7,7)))),sigma=norm(h);
    const tests=[...Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>r(i===j?1:0))),...Array.from({length:10},()=>Array.from({length:4},()=>r(ri(-3,3))))];
    for(const a of tests){
      const f=all.map(x=>sum(S.map((s,i)=>s[x].mul(a[i])))),a2=sum(a.map(v=>v.pow(2))),energy=inner(f,sub(f,Rm(f)));
      ck("finite_conditional_dirichlet",z.le(energy));ck("finite_conditional_dirichlet",energy.le(K.mul(a2)));
      let ff=f;
      for(let m=1;m<=4;m++){
        ff=Rm(ff);const g=sub(f,ff),em=inner(f,g);
        ck("finite_spectral_filter",z.le(em));ck("finite_spectral_filter",em.le(r(m).mul(energy)));ck("finite_spectral_filter",norm(g).le(em));
      }
    }
    let F=S.map(s=>s);
    for(let m=1;m<=4;m++){
      F=F.map(s=>Rm(s));const c=S.map((s,i)=>inner(h,sub(s,F[i])));
      ck("finite_source_response",sum(c.map(v=>v.pow(2))).le(r(m).mul(K).mul(sigma)));
      const hNext=Rm(h);for(let i=0;i<S.length;i++)ck("replica_bilinear",inner(h,sub(S[i],Rm(S[i]))).eq(inner(sub(h,hNext),S[i])));
    }
    const s=S[0];let exact=z;
    for(const J of cols){
      const mask=J.reduce((s,j)=>s|1<<j,0);
      for(const x of all){const ys=all.filter(y=>(x&~mask)===(y&~mask)),den=sum(ys.map(y=>wt[y]));for(const y of ys){
        exact=exact.add(p[x].mul(wt[y].div(den)).mul(h[x].sub(h[y])).mul(s[x].sub(s[y])).div(r(2*q)));
      }}
    }
    ck("replica_bilinear",exact.eq(inner(h,sub(s,Rm(s)))));
  }
  const addp=(a,b)=>{let m=new Map(a);for(const [k,v] of b){let x=(m.get(k)||z).add(v);if(x.eq(z))m.delete(k);else m.set(k,x)}return m};
  const scl=(a,s)=>new Map([...a].map(([k,v])=>[k,v.mul(s)]).filter(([k,v])=>!v.eq(z)));
  const subp=(a,b)=>addp(a,scl(b,r(-1))),cn=x=>new Map(x.eq(z)?[]:[[0,x]]),xx=Array.from({length:4},(_,i)=>new Map([[16**i,o]]));
  function mulp(a,b){let m=new Map;for(const [i,x] of a)for(const [j,y] of b){let k=i+j,v=(m.get(k)||z).add(x.mul(y));if(v.eq(z))m.delete(k);else m.set(k,v)}return m}
  function psum(a){return a.reduce(addp,new Map)}
  function dp(a,j){let m=new Map;for(const [k,v] of a){let e=Math.floor(k/16**j)%16;if(e)m.set(k-16**j,v.mul(r(e)))}return m}
  const Etable=[[[1,-1],[0,1],[3,-1],[2,1]],[[2,-1],[3,1],[0,1],[1,-1]],[[3,-1],[2,-1],[1,1],[0,1]]];
  function D(a,i){return psum(Etable[i].map(([j,s],k)=>scl(mulp(xx[j],dp(a,k)),r(s))))}
  function eps(a,b,c){if(a===b||a===c||b===c)return 0;return (a===0&&b===1&&c===2)||(a===1&&b===2&&c===0)||(a===2&&b===0&&c===1)?1:-1}
  const sq=a=>mulp(a,a);
  function integ(a){let v=z;for(const [k,x] of a){let es=Array.from({length:4},(_,i)=>Math.floor(k/16**i)%16);if(es.some(e=>e%2))continue;let num=1n,den=1n,M=es.reduce((s,e)=>s+e,0)/2;for(const e of es)for(let j=e-1;j>0;j-=2)num*=BigInt(j);for(let j=0;j<M;j++)den*=BigInt(4+2*j);v=v.add(x.mul(r(num,den)))}return v}
  for(let trial=0;trial<24;trial++){
    const a=r(ri(-4,4),5),p=addp(cn(o),scl(xx[0],a)),bp=Array.from({length:3},()=>psum([cn(r(ri(-3,3))),...xx.map(x=>scl(x,r(ri(-3,3)))),...Array.from({length:5},()=>scl(mulp(xx[ri(0,3)],xx[ri(0,3)]),r(ri(-3,3))))]));
    const v=bp.map(b=>mulp(p,b)),div=psum(v.map((b,j)=>D(b,j))),dpb=psum(bp.map((b,j)=>mulp(D(p,j),b))),divmu=addp(div,dpb);
    const grad=v.map((b,i)=>Array.from({length:3},(_,j)=>subp(D(b,j),psum(v.map((c,k)=>scl(c,r(eps(j,k,i))))))));
    const trace=psum(grad.flatMap((row,i)=>row.map((g,j)=>mulp(g,grad[j][i])))),hs=psum(grad.flat().map(sq)),vn=psum(v.map(sq)),bn=psum(bp.map(sq)),minusH=addp(mulp(mulp(p,scl(xx[0],a)),bn),sq(dpb));
    const lhs=integ(mulp(p,sq(divmu))),rhs=integ(mulp(p,psum([trace,scl(vn,r(2)),minusH])));
    ck("weighted_sphere_divergence",lhs.eq(rhs));ck("weighted_sphere_upper",lhs.le(integ(mulp(p,psum([hs,scl(vn,r(2)),minusH])))));
    for(let i=0;i<3;i++)for(let j=0;j<3;j++){
      const hh=addp(D(D(p,j),i),psum([0,1,2].map(k=>scl(D(p,k),r(eps(i,j,k))))));
      ck("weighted_sphere_divergence",integ(sq(subp(hh,i===j?scl(xx[0],a.neg()):cn(z)))).eq(z));
    }
    // Two hidden conditional densities p+ and p- with uniform marginal.
    // Use v=p+p- b to keep every divergence polynomial.
    const pm=subp(cn(o),scl(xx[0],a)),vMix=bp.map(b=>mulp(mulp(p,pm),b));
    const dm=psum(vMix.map((b,j)=>D(b,j))),dpPlus=dpb,dpMinus=scl(dpb,r(-1));
    const zp=mulp(pm,dpPlus),zm=mulp(p,dpMinus),dplus=addp(dm,zp),dminus=addp(dm,zm);
    const conditional= scl(addp(mulp(p,dplus),mulp(pm,dminus)),r(1,2));
    ck("hidden_mixture_divergence",integ(sq(subp(conditional,dm))).eq(z));
    const complete=integ(scl(addp(mulp(p,sq(dplus)),mulp(pm,sq(dminus))),r(1,2)));
    const missing=integ(scl(addp(mulp(p,sq(zp)),mulp(pm,sq(zm))),r(1,2)));
    ck("hidden_mixture_divergence",complete.eq(integ(sq(dm)).add(missing)));
    ck("hidden_mixture_divergence",z.le(missing));
  }
  for(let k=1;k<=40;k++){
    const t=r(k,41),ss=r(2).mul(t).div(o.add(t.pow(2))),cc=o.sub(t.pow(2)).div(o.add(t.pow(2)));
    ck("radial_base_hessian",ss.pow(2).add(cc.pow(2)).eq(o));ck("radial_base_hessian",r(2).div(ss.pow(2)).add(r(2).div(cc.pow(2))).eq(r(2).div(ss.pow(2).mul(cc.pow(2)))));
  }
  for(let k=2;k<=20;k++){
    const m=k*k,delta=r(1,m),varh=delta,scoreGram=r(m),energy=scoreGram.mul(delta),response=scoreGram.mul(varh);
    ck("double_cut_and_countercontrols",energy.eq(o));ck("double_cut_and_countercontrols",response.eq(o));ck("double_cut_and_countercontrols",r(1,k*k+1).le(r(1,k*k)));
    for(let j=1;j<=8;j++){const lambda=r(j,9),tau=r(4,9);if(tau.le(lambda))ck("double_cut_and_countercontrols",o.le(lambda.div(tau)));ck("double_cut_and_countercontrols",o.sub(o.sub(lambda).pow(k)).pow(2).le(r(k).mul(lambda)))}
  }
  return {status:"PASS",counts,total:Object.values(counts).reduce((a,b)=>a+b,0),scope:"Exact rational/integer finite controls: actual lattice incidence, finite signed Gibbs projections, sphere polynomial weighted divergence and hidden mixture identities, radial algebra and scalar countercontrols. No Wilson production, independent proof review, Lean or uniform gap."};
}
const result=suite(); if(result.total!==194706) throw Error('count mismatch'); console.log(JSON.stringify(result,null,2));
