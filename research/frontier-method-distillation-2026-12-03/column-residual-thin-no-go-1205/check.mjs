function suite(){
  function gcd(a,b){if(a<0n)a=-a;while(b){[a,b]=[b,a%b]}return a||1n}
  class R{constructor(a,b=1){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero");if(b<0n){a=-a;b=-b}let g=gcd(a,b);this.n=a/g;this.d=b/g}add(x){return new R(this.n*x.d+x.n*this.d,this.d*x.d)}sub(x){return new R(this.n*x.d-x.n*this.d,this.d*x.d)}mul(x){return new R(this.n*x.n,this.d*x.d)}div(x){return new R(this.n*x.d,this.d*x.n)}pow(k){if(k<0)return new R(this.d**BigInt(-k),this.n**BigInt(-k));return new R(this.n**BigInt(k),this.d**BigInt(k))}abs(){return this.n<0n?new R(-this.n,this.d):this}eq(x){return this.n===x.n&&this.d===x.d}le(x){return this.n*x.d<=x.n*this.d}num(){return Number(this.n)/Number(this.d)}}
  const r=(a,b=1)=>new R(a,b),z=r(0),o=r(1),sum=a=>a.reduce((v,x)=>v.add(x),z),dot=(a,b)=>sum(a.map((v,i)=>v.mul(b[i]))),mm=(A,B)=>A.map(row=>B[0].map((_,j)=>dot(row,B.map(x=>x[j])))),norm=A=>{let d=sum(A.flat());return A.map(row=>row.map(v=>v.div(d)))},marg=A=>A.map(sum),tmarg=A=>A[0].map((_,j)=>sum(A.map(row=>row[j]))),op=(a,b)=>a.map(x=>b.map(y=>x.mul(y))),diag=h=>[[h[0],z],[z,h[1]]],normalize=a=>a.map(x=>x.div(sum(a)));
  const counts={one_arm_messages:0,half_kernel_factorization:0,two_wall_factorization:0,interior_block_forgetting:0,compensated_score:0,conditional_likelihood_chain:0,mediated_countercontrol:0,private_reservoir_incidence:0,nested_path_geometry:0,thin_product_control:0,hellinger_pushforward:0,seed_defect_arithmetic:0};
  function ck(k,x){if(!x)throw Error(k+" failed #"+counts[k]);counts[k]++}
  let seed=12055759;function rng(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed}const ri=(a,b)=>a+rng()%(b-a+1);
  // Finite positive binary path analogue of inhomogeneous one-link
  // conditional chains, with arbitrary external fields and transported signs.
  // Maximum bond weight ratio g=3 gives theta=1/2 and Delta=2 log(3).
  const L=12,g=r(3);
  function path(){
    const h=Array.from({length:L+1},()=>[r(ri(1,15),ri(1,5)),r(ri(1,15),ri(1,5))]);
    const B=Array.from({length:L},()=>{const t=r(ri(1,3)),sg=ri(0,1);return [0,1].map(i=>[0,1].map(j=>(i^j)===sg?t:o))});
    return {h,B,seg:(a,b)=>{let K=diag(h[a]);for(let i=a;i<b;i++)K=mm(mm(K,B[i]),diag(h[i+1]));return K}}
  }
  function ratioBound(x,num,den){let y=x.pow(den),u=g.pow(num);return o.div(u).le(y)&&y.le(u)}
  for(let tr=0;tr<30;tr++){
    const paths=[path(),path()],full=paths.map(p=>norm(p.seg(0,L)));
    for(const Rr of [1,2,3,4,5]){
      const den=2**(Rr-1),left=[],right=[];
      for(let s=0;s<2;s++){
        const P=full[s],p=paths[s],l=marg(norm(p.seg(0,Rr))),rr=tmarg(norm(p.seg(L-Rr,L)));
        left.push(l);right.push(rr);
        for(let i=0;i<2;i++)for(let j=0;j<2;j++){
          ck("one_arm_messages",ratioBound(P[i][j].div(tmarg(P)[j]).div(l[i]),2,den));
          ck("one_arm_messages",ratioBound(P[i][j].div(marg(P)[i]).div(rr[j]),2,den));
          ck("half_kernel_factorization",ratioBound(P[i][j].div(l[i].mul(rr[j])),4,den));
        }
      }
      const actual=norm(full[0].map((row,i)=>row.map((x,j)=>x.mul(full[1][i][j])))),kl=normalize(left[0].map((v,i)=>v.mul(left[1][i]))),kr=normalize(right[0].map((v,i)=>v.mul(right[1][i])));
      for(let i=0;i<2;i++)for(let j=0;j<2;j++)ck("two_wall_factorization",ratioBound(actual[i][j].div(kl[i].mul(kr[j])),16,den));
    }
    // Central block consists of the two adjacent times 5,6. Compare
    // full fixed-wall law with local free endpoints, including all fields.
    for(const p of paths)for(const Rr of [1,2,3,4,5]){
      const a=5,b=6,den=2**(Rr-1),K=p.seg(a,b),Lf=tmarg(p.seg(a-Rr,a)),Rf=marg(p.seg(b,b+Rr)),free=norm(K.map((row,i)=>row.map((v,j)=>v.mul(Lf[i]).mul(Rf[j]).div(p.h[a][i].mul(p.h[b][j])))));
      const A=p.seg(0,a),B=p.seg(b,L),f=Array.from({length:2},()=>Array.from({length:2},()=>r(ri(-4,4),4))),F0=sum(f.flatMap((row,i)=>row.map((v,j)=>v.mul(free[i][j]))));
      for(let x=0;x<2;x++)for(let y=0;y<2;y++){
        const fixed=norm(K.map((row,i)=>row.map((v,j)=>v.mul(A[x][i]).mul(B[j][y]).div(p.h[a][i].mul(p.h[b][j])))));
        for(let i=0;i<2;i++)for(let j=0;j<2;j++)ck("interior_block_forgetting",ratioBound(fixed[i][j].div(free[i][j]),4,den));
        let m=sum(f.flatMap((row,i)=>row.map((v,j)=>v.mul(fixed[i][j]))));
        // eta=4 log(3)/den <=8/den, |f|<=1.
        ck("compensated_score",m.sub(F0).abs().le(r(8,den)));
      }
    }
  }
  // Exact likelihood-ratio decomposition for the hidden-wall info:
  // C,D independent fair retained labels, L,R latent collars, U,V
  // conditionally independent noisy copies of their own collar.
  // Direct conditional error = 0; mediated info remains strictly positive.
  const controls=[];
  for(const lam of [r(1,4),r(1,2),r(3,4),r(15,16)]){
    for(const e of [r(1,16),r(1,8),r(1,4)]){
      const jointLR=[0,1].map(i=>[0,1].map(j=>o.add(lam.mul(r(i===j?1:-1))).div(r(4))));
      const ch=[0,1].map(i=>[0,1].map(j=>i===j?o.sub(e):e));
      const jointUV=mm(mm(ch,jointLR),ch),tv=sum(jointUV.flat().map(x=>x.sub(r(1,4)).abs())).div(r(2)),l=lam.mul(o.sub(r(2).mul(e)).pow(2));
      ck("mediated_countercontrol",tv.eq(l.div(r(2)))&&z.le(tv)&&!tv.eq(z));
      for(let i=0;i<2;i++)for(let j=0;j<2;j++)for(let u=0;u<2;u++)for(let v=0;v<2;v++){
        const p=jointLR[i][j].mul(ch[i][u]).mul(ch[j][v]),ref=r(1,4).mul(ch[i][u]).mul(ch[j][v]);ck("conditional_likelihood_chain",p.div(ref).eq(r(4).mul(jointLR[i][j])));
      }
      controls.push({collar_correlation:lam.num(),wall_flip:e.num(),direct_conditional_log_error:0,wall_TV_from_independence:tv.num()});
    }
  }
  // Real four-dimensional periodic plaquette incidence for all independent
  // inner fine edges of all straight coarse paths on two nonadjacent walls.
  const geometry=[];
  for(const b of [4,8])for(const coarse of [3,4]){
    const N=b*coarse,T=8,used=new Set(),edges=new Set(),lengths=[N,N,N,T],wallTimes=[0,T/2];let n=0;
    const shift=(x,k,s)=>x.map((v,i)=>i===k?(v+s+lengths[k])%lengths[k]:v),key=(x,i,j)=>`${x.join(",")}:${Math.min(i,j)},${Math.max(i,j)}`;
    for(const t of wallTimes)for(let x=0;x<coarse;x++)for(let y=0;y<coarse;y++)for(let z0=0;z0<coarse;z0++)for(let d=0;d<3;d++){
      const base=[x*b,y*b,z0*b,t];
      for(let i=1;i<b-1;i++){
        const v=shift(base,d,i),ek=`${v.join(",")}:${d}`;ck("private_reservoir_incidence",!edges.has(ek));edges.add(ek);n++;
        for(let j=0;j<4;j++)if(j!==d){
          for(const w of [v,shift(v,j,-1)]){const k=key(w,d,j);ck("private_reservoir_incidence",!used.has(k));used.add(k)}
        }
      }
      // exact spatial path nesting: two half paths concatenate into the
      // straight b-edge path, with periodic wrap treated identically.
      const direct=Array.from({length:b},(_,i)=>shift(base,d,i).join(","));
      const nested=[...Array.from({length:b/2},(_,i)=>shift(base,d,i).join(",")),...Array.from({length:b/2},(_,i)=>shift(shift(base,d,b/2),d,i).join(","))];
      ck("nested_path_geometry",direct.every((v,i)=>v===nested[i]));ck("nested_path_geometry",new Set(direct).size===b);
    }
    geometry.push({b,coarse_side:coarse,active_edges_two_walls:n,incident_plaquettes:used.size});
  }
  // Exact finite group analog: biased independent binary holonomy products.
  for(let n=1;n<=30;n++){
    let p=[o,z],m=o;
    for(let j=0;j<n;j++){let rho=r(ri(-7,7),8);const q=[o.add(rho).div(r(2)),o.sub(rho).div(r(2))];p=[p[0].mul(q[0]).add(p[1].mul(q[1])),p[0].mul(q[1]).add(p[1].mul(q[0]))];m=m.mul(rho)}
    ck("thin_product_control",p[0].add(p[1]).eq(o));ck("thin_product_control",p[0].sub(p[1]).eq(m));ck("thin_product_control",m.abs().le(r(7,8).pow(n)));
  }
  // Hellinger/data-processing Cauchy identity using positive rational
  // square roots of unnormalized masses; no rounded square root comparisons.
  for(let j=0;j<40;j++){
    const u=Array.from({length:8},()=>r(ri(1,15),5)),v=Array.from({length:8},()=>r(ri(1,15),5));
    for(let i=0;i<4;i++){const a=u.slice(2*i,2*i+2),b=v.slice(2*i,2*i+2);ck("hellinger_pushforward",dot(a,b).pow(2).le(dot(a,a).mul(dot(b,b))))}
  }
  // Check explicit elementary constants used in the thin-path obstruction:
  // 1-u² >= 3/(4(1+r)) from r(1-u²)>=3u.
  for(let i=0;i<=40;i++)for(let j=0;j<=20;j++){
    const rr=r(i,2),u=r(j,20);
    if(r(3).mul(u).le(rr.mul(o.sub(u.pow(2))))){
      ck("seed_defect_arithmetic",r(3).div(r(4).mul(o.add(rr))).le(o.sub(u.pow(2))));
    }
  }
  return {status:"PASS",counts,total:Object.values(counts).reduce((a,b)=>a+b,0),geometry,mediated_controls:controls,scope:"Exact rational finite positive binary chains, local score and likelihood controls, actual four-dimensional private-edge incidence and nested geometry, finite-group and Cauchy controls. No new Wilson production, actual refinement estimate, independent continuous proof audit or Lean."}
}
const result=suite(); if(result.total!==44070) throw Error('count mismatch'); console.log(JSON.stringify(result,null,2));
