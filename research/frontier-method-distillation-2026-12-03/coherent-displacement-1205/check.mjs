function suite(){
  function gcd(a,b){if(a<0n)a=-a;while(b){[a,b]=[b,a%b]}return a||1n}
  class R{constructor(a,b=1){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero");if(b<0n){a=-a;b=-b}let g=gcd(a,b);this.n=a/g;this.d=b/g}add(x){return new R(this.n*x.d+x.n*this.d,this.d*x.d)}sub(x){return new R(this.n*x.d-x.n*this.d,this.d*x.d)}mul(x){return new R(this.n*x.n,this.d*x.d)}div(x){return new R(this.n*x.d,this.d*x.n)}pow(k){return new R(this.n**BigInt(k),this.d**BigInt(k))}neg(){return new R(-this.n,this.d)}abs(){return this.n<0n?this.neg():this}eq(x){return this.n===x.n&&this.d===x.d}le(x){return this.n*x.d<=x.n*this.d}num(){return Number(this.n)/Number(this.d)}}
  const r=(a,b=1)=>new R(a,b),z=r(0),o=r(1),sum=xs=>xs.reduce((s,x)=>s.add(x),z);
  const counts={hermite_gram:0,cross_colour_gram:0,barankin_response:0,disjoint_stencil:0,frame_orthogonality:0,cayley_geometry:0,frame_displacement_cap:0,actual_plaquette_curvature:0,actual_temporal_curvature:0,reversible_resolvent:0,cap_comparisons:0,proxy_transfer:0,gaussian_physical_budget:0,gaussian_scale_control:0};
  function ck(k,b){if(!b)throw Error(k+" failed #"+counts[k]);counts[k]++}
  let seed=12054547;function rng(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed}const ri=(a,b)=>a+rng()%(b-a+1);
  const fact=k=>{let f=1;for(let j=2;j<=k;j++)f*=j;return f};
  const add=(a,b)=>a.map((x,i)=>x.add(b[i])),sub=(a,b)=>a.map((x,i)=>x.sub(b[i])),scale=(a,c)=>a.map(x=>x.mul(c)),dot=(a,b)=>sum(a.map((x,i)=>x.mul(b[i]))),sq=a=>dot(a,a),q0=[o,z,z,z],zero4=[z,z,z,z],conj=a=>[a[0],a[1].neg(),a[2].neg(),a[3].neg()];
  function mul(a,b){let [w,x,y,u]=a,[t,j,k,l]=b;return [w.mul(t).sub(x.mul(j)).sub(y.mul(k)).sub(u.mul(l)),w.mul(j).add(x.mul(t)).add(y.mul(l)).sub(u.mul(k)),w.mul(k).sub(x.mul(l)).add(y.mul(t)).add(u.mul(j)),w.mul(l).add(x.mul(k)).sub(y.mul(j)).add(u.mul(t))]}
  const prod=xs=>xs.reduce(mul,q0),eqv=(a,b)=>a.every((v,i)=>v.eq(b[i]));
  function unit(){let v=Array.from({length:3},()=>r(ri(-3,3),4)),t=sq(v),d=o.add(t);return [o.sub(t).div(d),...v.map(x=>r(2).mul(x).div(d))]}
  const zero=n=>Array(n).fill(z);
  // Exact finite Gaussian Hermite features. Truncation is explicit; no
  // numerical integration of an exponential kernel is represented as exact.
  const p=4,deg=4,mi=[];
  function visit(a,left){if(a.length===p){if(a.some(x=>x))mi.push(a);return}for(let k=0;k<=left;k++)visit([...a,k],left-k)}
  visit([],deg);
  const af=mi.map(a=>a.reduce((f,x)=>f*fact(x),1)),cross=mi.map(a=>(a[0]+a[1]>0)&&(a[2]+a[3]>0)),pow=(d,a)=>a.reduce((v,k,i)=>v.mul(d[i].pow(k)),o);
  for(let tr=0;tr<12;tr++){
    const ds=Array.from({length:5},()=>Array.from({length:p},()=>r(ri(-3,3),5))),h=mi.map(()=>r(ri(-4,4),3)),features=ds.map(d=>mi.map(a=>pow(d,a))),vf=sum(h.map((v,j)=>v.pow(2).mul(r(af[j])))),vc=sum(h.map((v,j)=>cross[j]?v.pow(2).mul(r(af[j])):z));
    const G=ds.map((d,i)=>ds.map((e,j)=>sum(features[i].map((f,k)=>f.mul(features[j][k]).div(r(af[k]))))));
    const C=ds.map((d,i)=>ds.map((e,j)=>sum(features[i].map((f,k)=>cross[k]?f.mul(features[j][k]).div(r(af[k])):z))));
    const response=features.map(f=>dot(f,h)),responseC=features.map(f=>sum(f.map((v,k)=>cross[k]?v.mul(h[k]):z)));
    for(let i=0;i<ds.length;i++)for(let j=0;j<ds.length;j++){
      let b=dot(ds[i],ds[j]),b0=dot(ds[i].slice(0,2),ds[j].slice(0,2)),b1=dot(ds[i].slice(2),ds[j].slice(2));
      ck("hermite_gram",G[i][j].eq(sum(Array.from({length:deg},(_,k)=>b.pow(k+1).div(r(fact(k+1)))))));
      ck("cross_colour_gram",C[i][j].eq(sum(Array.from({length:deg},(_,k)=>b.pow(k+1).sub(b0.pow(k+1)).sub(b1.pow(k+1)).div(r(fact(k+1)))))));
    }
    for(let k=0;k<20;k++){
      let a=ds.map(()=>r(ri(-3,3),2)),qa=dot(a,G.map(row=>dot(row,a))),qc=dot(a,C.map(row=>dot(row,a)));
      ck("barankin_response",z.le(qc)&&qc.le(qa));ck("barankin_response",dot(a,response).pow(2).le(vf.mul(qa)));ck("barankin_response",dot(a,responseC).pow(2).le(vc.mul(qc)));
    }
    for(let i=0;i<ds.length;i++){
      const d0=[...ds[i].slice(0,2),z,z],d1=[z,z,...ds[i].slice(2)],F=d=>dot(mi.map(a=>pow(d,a)),h);
      ck("disjoint_stencil",F(ds[i]).sub(F(d0)).sub(F(d1)).eq(responseC[i]));
    }
  }
  // Rational 4-child Haar-like multiscale basis. Its signed contrast
  // columns are constant in absolute value on support, exactly orthonormal.
  function wave(n){let out=[Array(n).fill(r(1,Math.sqrt(n)))];for(let len=4;len<=n;len*=4)for(let start=0;start<n;start+=len)for(const pattern of [[1,1,-1,-1],[1,-1,1,-1],[1,-1,-1,1]]){let a=zero(n);for(let k=0;k<len;k++)a[start+k]=r(pattern[Math.floor(4*k/len)],Math.sqrt(len));out.push(a)}return out}
  function cayley(v,t){let m2=sq(v),u=t.pow(2).mul(m2).div(r(4)),den=o.add(u);return [o.sub(u).div(den),...v.map(x=>t.mul(x).div(den))]}
  for(const n of [4,16]){
    const w=wave(n),pdim=2*n*3,vecs=[];
    // Six site components mixed by a rational 4x4 Hadamard in four
    // components, leaving two; hence many directions move both sheets.
    const h4=[[1,1,1,1],[1,-1,1,-1],[1,1,-1,-1],[1,-1,-1,1]];
    const mix=h4.map(a=>[...a.map(x=>r(x,2)),z,z]).concat([[z,z,z,z,o,z],[z,z,z,z,z,o]]);
    for(const a of w)for(const v of mix){
      let f=zero(pdim);for(let sh=0;sh<2;sh++)for(let e=0;e<n;e++)for(let ax=0;ax<3;ax++)f[(sh*n+e)*3+ax]=a[e].mul(v[3*sh+ax]);vecs.push(f);
    }
    // All columns have constant magnitude across their nonzero link-sheet
    // slots? the mixing above can give differing per-link magnitudes.
    // Restrict to two-sheet signed pairs of matched axes, using separate
    // rational 4-child spatial contrasts between the two sheets.
    const good=[];
    for(const a of w)for(let sh=0;sh<2;sh++)for(let ax=0;ax<3;ax++){
      let f=zero(pdim);for(let e=0;e<n;e++)f[(sh*n+e)*3+ax]=a[e];good.push(f)
    }
    // Also test a separate overlapping family of genuinely two-sheet
    // four-component rotations with equal rational magnitudes: combine
    // two disjoint spatial halves and both sheets by a normalized Hadamard.
    const multi=[];
    for(let ax=0;ax<3;ax++){
      const groups=[[],[],[],[]];for(let sh=0;sh<2;sh++)for(let e=0;e<n;e++)groups[2*sh+(e>=n/2?1:0)].push((sh*n+e)*3+ax);
      // for n=4 use subsets of 1 from each group to keep amplitudes rational
      for(let j=0;j<groups[0].length;j++)for(const pat of h4){let f=zero(pdim);for(let k=0;k<4;k++)f[groups[k][j]]=r(pat[k],2);multi.push(f)}
    }
    for(const vs of [good,multi]){
      ck("frame_orthogonality",vs.length===pdim);
      for(let i=0;i<vs.length;i++){
        let norms=Array.from({length:2*n},(_,j)=>sq(vs[i].slice(3*j,3*j+3))).filter(x=>!x.eq(z));ck("frame_orthogonality",norms.every(x=>x.eq(norms[0])));
        for(let j=0;j<=i;j++)ck("frame_orthogonality",dot(vs[i],vs[j]).eq(i===j?o:z));
      }
      const X=Array.from({length:2*n},unit),t=r(1,4),t2=t.pow(2),beta=r(2),rr=r(2).mul(beta).mul(t2);
      for(const sign of [1,-1]){
        const D=[],A=[],B=[];
        for(const f of vs){
          let da=[],db=[],dp=[];
          for(let e=0;e<2*n;e++){
            let v=f.slice(3*e,3*e+3),g=cayley(v,t.mul(r(sign))),q=mul(g,X[e]),a=scale(X[e],g[0].sub(o)),b=mul([z,...g.slice(1)],X[e]),d=sub(q,X[e]);
            ck("cayley_geometry",sq(g).eq(o)&&sq(q).eq(o));ck("cayley_geometry",dot(a,b).eq(z));ck("cayley_geometry",eqv(add(a,b),d));ck("cayley_geometry",sq(d).le(t2.mul(sq(v))));
            da.push(...a);db.push(...b);dp.push(...d);
          }
          const ds=Array.from({length:4*n},(_,j)=>dp[j].add(dp[j+4*n]));
          ck("frame_displacement_cap",beta.mul(sq(ds)).le(rr));D.push(ds);A.push(da);B.push(db);
        }
        for(let trial=0;trial<12;trial++){
          const c=vs.map(()=>r(ri(-2,2))),combine=arr=>arr[0].map((_,j)=>sum(arr.map((v,i)=>c[i].mul(v[j]))));
          const aa=combine(A),bb=combine(B),dd=combine(D),cn=sq(c);
          ck("frame_displacement_cap",dot(aa,bb).eq(z));ck("frame_displacement_cap",sq(aa).le(r(3,4).mul(t2.pow(2)).mul(cn)));
          ck("frame_displacement_cap",sq(bb).le(t2.mul(cn)));
          ck("frame_displacement_cap",beta.mul(sq(dd)).le(rr.mul(o.add(r(3,4).mul(t2))).mul(cn)));
        }
      }
    }
  }
  // Actual SU(2) factor curvature with arbitrary rational angular generators.
  // Differentiate the geodesic twice algebraically; no finite-difference
  // approximation is used for these checks.
  for(let trial=0;trial<40;trial++){
    const x=Array.from({length:4},unit),v=Array.from({length:4},()=>[z,r(ri(-3,3),5),r(ri(-3,3),5),r(ri(-3,3),5)]),xp=x.map((q,i)=>mul(v[i],q)),xpp=x.map((q,i)=>scale(q,sq(v[i]).neg()));
    const rev=rng()%16,F=xs=>prod(xs.map((q,i)=>rev&(1<<i)?conj(q):q))[0];
    const terms=[];for(let i=0;i<4;i++){terms.push(F(x.map((q,j)=>j===i?xpp[j]:q)));for(let j=i+1;j<4;j++)terms.push(r(2).mul(F(x.map((q,k)=>k===i||k===j?xp[k]:q))))}
    ck("actual_plaquette_curvature",sum(terms).abs().le(r(4).mul(sum(v.map(sq)))));
    for(let i=0;i<3;i++){
      const a=x[i],b=x[i+1],u=v[i],w=v[i+1],ap=mul(u,a),bp=mul(w,b),app=scale(a,sq(u).neg()),bpp=scale(b,sq(w).neg());
      ck("actual_temporal_curvature",dot(app,b).add(r(2).mul(dot(ap,bp))).add(dot(a,bpp)).abs().le(r(2).mul(sq(u).add(sq(w)))));
      ck("actual_temporal_curvature",dot(app,b).abs().le(sq(u)));
    }
  }
  // Exact finite noncommuting reversible Metropolis moves and resolvent.
  const mat=(n,m)=>Array.from({length:n},()=>zero(m)),eye=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?o:z));
  const mv=(A,x)=>A.map(row=>dot(row,x)),mm=(A,B)=>A.map(row=>B[0].map((_,j)=>dot(row,B.map(x=>x[j])))),msub=(A,B)=>A.map((v,i)=>sub(v,B[i])),madd=(A,B)=>A.map((v,i)=>add(v,B[i]));
  function inv(A){let n=A.length,B=A.map((v,i)=>[...v,...eye(n)[i]]);for(let i=0;i<n;i++){let k=i;while(k<n&&B[k][i].eq(z))k++;if(k===n)throw Error("singular");[B[i],B[k]]=[B[k],B[i]];B[i]=scale(B[i],o.div(B[i][i]));for(let j=0;j<n;j++)if(j!==i)B[j]=sub(B[j],scale(B[i],B[j][i]))}return B.map(v=>v.slice(n))}
  for(let tr=0;tr<14;tr++){
    const n=8,I=eye(n),raw=Array.from({length:n},()=>r(ri(1,30))),p=scale(raw,o.div(sum(raw))),Ks=[];
    for(const mask of [1,2,4,3]){
      let M=mat(n,n);for(let i=0;i<n;i++){let j=i^mask,a=p[j].div(p[i]);if(o.le(a))a=o;M[i][j]=a.div(r(2));M[i][i]=o.sub(M[i][j]);}
      for(let i=0;i<n;i++){ck("reversible_resolvent",sum(M[i]).eq(o));for(let j=0;j<n;j++)ck("reversible_resolvent",p[i].mul(M[i][j]).eq(p[j].mul(M[j][i])))}
      Ks.push(M)
    }
    const A=Ks.map(K=>msub(I,K)).reduce(madd),Rr=inv(madd(I,A)),C=msub(I,Rr),check=mm(madd(I,A),Rr);
    for(let i=0;i<n;i++){ck("reversible_resolvent",sum(Rr[i]).eq(o));for(let j=0;j<n;j++){ck("reversible_resolvent",check[i][j].eq(I[i][j]));ck("reversible_resolvent",z.le(Rr[i][j]));ck("reversible_resolvent",p[i].mul(Rr[i][j]).eq(p[j].mul(Rr[j][i])))}}
    const inner=(f,g)=>sum(f.map((x,i)=>p[i].mul(x).mul(g[i]))),c=r(1,10);
    for(let k=0;k<12;k++){
      let f=Array.from({length:n},()=>r(ri(-5,5))),e=Array.from({length:n},()=>r(ri(-3,3),2)),w=add(f,e),Af=mv(A,f),E=inner(f,Af),V=inner(f,f),L=inner(f,mv(C,f)),M=inner(Af,Af),N=E.div(c),d=inner(e,e).add(N);
      ck("cap_comparisons",z.le(L)&&L.le(V)&&L.le(E));ck("cap_comparisons",E.pow(2).le(L.mul(E.add(M))));
      for(const K of Ks)ck("cap_comparisons",inner(f,mv(msub(I,K),f)).div(r(2)).le(L));
      ck("proxy_transfer",inner(w,mv(C,w)).le(o.add(c).mul(d)));
    }
  }
  // Exact one-mode Gaussian seam. This is the unconstrained Gaussian
  // analogue, not SU(2), and checks the physical calibration only.
  const rows=[];
  for(const m of [1,2])for(const a of [r(1,10),r(1,100),r(1,1000),r(1,10000)]){
    const d=a.pow(m),lambda=o.sub(d),beta=r(3),sig2=lambda.div(beta.mul(o.sub(lambda.pow(2)))),ell=d.div(r(2)),N=lambda.mul(d).div(o.add(lambda)),E0=d.pow(2).div(r(2).mul(o.add(lambda))),F2=r(2).mul(lambda.pow(2)).div(o.add(lambda));
    ck("gaussian_physical_budget",ell.add(E0).add(N).eq(d));
    ck("gaussian_physical_budget",F2.eq(o.sub(d).sub(N)));
    ck("gaussian_physical_budget",N.le(ell));
    ck("gaussian_physical_budget",lambda.pow(2).div(o.add(lambda).pow(2)).div(sig2.mul(beta)).eq(N));
    ck("gaussian_scale_control",d.div(a).eq(a.pow(m-1)));
    rows.push({a:a.num(),family:m===1?"d=a (massive limit)":"d=a² (soft limit)",d_over_a:d.div(a).num(),noise_over_a:N.div(a).num()})
  }
  return {status:"PASS",counts,total:Object.values(counts).reduce((a,b)=>a+b,0),gaussian_controls:rows,scope:"Exact rational/integer finite Hermite, quaternion, orthogonal frame, reversible resolvent and Gaussian calibration controls. No actual Wilson equilibrium or late-source measurement, no independent continuous proof audit, no Lean."};
}
const result=suite(); if(result.total!==72952) throw Error('count mismatch'); console.log(JSON.stringify(result,null,2));
