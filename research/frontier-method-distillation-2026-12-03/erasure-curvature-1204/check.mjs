function suite(){
  function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b){[a,b]=[b,a%b]}return a||1n}
  class R{
    constructor(a,b=1){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero denominator");if(b<0n){a=-a;b=-b}const g=gcd(a,b);this.n=a/g;this.d=b/g}
    add(x){return new R(this.n*x.d+x.n*this.d,this.d*x.d)}
    sub(x){return new R(this.n*x.d-x.n*this.d,this.d*x.d)}
    mul(x){return new R(this.n*x.n,this.d*x.d)}
    div(x){return new R(this.n*x.d,this.d*x.n)}
    pow(k){if(k<0)throw Error("negative exponent");return new R(this.n**BigInt(k),this.d**BigInt(k))}
    le(x){return this.n*x.d<=x.n*this.d}
    eq(x){return this.n===x.n&&this.d===x.d}
    ceil(){return Number((this.n+this.d-1n)/this.d)}
  }
  const r=(a,b=1)=>new R(a,b), zero=r(0), one=r(1);
  const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
  const masks=n=>Array.from({length:1<<n},(_,i)=>i);
  const counts={projection_increments:0,pair_curvature:0,derivative_identities:0,row_curvature:0,transfer_bound:0,gauge_flux_group_means:0,gauge_flux_mask_grams:0,gauge_flux_curve:0,leaf_pruning:0,radial_series_coefficients:0};
  function ck(name,ok){if(!ok)throw Error("Failed "+name+" #"+counts[name]);counts[name]++}
  function gram(W,F,n){
    const N=1<<n,T=W.reduce((a,b)=>a+b,0n);
    return masks(n).map(A=>{
      const d=Array(N).fill(0n),v=Array(N).fill(0n);
      for(let x=0;x<N;x++){d[x&A]+=W[x];v[x&A]+=W[x]*F[x]}
      let q=zero;for(let i=0;i<N;i++)if(d[i])q=q.add(r(v[i]**2n,d[i]*T));return q;
    })
  }
  function kap(W,n,B,i,j){
    const m=new Map();for(let x=0;x<(1<<n);x++){let k=x&B;if(!m.has(k))m.set(k,[0n,0n,0n,0n]);m.get(k)[((x>>i)&1)*2+((x>>j)&1)]+=W[x]}
    let max=0;
    for(const [a,b,c,d] of m.values()){
      const det=(a*d-b*c)**2n, den=(a+b)*(c+d)*(a+c)*(b+d);
      let k=0;while(BigInt(k*k)*den<10000n*det)k++;
      if(k>=100)throw Error("rounded correlation not strict");max=Math.max(max,k);
    }
    return r(max,100-max);
  }
  function prob(A,n,e){return one.sub(e).pow(pc(A)).mul(e.pow(n-pc(A)))}
  function curve(G,n,e){
    const F=(1<<n)-1;
    return masks(n).reduce((a,A)=>a.add(prob(A,n,e).mul(G[F].sub(G[A]))),zero)
  }
  let seed=93671;
  function rand(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed}
  for(const n of [3,4])for(let ex=0;ex<10;ex++){
    const all=masks(n),F=(1<<n)-1;
    const W=all.map(()=>BigInt(1+rand()%9));
    const V=all.map(()=>BigInt(Number(rand()%19)-9));
    const U=all.map(()=>BigInt(Number(rand()%17)-8));
    const K=new Map();
    for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(i!==j)for(const B of all)if(!(B&(1<<i|1<<j)))K.set(`${B},${i},${j}`,kap(W,n,B,i,j));
    let L=zero;
    for(let i=0;i<n;i++)for(const A of all)if(!(A&(1<<i))){
      let v=zero;for(let j=0;j<n;j++)if(A&(1<<j))v=v.add(K.get(`${A^(1<<j)},${i},${j}`));if(L.le(v))L=v
    }
    for(const val of [V,U,V.map((v,i)=>2n*v-3n*U[i])]){
      const G=gram(W,val,n);
      for(let i=0;i<n;i++)for(const A of all)if(!(A&(1<<i)))ck("projection_increments",G[A].le(G[A|1<<i]));
      for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(const B of all)if(!(B&(1<<i|1<<j))){
        const I=G[B|1<<i|1<<j].sub(G[B|1<<j]),J=G[B|1<<i|1<<j].sub(G[B|1<<i]);
        const R=G[B|1<<i].add(G[B|1<<j]).sub(G[B]).sub(G[B|1<<i|1<<j]);
        ck("pair_curvature",R.le(K.get(`${B},${i},${j}`).mul(I.add(J))));
      }
      for(const e of [r(1,7),r(1,3),r(2,3)]){
        const q=one.sub(e);let d1=zero,d2=zero,b1=zero,b2=zero;
        for(const A of all){
          const m=pc(A),k=n-m,loss=G[F].sub(G[A]);
          let p1=zero,p2=zero;
          if(k)p1=p1.add(r(k).mul(e.pow(k-1)).mul(q.pow(m)));
          if(m)p1=p1.sub(r(m).mul(e.pow(k)).mul(q.pow(m-1)));
          if(k>=2)p2=p2.add(r(k*(k-1)).mul(e.pow(k-2)).mul(q.pow(m)));
          if(k&&m)p2=p2.sub(r(2*k*m).mul(e.pow(k-1)).mul(q.pow(m-1)));
          if(m>=2)p2=p2.add(r(m*(m-1)).mul(e.pow(k)).mul(q.pow(m-2)));
          d1=d1.add(loss.mul(p1));d2=d2.add(loss.mul(p2));
          for(let i=0;i<n;i++)if(!(A&(1<<i))){
            b1=b1.add(prob(A,n-1,e).mul(G[A|1<<i].sub(G[A])));
            for(let j=0;j<n;j++)if(j!==i&&!(A&(1<<j)))b2=b2.add(prob(A,n-2,e).mul(G[A|1<<i].add(G[A|1<<j]).sub(G[A]).sub(G[A|1<<i|1<<j])));
          }
        }
        ck("derivative_identities",d1.eq(b1));ck("derivative_identities",d2.eq(b2));
        ck("row_curvature",d2.le(r(2).mul(L).div(q).mul(d1)));
      }
      const e=r(1,7),h=r(2,3),N=L.ceil();
      ck("transfer_bound",e.div(h).mul(one.sub(h).pow(2*N)).mul(curve(G,n,h)).le(curve(G,n,e)));
    }
  }
  // A gauge-invariant but nonlocal constrained Z2 model, not Wilson SU(2).
  for(const m of [1,2])for(const b of [2n,3n]){
    const n=4*m,all=masks(n),full=(1<<n)-1,cm=Array.from({length:m},(_,j)=>15<<(4*j));
    const allowed=all.filter(x=>cm.every(C=>pc(x&C)%2===pc(x&15)%2));
    const sign=x=>pc(x&15)%2?-1:1;
    let zp=0n,zm=0n;for(let d=0;d<16;d++){const w=b**BigInt(8-2*pc(d));if(pc(d)%2)zm+=w;else zp+=w}
    const total=BigInt(allowed.length)*(zp**BigInt(m)+zm**BigInt(m));
    const pPlus=r(zp**BigInt(m),zp**BigInt(m)+zm**BigInt(m)),p0=r(b**8n,zp);
    const rows=[];
    const trit=Array.from({length:n},(_,j)=>3**j);
    for(const x of allowed)for(const d of allowed){
      let code=0;
      for(let j=0;j<n;j++)if(!(d&(1<<j)))code+=((x&(1<<j))?1:2)*trit[j];
      rows.push({code,d,H:sign(x),w:b**BigInt(8*m-2*pc(d))});
    }
    const G=[];
    for(const A of all){
      const map=new Map();
      for(const row of rows){
        let key=0;for(let j=0;j<n;j++)if(A&(1<<j))key+=(Math.floor(row.code/trit[j])%3)*trit[j];
        const label=cm.some(C=>(A&C)===C&&!(row.d&C))?row.H:0;
        const v=map.get(key)||[0n,0n,label];
        if(v[2]!==label)throw Error("inconsistent conditional gauge label");
        v[0]+=row.w;v[1]+=BigInt(row.H)*row.w;map.set(key,v)
      }
      let gg=0n;
      for(const [den,num,label] of map.values()){ck("gauge_flux_group_means",num===BigInt(label)*den);if(label)gg+=den}
      G[A]=r(gg,total);
      const k=cm.filter(C=>(A&C)===C).length;
      ck("gauge_flux_mask_grams",G[A].eq(pPlus.mul(one.sub(one.sub(p0).pow(k)))));
    }
    for(const e of [r(1,10),r(1,3),r(2,3)]){
      const expected=pPlus.mul(one.sub(p0.mul(one.sub(e).pow(4))).pow(m).sub(one.sub(p0).pow(m)));
      ck("gauge_flux_curve",curve(G,n,e).eq(expected))
    }
    ck("gauge_flux_curve",one.sub(pPlus).le(one.sub(G[full])));
  }
  // Haar Z2 leaf pruning test: two 4-cycles connected by a bridge, and one leaf.
  const E=[[0,1],[1,2],[2,3],[3,0],[4,5],[5,6],[6,7],[7,4],[3,4],[7,8]],n=E.length;
  function core(A){let C=A;for(;;){const deg=Array(9).fill(0);for(let i=0;i<n;i++)if(C&(1<<i)){deg[E[i][0]]++;deg[E[i][1]]++}
    let D=C;for(let i=0;i<n;i++)if(C&(1<<i)&&(deg[E[i][0]]===1||deg[E[i][1]]===1))D&=~(1<<i);if(D===C)return C;C=D}}
  const hist=masks(n).map(A=>{const H=new Map();for(let g=0;g<512;g++){let x=0;for(let i=0;i<n;i++)if(A&(1<<i)&&(((g>>E[i][0])^(g>>E[i][1]))&1))x|=1<<i;H.set(x,(H.get(x)||0)+1)}return H});
  for(const A of masks(n)){const C=core(A),mult=2**pc(A^C);let ok=hist[A].size===hist[C].size*mult;
    for(const [x,v] of hist[A])ok=ok&&v*mult===hist[C].get(x&C);
    ck("leaf_pruning",ok)}
  ck("leaf_pruning",(core((1<<n)-1)&(1<<8))!==0&&(core((1<<n)-1)&(1<<9))===0);
  // Nonnegative coefficients in the radial replica kernel.
  for(let k=1;k<=9;k++)for(const a of [r(0),r(1,3),r(1),r(3),r(4)])for(const b of [r(0),r(1,2),r(2),r(4)]){
    ck("radial_series_coefficients",a.pow(k).sub(b.pow(k)).pow(2).le(r(4).pow(2*k)))
  }
  return {status:"PASS",counts,total:Object.values(counts).reduce((a,b)=>a+b,0),scope:"Exact rational/integer finite controls only. No continuous SU(2) sampling, Gaussian quadrature, Wilson production, Lean or uniform gap proof."}
}
console.log(JSON.stringify(suite(), null, 2));
