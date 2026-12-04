function suite(){
  function gcd(a,b){if(a<0n)a=-a;while(b){[a,b]=[b,a%b]}return a||1n}
  class R{constructor(a,b=1){a=BigInt(a);b=BigInt(b);if(b===0n)throw Error("zero denominator");if(b<0n){a=-a;b=-b}let g=gcd(a,b);this.n=a/g;this.d=b/g}add(x){return new R(this.n*x.d+x.n*this.d,this.d*x.d)}sub(x){return new R(this.n*x.d-x.n*this.d,this.d*x.d)}mul(x){return new R(this.n*x.n,this.d*x.d)}div(x){return new R(this.n*x.d,this.d*x.n)}pow(k){return new R(this.n**BigInt(k),this.d**BigInt(k))}eq(x){return this.n===x.n&&this.d===x.d}le(x){return this.n*x.d<=x.n*this.d}neg(){return new R(-this.n,this.d)}}
  const r=(a,b=1)=>new R(a,b),z=r(0),o=r(1),pc=x=>{let k=0;while(x){x&=x-1;k++}return k},masks=n=>Array.from({length:1<<n},(_,i)=>i),sgn=(x,a)=>pc(x&a)%2?-1:1;
  const count={frame_projection:0,frame_derivative:0,frame_psd_minors:0,frame_reserve:0,shared_signal_controls:0,plaquette_even_expansion:0,plaquette_mixed_oscillation:0,fibre_amplitude_and_orthogonality:0,parity_likelihood:0,parity_uniform_orbits:0,parity_odd_reserve:0,local_coverage:0,local_dual_certificate:0,local_odd_projection:0,local_isolation_price:0,transport_gauge:0};
  function ck(k,v){if(!v)throw Error(k+" failed #"+count[k]);count[k]++}
  let seed=12041233;
  function rand(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed}
  const mat=(n,m)=>Array.from({length:n},()=>Array(m).fill(z));
  function det(A){if(!A.length)return o;if(A.length===1)return A[0][0];let s=z;for(let j=0;j<A.length;j++){const t=A[0][j].mul(det(A.slice(1).map(row=>row.filter((_,i)=>i!==j))));s=j%2?s.sub(t):s.add(t)}return s}
  function psd(A){for(let mask=1;mask<(1<<A.length);mask++){let ids=masks(Math.ceil(Math.log2(A.length))).filter(i=>i<A.length&&mask&(1<<i));ck("frame_psd_minors",z.le(det(ids.map(i=>ids.map(j=>A[i][j])))))}}
  for(let n=2;n<=4;n++)for(let trial=0;trial<8;trial++){
    const all=masks(n),N=1<<(n+1),full=(1<<n)-1;
    const W=Array.from({length:N},()=>BigInt(1+rand()%13)),T=W.reduce((a,b)=>a+b,0n);
    const w=Array.from({length:N},()=>[r(Number(rand()%19)-9),r(Number(rand()%17)-8)]);
    let mean=[z,z];for(let x=0;x<N;x++)for(let j=0;j<2;j++)mean[j]=mean[j].add(w[x][j].mul(r(W[x],T)));
    for(let x=0;x<N;x++)for(let j=0;j<2;j++)w[x][j]=w[x][j].sub(mean[j]);
    const Q=all.map(A=>{
      let den=Array(1<<n).fill(0n),num=Array.from({length:1<<n},()=>[z,z]);
      for(let x=0;x<N;x++){let k=x&A;den[k]+=W[x];for(let j=0;j<2;j++)num[k][j]=num[k][j].add(w[x][j].mul(r(W[x])))}
      return Array.from({length:N},(_,x)=>num[x&A].map(v=>v.div(r(den[x&A]))))
    });
    for(const e of [r(1,9),r(1,3),r(3,4),r(1)]){
      const q=o.sub(e),J=mat(2,2),D=mat(2,2),B=mat(2,2),Tt=mat(2,2),C=mat(2,2),UV=mat(2,2),UFV=mat(2,2),Bder=mat(2,2),ell=mat(2,2);
      function plus(M,i,j,v){M[i][j]=M[i][j].add(v)}
      for(let x=0;x<N;x++)for(let i=0;i<2;i++)for(let j=0;j<2;j++)plus(ell,i,j,w[x][i].sub(Q[full][x][i]).mul(w[x][j].sub(Q[full][x][j])).mul(r(W[x],T)));
      for(const A of all){
        let k=pc(A),m=n-k,prob=q.pow(k).mul(e.pow(m)),der=z;
        if(m)der=der.add(r(m).mul(q.pow(k)).mul(e.pow(m-1)));if(k)der=der.sub(r(k).mul(q.pow(k-1)).mul(e.pow(m)));
        const ids=Array.from({length:n},(_,i)=>i).filter(i=>!(A&(1<<i)));
        for(let x=0;x<N;x++){
          const u=w[x].map((v,j)=>v.sub(Q[A][x][j])),f=Q[full][x].map((v,j)=>v.sub(Q[A][x][j])),vs=ids.map(i=>Q[A|1<<i][x].map((v,j)=>v.sub(Q[A][x][j]))),v=vs.reduce((s,a)=>s.map((b,j)=>b.add(a[j])),[z,z]);
          const p=prob.mul(r(W[x],T)),dp=e.mul(der).mul(r(W[x],T));
          for(let i=0;i<2;i++)for(let j=0;j<2;j++){
            plus(J,i,j,p.mul(u[i]).mul(u[j]));plus(D,i,j,p.mul(f[i]).mul(f[j]));
            plus(Tt,i,j,p.mul(v[i]).mul(v[j]));plus(UV,i,j,p.mul(u[i]).mul(v[j]));plus(UFV,i,j,p.mul(f[i]).mul(v[j]));plus(Bder,i,j,dp.mul(u[i]).mul(u[j]));
            for(let a=0;a<vs.length;a++){plus(B,i,j,p.mul(vs[a][i]).mul(vs[a][j]));for(let b=0;b<vs.length;b++)if(a!==b)plus(C,i,j,p.mul(vs[a][i]).mul(vs[b][j]))}
          }
        }
      }
      for(let i=0;i<2;i++)for(let j=0;j<2;j++){
        ck("frame_projection",UV[i][j].eq(B[i][j]));ck("frame_projection",UFV[i][j].eq(B[i][j]));ck("frame_projection",Tt[i][j].eq(B[i][j].add(C[i][j])));ck("frame_derivative",Bder[i][j].eq(B[i][j]));ck("frame_reserve",J[i][j].eq(D[i][j].add(ell[i][j])));
      }
      for(const G of [J,D])psd([0,1,2,3].map(i=>[0,1,2,3].map(j=>i<2?(j<2?G[i][j]:B[i][j-2]):(j<2?B[i-2][j]:Tt[i-2][j-2]))));
    }
  }
  for(let n=1;n<=9;n++)for(const e of [r(1,9),r(1,3),r(3,4)]){
    let d=e.pow(n),b=r(n).mul(d),c=r(n-1).mul(b);
    ck("shared_signal_controls",b.mul(b).eq(d.mul(b.add(c))));
    let par=o.sub(o.sub(e).pow(n)),pb=r(n).mul(e).mul(o.sub(e).pow(n-1));
    ck("shared_signal_controls",pb.le(par));
  }
  function add(a,b){return a.map((x,i)=>x.add(b[i]))}
  function sub(a,b){return a.map((x,i)=>x.sub(b[i]))}
  function scale(a,s){return a.map(x=>x.mul(s))}
  function dot(a,b){return a.reduce((s,x,i)=>s.add(x.mul(b[i])),z)}
  function conj(a){return [a[0],a[1].neg(),a[2].neg(),a[3].neg()]}
  function mul(a,b){let [w,x,y,u]=a,[t,j,k,l]=b;return [w.mul(t).sub(x.mul(j)).sub(y.mul(k)).sub(u.mul(l)),w.mul(j).add(x.mul(t)).add(y.mul(l)).sub(u.mul(k)),w.mul(k).sub(x.mul(l)).add(y.mul(t)).add(u.mul(j)),w.mul(l).add(x.mul(k)).sub(y.mul(j)).add(u.mul(t))]}
  const id=[o,z,z,z],prod=xs=>xs.reduce(mul,id);
  function unit(){let v=Array.from({length:3},()=>r(Number(rand()%9)-4,5)),s=dot(v,v),den=o.add(s);return [o.sub(s).div(den),...v.map(x=>r(2).mul(x).div(den))]}
  for(let t=0;t<36;t++){
    let x=Array.from({length:4},unit),y=Array.from({length:4},unit),m=x.map((v,i)=>scale(add(v,y[i]),r(1,2))),d=x.map((v,i)=>scale(sub(v,y[i]),r(1,2)));
    for(let i=0;i<4;i++){ck("fibre_amplitude_and_orthogonality",dot(m[i],d[i]).eq(z));ck("fibre_amplitude_and_orthogonality",dot(m[i],m[i]).add(dot(d[i],d[i])).eq(o))}
    let reverse=rand()%16;
    const F=qs=>prod(qs.map((v,i)=>reverse&(1<<i)?conj(v):v))[0],js=masks(4).filter(a=>pc(a)%2===0).map(a=>[a,r(2).mul(F(m.map((v,i)=>a&(1<<i)?d[i]:v)))]);
    const energy=masks(4).map(s=>{let X=m.map((v,i)=>add(v,scale(d[i],r(sgn(s,1<<i))))),Y=m.map((v,i)=>sub(v,scale(d[i],r(sgn(s,1<<i)))));return F(X).add(F(Y))});
    for(let s=0;s<16;s++){ck("plaquette_even_expansion",energy[s].eq(js.reduce((v,[a,c])=>v.add(c.mul(r(sgn(s,a)))),z)));
      for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){
        let a=1<<i,b=1<<j,delta=energy[s].sub(energy[s^a]).sub(energy[s^b]).add(energy[s^a^b]);
        ck("plaquette_mixed_oscillation",delta.pow(2).le(r(64).mul(dot(d[i],d[i])).mul(dot(d[j],d[j]))));
      }
    }
    let U=unit(),V=unit(),Z=unit(),g=unit(),g1=mul(conj(U),mul(g,U)),g2=mul(conj(V),mul(g1,V));
    let P=mul(U,V),Zp=mul(g2,mul(Z,conj(g)));
    ck("transport_gauge",mul(g,mul(U,conj(g1))).every((v,i)=>v.eq(U[i])));
    ck("transport_gauge",mul(g1,mul(V,conj(g2))).every((v,i)=>v.eq(V[i])));
    ck("transport_gauge",mul(P,Zp).every((v,i)=>v.eq(mul(g,mul(mul(P,Z),conj(g)))[i])));
    ck("transport_gauge",mul(P,Zp)[0].eq(mul(P,Z)[0]));
  }
  for(const [n,edges] of [[4,[3,6,12,9,15]],[5,[3,6,12,24,15,30]],[6,[3,6,12,24,48,15,60]]]){
    const all=masks(n),full=(1<<n)-1,central=(1<<(n-1))-1;
    for(let trial=0;trial<4;trial++){
      const q=edges.map(()=>BigInt(2+rand()%4)),s=edges.map(()=>rand()%3===0?-1:1),weights=all.map(x=>edges.reduce((w,a,i)=>w*(sgn(x,a)===s[i]?q[i]:1n),1n));
      let fl=all.map(()=>0n),iso=all.map(()=>0n),grand=0n,total=weights.reduce((a,b)=>a+b,0n);
      const val=all.map(x=>r((x&central)*((x&central)%3-1)));
      for(const A of masks(edges.length)){
        const ids=edges.map((a,i)=>i).filter(i=>A&(1<<i)),factor=ids.reduce((w,i)=>w*(q[i]-1n),1n),allowed=all.filter(x=>ids.every(i=>sgn(x,edges[i])===s[i]));if(!allowed.length)continue;
        grand+=factor*BigInt(allowed.length);for(const x of allowed){fl[x]+=factor;if(ids.every(i=>!(edges[i]&1)))iso[x]+=factor}
        const K=all.filter(v=>ids.every(i=>sgn(v,edges[i])===1));ck("parity_uniform_orbits",K.length===allowed.length&&K.every(v=>allowed.includes(v^allowed[0])));
        const minus=x=>val[x].sub(val[x^full]).mul(r(1,2)),plus=x=>val[x].add(val[x^full]).mul(r(1,2));
        const avg=(xs,f)=>xs.reduce((a,x)=>a.add(f(x)),z).div(r(xs.length));
        const variance=(xs,f)=>avg(xs,x=>f(x).pow(2)).sub(avg(xs,f).pow(2));
        const odd=avg(allowed,x=>minus(x).pow(2));
        ck("parity_odd_reserve",avg(allowed,minus).eq(z));ck("parity_odd_reserve",odd.le(variance(allowed,x=>val[x])));
        for(let radius=1;radius<=3;radius++){
          let H=new Set([0]);for(let v of K)if(pc(v)<=radius){for(let h of [...H])H.add(h^v)}
          let hs=[...H],coverage=hs.some(v=>(v&central)===central),orbits=new Map();
          for(const x of allowed){let key=Math.min(...hs.map(v=>v^x));if(!orbits.has(key))orbits.set(key,[]);orbits.get(key).push(x)}
          let L=z,Lp=z,Lm=z,ob=z;
          for(const xs of orbits.values()){
            ck("parity_uniform_orbits",xs.length===hs.length);
            const prob=r(xs.length,allowed.length);L=L.add(prob.mul(variance(xs,x=>val[x])));Lp=Lp.add(prob.mul(variance(xs,plus)));Lm=Lm.add(prob.mul(variance(xs,minus)));ob=ob.add(prob.mul(avg(xs,minus).pow(2)));
            if(coverage)ck("local_coverage",avg(xs,minus).eq(z));
          }
          ck("local_odd_projection",L.eq(Lp.add(Lm)));ck("local_odd_projection",Lm.eq(odd.sub(ob)));ck("local_odd_projection",Lm.le(L));
          if(coverage)ck("local_coverage",odd.le(L));else{
            let a=all.find(a=>(a&central)===a&&pc(a)%2===1&&hs.every(v=>sgn(v,a)===1));ck("local_dual_certificate",a!==undefined);
            ck("local_dual_certificate",[...orbits.values()].every(xs=>variance(xs,x=>r(sgn(x,a))).eq(z)));
            ck("local_dual_certificate",sgn(full,a)===-1);
          }
        }
      }
      ck("parity_likelihood",grand===total);
      for(const x of all){ck("parity_likelihood",fl[x]===weights[x]);let denom=edges.reduce((p,a,i)=>p*((a&1)&&sgn(x,a)===s[i]?q[i]:1n),1n);ck("local_isolation_price",iso[x]*denom===weights[x]);}
    }
  }
  return {status:"PASS",counts:count,total:Object.values(count).reduce((a,b)=>a+b,0),scope:"Exact rational and integer finite identities, signed hypergraph enumeration, and rational quaternion tests. No Wilson production, conditional mixing or continuum proof, Lean or independent cold review."}
}
const result=suite(); if (result.total!==31168) throw Error('baseline count mismatch'); console.log(JSON.stringify(result,null,2));
