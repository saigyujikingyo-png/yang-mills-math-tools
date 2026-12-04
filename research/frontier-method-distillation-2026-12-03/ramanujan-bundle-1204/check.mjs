// Replay with Node >=18; no external dependencies.
function run(){
  function gcd(a,b){a=a<0n?-a:a;while(b)[a,b]=[b,a%b];return a}
  class Q{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error("division by zero");if(d<0n){n=-n;d=-d}const g=gcd(n,d);this.n=n/g;this.d=d/g}
    add(x){return new Q(this.n*x.d+x.n*this.d,this.d*x.d)} sub(x){return new Q(this.n*x.d-x.n*this.d,this.d*x.d)} mul(x){return new Q(this.n*x.n,this.d*x.d)} div(x){return new Q(this.n*x.d,this.d*x.n)}
    pow(k){return new Q(this.n**BigInt(k),this.d**BigInt(k))} eq(x){return this.n===x.n&&this.d===x.d} le(x){return this.n*x.d<=x.n*this.d} neg(){return new Q(-this.n,this.d)}}
  const O=new Q(1),Z=new Q(0),two=new Q(2),four=new Q(4),sum=a=>a.reduce((s,x)=>s.add(x),Z);
  const counts={twist:0,orbits:0,oriented_center:0,cochain:0,bridge_ratio:0,krylov:0,replica_variance:0,tube_thermal:0};
  function ok(k,b){if(!b)throw Error(k+" check "+counts[k]);counts[k]++}
  const edges=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],idx=(i,j)=>edges.findIndex(([a,b])=>a===Math.min(i,j)&&b===Math.max(i,j)),bit=(w,i)=>(w>>i)&1,parity=(k,m)=>(bit(k,0)*bit(m,0)^bit(k,1)*bit(m,1)^bit(k,2)*bit(m,2)),pf=w=>bit(w,0)*bit(w,5)^bit(w,1)*bit(w,4)^bit(w,2)*bit(w,3);
  function pack(i,k,m){let w=0,others=[0,1,2,3].filter(j=>j!==i);others.forEach((j,l)=>{let a=others.filter(v=>v!==j);w|=bit(k,l)<<idx(i,j);w|=bit(m,l)<<idx(a[0],a[1])});return w}
  // Positive product mixtures satisfy nonnegative partial Fourier traces on every star.
  for(let seed=0;seed<24;seed++){
    let z=Array.from({length:64},(_,w)=>Array.from({length:3},(_,t)=>{let a=BigInt(1+t);for(let j=0;j<6;j++){let d=BigInt(3+((seed*7+j*5+t*3)%11));let r=1n+BigInt((seed*5+j*3+t*7)%Number(d));a*=bit(w,j)?r:d}return a}).reduce((s,a)=>s+a,0n));
    for(let w=0;w<64;w++)ok("twist",z[w]<=z[0]&&z[w]>0n);
    let zp=z.reduce((s,a)=>s+a,0n),zm=z.reduce((s,a,w)=>s+(pf(w)?-a:a),0n);
    for(let i=0;i<4;i++){
      let tr=Array.from({length:8},(_,m)=>Array.from({length:8},(_,q)=>Array.from({length:8},(_,k)=>(parity(k,q)?-1n:1n)*z[pack(i,k,m)]).reduce((s,x)=>s+x,0n)));
      for(let m=0;m<8;m++)for(let q=0;q<8;q++){ok("twist",tr[m][q]>=0n&&tr[m][q]<=tr[m][0]&&tr[m][0]<=tr[0][0])}
      ok("twist",tr.reduce((s,row)=>s+row[0],0n)===zp);ok("twist",tr.reduce((s,row,m)=>s+row[m],0n)===zm);
      ok("twist",zm>=tr[0][0]&&zm<=zp&&zp<=8n*tr[0][0]);
    }
    ok("twist",8n*zm>=zp&&zp<=64n*z[0]);
  }
  const perm=a=>a.length?a.flatMap((x,i)=>perm(a.filter((_,j)=>j!==i)).map(p=>[x,...p])):[[]],ps=perm([0,1,2,3]),rotate=(w,p)=>edges.reduce((s,[a,b],i)=>s|(bit(w,i)<<idx(p[a],p[b])),0);
  let orbits={edge_order:edges};
  for(let [label,group,expected] of [["cube_S4",ps,11],["half_cube_S3",ps.filter(p=>p[0]===0),20]]){
    let rem=new Set(Array.from({length:64},(_,i)=>i)),list=[];
    while(rem.size){let rep=Math.min(...rem),members=[...new Set(group.map(p=>rotate(rep,p)))].sort((a,b)=>a-b);members.forEach(w=>{ok("orbits",rem.has(w)&&pf(w)===pf(rep));rem.delete(w)});list.push({representative:rep,multiplicity:members.length,pfaffian:pf(rep),members})}
    ok("orbits",list.length===expected);ok("orbits",list.filter(x=>x.pfaffian===0).reduce((s,x)=>s+x.multiplicity,0)===36);ok("orbits",list.filter(x=>x.pfaffian===1).reduce((s,x)=>s+x.multiplicity,0)===28);orbits[label]=list;
  }
  // Proper signed permutations of oriented 2-form preserve Pf mod p.
  for(let N of [2,3,4]){const mod=x=>(x%N+N)%N,PF=w=>mod(w[0]*w[5]-w[1]*w[4]+w[2]*w[3]);
    for(let mask=0;mask<N**6;mask+=N===4?7:1){let w=Array.from({length:6},(_,i)=>Math.floor(mask/N**i)%N);
      for(let p of ps){let inv=0;for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)if(p[i]>p[j])inv++;let s=[inv%2?-1:1,1,1,1],v=Array(6).fill(0);edges.forEach(([a,b],j)=>v[idx(p[a],p[b])]=mod((p[a]<p[b]?1:-1)*s[a]*s[b]*w[j]));ok("oriented_center",PF(v)===PF(w))}
    }
  }
  // Stack closure and closed slice-center seam factors on a rectangular lattice.
  const lens=[4,4,6,8],sites=[];for(let x=0;x<lens[0];x++)for(let y=0;y<lens[1];y++)for(let z=0;z<lens[2];z++)for(let t=0;t<lens[3];t++)sites.push([x,y,z,t]);
  const shift=(x,i)=>x.map((v,j)=>j===i?(v+1)%lens[i]:v);
  function b(x,a,b,u,v){return idx(a,b)===idx(u,v)&&x[u]===lens[u]-1&&x[v]===lens[v]-1?1:0}
  for(let x of sites)for(let [u,v] of edges)for(let a=0;a<4;a++)for(let j=a+1;j<4;j++)for(let k=j+1;k<4;k++){
    let d=b(shift(x,a),j,k,u,v)^b(x,j,k,u,v)^b(shift(x,j),a,k,u,v)^b(x,a,k,u,v)^b(shift(x,k),a,j,u,v)^b(x,a,j,u,v);ok("cochain",d===0)
  }
  for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(j!==i)for(let x of sites.filter(x=>x[i]===0)){
    const alpha=(y,k)=>k===j&&y[j]===lens[j]-1?1:0;
    for(let a=0;a<4;a++)for(let b=a+1;b<4;b++)if(a!==i&&b!==i)ok("cochain",(alpha(x,a)^alpha(shift(x,a),b)^alpha(shift(x,b),a)^alpha(x,b))===0);
    ok("cochain",alpha(x,j)===b(x.map((v,k)=>k===i?lens[i]-1:v),i,j,i,j))
  }
  for(let seed=1;seed<=32;seed++){let u=Array.from({length:5},(_,i)=>new Q(seed+i+1,7+i)),v=Array.from({length:5},(_,i)=>new Q(seed*2+i+3,9+i)),A=sum(u.map((x,i)=>x.mul(v[i]).div(x.add(v[i])))).div(sum(u)),B=sum(v.map((x,i)=>x.mul(u[i]).div(x.add(u[i])))).div(sum(v));ok("bridge_ratio",A.div(B).eq(sum(v).div(sum(u))))}
  // Scalar pinned Krylov moment bounds: known atom plus two nontrivial eigenvalues.
  for(let a=1;a<=12;a++)for(let b=a+1;b<=15;b++){let x=new Q(a,16),y=new Q(b,16),weights=[new Q(1,7),new Q(2,7),new Q(4,7)],ls=[O,x,y],M=k=>sum(ls.map((l,i)=>weights[i].mul(l.pow(k)))),m0=M(0),m1=M(1),m2=M(2),s=m0.sub(m1).div(m0.sub(two.mul(m1)).add(m2)),p=[O.sub(s),s],cost=sum(ls.map((l,i)=>weights[i].mul(p[0].add(p[1].mul(l)).pow(2))));
    ok("krylov",cost.le(m2)&&weights[0].le(cost));let p2=l=>l.sub(x).mul(l.sub(y)).div(O.sub(x).mul(O.sub(y)));ok("krylov",p2(O).eq(O));ok("krylov",sum(ls.map((l,i)=>weights[i].mul(p2(l).pow(2)))).eq(weights[0]));
  }
  const cheb=(n,x)=>{if(n===0)return O;let a=O,b=x;for(let k=2;k<=n;k++){let c=two.mul(x).mul(b).sub(a);a=b;b=c}return b};
  for(let m=1;m<=6;m++)for(let k=0;k<=30;k++){let d=new Q(1,16),x=new Q(k,32),p=cheb(m,two.mul(x).div(O.sub(d)).sub(O)).div(cheb(m,O.add(d).div(O.sub(d))));ok("krylov",p.pow(2).le(four.mul(new Q(3,5).pow(2*m))))}
  // Matrix constrained minimum: exact SPD Gram and full cross terms.
  const trans=A=>A[0].map((_,i)=>A.map(r=>r[i])),mm=(A,B)=>A.map(r=>B[0].map((_,j)=>sum(r.map((v,k)=>v.mul(B[k][j]))))),eye=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?O:Z)),add=(A,B)=>A.map((r,i)=>r.map((v,j)=>v.add(B[i][j]))),sub=(A,B)=>A.map((r,i)=>r.map((v,j)=>v.sub(B[i][j])));
  function inv(A){let n=A.length,a=A.map((r,i)=>r.concat(eye(n)[i]));for(let i=0;i<n;i++){let h=a.findIndex((r,k)=>k>=i&&r[i].n!==0n);if(h<0)throw Error("singular");[a[i],a[h]]=[a[h],a[i]];let v=a[i][i];a[i]=a[i].map(x=>x.div(v));for(let k=0;k<n;k++)if(k!==i){let v=a[k][i];a[k]=a[k].map((x,j)=>x.sub(v.mul(a[i][j])));}}return a.map(r=>r.slice(n))}
  let L=[[O,Z,O,Z,O,Z],[Z,O,Z,O,Z,O]];
  for(let seed=1;seed<=8;seed++){let R=Array.from({length:6},(_,i)=>Array.from({length:6},(_,j)=>new Q((seed*(i+1)+3*i*j+j*j)%7-3))),G=add(mm(trans(R),R),eye(6)),Gi=inv(G),H=inv(mm(mm(L,Gi),trans(L))),C=mm(mm(Gi,trans(L)),H),E=Array.from({length:6},(_,i)=>[new Q(i<4?i+seed:-(i===4?(0+seed)+(2+seed):(1+seed)+(3+seed))),new Q(i<4?seed-i:-(i===4?(seed)+(seed-2):(seed-1)+(seed-3)))]);
    let C2=add(C,E),D=sub(mm(mm(trans(C2),G),C2),H),D2=mm(mm(trans(E),G),E);
    ok("krylov",mm(L,C).every((r,i)=>r.every((x,j)=>x.eq(eye(2)[i][j]))));ok("krylov",mm(L,E).every(r=>r.every(x=>x.eq(Z))));ok("krylov",D.every((r,i)=>r.every((x,j)=>x.eq(D2[i][j]))));ok("krylov",Z.le(D[0][0])&&Z.le(D[1][1])&&D[0][1].pow(2).le(D[0][0].mul(D[1][1])));
  }
  for(let r=2;r<=7;r++)for(let m=-2;m<=2;m++)for(let sig=1;sig<=3;sig++){
    let us=[],den=new Q(r*(r-1));for(let mask=0;mask<2**r;mask++){let xs=Array.from({length:r},(_,j)=>new Q(m+sig*(bit(mask,j)?1:-1)));us.push(sum(xs).pow(2).sub(sum(xs.map(x=>x.pow(2)))).div(den))}
    let mean=sum(us).div(new Q(us.length)),var0=sum(us.map(x=>x.sub(mean).pow(2))).div(new Q(us.length));
    ok("replica_variance",mean.eq(new Q(m*m)));ok("replica_variance",var0.eq(new Q(4*m*m*sig*sig,r).add(new Q(2*sig**4,r*(r-1)))));
  }
  const rootdiff=(A,B,C)=>{let k=A.add(B).sub(C);return k.le(Z)||k.pow(2).le(four.mul(A).mul(B))};
  for(let j=0;j<16;j++){
    let lam=new Q(j,16),S=n=>lam.pow(n),p=(k,x,z)=>O.add(S(k).mul(new Q(x*z)));
    for(let L=2;L<=6;L++)for(let t=1;t<L;t++){
      let loss=Z,Dvac=Z,heat=Z,Dbridge=Z;
      for(let x of [-1,1])for(let z of [-1,1]){let u=p(L,x,z),m=S(t).mul(new Q(x)).add(S(L-t).mul(new Q(z))).div(u),w=S(t).mul(new Q(x));loss=loss.add(u.mul(m.sub(w).pow(2)).div(four));Dvac=Dvac.add(u.mul(m.pow(2)).div(four));heat=heat.add(u.pow(2).mul(m.pow(2)).div(four));}
      ok("tube_thermal",loss.le(new Q(3).mul(S(2*(L-t)).add(S(2*L)))));ok("tube_thermal",rootdiff(heat,Dvac,S(2*L)));
    }
    for(let r=1;r<=5;r++){
      let sq=Z;for(let x of [-1,1])for(let z of [-1,1]){let u=p(2*r,x,z),m=S(r).mul(new Q(x+z)).div(u);sq=sq.add(u.mul(m.pow(2)).div(four))}
      let T=O.sub(sq),bound=O.sub(S(2*r)).div(O.add(S(2*r)));ok("tube_thermal",T.eq(bound));ok("tube_thermal",two.mul(T).div(O.add(T)).eq(O.sub(S(2*r))));
      for(let b=2;b<=10;b++)ok("tube_thermal",new Q(b).mul(T).div(O.add(new Q(b-1).mul(T))).le(O.sub(S(b*r))));
    }
    for(let N=6;N<=10;N++)for(let ell=1;ell<N;ell++){
      let A=Z,B=Z;for(let x of [-1,1])for(let z of [-1,1]){let f=new Q(x+2*z,3),u=p(ell,x,z),v=p(N-ell,z,x);A=A.add(f.pow(2).mul(u).mul(v).div(four));B=B.add(f.pow(2).mul(u).div(four))}
      // Cauchy on the square-root tail coefficients gives the slightly wider rational check.
      ok("tube_thermal",rootdiff(A,B,S(2*ell).add(new Q(3).mul(S(2*(N-ell))))));if(N===2*ell)ok("tube_thermal",rootdiff(A,B,S(N)));
    }
  }
  return {report:{counts,total:Object.values(counts).reduce((a,b)=>a+b,0),failures:0,scope:"Exact finite algebra, rational conditional Markov examples, combinatorial cochain/orbit checks; no Wilson simulation or Lean; no proof of uniform physical seed."},orbits};
}
console.log(JSON.stringify(run(),null,2));
