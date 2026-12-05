function suite(){
 class R{constructor(a,b=1){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero denominator");if(b<0n){a=-a;b=-b}let x=a<0n?-a:a,y=b;while(y)[x,y]=[y,x%y];this.n=a/x;this.d=b/x}add(v){return new R(this.n*v.d+this.d*v.n,this.d*v.d)}sub(v){return new R(this.n*v.d-this.d*v.n,this.d*v.d)}mul(v){return new R(this.n*v.n,this.d*v.d)}div(v){return new R(this.n*v.d,this.d*v.n)}pow(k){return k<0?new R(this.d**BigInt(-k),this.n**BigInt(-k)):new R(this.n**BigInt(k),this.d**BigInt(k))}neg(){return new R(-this.n,this.d)}abs(){return this.n<0n?this.neg():this}eq(v){return this.n===v.n&&this.d===v.d}le(v){return this.n*v.d<=v.n*this.d}num(){return Number(this.n)/Number(this.d)}}
 const r=(a,b=1)=>new R(a,b),z=r(0),o=r(1),sum=a=>a.reduce((v,x)=>v.add(x),z),dot=(a,b)=>sum(a.map((v,i)=>v.mul(b[i]))),tr=A=>A[0].map((_,i)=>A.map(row=>row[i])),mm=(A,B)=>A.map(row=>tr(B).map(c=>dot(row,c))),diag=a=>a.map((v,i)=>a.map((_,j)=>i===j?v:z)),outer=(a,b)=>a.map(x=>b.map(y=>x.mul(y))),sc=(A,k)=>A.map(row=>row.map(v=>v.mul(k))),sub=(A,B)=>A.map((row,i)=>row.map((v,j)=>v.sub(B[i][j])));
 const C={decimated_cross_ratio:0,label_factorization:0,parity_angle_PSD:0,interval_projection:0,weighted_column:0,conditional_two_column:0,actual_block_incidence:0,colour_independence:0,weight_autocorrelation:0,geometric_margin:0,finite_projection_square:0,support_and_time_scale:0,collective_obstruction:0};
 function ck(k,v){if(!v)throw Error(k+" #"+C[k]);C[k]++}
 let seed=12056062;function rng(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed}const ri=(a,b)=>a+((rng()>>>8)%(b-a+1));
 function psd(A){let B=A.map(row=>row.slice()),n=B.length;for(let k=0;k<n;k++){if(!z.le(B[k][k]))return false;if(B[k][k].eq(z)){if(B[k].some((v,j)=>j>=k&&!v.eq(z)))return false;continue}for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++)B[i][j]=B[i][j].sub(B[i][k].mul(B[k][j]).div(B[k][k]))}return true}
 const bit=(x,t)=>(x>>t)&1;
 function law(N,field,bond,left,right){let p=Array.from({length:2**N},(_,x)=>{let v=bond[0][left][bit(x,0)];for(let j=0;j<N;j++){v=v.mul(field[j][bit(x,j)]);if(j+1<N)v=v.mul(bond[j+1][bit(x,j)][bit(x,j+1)])}return v.mul(bond[N][bit(x,N-1)][right])});let s=sum(p);return p.map(v=>v.div(s))}
 function cond(f,p,mask){let d=new Map,m=new Map;for(let i=0;i<p.length;i++){let k=i&mask;d.set(k,(d.get(k)||z).add(p[i]));m.set(k,(m.get(k)||z).add(p[i].mul(f[i])))}return p.map((_,i)=>m.get(i&mask).div(d.get(i&mask)))}
 const norm=(v,p)=>sum(v.map((x,i)=>x.pow(2).mul(p[i]))),comp=(a,b)=>a.map((x,i)=>x.sub(b[i])),energy=(f,p,mask)=>norm(comp(f,cond(f,p,mask)),p);
 const controls=[];
 for(const [Rr,b] of [[2,2],[2,3],[2,4],[3,2],[3,3]]){
   const N=(b+1)*Rr-1,full=(1<<N)-1,masks=Array.from({length:b},(_,j)=>{let a=0;for(let t=j*Rr+1;t<(j+2)*Rr;t++)a|=1<<(t-1);return full^a});
   const fixed=[0,1].map(par=>masks.reduce((a,m,j)=>j%2===par?a&m:a,full));
   ck("label_factorization",(fixed[0]&fixed[1])===0);
   let labels=Array.from({length:b},(_,j)=>{let a=0;if(j===0)for(let t=1;t<=Rr;t++)a|=1<<(t-1);else if(j===b-1)for(let t=b*Rr;t<(b+1)*Rr;t++)a|=1<<(t-1);else a=1<<((j+1)*Rr-1);return a});
   for(let parity=0;parity<2;parity++)ck("label_factorization",fixed[parity]===labels.reduce((a,m,j)=>(j+1)%2===parity?a|m:a,0));
   const kappa=Rr===2?r(3,5):r(3,10);
   for(let rep=0;rep<3;rep++){
     let field=Array.from({length:N},()=>[r(ri(1,6)),r(ri(1,6))]),bond=Array.from({length:N+1},()=>{const v=r(ri(1,3)),sg=ri(0,1);return [0,1].map(i=>[0,1].map(j=>(i^j)===sg?v:o))}),p=law(N,field,bond,ri(0,1),ri(0,1));
     for(let a=1;a<b;a++){
       let l=a*Rr,rr=(a+1)*Rr,K=bond[l];
       for(let j=l+1;j<rr;j++)K=mm(mm(K,diag(field[j-1])),bond[j]);
       let ratio=K[0][0].mul(K[1][1]).div(K[0][1].mul(K[1][0])),den=2**(Rr-1);
       ck("decimated_cross_ratio",ratio.pow(den).le(r(9))&&r(1,9).le(ratio.pow(den)));
     }
     let A=[...new Set(p.map((_,i)=>i&fixed[0]))],B=[...new Set(p.map((_,i)=>i&fixed[1]))],ia=new Map(A.map((x,i)=>[x,i])),ib=new Map(B.map((x,i)=>[x,i])),joint=A.map(()=>B.map(()=>z));
     for(let i=0;i<p.length;i++){let a=ia.get(i&fixed[0]),b0=ib.get(i&fixed[1]);joint[a][b0]=joint[a][b0].add(p[i])}
     const pa=joint.map(sum),pb=tr(joint).map(sum),cov=sub(mm(mm(joint,diag(pb.map(v=>o.div(v)))),tr(joint)),outer(pa,pa));
     ck("parity_angle_PSD",psd(sub(sc(sub(diag(pa),outer(pa,pa)),kappa.pow(2)),cov)));
     for(let q=0;q<4;q++){
       let f=p.map(()=>r(ri(-3,3))),varf=norm(f,p).sub(dot(f,p).pow(2)),E=masks.map(m=>energy(f,p,m)),EE=fixed.map(m=>energy(f,p,m));
       ck("interval_projection",o.sub(kappa).mul(varf).le(sum(EE)));
       for(let par=0;par<2;par++)ck("interval_projection",EE[par].le(sum(E.filter((_,j)=>j%2===par))));
       let w=Array.from({length:b},(_,j)=>r(2*Math.min(j+1,b-j),b+1));
       ck("weighted_column",r(2,b+1).mul(o.sub(kappa)).mul(varf).le(dot(w,E)));
     }
     controls.push({R:Rr,starts:b,internal_variables:N,parity_label_counts:[A.length,B.length],kappa_upper:kappa.num()});
   }
 }
 {
  const Rr=2,b=2,N=5,n=10,full=(1<<n)-1,maskcol=(1<<N)-1,kappa=r(3,5);
  for(let rep=0;rep<3;rep++){
   let p=Array.from({length:1<<n},(_,i)=>{let v=o;for(let e=0;e<2;e++)for(let j=0;j<N-1;j++)if(bit(i,e*N+j)===bit(i,e*N+j+1))v=v.mul(r(3));for(let j=0;j<N;j++)if(bit(i,j)===bit(i,j+N))v=v.mul(r(rep+2));return v});let total=sum(p);p=p.map(v=>v.div(total));
   for(let k=0;k<4;k++){let f=p.map(()=>r(ri(-4,4))),Ec=z,Eb=z;for(let e=0;e<2;e++){Ec=Ec.add(energy(f,p,full^(maskcol<<(e*N))));for(let j=0;j<b;j++){let active=((1<<(2*Rr-1))-1)<<(e*N+j*Rr);Eb=Eb.add(energy(f,p,full^active))}}ck("conditional_two_column",o.sub(kappa).mul(Ec).le(Eb))}
  }
 }
 const geo=[];
 for(const Rr of [2,3,5]){
  const L=4,J=6,T=J*Rr,V=L**3,n=3*V,shift=(x,d)=>{let a=[x%L,Math.floor(x/L)%L,Math.floor(x/L**2)];a[d]=(a[d]+1)%L;return a[0]+L*a[1]+L*L*a[2]},adj=Array.from({length:n},()=>new Set),p=[];
  for(let x=0;x<V;x++)for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)p.push([3*x+i,3*shift(x,i)+j,3*shift(x,j)+i,3*x+j]);
  for(let f of p)for(let e of f)for(let d of f)if(e!==d)adj[e].add(d);
  const sup=Array.from({length:J},(_,j)=>new Set(Array.from({length:2*Rr-1},(_,k)=>(j*Rr+k+1)%T))),off=(a,b)=>(a-b+J)%J,over=(A,B)=>[...A].some(t=>B.has(t)),near=(A,B)=>[...A].some(t=>B.has(t)||B.has((t+1)%T)||B.has((t+T-1)%T));
  for(let e=0;e<n;e++)ck("actual_block_incidence",adj[e].size===12);
  for(let i=0;i<J;i++)for(let j=0;j<J;j++){let yes=[0,1,J-1].includes(off(i,j));ck("actual_block_incidence",over(sup[i],sup[j])===yes);ck("actual_block_incidence",near(sup[i],sup[j])===yes)}
  const a=Array.from({length:n*J},()=>new Set);
  for(let e=0;e<n;e++)for(let j=0;j<J;j++){let i=e*J+j;for(let d of [e,...adj[e]])for(let k=0;k<J;k++)if(i!==d*J+k&&(d===e?near(sup[j],sup[k]):over(sup[j],sup[k])))a[i].add(d*J+k);ck("actual_block_incidence",a[i].size===38)}
  const colour=Array(n*J).fill(-1);let mx=0;
  for(let i=0;i<a.length;i++){let seen=new Set([...a[i]].map(j=>colour[j]));let c=0;while(seen.has(c))c++;colour[i]=c;mx=Math.max(mx,c);ck("colour_independence",c<39)}
  for(let i=0;i<a.length;i++)for(let j of a[i])ck("colour_independence",colour[i]!==colour[j]);
  geo.push({R:Rr,block_vertices:a.length,degree:38,greedy_colours:mx+1});
 }
 for(const bs of [3,4,8,17,64])for(const m of [2,3,5,9,32,64]){
  let bt=2*m-1,w=Array.from({length:bt},(_,j)=>r(Math.min(j+1,bt-j),m)),cs=sum(w),c0=sum(w.map(x=>x.pow(2))),t=o.sub(sum(w.slice(1).map((v,j)=>v.mul(w[j]))).div(c0)),s=r(12,bs).sub(r(2,bs*bs)),B=r(3).mul(s).add(r(26).sub(r(2).mul(s)).mul(t));
  ck("weight_autocorrelation",cs.eq(r(m)));ck("weight_autocorrelation",c0.eq(r(2*m*m+1,3*m)));ck("weight_autocorrelation",t.eq(r(3,2*m*m+1)));
  for(const [j,k] of [[0,1],[1,0],[1,1],[2,0],[2,1]]){let ds=o.sub(r(bs-1,bs).pow(j)),D=ds.add(k?t:z).sub(k?ds.mul(t):z),cross=r(bs-1,bs).pow(j).mul(k?o.sub(t):o);ck("weight_autocorrelation",D.eq(o.sub(cross)))}
  ck("geometric_margin",B.le(r(36,bs).add(r(39,m*m))));
  let kappa=r(1,2),threshold=B.mul(c0).mul(r(m)).div(cs.mul(o.sub(kappa)));
  ck("geometric_margin",threshold.eq(r(2*m*m-1,m).mul(s).add(r(26,m)).div(o.sub(kappa))));
 }
 {
  const n=6,N=1<<n,full=N-1,p0=Array.from({length:N},(_,x)=>r(2).pow(Array.from({length:n},(_,i)=>bit(x,i)===bit(x,(i+1)%n)?1:0).reduce((a,b)=>a+b,0))),total=sum(p0),p=p0.map(v=>v.div(total)),w=[r(1,2),o,r(1,2),z,z,z],c0=sum(w.map(x=>x.pow(2))),d=c0.sub(sum(w.map((v,i)=>v.mul(w[(i+1)%n])))),B=r(2).mul(d).div(c0),ms=Array.from({length:n},(_,i)=>full^(1<<i)),h=(v,i)=>comp(v,cond(v,p,ms[i]));
  for(let rep=0;rep<12;rep++){let f=p.map(()=>r(ri(-4,4))),hs=ms.map((_,i)=>h(f,i)),H=f.map((_,i)=>sum(hs.map(v=>v[i]))),q=norm(H,p),en=sum(hs.map(v=>norm(v,p))),lhs=z;for(let j=0;j<n;j++){let fz=f.map((_,i)=>sum(hs.map((v,k)=>v[i].mul(w[(k-j+n)%n]))));lhs=lhs.add(norm(fz,p))}ck("finite_projection_square",lhs.le(c0.mul(q.add(B.mul(en)))))}
 }
 const scaleExamples=[];
 for(const k of [6,8,10,12]){
  const a=r(1,2**(4*k)),Rr=2**(3*k),m=2**k,bs=2**(4*k),S=r(12,bs).sub(r(2,BigInt(bs)*BigInt(bs))),Dt=r(3,2*m*m+1),B=r(3).mul(S).add(r(26).sub(r(2).mul(S)).mul(Dt)),lam=r(60,m),Gamma=r(3*m,2*m*m+1).mul(r(1,2)).mul(lam).sub(B);
  ck("support_and_time_scale",a.mul(r(Rr*m)).eq(o));ck("support_and_time_scale",r(m*m,bs).eq(a.mul(r(Rr)).pow(2)));ck("support_and_time_scale",Gamma.mul(r(m*m)).le(r(45)));ck("support_and_time_scale",r(3).le(Gamma.mul(r(m*m))));
  scaleExamples.push({a:a.num(),R:Rr,m,b_s:bs,lambda_col_assumed:lam.num(),Gamma:Gamma.num(),Gamma_over_aR_squared:Gamma.mul(r(m*m)).num()});
 }
 for(const e of [r(1,4),r(1,16),r(1,128),r(1,1024)]){let p=[o.sub(e).div(r(2)),e.div(r(2)),e.div(r(2)),o.sub(e).div(r(2))],f=[r(-2),z,z,r(2)],V=norm(f,p),En=energy(f,p,1).add(energy(f,p,2));ck("collective_obstruction",En.eq(r(2).mul(e).mul(V)))}
 return {status:"PASS",counts:C,total:Object.values(C).reduce((a,b)=>a+b,0),geometry:geo,finite_column_controls:controls,conditional_scale_examples:scaleExamples,scope:"Exact rational finite positive binary chains, parity label angles, interval and weighted projection comparisons, actual cubic Wilson block incidence, window overlap arithmetic, finite projection square inequality and countercontrols. No Wilson production, actual weak-coupling window lower, independent proof audit or Lean."};
}
const result=suite(); if(result.total!==139673) throw Error('count mismatch'); console.log(JSON.stringify(result,null,2));
