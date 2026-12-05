function suite(){
 class R{constructor(a,b=1){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero");if(b<0n){a=-a;b=-b}let x=a<0n?-a:a,y=b;while(y)[x,y]=[y,x%y];this.n=a/x;this.d=b/x}add(v){return new R(this.n*v.d+v.n*this.d,this.d*v.d)}sub(v){return new R(this.n*v.d-v.n*this.d,this.d*v.d)}mul(v){return new R(this.n*v.n,this.d*v.d)}div(v){return new R(this.n*v.d,this.d*v.n)}pow(k){return new R(this.n**BigInt(k),this.d**BigInt(k))}neg(){return new R(-this.n,this.d)}eq(v){return this.n===v.n&&this.d===v.d}le(v){return this.n*v.d<=v.n*this.d}}
 const r=(a,b=1)=>new R(a,b),z=r(0),o=r(1),sum=a=>a.reduce((v,x)=>v.add(x),z),dot=(a,b)=>sum(a.map((x,i)=>x.mul(b[i]))),tr=A=>A[0].map((_,j)=>A.map(row=>row[j])),mm=(A,B)=>{let bt=tr(B);return A.map(row=>bt.map(c=>dot(row,c)))},eye=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?o:z)),diag=p=>p.map((v,i)=>p.map((_,j)=>i===j?v:z)),outer=(a,b)=>a.map(x=>b.map(y=>x.mul(y))),sc=(A,k)=>A.map(row=>row.map(x=>x.mul(k))),ma=(A,B)=>A.map((row,i)=>row.map((x,j)=>x.add(B[i][j]))),ms=(A,B)=>A.map((row,i)=>row.map((x,j)=>x.sub(B[i][j]))),mp=(A,k)=>{let B=eye(A.length);for(let i=0;i<k;i++)B=mm(B,A);return B},eqm=(A,B)=>A.every((row,i)=>row.every((x,j)=>x.eq(B[i][j])));
 function psd(A){if(!eqm(A,tr(A)))return false;let B=A.map(row=>row.slice());for(let k=0;k<B.length;k++){if(!z.le(B[k][k]))return false;if(B[k][k].eq(z)){if(B[k].slice(k).some(x=>!x.eq(z)))return false;continue}for(let i=k+1;i<B.length;i++)for(let j=k+1;j<B.length;j++)B[i][j]=B[i][j].sub(B[i][k].mul(B[k][j]).div(B[k][k]))}return true}
 const counts={actual_colouring:0,private_staple:0,finite_reversibility:0,conditional_variance:0,source_weighted_bad_event:0,refined_good_labels:0,empty_good_label:0,scalar_smoothing:0,scalar_relative_price:0,actual_slow_field_plaquette:0,negative_path:0,field_alignment_symmetry:0,quadratic_normalizer_integrand:0};
 const ck=(k,b)=>{if(!b)throw Error(k+" #"+counts[k]);counts[k]++};
 const geometry=[];
 for(const L of [4,6,8]){
  const V=L**3,N=3*V,T=4;
  const coords=v=>[v%L,Math.floor(v/L)%L,Math.floor(v/(L*L))],idx=(a,b,c)=>((c+L)%L)*L*L+((b+L)%L)*L+(a+L)%L;
  const sh=(v,d)=>{let x=coords(v);x[d]=(x[d]+1)%L;return idx(...x)};
  const M=L/2,zc=Array.from({length:M},(_,j)=>M%2===0?j%2:j===M-1?2:j%2);
  for(let j=0;j<M;j++)ck("actual_colouring",zc[j]!==zc[(j+1)%M]);
  const col=(e,t)=>{let v=Math.floor(e/3),[x,y,z0]=coords(v);return e%3===0&&z0%2===1?4*zc[(z0-1)/2]+2*(y%2)+(t%2):-1};
  const P=[];for(let v=0;v<V;v++)for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)P.push([3*v+i,3*sh(v,i)+j,3*sh(v,j)+i,3*v+j]);
  for(let t=1;t<=T;t++)for(const f of P){let c=f.map(e=>col(e,t)).filter(x=>x>=0);ck("actual_colouring",new Set(c).size===c.length)}
  for(let t=1;t<T;t++)for(let e=0;e<N;e++)if(col(e,t)>=0)ck("actual_colouring",col(e,t)!==col(e,t+1));
  let used=new Set;
  for(let v=0;v<V;v++){let [x,y,z0]=coords(v);if(z0%2)continue;let up=3*idx(x,y,z0+1),dn=3*idx(x,y,z0-1);for(let t=1;t<=T;t++){let key=t*N+up;ck("private_staple",!used.has(key));used.add(key);ck("private_staple",col(up,t)>=0&&col(dn,t)>=0&&col(up,t)!==col(dn,t))}}
  geometry.push({L,interior_times:T,private_link_times:used.size,colour_bound:12,actual_colours:4*new Set(zc).size})
 }
 for(const u of [[1,3,2,4],[4,1,1,4],[3,2,4,1]]){
   const n=4,g=3,J=Array.from({length:n},(_,x)=>Array.from({length:n},(_,y)=>r(u[x]*u[y]*g**(2-Number((x^y)&1)-Number((x^y)>>1&1))))),p0=J.map(sum),p=p0.map(v=>v.div(sum(p0))),P=J.map((row,i)=>row.map(x=>x.div(p0[i]))),Dp=mm(diag(p),ms(eye(n),mp(P,2))),D1=mm(diag(p),ms(eye(n),P));
   ck("finite_reversibility",psd(J)&&psd(Dp)&&psd(ms(sc(D1,r(2)),Dp)));
   const rows=[];for(let a=0;a<n;a++)for(let b=0;b<n;b++)for(let c=0;c<n;c++)rows.push({x:[a,b,c],mass:p[a].mul(P[a][b]).mul(P[b][c])});
   for(const parity of [0,1])for(const source of [0,1,2]){
     const groups=new Map;
     for(const v of rows){const key=v.x.map((x,t)=>t%2===parity?x>>1:x).join(",");let a=groups.get(key)||[];a.push(v);groups.set(key,a)}
     let G=sc(eye(n),z),mx=z,Bdiag=Array(n).fill(z);
     const bad=x=>x.every((v,t)=>t%2!==parity||(v&1)===1);
     for(const a of groups.values()){let mass=sum(a.map(v=>v.mass)),rx=Array.from({length:n},(_,i)=>sum(a.filter(v=>v.x[source]===i).map(v=>v.mass))),bmass=sum(a.filter(v=>bad(v.x)).map(v=>v.mass)),pr=bmass.div(mass);
       if(mx.le(pr))mx=pr;G=ma(G,sc(outer(rx,rx),o.div(mass)));for(const v of a)if(bad(v.x))Bdiag[v.x[source]]=Bdiag[v.x[source]].add(v.mass);
     }
     ck("conditional_variance",psd(ms(Dp,ms(diag(p),G))));
     ck("source_weighted_bad_event",psd(ms(ma(sc(diag(p),r(2).mul(mx)),sc(D1,r(4))),diag(Bdiag))));
     let G0=sc(eye(n),z),Gg=sc(eye(n),z);
     for(let k=0;k<2;k++){
       let a=rows.filter(v=>(v.x[1]&1)===k),mass=sum(a.map(v=>v.mass)),rx=Array.from({length:n},(_,i)=>sum(a.filter(v=>v.x[source]===i).map(v=>v.mass)));
       G0=ma(G0,sc(outer(rx,rx),o.div(mass)));
       let b=a.filter(v=>!bad(v.x)),massb=sum(b.map(v=>v.mass)),rb=Array.from({length:n},(_,i)=>sum(b.filter(v=>v.x[source]===i).map(v=>v.mass)));
       if(!massb.eq(z))Gg=ma(Gg,sc(outer(rb,rb),o.div(massb)));else ck("empty_good_label",rb.every(x=>x.eq(z)));
     }
     ck("refined_good_labels",psd(ms(ma(Gg,diag(Bdiag)),G0)));
   }
 }
 const C=r(10,3);
 for(const s of [4,8,16,32,64,128])for(const ell of [1,2,4,8].filter(l=>2*l<=s))for(let j=0;j<=24;j++){
   const x=r(j,24),y=x.pow(2*ell),b=x.pow(s),D=o.sub(b);
   ck("scalar_smoothing",y.mul(o.sub(x)).mul(r(2*ell)).le(D));
   ck("scalar_relative_price",o.sub(y).add(C.mul(y).mul(D)).le(C.add(r(20*ell,7*s)).mul(D)));
   ck("scalar_relative_price",o.sub(y).add(C.mul(y).mul(D)).add(r(48).mul(y).mul(o.sub(x))).le(C.add(r(20*ell,7*s)).add(r(24,ell)).mul(D)));
 }
 const conjugate=a=>[a[0],...a.slice(1).map(x=>x.neg())],unit=[o,z,z,z],Iquat=[z,o,z,z];
 function mul(a,b){let [w,x,y,k]=a,[v,i,j,l]=b;return [w.mul(v).sub(x.mul(i)).sub(y.mul(j)).sub(k.mul(l)),w.mul(i).add(x.mul(v)).add(y.mul(l)).sub(k.mul(j)),w.mul(j).sub(x.mul(l)).add(y.mul(v)).add(k.mul(i)),w.mul(l).add(x.mul(j)).sub(y.mul(i)).add(k.mul(v))]}
 function axial(t){return [o.sub(t.pow(2)).div(o.add(t.pow(2))),r(2).mul(t).div(o.add(t.pow(2))),z,z]}
 let power=[unit];for(let k=1;k<=4;k++)power.push(mul(power[k-1],Iquat));
 for(const L of [4,8,16,32,64,128]){
   let q=Array.from({length:L},(_,j)=>mul(power[Math.floor(j/(L/4))],axial(r(j%(L/4),L/4))));
   for(let j=0;j<L;j++){
     let pla=mul(mul(mul(q[j],unit),conjugate(q[(j+1)%L])),conjugate(unit));
     ck("actual_slow_field_plaquette",o.sub(pla[0]).eq(o.sub(dot(q[j],q[(j+1)%L])))&&o.sub(pla[0]).le(r(32,L*L)));
     ck("actual_slow_field_plaquette",dot(q[j],q[j]).eq(o));
   }
   ck("negative_path",dot(q[0],q[L/2]).eq(r(-1)));
 }
 const J=diag([o,r(-1),r(-1),r(-1)]);
 for(const den of [1,2,3,4,5])for(const num of [0,1,2,3]){
   const q=axial(r(num,den)),co=q[0],si=q[1],V=[[co,si.neg(),z,z],[si,co,z,z],[z,z,o,z],[z,z,z,o]],E=ms(V,eye(4)),Eeven=sc(ma(E,mm(J,mm(E,J))),r(1,2)),delta2=r(2).mul(o.sub(co)),v=Array.from({length:4},(_,i)=>axial(r(i,3)));
   ck("field_alignment_symmetry",eqm(Eeven,diag([co.sub(o),co.sub(o),z,z])));
   for(const a of v)for(const b of v){const t=dot(a,Eeven.map(row=>dot(row,b)));ck("quadratic_normalizer_integrand",t.pow(2).le(delta2.pow(2).div(r(4))))}
 }
 return {status:"PASS",counts,total:Object.values(counts).reduce((a,b)=>a+b,0),geometry,scope:"Exact rational finite controls of original spatial/time colouring and private staples, reversible binary path conditional variance and all-source bad-event/refined label Gram including empty branches, scalar smoothing price, rational slowly rotating SU(2) background and plane-rotation even integrand. Not an infinite-dimensional proof audit or Wilson production."};
}
const result=suite();if(result.total!==16360)throw Error('count mismatch');console.log(JSON.stringify(result,null,2));
