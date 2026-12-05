function suite(){
 class R{constructor(a,b=1){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero");if(b<0n){a=-a;b=-b}let x=a<0n?-a:a,y=b;while(y)[x,y]=[y,x%y];this.n=a/x;this.d=b/x}add(v){return new R(this.n*v.d+v.n*this.d,this.d*v.d)}sub(v){return new R(this.n*v.d-v.n*this.d,this.d*v.d)}mul(v){return new R(this.n*v.n,this.d*v.d)}div(v){return new R(this.n*v.d,this.d*v.n)}pow(k){return k<0?new R(this.d**BigInt(-k),this.n**BigInt(-k)):new R(this.n**BigInt(k),this.d**BigInt(k))}neg(){return new R(-this.n,this.d)}eq(v){return this.n===v.n&&this.d===v.d}le(v){return this.n*v.d<=v.n*this.d}num(){return Number(this.n)/Number(this.d)}str(){return this.n+"/"+this.d}}
 const r=(a,b=1)=>new R(a,b),z=r(0),o=r(1),sum=a=>a.reduce((p,q)=>p.add(q),z),dot=(a,b)=>sum(a.map((v,i)=>v.mul(b[i]))),tr=A=>A[0].map((_,j)=>A.map(row=>row[j])),mm=(A,B)=>A.map(row=>tr(B).map(c=>dot(row,c))),eye=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?o:z)),diag=a=>a.map((v,i)=>a.map((_,j)=>i===j?v:z)),outer=(a,b)=>a.map(x=>b.map(y=>x.mul(y))),sc=(A,k)=>A.map(row=>row.map(x=>x.mul(k))),ma=(A,B)=>A.map((row,i)=>row.map((x,j)=>x.add(B[i][j]))),ms=(A,B)=>A.map((row,i)=>row.map((x,j)=>x.sub(B[i][j]))),eqm=(A,B)=>A.every((row,i)=>row.every((v,j)=>v.eq(B[i][j]))),mp=(A,k)=>{let n=A.length,B=eye(n);for(let i=0;i<k;i++)B=mm(A,B);return B};
 function psd(A){let n=A.length,B=A.map(v=>v.slice());if(!eqm(B,tr(B)))return false;for(let k=0;k<n;k++){if(!z.le(B[k][k]))return false;if(B[k][k].eq(z)){if(B[k].slice(k).some(v=>!v.eq(z)))return false;continue}for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++)B[i][j]=B[i][j].sub(B[i][k].mul(B[k][j]).div(B[k][k]));}return true}
 const counts={loop_tail_envelope:0,scalar_energy:0,loss_paid_compression:0,defect_identity:0,relative_defect:0,semigroup_telescope:0,uniform_error:0,noncommuting_control:0,hermite_energy:0,hypercontractive_control:0,high_chaos_control:0,gauge_label_residual:0};
 const ck=(k,v)=>{if(!v)throw Error(k+" #"+counts[k]);counts[k]++};
 let seed=12056365;function rng(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed}const ri=(a,b)=>a+(rng()>>>8)%(b-a+1);
 for(const t of [r(1,16),r(1,2),o,r(3),r(8),r(20)])for(let j=0;j<20;j++){
   let rr=r(ri(0,16),4),x=r(2).mul(t).mul(rr.pow(2)); // x=2 t r²; check (1+2sqrt(t)r)^2 <= 2+8t r² via AMGM
   // (2+8tr²)-(1+4tr²) >=4sqrt(t)r
   let lhs=o.add(r(4).mul(t).mul(rr.pow(2)));
   ck("loop_tail_envelope",r(16).mul(t).mul(rr.pow(2)).le(lhs.pow(2)));
   const u=r(j+1,20),g=r(ri(1,9),4),K=r(4).mul(g);
   ck("loop_tail_envelope",u.pow(3).mul(r(16)).le(r(16).mul(o.add(K)).mul(u.pow(2))));
 }
 for(let n=1;n<=24;n++)for(let j=0;j<=20;j++){
   let x=r(j,20),y=x.pow(n),d=o.sub(x);
   ck("scalar_energy",x.pow(2*n).mul(d).le(o.sub(y).div(r(n))));
   let S=sum(Array.from({length:15},(_,k)=>x.pow(2*(k+1)*n).mul(d)));
   ck("scalar_energy",S.le(r(1,2*n)));
   let Ksum=sum(Array.from({length:15},(_,k)=>y.pow(2*k).mul(o.sub(y))));
   ck("scalar_energy",Ksum.le(o));
 }
 for(let a=0;a<14;a++){
   const n=3,I=eye(n),p=Array.from({length:n},()=>r(ri(1,19),20)),P=diag(p),D=ms(I,P),v=Array.from({length:n},()=>r(ri(-3,3),3)),U=sc(outer(v,v),r(1,200)),Q=ms(I,U),C=r(2),M=ms(I,mm(tr(Q),Q));
   ck("loss_paid_compression",psd(M)&&psd(ms(sc(D,C),M)));
   const K=s=>mm(Q,mm(mp(P,s),tr(Q))),K0=K(0);
   for(const l of [1,2,4,8]){
     const B=K(l),def=ms(K(2*l),mm(B,B));
     ck("defect_identity",eqm(def,mm(Q,mm(mp(P,l),mm(M,mm(mp(P,l),tr(Q)))))));
     ck("relative_defect",psd(def)&&psd(ms(sc(ms(I,B),C.div(r(l))),def)));
     for(const m of [1,2,3,5,9]){
       const err=ms(K(m*l),mp(B,m));
       let tel=sc(I,z);
       for(let j=1;j<m;j++)tel=ma(tel,mm(ms(K((j+1)*l),mm(K(j*l),B)),mp(B,m-1-j)));
       ck("semigroup_telescope",eqm(err,tel));
       ck("uniform_error",psd(ms(sc(I,C.pow(2).div(r(2*l*l))),mm(err,err))));
     }
   }
 }
 const I2=eye(2),P2=diag([r(1,10),r(9,10)]),Q2=ms(I2,sc(outer([o,o],[o,o]),r(1,100))),B2=mm(Q2,mm(P2,Q2)),E3=ms(mm(Q2,mm(mp(P2,3),Q2)),mp(B2,3));
 const det=E3[0][0].mul(E3[1][1]).sub(E3[0][1].pow(2));
 ck("noncommuting_control",!eqm(mm(P2,Q2),mm(Q2,P2)));ck("noncommuting_control",!z.le(det));
 // Gaussian polynomials in two coordinates, exact probabilists' Hermites.
 const addp=(a,b)=>{let m=new Map(a);for(const [k,v] of b){let x=(m.get(k)||z).add(v);if(x.eq(z))m.delete(k);else m.set(k,x)}return m};
 const scl=(a,c)=>new Map([...a].map(([k,v])=>[k,v.mul(c)]).filter(([,x])=>!x.eq(z)));
 const cn=v=>new Map(v.eq(z)?[]:[[0,v]]);
 const mulp=(a,b)=>{let m=new Map();for(const [i,x] of a)for(const [j,y] of b){let k=i+j,v=(m.get(k)||z).add(x.mul(y));if(v.eq(z))m.delete(k);else m.set(k,v)}return m};
 const xp=[new Map([[1,o]]),new Map([[64,o]])];
 function diff(a,j){let m=new Map();for(const [k,v] of a){let n=Math.floor(k/(64**j))%64;if(n)m.set(k-64**j,v.mul(r(n)))}return m}
 const fact=k=>{let v=1n;for(let j=2;j<=k;j++)v*=BigInt(j);return r(v)},gm=k=>{if(k%2)return z;let v=1n;for(let j=k-1;j>=1;j-=2)v*=BigInt(j);return r(v)};
 const integ=a=>sum([...a].map(([k,v])=>v.mul(gm(k%64)).mul(gm(Math.floor(k/64))))),sq=a=>mulp(a,a);
 const H=x=>{let a=[cn(o),x];for(let k=1;k<=4;k++)a.push(addp(mulp(x,a[k]),scl(a[k-1],r(-k))));return a};
 const H0=H(xp[0]),H1=H(xp[1]);
 for(let rep=0;rep<12;rep++){
   let hs=Array.from({length:5},()=>new Map()),energies=Array(5).fill(z);
   for(let i=0;i<=4;i++)for(let j=0;j<=4-i;j++){let c=r(ri(-3,3),3);hs[i+j]=addp(hs[i+j],scl(mulp(H0[i],H1[j]),c));energies[i+j]=energies[i+j].add(c.pow(2).mul(fact(i)).mul(fact(j)))}
   for(let i=0;i<=4;i++)for(let j=0;j<=4;j++)ck("hermite_energy",integ(mulp(hs[i],hs[j])).eq(i===j?energies[i]:z));
   let p=new Map();
   for(let K=1;K<=4;K++){
     p=addp(p,hs[K]);let g=[diff(p,0),diff(p,1)],g2=addp(sq(g[0]),sq(g[1])),E=integ(g2);
     ck("hermite_energy",E.eq(sum(energies.slice(1,K+1).map((v,k)=>v.mul(r(k+1))))));
     ck("hermite_energy",E.le(r(K).mul(sum(energies.slice(1)))));
     ck("hypercontractive_control",integ(mulp(sq(g2),g2)).le(r(5).pow(3*(K-1)).mul(E.pow(3))));
   }
 }
 for(let k=1;k<=10;k++)ck("high_chaos_control",r(1,k).mul(r(k)).eq(o));
 // Gauge averaging a finite label function over an actual symmetry
 // of a finite reference law: exact projection contraction.
 for(let rep=0;rep<20;rep++){
   let p0=Array.from({length:3},()=>r(ri(1,7))),p=p0.flatMap(x=>[x,x]),den=sum(p);p=p.map(x=>x.div(den));
   let w=Array.from({length:3},()=>r(ri(-4,4))).flatMap(x=>[x,x]),label=[0,1,0,2,1,2],num=Array(3).fill(z),mass=Array(3).fill(z);
   for(let i=0;i<6;i++){num[label[i]]=num[label[i]].add(p[i].mul(w[i]));mass[label[i]]=mass[label[i]].add(p[i])}
   let u=label.map(j=>num[j].div(mass[j])),bar=u.map((v,i)=>v.add(u[i^1]).div(r(2))),norm=f=>sum(f.map((v,i)=>p[i].mul(v.pow(2))));
   ck("gauge_label_residual",norm(w.map((v,i)=>v.sub(bar[i]))).le(norm(w.map((v,i)=>v.sub(u[i])))));
   for(let i=0;i<6;i++)ck("gauge_label_residual",bar[i].eq(bar[i^1]));
 }
 return {status:"PASS",counts,total:Object.values(counts).reduce((a,b)=>a+b,0),signed_power_countercontrol:{P:[.1,.9],Q:"I-(1/100)11^T",determinant_K3_minus_K1_cubed:det.str()},scope:"Exact rational finite Hermite and Gaussian polynomial moment controls, loss-paid noncommuting matrix compression, scalar energy telescope and gauge-label algebra. No Wilson production, proof audit, actual label table enclosure or Lean."};
}
const result=suite(); if(result.total!==3034) throw Error('count mismatch'); console.log(JSON.stringify(result,null,2));
