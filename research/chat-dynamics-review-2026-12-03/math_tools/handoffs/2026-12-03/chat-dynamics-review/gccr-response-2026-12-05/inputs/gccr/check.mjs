function suite(){
 class R{constructor(a,b=1){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero");if(b<0n){a=-a;b=-b}let x=a<0n?-a:a,y=b;while(y)[x,y]=[y,x%y];this.n=a/x;this.d=b/x}add(v){return new R(this.n*v.d+v.n*this.d,this.d*v.d)}sub(v){return new R(this.n*v.d-v.n*this.d,this.d*v.d)}mul(v){return new R(this.n*v.n,this.d*v.d)}div(v){return new R(this.n*v.d,this.d*v.n)}pow(k){return k<0?new R(this.d**BigInt(-k),this.n**BigInt(-k)):new R(this.n**BigInt(k),this.d**BigInt(k))}neg(){return new R(-this.n,this.d)}eq(v){return this.n===v.n&&this.d===v.d}le(v){return this.n*v.d<=v.n*this.d}abs(){return this.n<0n?this.neg():this}num(){return Number(this.n)/Number(this.d)}str(){return this.n+"/"+this.d}}
 const r=(a,b=1)=>new R(a,b),z=r(0),o=r(1),sum=a=>a.reduce((p,q)=>p.add(q),z),dot=(a,b)=>sum(a.map((v,i)=>v.mul(b[i]))),tr=A=>A[0].map((_,j)=>A.map(row=>row[j])),mm=(A,B)=>A.map(row=>tr(B).map(c=>dot(row,c))),eye=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?o:z)),diag=a=>a.map((v,i)=>a.map((_,j)=>i===j?v:z)),outer=(a,b)=>a.map(x=>b.map(y=>x.mul(y))),sc=(A,k)=>A.map(row=>row.map(x=>x.mul(k))),ma=(A,B)=>A.map((row,i)=>row.map((x,j)=>x.add(B[i][j]))),ms=(A,B)=>A.map((row,i)=>row.map((x,j)=>x.sub(B[i][j]))),eqm=(A,B)=>A.every((row,i)=>row.every((v,j)=>v.eq(B[i][j]))),mp=(A,k)=>{let B=eye(A.length);for(let i=0;i<k;i++)B=mm(A,B);return B};
 function psd(A){let n=A.length,B=A.map(v=>v.slice());if(!eqm(B,tr(B)))return false;for(let k=0;k<n;k++){if(!z.le(B[k][k]))return false;if(B[k][k].eq(z)){if(B[k].slice(k).some(v=>!v.eq(z)))return false;continue}for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++)B[i][j]=B[i][j].sub(B[i][k].mul(B[k][j]).div(B[k][k]))}return true}
 function inv(A){let n=A.length,B=A.map((row,i)=>[...row,...eye(n)[i]]);for(let k=0;k<n;k++){let j=k;while(j<n&&B[j][k].eq(z))j++;if(j===n)throw Error("singular");[B[j],B[k]]=[B[k],B[j]];let p=B[k][k];B[k]=B[k].map(x=>x.div(p));for(let i=0;i<n;i++)if(i!==k){let c=B[i][k];B[i]=B[i].map((x,j)=>x.sub(c.mul(B[k][j])))}}return B.map(row=>row.slice(n))}
 const wpsd=(A,p)=>psd(mm(diag(p),A)),one=n=>Array(n).fill(o),proj=p=>outer(one(p.length),p),meanRows=P=>P.map(sum);
 const C={positive_joint:0,cross_ratio:0,conditional_channel:0,loss_paid_single_slice:0,fast_omitted:0,deterministic_label:0,renewal_identity:0,renewal_positivity:0,schur_equivalence:0,relative_tail:0,nested_schur:0,nested_pivot:0,powered_kernel:0,coarse_cross_ratio:0,rg_time_budget:0,soft_countercontrol:0,quaternion_commutator:0,oscillator_scaling:0};
 function ck(k,b){if(!b)throw Error(k+" #"+C[k]);C[k]++}
 let seed=12056668;function rng(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed}const ri=(a,b)=>a+(rng()>>>8)%(b-a+1);
 function labels(p,L){const m=Math.max(...L)+1,nu=Array.from({length:m},(_,b)=>sum(p.filter((x,i)=>L[i]===b))),Q=nu.map((v,b)=>p.map((x,i)=>L[i]===b?x.div(v):z)),J=L.map(b=>nu.map((_,k)=>b===k?o:z)),E=mm(J,Q),O=ms(eye(p.length),E);return {nu,Q,J,E,O}}
 function crossMax(P,L){let Rr=o;for(let x=0;x<P.length;x++)for(let u=0;u<P.length;u++)if(L[x]===L[u])for(let y=0;y<P.length;y++)for(let v=0;v<P.length;v++){let a=P[x][y].mul(P[u][v]),b=P[x][v].mul(P[u][y]),q=a.div(b);if(Rr.le(q))Rr=q}return Rr}
 const odds=t=>o.add(t).div(o.sub(t)).pow(2), thetaFor=Rr=>[r(1,16),r(1,8),r(1,4),r(1,3),r(1,2),r(2,3),r(3,4),r(7,8),r(15,16),r(63,64)].find(t=>Rr.le(odds(t)));
 function short(A,L){let {Q,J,E,O}=L,AO=mm(O,mm(A,O)),B=ma(AO,E),left=mm(Q,mm(A,O)),right=mm(O,mm(A,J));return ms(mm(Q,mm(A,J)),mm(left,mm(inv(B),right)))}
 let examples=[],positive=0,negative=0;
 for(let trial=0;trial<12;trial++){
   const n=8,raw=Array.from({length:n},(_,i)=>[r(1),r(i<4?ri(10,13):ri(1,2)),r(i<4?ri(1,2):ri(10,13)),r(ri(1,4),3)]),J0=mm(raw,tr(raw)),den=sum(J0.flat()),joint=sc(J0,o.div(den)),p=meanRows(joint),P=joint.map((row,i)=>row.map(x=>x.div(p[i]))),I=eye(n),Pc=ms(P,proj(p)),L0=[0,0,1,1,2,2,3,3],L1=[0,0,0,0,1,1,1,1],fine=labels(p,L0),coarse=labels(p,L1),next=labels(fine.nu,[0,0,1,1]);
   ck("positive_joint",wpsd(P,p)&&wpsd(Pc,p)&&wpsd(ms(I,P),p)&&meanRows(P).every(v=>v.eq(o)));
   const R0=crossMax(P,L0),R1=crossMax(P,L1),t0=thetaFor(R0),t1=thetaFor(R1);if(!t0||!t1)throw Error("theta exhausted");
   ck("cross_ratio",R0.le(odds(t0))&&R1.le(odds(t1)));
   for(const [L,tt] of [[fine,t0],[coarse,t1]]){
     const {Q,J,E,O,nu}=L,k=Q.length;ck("deterministic_label",eqm(mm(Q,J),eye(k))&&eqm(mm(E,E),E)&&eqm(mm(E,O),sc(I,z)));
     ck("loss_paid_single_slice",wpsd(ms(ms(I,mp(P,2)),sc(O,o.sub(tt.pow(2)))),p));
     ck("fast_omitted",wpsd(ms(sc(O,tt.pow(2)),mm(O,mm(mp(P,2),O))),p));
     // conditional row TV from each endpoint pair within an individual label
     const labs=L===fine?L0:L1;
     for(let x=0;x<n;x++)for(let u=0;u<n;u++)if(labs[x]===labs[u]){
       let tv=sum(P[x].map((v,y)=>v.sub(P[u][y]).abs())).div(r(2));
       ck("conditional_channel",tv.le(tt))
     }
   }
   // exact weighted first-return coefficients, including noncommuting order
   const K=j=>mm(fine.Q,mm(mp(Pc,j),fine.J)),d=fine.nu.length,Ik=eye(d),A=mm(fine.O,mm(Pc,fine.O)),F=mm(fine.O,mm(Pc,fine.J)),Ft=mm(fine.Q,mm(Pc,fine.O)),B=[null,K(1)];
   ck("renewal_positivity",wpsd(B[1],fine.nu));
   for(let j=2;j<=9;j++){
     let q=K(j);for(let i=1;i<j;i++)q=ms(q,mm(B[i],K(j-i)));B.push(q);
     let trueB=mm(Ft,mm(mp(A,j-2),F));ck("renewal_identity",eqm(q,trueB));ck("renewal_positivity",wpsd(q,fine.nu));
   }
   ck("renewal_identity",eqm(B[2],ms(K(2),mp(K(1),2))));
   ck("fast_omitted",wpsd(ms(sc(Ik,t0.pow(2)),B[2]),fine.nu));
   for(const zet of [o.add(t1).div(r(2)),r(9).add(t1).div(r(10))]){
     const H=ms(sc(I,zet),Pc),S=short(H,fine),direct=short(H,coarse),twice=short(S,next);
     const fullpos=wpsd(H,p),smallpos=wpsd(S,fine.nu);ck("schur_equivalence",fullpos===smallpos);
     if(fullpos)positive++;else negative++;
     ck("nested_schur",eqm(direct,twice));ck("nested_schur",fullpos===wpsd(twice,next.nu));
     ck("nested_pivot",wpsd(ms(mm(next.O,mm(S,next.O)),sc(next.O,zet.sub(t1))),fine.nu));
     for(const N of [1,2,4,8]){
       let T=ms(sc(Ik,zet),K(1));for(let j=2;j<=N+1;j++)T=ms(T,sc(B[j],zet.pow(1-j)));
       const tail=ms(T,S),price=t0.div(zet).pow(N).div(zet.sub(t0));
       ck("relative_tail",wpsd(tail,fine.nu)&&wpsd(ms(sc(B[2],price),tail),fine.nu));
     }
   }
   // True recursively powered stochastic compression (not exact powers of original P).
   const P1=mm(fine.Q,mm(mp(P,3),fine.J)),P2=mm(next.Q,mm(mp(P1,4),next.J));
   ck("powered_kernel",wpsd(P1,fine.nu)&&wpsd(P2,next.nu)&&meanRows(P1).every(v=>v.eq(o))&&meanRows(P2).every(v=>v.eq(o)));
   ck("coarse_cross_ratio",crossMax(mp(P,3),L1).le(R1));
   ck("coarse_cross_ratio",crossMax(P1,[0,0,1,1]).le(R1));
   ck("coarse_cross_ratio",crossMax(mp(P1,4),[0,0,1,1]).le(R1));
   ck("loss_paid_single_slice",wpsd(ms(ms(eye(fine.nu.length),mp(P1,2)),sc(next.O,o.sub(t1.pow(2)))),fine.nu));
   examples.push({fine_ratio:R0.num(),coarse_ratio:R1.num(),theta_fine:t0.num(),theta_coarse:t1.num()})
 }
 if(positive===0||negative===0)throw Error("need both spectral decisions");
 for(let j=1;j<=20;j++){
   let x=r(j,21),C0=r(2),s=j+1;ck("rg_time_budget",o.sub(x.pow(s).mul(o.sub(C0.mul(o.sub(x))))).le(r(s).add(C0).mul(o.sub(x))));
   let product=o;for(let i=1;i<=j;i++)product=product.mul(o.add(r(1,2**i)));ck("rg_time_budget",product.le(r(3)));
   const a=r(1,10*j),l=o.sub(a.pow(2)),P=[[o.add(l).div(r(2)),o.sub(l).div(r(2))],[o.sub(l).div(r(2)),o.add(l).div(r(2))]],ratio=crossMax(P,[0,0]);
   ck("soft_countercontrol",ratio.eq(odds(l)));
   ck("soft_countercontrol",o.sub(l.pow(10*j)).le(a));
 }
 // Exact SU(2) quaternion commutator identity on unit quaternions.
 const add=(a,b)=>a.map((x,i)=>x.add(b[i])),sub=(a,b)=>a.map((x,i)=>x.sub(b[i])),sq=a=>dot(a,a),conj=a=>[a[0],...a.slice(1).map(x=>x.neg())];
 function mul(a,b){let [w,x,y,k]=a,[v,i,j,l]=b;return [w.mul(v).sub(x.mul(i)).sub(y.mul(j)).sub(k.mul(l)),w.mul(i).add(x.mul(v)).add(y.mul(l)).sub(k.mul(j)),w.mul(j).sub(x.mul(l)).add(y.mul(v)).add(k.mul(i)),w.mul(l).add(x.mul(j)).sub(y.mul(i)).add(k.mul(v))]}
 function q(){let a=Array.from({length:3},()=>r(ri(-4,4),3)),d=o.add(sq(a));return [o.sub(sq(a)).div(d),...a.map(x=>r(2).mul(x).div(d))]}
 function cross(a,b){return [a[1].mul(b[2]).sub(a[2].mul(b[1])),a[2].mul(b[0]).sub(a[0].mul(b[2])),a[0].mul(b[1]).sub(a[1].mul(b[0]))]}
 for(let i=0;i<120;i++){let a=q(),b=q(),comm=mul(mul(mul(a,b),conj(a)),conj(b)),v=cross(a.slice(1),b.slice(1));ck("quaternion_commutator",sq(a).eq(o)&&sq(b).eq(o));ck("quaternion_commutator",o.sub(comm[0]).eq(r(2).mul(sq(v))));ck("quaternion_commutator",sq(sub(mul(a,b),mul(b,a))).eq(r(4).mul(sq(v))))}
 for(let d=2;d<=8;d++)for(let i=1;i<=4;i++){let l=r(i,3),nu=r(d),kappa=nu.mul(l.pow(6));ck("oscillator_scaling",kappa.div(l.pow(2)).eq(nu.mul(l.pow(4))));ck("oscillator_scaling",r(d-1).mul(r(1,2*(d-1))).eq(r(1,2)))}
 return {status:"PASS",counts:C,total:Object.values(C).reduce((p,q)=>p+q,0),schur_decisions:{positive,negative},finite_kernel_examples:examples,scope:"Exact rational positive reversible finite kernel, conditional row-TV/cross-ratio, projection omission, first-return matrix recursion, target-energy Schur and tail, nested elimination, powered coarse kernel, soft countercontrol and SU(2) quaternion commutator tests. Not continuous Wilson production or independent analytic proof/Lean."}
}
const result=suite();if(result.total!==1648)throw Error('count mismatch');console.log(JSON.stringify(result,null,2));
