function supplementary(){
 class R{constructor(a,b=1){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero");if(b<0n){a=-a;b=-b}let x=a<0n?-a:a,y=b;while(y)[x,y]=[y,x%y];this.n=a/x;this.d=b/x}add(v){return new R(this.n*v.d+v.n*this.d,this.d*v.d)}sub(v){return new R(this.n*v.d-v.n*this.d,this.d*v.d)}mul(v){return new R(this.n*v.n,this.d*v.d)}div(v){return new R(this.n*v.d,this.d*v.n)}pow(k){return new R(this.n**BigInt(k),this.d**BigInt(k))}eq(v){return this.n===v.n&&this.d===v.d}le(v){return this.n*v.d<=v.n*this.d}}
 const r=(a,b=1)=>new R(a,b),z=r(0),o=r(1),sum=a=>a.reduce((s,v)=>s.add(v),z),dot=(a,b)=>sum(a.map((x,i)=>x.mul(b[i]))),tr=A=>A[0].map((_,j)=>A.map(row=>row[j])),mm=(A,B)=>A.map(row=>tr(B).map(c=>dot(row,c))),mv=(A,b)=>A.map(row=>dot(row,b)),ma=(A,B)=>A.map((row,i)=>row.map((x,j)=>x.add(B[i][j]))),ms=(A,B)=>A.map((row,i)=>row.map((x,j)=>x.sub(B[i][j]))),sc=(A,k)=>A.map(row=>row.map(x=>x.mul(k))),eye=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?o:z));
 const C={soft_arm_case:0,unregularized_bound:0,regularized_clock_ratio:0,matrix_barrier:0,matrix_damping:0};
 const ck=(k,b)=>{if(!b)throw Error(k+" #"+C[k]);C[k]++};
 for(let eps of [r(1,100),r(1,1000),r(1,10000)])for(let a of [0,1,4,16]){
  let rho=o.sub(r(2).mul(eps)).pow(2),d=o.sub(rho.pow(2*a+1)),V0=o.sub(d.div(r(2))),V1=d.div(r(2)),F=o.sub(rho.pow(2*a)).div(r(2)),L0=V0.sub(F),L1=V1.sub(F),p=r(1,2);
  ck("soft_arm_case",F.le(p.mul(d))&&!L1.eq(z));
  if(p.mul(d).le(V0.div(r(4)))){ck("unregularized_bound",V0.div(V1).le(r(16).mul(L0.div(L1))));ck("unregularized_bound",V0.div(r(4)).le(L0)&&L1.le(r(4).mul(V1)))}
  let J0=L0.add(p.mul(d)).div(L1.add(p.mul(d))),J1=V0.div(V1);ck("regularized_clock_ratio",J0.le(r(10).mul(J1))&&J1.le(r(10).mul(J0)));
 }
 let seed=9395;const rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%11-5};
 for(let rep=0;rep<30;rep++){
  const n=3,mat=()=>Array.from({length:n},()=>Array.from({length:n},()=>r(rand(),5))),A0=mat(),B0=mat(),D0=mat(),V=ma(mm(tr(A0),A0),eye(n)),R0=mm(tr(B0),B0),slack=mm(tr(D0),D0);
  let A=r(2),b=r(1,5),bd=r(rand(),30),p=r(3,2),lam=r(-4),e=r(1,10),N=sc(R0,p),F=ms(ma(sc(ms(R0,sc(V,A.mul(b))),lam),sc(V,e.mul(b))),ma(sc(R0,A.mul(b).add(p).sub(bd.div(b))),slack));
  for(let j=0;j<8;j++){
   let x=Array.from({length:n},()=>r(rand(),3));if(x.every(v=>v.eq(z)))continue;
   let vv=dot(x,mv(V,x)),rr=dot(x,mv(R0,x)),ff=dot(x,mv(F,x)),nn=dot(x,mv(N,x)),g=rr.div(vv),G=g.div(b),Gp=g.pow(2).add(nn.add(ff).div(vv)).div(b).sub(bd.div(b).mul(G));
   ck("matrix_barrier",Gp.le(b.mul(G).add(lam).mul(G.sub(A)).add(e)));
   if(A.le(G)&&b.mul(G).add(lam).le(r(-1).mul(b)))ck("matrix_damping",Gp.le(b.mul(G.sub(A)).mul(r(-1)).add(e)));
  }
 }
 return {status:"PASS",counts:C,total:Object.values(C).reduce((a,b)=>a+b,0),scope:"Targeted exact soft-chain unregularized and regularized arm-clock bounds, noncommuting finite quadratic-form barrier and damping algebra. Synthetic finite controls only."}
}
const result=supplementary();if(result.total!==410)throw Error('count mismatch');console.log(JSON.stringify(result,null,2));
