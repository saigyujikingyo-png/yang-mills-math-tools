function suite(){
  function gcd(a,b){if(a<0n)a=-a;while(b){[a,b]=[b,a%b]}return a||1n}
  class R{constructor(a,b=1){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero");if(b<0n){a=-a;b=-b}const g=gcd(a,b);this.n=a/g;this.d=b/g}add(x){return new R(this.n*x.d+x.n*this.d,this.d*x.d)}sub(x){return new R(this.n*x.d-x.n*this.d,this.d*x.d)}mul(x){return new R(this.n*x.n,this.d*x.d)}div(x){return new R(this.n*x.d,this.d*x.n)}pow(k){return new R(this.n**BigInt(k),this.d**BigInt(k))}neg(){return new R(-this.n,this.d)}eq(x){return this.n===x.n&&this.d===x.d}le(x){return this.n*x.d<=x.n*this.d}num(){return Number(this.n)/Number(this.d)}str(){return `${this.n}/${this.d}`}}
  const r=(a,b=1)=>new R(a,b),z=r(0),o=r(1),sum=xs=>xs.reduce((s,v)=>s.add(v),z);
  const c={primal_variation:0,dual_variation:0,compression:0,coarse_power:0,scalar_time_price:0,bridge_projection:0,full_score_centering:0,one_path_cost:0,one_path_response:0,one_path_training:0,frozen_certificate:0,old_label_weight:0,thermal_obstruction:0};
  function ck(k,v){if(!v)throw Error(k+" #"+c[k]);c[k]++}
  let seed=12054850;function rand(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed}const ri=(a,b)=>a+rand()%(b-a+1);
  const zeros=n=>Array(n).fill(z),mat=(n,m)=>Array.from({length:n},()=>zeros(m)),eye=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?o:z));
  const tr=A=>A[0].map((_,j)=>A.map(row=>row[j])),dot=(a,b)=>sum(a.map((v,i)=>v.mul(b[i]))),mv=(A,v)=>A.map(row=>dot(row,v)),mm=(A,B)=>A.map(row=>tr(B).map(col=>dot(row,col))),ma=(A,B)=>A.map((row,i)=>row.map((v,j)=>v.add(B[i][j]))),ms=(A,B)=>A.map((row,i)=>row.map((v,j)=>v.sub(B[i][j]))),sc=(A,k)=>A.map(row=>row.map(v=>v.mul(k))),outer=(a,b)=>a.map(x=>b.map(y=>x.mul(y))),sy=A=>sc(ma(A,tr(A)),r(1,2)),quad=(v,A)=>dot(v,mv(A,v)),eqm=(A,B)=>A.every((row,i)=>row.every((v,j)=>v.eq(B[i][j])));
  function inv(A){let n=A.length,B=A.map((row,i)=>[...row,...eye(n)[i]]);for(let j=0;j<n;j++){let k=j;while(k<n&&B[k][j].eq(z))k++;if(k===n)throw Error("singular");[B[j],B[k]]=[B[k],B[j]];B[j]=B[j].map(v=>v.div(B[j][j]));for(let i=0;i<n;i++)if(i!==j){let p=B[i][j];B[i]=B[i].map((v,k)=>v.sub(p.mul(B[j][k])))}}return B.map(row=>row.slice(n))}
  function mp(A,k){let M=eye(A.length);for(let i=0;i<k;i++)M=mm(M,A);return M}
  function psd(A){let B=A.map(row=>row.slice()),n=B.length;for(let k=0;k<n;k++){if(!z.le(B[k][k]))return false;if(B[k][k].eq(z)){if(B[k].some((v,i)=>i>=k&&!v.eq(z)))return false;continue}for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++)B[i][j]=B[i][j].sub(B[i][k].mul(B[k][j]).div(B[k][k]))}return true}
  const cap=(A,b)=>ms(eye(A.length),inv(ma(eye(A.length),sc(A,b))));
  for(let t=0;t<24;t++){
    const X=Array.from({length:5},()=>Array.from({length:4},()=>r(ri(-4,4),5))),A=mm(tr(X),X),J=[[r(3,5),z],[r(4,5),z],[z,r(5,13)],[z,r(12,13)]],B=mm(tr(J),mm(cap(A,o),J));
    ck("compression",eqm(mm(tr(J),J),eye(2)));
    // choose physical positive contraction with D1>= compressed cap
    const P=sc(ms(eye(2),B),r(ri(2,10),11));
    for(const b of [1,2,3,5,12]){
      const Cb=cap(A,r(b)),Db=ms(eye(2),mp(P,b)),rhs=mm(tr(J),mm(Cb,J)),fB=sc(mm(B,inv(ma(eye(2),sc(B,r(b-1))))),r(b));
      ck("compression",psd(ms(fB,rhs)));
      ck("coarse_power",psd(ms(Db,fB)));ck("coarse_power",psd(ms(Db,rhs)));
      for(let k=0;k<4;k++){
        let g=Array.from({length:4},()=>r(ri(-5,5),3)),u=mv(inv(ma(eye(4),sc(A,r(b)))),g),q=quad(g,Cb),err=g.map((x,i)=>x.sub(u[i]));
        ck("primal_variation",q.eq(dot(err,err).add(r(b).mul(quad(u,A)))));
        let v=mv(X,u).map(x=>x.mul(r(b))),Dv=mv(tr(X),v);
        ck("dual_variation",q.eq(r(2).mul(dot(g,Dv)).sub(dot(Dv,Dv)).sub(dot(v,v).div(r(b)))));
        let f=Array.from({length:4},()=>r(ri(-5,5))),d=g.map((x,i)=>x.sub(f[i]));ck("primal_variation",q.le(dot(d,d).add(r(b).mul(quad(f,A)))));
      }
    }
  }
  for(let i=0;i<=20;i++)for(let b=1;b<=24;b++){
    const x=r(i,21);ck("scalar_time_price",r(b).mul(o.sub(x)).div(o.add(r(b-1).mul(o.sub(x)))).le(o.sub(x.pow(b))));
    if(b>=2)ck("scalar_time_price",x.pow(b).div(o.sub(x.pow(b))).le(r(2,b).mul(x.pow(2)).div(o.sub(x.pow(2)))));
  }
  // A positive product of two binary Markov chains. Exact additive
  // complete scores (with a weight reading only the other coordinate).
  // This tests all one-path identities, not continuous Wilson sampling.
  const states=[[-1,-1],[-1,1],[1,-1],[1,1]],n=4;
  for(const [l0,l1] of [[r(1,2),r(2,3)],[r(4,5),r(1,3)],[r(9,10),r(1,2)],[r(2,5),r(7,8)]]){
    const L=[l0,l1],P=states.map(x=>states.map(y=>L.reduce((p,l,i)=>p.mul(o.add(l.mul(r(x[i]*y[i]))).div(r(2))),o)));
    const W=states.map(x=>[r(x[0]).add(r(x[0]*x[1],3)),r(x[1]).sub(r(x[0]*x[1],4))]);
    const score=(x,a,y)=>L.map((l,i)=>r(2+x[1-i],2).mul(o.add(l.pow(2)).mul(r(x[i])).sub(l.mul(r(a[i]+y[i]))).div(o.sub(l.pow(2)))));
    const current=(x,a,y)=>L.map((l,i)=>r(2+x[1-i],2).mul(l.mul(r(y[i]-a[i])).div(o.sub(l.pow(2)))));
    const Y=mat(4,2),C=mat(2,2),Igram=mat(2,2),G=mat(2,2),crossArm=mat(2,2);
    for(let a=0;a<n;a++)for(let y=0;y<n;y++){
      const g=states.reduce((v,_,x)=>v.map((s,k)=>s.add(P[a][x].mul(P[x][y]).mul(score(states[x],states[a],states[y])[k]))),zeros(2));
      for(const v of g)ck("full_score_centering",v.eq(z));
    }
    for(let x=0;x<n;x++)for(let a=0;a<n;a++)for(let y=0;y<n;y++){
      const w=P[x][a].mul(P[x][y]),p=w.div(r(n)),S=score(states[x],states[a],states[y]),j=current(states[x],states[a],states[y]),sm=S.map((v,k)=>v.add(j[k])),sp=S.map((v,k)=>v.sub(j[k]));
      for(let k=0;k<2;k++)Y[x][k]=Y[x][k].add(w.mul(S[k]));
      for(let i=0;i<2;i++)for(let k=0;k<2;k++){
        C[i][k]=C[i][k].add(p.mul(S[i]).mul(S[k]));Igram[i][k]=Igram[i][k].add(p.mul(j[i]).mul(j[k]));crossArm[i][k]=crossArm[i][k].add(p.mul(sm[i]).mul(sp[k]));
      }
      for(let i=0;i<2;i++){const aa=score(states[x],states[a],states[0]),ja=current(states[x],states[a],states[0]);ck("old_label_weight",sm[i].eq(aa[i].add(ja[i])))}
    }
    for(let i=0;i<2;i++)for(let k=0;k<2;k++)G[i][k]=sum(Y.map(row=>row[i].mul(row[k]))).div(r(n));
    ck("one_path_cost",eqm(G,ms(C,Igram)));ck("one_path_cost",eqm(G,crossArm));
    for(const N of [1,2,4]){
      const VN=mm(mp(P,N),W),V1=mm(mp(P,N-1),W),GN=sc(mm(tr(VN),VN),r(1,n)),H=sc(mm(tr(Y),VN),r(1,n));
      const Rr=[[r(ri(-4,4),3),r(ri(-4,4),3)],[r(ri(-4,4),3),r(ri(-4,4),3)]];
      let Hraw=mat(2,2),Graw=mat(2,2),zeroWrong=mat(2,2),lossRaw=mat(2,2),armCross=mat(2,2);
      for(let x=0;x<n;x++)for(let a=0;a<n;a++)for(let y=0;y<n;y++){
        const p=P[x][a].mul(P[x][y]).div(r(n)),S=score(states[x],states[a],states[y]),j=current(states[x],states[a],states[y]),sm=S.map((v,k)=>v.add(j[k])),sp=S.map((v,k)=>v.sub(j[k])),wm=V1[a],wp=V1[y],diff=wp.map((v,k)=>v.sub(wm[k]).div(r(2)));
        const rm=wm.map((v,k)=>v.sub(dot(sm,tr(Rr)[k]))),rp=wp.map((v,k)=>v.sub(dot(sp,tr(Rr)[k])));
        Hraw=ma(Hraw,sc(outer(j,diff),p));Graw=ma(Graw,sc(outer(wm,wp),p));zeroWrong=ma(zeroWrong,sc(outer(S,wp),p));lossRaw=ma(lossRaw,sc(outer(rm,rp),p));armCross=ma(armCross,sc(outer(sm,wp),p));
      }
      ck("one_path_response",eqm(Hraw,H));ck("one_path_response",eqm(armCross,H));ck("one_path_response",eqm(zeroWrong,mat(2,2)));ck("one_path_cost",eqm(Graw,GN));
      const centralResidual=ms(VN,mm(Y,Rr)),expectLoss=sc(mm(tr(centralResidual),centralResidual),r(1,n));
      ck("one_path_training",eqm(sy(lossRaw),expectLoss));
      for(const b of [2,3,5,10]){
        const Mb=ms(C,sc(Igram,r(b-1,b))),physical=sc(mm(tr(VN),mm(ms(eye(n),mp(P,b)),VN)),r(1,n)),RR=mm(tr(Rr),mm(Mb,Rr)),response=ma(mm(tr(H),Rr),mm(tr(Rr),H)),lower=ms(response,RR),loss=ma(sy(lossRaw),sc(mm(tr(Rr),mm(Igram,Rr)),r(1,b)));
        ck("one_path_training",eqm(lower,ms(GN,loss)));ck("frozen_certificate",psd(ms(physical,lower)));ck("frozen_certificate",psd(ms(physical,mm(tr(H),mm(inv(Mb),H)))));
      }
      // Actual bridge conditional variance from both endpoints
      let wall=GN;
      for(let a=0;a<n;a++)for(let y=0;y<n;y++){
        const q=sum(states.map((_,x)=>P[a][x].mul(P[x][y]))),u=[0,1].map(k=>sum(states.map((_,x)=>P[a][x].mul(P[x][y]).mul(VN[x][k]))).div(q));
        wall=ms(wall,sc(outer(u,u),q.div(r(n))));
      }
      const Bwall=mm(ms(eye(n),mp(P,2)),inv(ma(eye(n),mp(P,2)))),upper=sc(mm(tr(VN),mm(Bwall,VN)),r(1,n));
      ck("bridge_projection",psd(ms(upper,wall)));ck("bridge_projection",psd(ms(wall,mm(tr(H),mm(inv(C),H)))));
    }
  }
  // Finite periodic two-state path, positive transfer, same raw additive
  // score. Conditional arms are not independent because of the outer arc.
  const l=r(1,2),Pxy=(x,y)=>o.add(l.mul(r(x*y))).div(r(2)),periodic=[];
  for(const T of [5,6,8,10]){
    let Z=z,Cr=z,Jr=z,Hr=z,Gc=z,rawY2=z,rows=[];
    for(let k=0;k<1<<T;k++){
      const x=Array.from({length:T},(_,i)=>k&(1<<i)?1:-1),p=x.reduce((s,a,i)=>s.mul(Pxy(a,x[(i+1)%T])),o);Z=Z.add(p);rows.push({x,p});
    }
    const means=[z,z],masses=[z,z];
    for(const {x,p} of rows){
      const wt=p.div(Z),s=o.add(l.pow(2)).mul(r(x[0])).sub(l.mul(r(x[1]+x[T-1]))).div(o.sub(l.pow(2))),j=l.mul(r(x[1]-x[T-1])).div(o.sub(l.pow(2))),idx=x[0]>0?1:0;
      Cr=Cr.add(wt.mul(s.pow(2)));Jr=Jr.add(wt.mul(j.pow(2)));Hr=Hr.add(wt.mul(j).mul(r(x[2]-x[T-2],2)));Gc=Gc.add(wt.mul(r(x[2]*x[T-2])));means[idx]=means[idx].add(wt.mul(s));masses[idx]=masses[idx].add(wt);
    }
    rawY2=sum(means.map((v,i)=>v.pow(2).div(masses[i])));
    ck("thermal_obstruction",!Cr.sub(Jr).eq(rawY2));ck("thermal_obstruction",!Hr.eq(l.pow(2)));ck("thermal_obstruction",!Gc.eq(l.pow(4)));
    periodic.push({period:T,raw_cost_difference:Cr.sub(Jr).num(),actual_central_score_norm:rawY2.num(),raw_response:Hr.num(),vacuum_response:0.25,raw_G2:Gc.num(),vacuum_G2:0.0625});
  }
  return {status:"PASS",counts:c,total:Object.values(c).reduce((a,b)=>a+b,0),periodic_controls:periodic,scope:"Exact rational finite operator, positive reversible binary path, and periodic trace countercontrols. No continuous Wilson proof audit, Wilson production chain, late-state measurement or Lean."};
}
const result=suite(); if(result.total!==3699) throw Error('count mismatch'); console.log(JSON.stringify(result,null,2));
