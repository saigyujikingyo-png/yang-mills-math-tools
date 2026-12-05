function suite(){
 class R{constructor(a,b=1){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero denominator");if(b<0n){a=-a;b=-b}let u=a<0n?-a:a,v=b;while(v)[u,v]=[v,u%v];this.n=a/u;this.d=b/u}add(v){return new R(this.n*v.d+v.n*this.d,this.d*v.d)}sub(v){return new R(this.n*v.d-v.n*this.d,this.d*v.d)}mul(v){return new R(this.n*v.n,this.d*v.d)}div(v){return new R(this.n*v.d,this.d*v.n)}neg(){return new R(-this.n,this.d)}pow(k){if(k<0)return new R(this.d**BigInt(-k),this.n**BigInt(-k));return new R(this.n**BigInt(k),this.d**BigInt(k))}eq(v){return this.n===v.n&&this.d===v.d}le(v){return this.n*v.d<=v.n*this.d}num(){return Number(this.n)/Number(this.d)}}
 const r=(a,b=1)=>new R(a,b),z=r(0),o=r(1),sum=a=>a.reduce((u,v)=>u.add(v),z),dot=(a,b)=>sum(a.map((v,i)=>v.mul(b[i]))),sq=a=>dot(a,a),add=(a,b)=>a.map((x,i)=>x.add(b[i])),sub=(a,b)=>a.map((x,i)=>x.sub(b[i])),sv=(a,c)=>a.map(v=>v.mul(c)),tr=A=>A[0].map((_,j)=>A.map(row=>row[j])),mm=(A,B)=>{let bt=tr(B);return A.map(row=>bt.map(c=>dot(row,c)))},mv=(A,b)=>A.map(row=>dot(row,b)),eye=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?o:z)),outer=(a,b)=>a.map(x=>b.map(y=>x.mul(y))),ma=(A,B)=>A.map((row,i)=>row.map((x,j)=>x.add(B[i][j]))),ms=(A,B)=>A.map((row,i)=>row.map((x,j)=>x.sub(B[i][j]))),sc=(A,c)=>A.map(row=>row.map(x=>x.mul(c))),eqm=(A,B)=>A.every((row,i)=>row.every((x,j)=>x.eq(B[i][j]))),mp=(A,k)=>{let M=eye(A.length);for(let i=0;i<k;i++)M=mm(M,A);return M};
 function psd(A){if(!eqm(A,tr(A)))return false;let B=A.map(row=>row.slice());for(let k=0;k<B.length;k++){if(!z.le(B[k][k]))return false;if(B[k][k].eq(z)){if(B[k].slice(k).some(v=>!v.eq(z)))return false;continue}for(let i=k+1;i<B.length;i++)for(let j=k+1;j<B.length;j++)B[i][j]=B[i][j].sub(B[i][k].mul(B[k][j]).div(B[k][k]))}return true}
 function inv(A){let B=A.map((row,i)=>[...row,...eye(A.length)[i]]),n=A.length;for(let k=0;k<n;k++){let j=k;while(j<n&&B[j][k].eq(z))j++;if(j===n)throw Error("singular");[B[k],B[j]]=[B[j],B[k]];let d=B[k][k];B[k]=B[k].map(x=>x.div(d));for(let i=0;i<n;i++)if(i!==k){let c=B[i][k];B[i]=B[i].map((v,j)=>v.sub(c.mul(B[k][j])))}}return B.map(row=>row.slice(n))}
 const C={chart_hessian:0,chart_pair_bound:0,haar_curvature:0,strong_field_constants:0,block_poincare:0,block_constants:0,message_invariance:0,lc_gaussian_controls:0,nonabelian_commutators:0,loop_telescope:0,layer_incidence:0,layer_action:0,curvature_gram:0,curvature_scale:0,source_good_label:0};
 const ck=(k,b)=>{if(!b)throw Error(k+" #"+C[k]);C[k]++};let seed=810983;function rng(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed}const ri=(a,b)=>a+(rng()>>>8)%(b-a+1);
 const unit=[o,z,z,z],cj=a=>[a[0],...a.slice(1).map(x=>x.neg())];
 function mul(a,b){let [w,x,y,k]=a,[v,i,j,l]=b;return [w.mul(v).sub(x.mul(i)).sub(y.mul(j)).sub(k.mul(l)),w.mul(i).add(x.mul(v)).add(y.mul(l)).sub(k.mul(j)),w.mul(j).sub(x.mul(l)).add(y.mul(v)).add(k.mul(i)),w.mul(l).add(x.mul(j)).sub(y.mul(i)).add(k.mul(v))]}
 function q(v){let d=o.add(sq(v));return [o.sub(sq(v)).div(d),...v.map(a=>r(2).mul(a).div(d))]}
 function Ad(Q){return tr(eye(3).map(v=>mul(mul(Q,[z,...v]),cj(Q)).slice(1)))}
 const qrand=()=>q(Array.from({length:3},()=>r(ri(-5,5),7)));
 const Lq=x=>ma(sc(eye(3),o.div(x[0])),sc(outer(x.slice(1),x.slice(1)),o.div(x[0].pow(3))));
 const Jq=x=>[sv(x.slice(1),o.neg().div(x[0])),...eye(3)];
 function hessian(X,Y,Rr){let A=sc(Lq(X),mv(Rr,Y)[0]),D=sc(Lq(Y),mv(tr(Rr),X)[0]),B=sc(mm(tr(Jq(X)),mm(Rr,Jq(Y))),r(-1));return [...A.map((row,i)=>[...row,...B[i]]),...D.map((row,i)=>[...tr(B)[i],...row])]}
 function refH(O){let B=sc(O,r(-1));return [...eye(3).map((row,i)=>[...row,...B[i]]),...eye(3).map((row,i)=>[...tr(B)[i],...row])]}
 const rr=r(1,16),delta=r(1,8),aa=delta.add(r(2).mul(rr)).pow(2).div(r(2)),bb=rr.pow(2).add(delta).div(o.sub(rr.pow(2)));
 for(let rep=0;rep<60;rep++){
   let X=q(Array.from({length:3},()=>r(ri(-3,3),200))),Y=q(Array.from({length:3},()=>r(ri(-3,3),200))),O=Ad(qrand()),RH=[[o,z,z,z],...O.map(row=>[z,...row])],p=q([r(ri(-3,3),64),z,z]),V=[[p[0],p[1].neg(),z,z],[p[1],p[0],z,z],[z,z,o,z],[z,z,z,o]],Rr=mm(V,RH);
   ck("chart_hessian",sq(X).eq(o)&&sq(Y).eq(o)&&sq(X.slice(1)).le(rr.pow(2))&&sq(Y.slice(1)).le(rr.pow(2)));
   ck("chart_hessian",sq(sub(mv(Rr,unit),unit)).le(delta.pow(2))&&eqm(mm(tr(Rr),Rr),eye(4)));
   const H=hessian(X,Y,Rr);
   ck("chart_pair_bound",psd(ma(ms(H,refH(O)),sc(eye(6),aa.add(bb)))));
   let h=o.sub(sq(X.slice(1))),Haar=sc(ma(sc(eye(3),o.div(h)),sc(outer(X.slice(1),X.slice(1)),r(2).div(h.pow(2)))),r(-1));
   ck("haar_curvature",psd(ma(Haar,sc(eye(3),r(17,16)))));
 }
 const HR=rr.pow(2).add(o).div(o.sub(rr.pow(2)).pow(2)),c0=o.sub(aa),k0=o.div(o.sub(rr.pow(2))),m0=r(1,2),l0=r(1,4);
 ck("strong_field_constants",HR.le(r(17,16)));
 ck("strong_field_constants",m0.le(o.sub(HR.div(r(4))).sub(r(4).mul(k0.sub(c0)))));
 ck("strong_field_constants",k0.pow(2).le(c0.sub(l0).mul(m0.add(c0).add(l0))));
 ck("strong_field_constants",k0.div(m0.add(c0).add(l0)).le(r(3,5)));
 for(let B=2;B<=12;B++){
   const L=Array.from({length:B},(_,i)=>Array.from({length:B},(_,j)=>i===j?r((i>0?1:0)+(i+1<B?1:0)):Math.abs(i-j)===1?r(-1):z)),mean=Array.from({length:B},()=>Array(B).fill(r(1,B)));
   ck("block_poincare",psd(ms(L,sc(ms(eye(B),mean),r(4,B*B)))));
   for(let rep=0;rep<8;rep++){let v=Array.from({length:B*B},()=>r(ri(-5,5))),avg=sum(v).div(r(B*B));v=v.map(x=>x.sub(avg));let e=z;for(let i=0;i<B;i++)for(let j=0;j<B;j++){let a=v[i*B+j];if(i+1<B)e=e.add(a.sub(v[(i+1)*B+j]).pow(2));if(j+1<B)e=e.add(a.sub(v[i*B+j+1]).pow(2))}ck("block_poincare",sq(v).mul(r(4,B*B)).le(e))}
 }
 const forecasts=[];
 for(let B=2;B<=128;B++){
   let rB=r(1,32*B),dB=r(1,64*B*B),a=dB.add(r(2).mul(rB)).pow(2).div(r(2)),b=rB.pow(2).add(dB).div(o.sub(rB.pow(2))),H=o.add(rB.pow(2)).div(o.sub(rB.pow(2)).pow(2)),m=r(2,B*B),c=o.sub(r(1,64*B*B)),k=o.add(r(1,512*B*B)),l=r(1,2*B);
   ck("block_constants",a.le(r(1,64*B*B))&&a.add(b).le(r(1,32*B*B))&&o.div(o.sub(rB.pow(2))).le(k));
   ck("block_constants",m.le(r(4,B*B).sub(r(4).mul(a.add(b))).sub(H.div(r(2*B*B)))));
   ck("message_invariance",l.le(c)&&k.pow(2).le(c.sub(l).mul(m.add(c).add(l))));
   let rho=k.div(m.add(c).add(l));ck("message_invariance",rho.le(o.div(o.add(l)))&&rho.pow(2*B).le(r(1,2)));
   if([2,4,8,16,32,64].includes(B))forecasts.push({B,beta_min:2*B*B,chart_radius:rB.num(),transport_error:dB.num(),conditional_lag:2*B,rho:rho.num()});
 }
 for(const B of [2,3,5,8]){
   let m=r(2,B*B),c=o.sub(r(1,64*B*B)),k=o.add(r(1,512*B*B)),l=r(1,2*B),rho=k.div(m.add(c).add(l));
   for(const n of [2,4,7]){
     let H=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?m.add(r(2).mul(c)):Math.abs(i-j)===1?k.neg():z));
     ck("lc_gaussian_controls",psd(H));let Cov=inv(H),L=c;
     for(let i=0;i<n-1;i++){
       let right=c;for(let j=n-1;j>i+1;j--)right=c.sub(k.pow(2).div(m.add(c).add(right)));
       let A=m.add(c).add(L),D=m.add(c).add(right),marg=inv([[A,k.neg()],[k.neg(),D]]);
       ck("lc_gaussian_controls",marg[0][0].eq(Cov[i][i])&&marg[0][1].eq(Cov[i][i+1])&&marg[1][1].eq(Cov[i+1][i+1]));
       ck("lc_gaussian_controls",k.pow(2).le(rho.pow(2).mul(A).mul(D)));
       L=c.sub(k.pow(2).div(m.add(c).add(L)));ck("message_invariance",l.le(L));
     }
     ck("lc_gaussian_controls",Cov[0][n-1].pow(2).le(rho.pow(2*(n-1)).mul(Cov[0][0]).mul(Cov[n-1][n-1])));
   }
 }
 const nonab=[];
 for(const t of [r(1,10),r(1,3),r(1,2),r(1),r(2,3)]){
   let U=q([t,z,z]),V=q([z,t,z]),cc=U[0],ss=U[1],hp=mul(mul(mul(U,V),cj(U)),cj(V)),hm=mul(mul(mul(cj(U),cj(V)),U),V),A=hp.slice(1),B=hm.slice(1),I=eye(3),L=ma(mm(tr(ms(I,Ad(hp))),ms(I,Ad(hp))),mm(tr(ms(I,Ad(hm))),ms(I,Ad(hm))));
   ck("nonabelian_commutators",hp[0].eq(o.sub(r(2).mul(ss.pow(4))))&&hm[0].eq(hp[0]));
   ck("nonabelian_commutators",A.every((x,i)=>x.eq([r(2).mul(cc).mul(ss.pow(3)),r(-2).mul(cc).mul(ss.pow(3)),r(2).mul(cc.pow(2)).mul(ss.pow(2))][i])));
   ck("nonabelian_commutators",B[0].eq(A[0].neg())&&B[1].eq(A[1].neg())&&B[2].eq(A[2]));
   let a=r(4).mul(cc.pow(2)).mul(ss.pow(6)),b=r(2).mul(cc.pow(4)).mul(ss.pow(4)),lam=a.le(b)?a:b;
   ck("curvature_gram",psd(ms(L,sc(I,r(16).mul(lam)))));
   ck("curvature_gram",psd(L));nonab.push({parameter:t.num(),plaquette_defect:o.sub(hp[0]).num(),covariant_floor:lam.num()});
 }
 let U=[r(3,5),r(4,5),z,z],V=[r(3,5),z,r(4,5),z],O1=Ad(U),O2=Ad(V);
 for(const L of [4,6]){
   const idx=(x,y)=>((y+L)%L)*L+(x+L)%L,shift=(i,d)=>idx(i%L+(d===1?1:d===-1?-1:0),Math.floor(i/L)+(d===2?1:d===-2?-1:0));
   const trans=d=>d===1?O1:d===2?O2:d===-1?tr(O1):tr(O2),edge=(i,d)=>d>0?2*i+d-1:2*shift(i,d)+(-d)-1;
   let counts=Array(2*L*L).fill(0),xis=Array.from({length:L*L},()=>Array.from({length:3},()=>r(ri(-3,3),3))),E=z,total=z;
   for(let i=0;i<L*L;i++)for(const d of [1,2])E=E.add(sq(sub(xis[i],mv(trans(d),xis[shift(i,d)]))));
   for(let v=0;v<L*L;v++)for(const path of [[1,2,-1,-2],[-1,-2,1,2]]){
     let cur=v,P=eye(3),s=Array(3).fill(z),local=z;for(let d of path){let next=shift(cur,d),Rr=trans(d),diff=sub(xis[cur],mv(Rr,xis[next]));s=add(s,mv(P,diff));local=local.add(sq(diff));counts[edge(cur,d)]++;P=mm(P,Rr);cur=next;}
     ck("loop_telescope",cur===v&&s.every((x,i)=>x.eq(sub(xis[v],mv(P,xis[v]))[i])));
     ck("loop_telescope",sq(s).le(r(4).mul(local)));total=total.add(sq(s));
   }
   ck("layer_incidence",counts.every(x=>x===4));ck("curvature_gram",total.le(r(16).mul(E))&&r(1,10).mul(sum(xis.map(sq))).le(E));
   for(let rep=0;rep<12;rep++){let x=qrand(),y=qrand();for(let A of [U,V]){let pl=mul(mul(mul(A,y),cj(A)),cj(x));ck("layer_action",pl[0].eq(dot(x,mul(mul(A,y),cj(A)))))}}
 }
 const rc=r(1,64),a=r(2).mul(rc.pow(2)),b=rc.pow(2).div(o.sub(rc.pow(2))),m=r(1,16),c=o.sub(a),k=o.div(o.sub(rc.pow(2))),l=r(1,8);
 ck("curvature_scale",m.le(r(1,10).sub(r(4).mul(a.add(b))).sub(r(2,64))));
 ck("curvature_scale",k.pow(2).le(c.sub(l).mul(m.add(c).add(l)))&&k.div(m.add(c).add(l)).le(r(6,7)));
 ck("curvature_scale",r(6,7).pow(5).le(r(1,2)));
 // Conditional good-label energy with the original stationary weights.
 const P=[[r(3,4),r(1,4)],[r(1,4),r(3,4)]],p=[r(1,2),r(1,2)],Dphys=sc(ms(eye(2),mp(P,2)),r(1,2));
 let G=sc(eye(2),z),Bad=sc(eye(2),z);
 for(let y=0;y<2;y++){
   let rx=Array.from({length:2},(_,x)=>p[x].mul(P[x][y]));
   if(y===0)G=ma(G,sc(outer(rx,rx),o.div(p[y])));else Bad=ma(Bad,rx.map((v,i)=>rx.map((_,j)=>i===j?v:z)));
 }
 ck("source_good_label",psd(ms(ma(Dphys,Bad),ms(sc(eye(2),r(1,2)),G))));
 return {status:"PASS",counts:C,total:Object.values(C).reduce((a,b)=>a+b,0),block_examples:forecasts,nonabelian_examples:nonab,scope:"Exact rational chart differential checks, Haar curvature, block Laplacian and Riccati constants, finite scalar Gaussian marginal covariance, genuine Wilson plaquette/adjoint holonomy algebra, loop incidence and finite good-label energy. Not a uniform original vacuum good-label bound, mass-gap proof, independent continuous audit or new Wilson production."};
}
const result=suite();if(result.total!==1284)throw Error('count mismatch');console.log(JSON.stringify(result,null,2));
