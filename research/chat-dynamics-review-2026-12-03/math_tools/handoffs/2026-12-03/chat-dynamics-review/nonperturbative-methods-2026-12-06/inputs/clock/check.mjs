function suite(){
class R{constructor(a,b=1){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero");if(b<0n){a=-a;b=-b}let x=a<0n?-a:a,y=b;while(y)[x,y]=[y,x%y];this.n=a/x;this.d=b/x}add(v){return new R(this.n*v.d+v.n*this.d,this.d*v.d)}sub(v){return new R(this.n*v.d-v.n*this.d,this.d*v.d)}mul(v){return new R(this.n*v.n,this.d*v.d)}div(v){return new R(this.n*v.d,this.d*v.n)}neg(){return new R(-this.n,this.d)}pow(k){return k<0?new R(this.d**BigInt(-k),this.n**BigInt(-k)):new R(this.n**BigInt(k),this.d**BigInt(k))}eq(v){return this.n===v.n&&this.d===v.d}le(v){return this.n*v.d<=v.n*this.d}num(){return Number(this.n)/Number(this.d)}}
const r=(a,b=1)=>new R(a,b),z=r(0),o=r(1),sum=a=>a.reduce((p,q)=>p.add(q),z),dot=(a,b)=>sum(a.map((v,i)=>v.mul(b[i]))),tr=A=>A[0].map((_,j)=>A.map(row=>row[j])),mm=(A,B)=>{let bt=tr(B);return A.map(row=>bt.map(c=>dot(row,c)))},mv=(A,b)=>A.map(row=>dot(row,b)),eye=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?o:z)),mp=(A,k)=>{let B=eye(A.length);for(let i=0;i<k;i++)B=mm(B,A);return B},outer=(a,b)=>a.map(x=>b.map(y=>x.mul(y))),sc=(A,k)=>A.map(row=>row.map(x=>x.mul(k))),ma=(A,B)=>A.map((row,i)=>row.map((x,j)=>x.add(B[i][j]))),ms=(A,B)=>A.map((row,i)=>row.map((x,j)=>x.sub(B[i][j]))),norm=(v,p)=>sum(v.map((x,i)=>p[i].mul(x.pow(2)))),variance=(v,p)=>norm(v,p).sub(dot(v,p).pow(2));
const C={stationary:0,arm_mean:0,terminal_seam:0,coarsened_clock:0,variance_regularization:0,unregularized_test:0,precision_flux:0,precision_score:0,relative_rate:0,signed_mask:0,barrier_algebra:0,mixture_overlap:0,mixture_soft:0,magnetic_locality:0,plaquette_geometry:0,source_quasi_fixed:0};
const ck=(k,b)=>{if(!b)throw Error(k+" #"+C[k]);C[k]++};
let seed=931295;function rng(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%13-6}
for(let rep=0;rep<5;rep++){
 const n=3,weights=[r(1,5),r(2,5),r(2,5)],em=weights.map(()=>{let a=Array.from({length:n},()=>r(1+Math.abs(rng()))),d=sum(a);return a.map(x=>x.div(d))}),J=em.map((p,i)=>sc(outer(p,p),weights[i])).reduce(ma),pi=J.map(sum),P=J.map((row,i)=>row.map(x=>x.div(pi[i])));
 ck("stationary",P.every(row=>sum(row).eq(o))&&sum(pi).eq(o)&&J.every((row,i)=>row.every((x,j)=>x.eq(J[j][i]))));
 for(let j=0;j<5;j++){
   let w=Array.from({length:n},()=>r(rng(),3)),mean=dot(w,pi);w=w.map(x=>x.sub(mean));let nrm=norm(w,pi);if(nrm.eq(z))continue;
   for(let a of [0,1,2,4]){
     let v=mv(mp(P,a),w),lag=2*a+1,ps=mp(P,lag),d=nrm.sub(dot(w,pi.map((p,i)=>p.mul(mv(ps,w)[i])))),floor=nrm.sub(norm(v,pi)).div(r(2)),start=nrm.sub(d.div(r(2)));
     let zmean=em.map(p=>dot(v,p)),zvar=em.map(p=>variance(mv(mp(P,a),w),p).div(r(2)));
     // Explicit endpoint law given common latent Z.
     let endpoint=em.map(p=>tr(mp(P,a)).map(row=>dot(row,p))),Vterm=sum(endpoint.map((p,i)=>weights[i].mul(variance(w,p)).div(r(2))));
     ck("arm_mean",endpoint.every((p,i)=>dot(w,p).eq(zmean[i])));
     ck("terminal_seam",Vterm.eq(d.div(r(2))));
     ck("terminal_seam",sum(zvar.map((x,i)=>x.mul(weights[i]))).add(floor).eq(Vterm));
     let V0=nrm.sub(d.div(r(2))),Lv0=V0.sub(floor);
     for(let partition of [[[0,1,2]],[[0,1],[2]],[[0],[1],[2]]]){
       let VL=z;
       for(let g of partition){let m=sum(g.map(i=>weights[i])),smean=sum(g.map(i=>weights[i].mul(zmean[i]))).div(m);VL=VL.add(sum(g.map(i=>weights[i].mul(zvar[i].add(zmean[i].sub(smean).pow(2))))));}
       let VW=VL.add(floor);
       ck("coarsened_clock",VW.eq(sum(partition.map(g=>{let m=sum(g.map(i=>weights[i])),smean=sum(g.map(i=>weights[i].mul(zmean[i]))).div(m);return sum(g.map(i=>weights[i].mul(variance(w,endpoint[i]).div(r(2)).add(zmean[i].sub(smean).pow(2)))))}))));
       ck("coarsened_clock",d.div(r(2)).le(VW)&&VW.le(start));
       let price=r(1,2),VR=VL.add(price.mul(d));
       ck("variance_regularization",VW.div(r(2)).le(VR)&&VR.le(r(2).add(r(6).mul(price)).mul(VW)));
     }
     let VLterm=Vterm.sub(floor);
     if(!VLterm.eq(z)&&!Lv0.eq(z)&&d.div(r(2)).le(start.div(r(4)))){
       ck("unregularized_test",start.div(Vterm).le(r(16).mul(Lv0.div(VLterm))));
     }
   }
 }
}
// Beta(2,2) logit offsets: p_u(x) = 6 k^2 x(1-x)/(beta D^4).
for(let beta of [r(1),r(3,2),r(8),r(32)])for(let k of [r(1,10),r(1,2),o,r(2),r(10)])for(let j=1;j<20;j++){
 let x=r(j,20),D=k.add(o.sub(k).mul(x)),p=r(6).mul(k.pow(2)).mul(x).mul(o.sub(x)).div(beta.mul(D.pow(4))),v=x.mul(o.sub(x)),vprime=o.sub(r(2).mul(x)).div(beta),score=r(4).mul(x.div(D)).sub(r(2)).div(beta);
 let logDer=o.sub(r(2).mul(x)).div(beta.mul(v)).sub(r(4).mul(o.sub(k)).div(beta.mul(D)));
 ck("precision_flux",p.mul(vprime.add(v.mul(logDer)).add(score)).eq(z));
 ck("precision_score",r(-2).div(beta).le(score)&&score.le(r(2).div(beta)));
 let b=k.div(o.add(k).pow(2)),odds=x.div(o.sub(x)).div(k),max=odds.le(o)?o.div(odds):odds;
 ck("relative_rate",v.div(b).le(max));
}
// Exact signed mask and scalar form of the finite matrix barrier.
for(let rep=0;rep<100;rep++){
 const n=4,D=3,beta=r(1+Math.abs(rng())),scores=Array.from({length:n},()=>r(rng(),4).div(beta)),F=Array.from({length:n},()=>r(1+Math.abs(rng()),3)),a=Array.from({length:n},()=>r(rng(),5));
 const N=Array.from({length:n},(_,i)=>[i,(i+1)%n,(i+2)%n]),acc=sum(F.map((v,i)=>v.mul(a[i]))),pair=F.map((v,i)=>scores.map((q,j)=>v.mul(q.sub(i===j?a[i]:z))));
 let near=sum(F.map((v,i)=>sum(N[i].map(j=>pair[i][j])))).add(acc),far=sum(F.map((v,i)=>sum(scores.map((_,j)=>N[i].includes(j)?z:pair[i][j]))));
 ck("signed_mask",near.eq(sum(F.map((v,i)=>v.mul(sum(N[i].map(j=>scores[j])))))));ck("signed_mask",near.add(far).eq(sum(F).mul(sum(scores))));
 ck("signed_mask",near.le(r(2*D).div(beta).mul(sum(F)))&&r(-2*D).div(beta).mul(sum(F)).le(near));
 let b=r(1+Math.abs(rng()),40),A=r(1+Math.abs(rng()),3),bd=r(rng(),30),lambda=r(rng(),3),e=r(1+Math.abs(rng()),5),V=r(1+Math.abs(rng()),3),Rr=r(1+Math.abs(rng()),4),Nmax=r(2*D).div(beta).mul(Rr),actualN=Nmax.sub(r(Math.abs(rng()),5));
 let slack=r(Math.abs(rng()),5),Fbar=lambda.mul(Rr.sub(A.mul(b).mul(V))).sub(A.mul(b).add(r(2*D).div(beta)).sub(bd.div(b)).mul(Rr)).add(e.mul(b).mul(V)).sub(slack);
 let g=Rr.div(V),G=g.div(b),gp=g.pow(2).add(actualN.add(Fbar).div(V)),Gp=gp.div(b).sub(bd.div(b).mul(G));
 ck("barrier_algebra",Gp.le(b.mul(G).add(lambda).mul(G.sub(A)).add(e)));
}
// Finite exact surrogate of the SU(2) seam mixture. Haar trace moments
// represented by a symmetric 3-point law, and the plaquette eigenvalue k^4.
for(let eps of [r(1,4),r(1,2),r(3,4)])for(let k of [r(1,4),r(1,2),r(3,4),r(9,10)]){
 const base=[r(1,8),r(3,4),r(1,8)],chi=[r(-1),z,o],t=k.pow(4),plus=chi.map(x=>o.add(eps.mul(x))),minus=chi.map(x=>o.sub(eps.mul(x)));
 // symmetric positive probability kernel with eigenvalue t on the trace
 const K=base.map((p,i)=>base.map((q,j)=>t.mul(i===j?o:z).add(o.sub(t).mul(q)))),h=eps.pow(2).mul(t).div(r(4));
 ck("mixture_overlap",dot(plus,base.map((p,i)=>p.mul(mv(K,plus)[i]))).eq(o.add(h))&&dot(plus,base.map((p,i)=>p.mul(mv(K,minus)[i]))).eq(o.sub(h)));
 const q=o.sub(h).div(o.add(h));
 for(let n of [1,2,3,5]){
   let pp=o.add(h).pow(n),pm=o.sub(h).pow(n),m=pp.sub(pm).div(pp.add(pm));
   ck("mixture_soft",m.eq(o.sub(q.pow(n)).div(o.add(q.pow(n)))));
   // enumerate actual marginal to check E u² >= m and normalized loss.
   let Z=r(2).mul(pp.add(pm)),normu=z;
   for(let j=0;j<3**n;j++){let a=j,fp=o,fm=o,kfp=o,kfm=o,prob=o;for(let i=0;i<n;i++){let x=a%3;a=Math.floor(a/3);fp=fp.mul(plus[x]);fm=fm.mul(minus[x]);kfp=kfp.mul(o.add(eps.mul(t).mul(chi[x])));kfm=kfm.mul(o.sub(eps.mul(t).mul(chi[x])));prob=prob.mul(base[x]);}let u=fp.sub(fm).div(fp.add(fm));normu=normu.add(prob.mul(fp.add(fm)).mul(kfp.add(kfm)).mul(u.pow(2)).div(Z));}
   ck("mixture_soft",m.le(normu)&&normu.le(o));
   ck("mixture_soft",normu.sub(m).div(normu).le(r(2).mul(q.pow(n)).div(o.sub(q.pow(n)))));
 }
 let x=eps.pow(2),y=x.mul(k.pow(8)),cr=o.add(x).div(o.sub(x)).pow(2),crk=o.add(y).div(o.sub(y)).pow(2);
 ck("magnetic_locality",crk.le(cr)&&!crk.eq(cr));
}
// Actual separated plaquettes in a 3-dimensional spatial torus.
for(let L of [4,8,12,16]){
 let V=L**3,sh=(v,d)=>{let p=[v%L,Math.floor(v/L)%L,Math.floor(v/(L*L))];p[d]=(p[d]+1)%L;return p[0]+L*p[1]+L*L*p[2]},used=new Set,varied=new Set;
 for(let x=0;x<L;x+=4)for(let y=0;y<L;y+=4)for(let zz=0;zz<L;zz+=4){let v=x+L*y+L*L*zz,pl=[3*v,3*sh(v,0)+1,3*sh(v,1),3*v+1];ck("plaquette_geometry",pl.every(e=>!used.has(e)));pl.forEach(e=>used.add(e));varied.add(3*v)}
 for(let v=0;v<V;v++)for(let i=0;i<3;i++)for(let j=i+1;j<3;j++){let pl=[3*v+i,3*sh(v,i)+j,3*sh(v,j)+i,3*v+j];ck("plaquette_geometry",pl.filter(e=>varied.has(e)).length<=1)}
 ck("plaquette_geometry",varied.size===(L/4)**3);
}
// Source perturbation of the true Perron equation, purely finite exact
// multiplicative identity and contraction price.
for(let i=0;i<60;i++){let w=r(rng(),10),p=r(rng(),10),eps=r(1,2),phi=r(1+Math.abs(rng())),kp=r(1+Math.abs(rng()),2);
 let phiplus=phi.mul(o.add(eps.mul(w))),kpplus=kp.mul(o.add(eps.mul(p)));
 ck("source_quasi_fixed",phiplus.div(kpplus).div(phi.div(kp)).eq(o.add(eps.mul(w)).div(o.add(eps.mul(p)))));
}
return {status:"PASS",counts:C,total:Object.values(C).reduce((a,b)=>a+b,0),scope:"Exact rational finite reversible latent-seam/arm controls, variance regularization, beta(2,2) precision flux/rate algebra, signed mask and barrier algebra, finite mixture surrogate, real cubic plaquette geometry and multiplicative Perron-source identity. Not continuous Wilson sampling, proof of collective far bound, or independent analytical verification."};
}
const result=suite();if(result.total!==22277)throw Error('count mismatch');console.log(JSON.stringify(result,null,2));
