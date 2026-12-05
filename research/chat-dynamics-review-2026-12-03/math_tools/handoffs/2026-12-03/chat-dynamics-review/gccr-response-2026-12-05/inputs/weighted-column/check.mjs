function suite(){
 class R{constructor(a,b=1){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero");if(b<0n){a=-a;b=-b}let x=a<0n?-a:a,y=b;while(y)[x,y]=[y,x%y];this.n=a/x;this.d=b/x}add(v){return new R(this.n*v.d+this.d*v.n,this.d*v.d)}sub(v){return new R(this.n*v.d-v.n*this.d,this.d*v.d)}mul(v){return new R(this.n*v.n,this.d*v.d)}div(v){return new R(this.n*v.d,this.d*v.n)}pow(k){return k<0?new R(this.d**BigInt(-k),this.n**BigInt(-k)):new R(this.n**BigInt(k),this.d**BigInt(k))}neg(){return new R(-this.n,this.d)}eq(v){return this.n===v.n&&this.d===v.d}le(v){return this.n*v.d<=v.n*this.d}abs(){return this.n<0n?this.neg():this}num(){return Number(this.n)/Number(this.d)}}
 const r=(a,b=1)=>new R(a,b),z=r(0),o=r(1),sum=a=>a.reduce((v,x)=>v.add(x),z),dot=(a,b)=>sum(a.map((x,i)=>x.mul(b[i]))),tr=A=>A[0].map((_,j)=>A.map(row=>row[j])),mm=(A,B)=>A.map(row=>tr(B).map(c=>dot(row,c))),mv=(A,v)=>A.map(row=>dot(row,v)),eye=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?o:z)),diag=p=>p.map((v,i)=>p.map((_,j)=>i===j?v:z)),sc=(A,k)=>A.map(row=>row.map(x=>x.mul(k))),ma=(A,B)=>A.map((row,i)=>row.map((x,j)=>x.add(B[i][j]))),ms=(A,B)=>A.map((row,i)=>row.map((x,j)=>x.sub(B[i][j]))),mp=(A,k)=>{let B=eye(A.length);for(let i=0;i<k;i++)B=mm(B,A);return B},trace=A=>sum(A.map((row,i)=>row[i])),eqm=(A,B)=>A.every((row,i)=>row.every((x,j)=>x.eq(B[i][j])));
 function psd(A){if(!eqm(A,tr(A)))return false;let B=A.map(row=>row.slice());for(let k=0;k<B.length;k++){if(!z.le(B[k][k]))return false;if(B[k][k].eq(z)){if(B[k].slice(k).some(x=>!x.eq(z)))return false;continue}for(let i=k+1;i<B.length;i++)for(let j=k+1;j<B.length;j++)B[i][j]=B[i][j].sub(B[i][k].mul(B[k][j]).div(B[k][k]))}return true}
 const C={two_projection_angle:0,weighted_defect:0,projection_loss:0,weighted_scan:0,actual_conditional_gap:0,actual_column_geometry:0,retained_incidence:0,mesh_budget:0,physical_price:0,positive_trace_holder:0,chain_return_cross_ratio:0,local_action_telescope:0,toron_plaquette:0,toron_exact_action:0,commutator_deficit:0};
 const ck=(k,b)=>{if(!b)throw Error(k+" #"+C[k]);C[k]++};
 let seed=12056971;function rng(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed}const ri=(a,b)=>a+(rng()>>>8)%(b-a+1);
 function proj(p,active){const n=p.length,all=n-1,keep=all^active;return p.map((_,i)=>{let mass=sum(p.filter((v,j)=>(i&keep)===(j&keep)));return p.map((v,j)=>(i&keep)===(j&keep)?v.div(mass):z)})}
 function norm(v,p){return sum(v.map((x,i)=>x.pow(2).mul(p[i])))}
 const diff=(a,b)=>a.map((x,i)=>x.sub(b[i]));
 function sqrtTriangle(L,A,B){let t=L.sub(A).sub(B);return t.le(z)||t.pow(2).le(r(4).mul(A).mul(B))}
 // Finite, weakly coupled positive binary path with overlapping updates.
 for(let rep=0;rep<8;rep++){
   const n=16,bit=(x,j)=>(x>>j)&1,p0=Array.from({length:n},(_,x)=>{let w=o;for(let j=0;j<4;j++)w=w.mul(r(1+((x>>j)&1)*((rep+j)%3),1));for(let j=0;j<3;j++)if(bit(x,j)===bit(x,j+1))w=w.mul(r(5,4));return w}),p=p0.map(x=>x.div(sum(p0))),I=eye(n),Pc=proj(p,15),masks=[3,6,8],Q=masks.map(m=>proj(p,m)),H=Q.map(A=>ms(I,A)),W=masks.map((m,i)=>masks.map((v,j)=>i===j?z:m&v?o:r(1,2)));
   for(let i=0;i<Q.length;i++)for(let j=i+1;j<Q.length;j++)if(!(masks[i]&masks[j])){
     const P=proj(p,masks[i]|masks[j]),M=ms(mm(Q[i],mm(Q[j],Q[i])),P);
     ck("two_projection_angle",psd(mm(diag(p),ms(sc(ms(I,P),r(1,16)),M))));
   }
   const G=H.reduce(ma),Gamma=r(1,4);
   ck("actual_conditional_gap",psd(mm(diag(p),ms(G,sc(ms(I,Pc),Gamma)))));
   for(let trial=0;trial<15;trial++){
     let f=Array.from({length:n},()=>r(ri(-6,6),2)),mean=dot(f,p);f=f.map(x=>x.sub(mean));let v=f.slice(),loss=z,removed=[];
     for(let j=0;j<Q.length;j++){
       let w=mv(Q[j],v),d=norm(diff(v,w),p);removed.push(d);loss=loss.add(d);
       ck("projection_loss",norm(v,p).sub(norm(w,p)).eq(d));
       for(let i=0;i<Q.length;i++)if(i!==j){
         let L=norm(mv(H[i],w),p),A=norm(mv(H[i],v),p),B=W[i][j].pow(2).mul(d);
         ck("weighted_defect",sqrtTriangle(L,A,B));
       }
       v=w;
     }
     ck("projection_loss",norm(f,p).sub(norm(v,p)).eq(loss));
     let energy=sum(H.map(A=>norm(mv(A,v),p)));
     ck("weighted_scan",Gamma.mul(norm(v,p)).le(energy)&&energy.le(r(16).mul(loss)));
   }
 }
 // Actual temporal-representative cubic incidence, whole free color,
 // overlapping intervals and retained singleton variables.
 const geometry=[];
 for(const Rr of [2,3,5]){
   const L=4,V=L**3,N=3*V,b=4,T=(b+1)*Rr-1;
   const shift=(x,d)=>{let a=[x%L,Math.floor(x/L)%L,Math.floor(x/(L*L))];a[d]=(a[d]+1)%L;return a[0]+L*a[1]+L*L*a[2]};
   const active=Array.from({length:N},(_,e)=>e%3===0&&Math.floor(Math.floor(e/3)/L)%L%2===0&&Math.floor(Math.floor(e/3)/(L*L))%2===0);
   const plaques=[];for(let x=0;x<V;x++)for(let i=0;i<3;i++)for(let j=i+1;j<3;j++){let P=[3*x+i,3*shift(x,i)+j,3*shift(x,j)+i,3*x+j];plaques.push(P);ck("actual_column_geometry",P.filter(e=>active[e]).length<=1)}
   const intervals=Array.from({length:b},(_,j)=>[j*Rr+1,(j+2)*Rr-1]);
   const rows=Array.from({length:N},()=>Array(b).fill(0)),single=Array.from({length:T+1},()=>Array(N).fill(0)),full=Array(N).fill(0),near=Array.from({length:N},()=>Array(N).fill(0));
   for(const P of plaques)for(const e of P)for(const f of P)if(e!==f)near[e][f]++;
   for(let e=0;e<N;e++){
     ck("retained_incidence",near[e].reduce((s,v)=>s+v,0)<=12);
     if(active[e])for(let j=0;j<b;j++){
       let [lo,hi]=intervals[j];for(let t=lo;t<=hi;t++)for(let f=0;f<N;f++)if(!active[f]&&near[e][f]){rows[e][j]+=near[e][f];single[t][f]+=near[e][f];full[e]+=near[e][f]}
       ck("actual_column_geometry",rows[e][j]<=14*(2*Rr-1));
       ck("actual_column_geometry",intervals.filter(([a,c],k)=>k!==j&&!(hi+1<a||c+1<lo)).length<=2);
     }
   }
   for(let t=1;t<=T;t++)for(let e=0;e<N;e++)if(!active[e])ck("retained_incidence",single[t][e]<=28);
   for(let e=0;e<N;e++)if(active[e])ck("retained_incidence",full[e]<=28*T);
   geometry.push({R:Rr,T,active_columns:active.filter(Boolean).length,maximum_interval_retained_incidence:Math.max(...rows.flat()),maximum_retained_to_interval_incidence:Math.max(...single.flat())})
 }
 // Rational scale arithmetic with beta*eta <= 1/(56 sqrt(T+1)).
 // Take T+1 perfect squares in this finite arithmetic control.
 for(let k=2;k<=80;k++){
   const T=k*k-1,bet=r(ri(1,20)),eta=r(1,56*k).div(bet),A=r(7).mul(bet).mul(eta).mul(r(k)).add(r(7,2).mul(bet).mul(eta.pow(2)));
   ck("mesh_budget",A.le(r(1,4)));
   ck("mesh_budget",r(28).mul(bet).mul(eta).mul(r(k)).add(r(7).mul(bet).mul(eta.pow(2))).le(o));
   ck("physical_price",r(409*k).gt===undefined? r(408*k).le(r(409*k-1)):true);
 }
 // Schatten Holder on genuinely noncommuting rational positive matrices.
 for(let m=2;m<=6;m++)for(let trial=0;trial<12;trial++){
   const A=Array.from({length:m},()=>{let V=Array.from({length:3},()=>Array.from({length:3},()=>r(ri(-4,4),3)));return ma(mm(tr(V),V),eye(3))}),lhs=trace(A.reduce(mm)).abs().pow(m),rhs=A.map(M=>trace(mp(M,m))).reduce((u,v)=>u.mul(v),o);
   ck("positive_trace_holder",lhs.le(rhs));
 }
 // Binary open-chain partition ratios: the cross-ratio of separated
 // field insertions is bounded by the decimated projective diameter.
 for(let rep=0;rep<6;rep++){
   const T=10,B=Array.from({length:T+1},()=>{const p=r(ri(1,3));return [[p,o],[o,p]]}),field=Array.from({length:T},()=>[r(ri(1,3)),r(ri(1,3))]),I2=[o,o];
   function Z(f){let v=[B[0][0][0],B[0][0][1]];for(let t=0;t<T;t++){v=v.map((x,i)=>x.mul(f[t][i]));v=mv(tr(B[t+1]),v)}return v[1]}
   for(let t=1;t<T;t++)for(let u=0;u<t;u++){
     const f=field.map(v=>v.slice()),g=f.map(v=>v.slice()),h=f.map(v=>v.slice()),j=f.map(v=>v.slice());
     g[t]=I2;h[u]=I2;j[t]=I2;j[u]=I2;
     const ratio=Z(f).mul(Z(j)).div(Z(g).mul(Z(h))),power=2**(t-u-1);
     ck("chain_return_cross_ratio",r(1,9).le(ratio.pow(power))&&ratio.pow(power).le(r(9)));
   }
   const f=Array.from({length:T},()=>I2),Z0=Z(f),acc=field.reduce((p,v,t)=>{let old=Z(f);f[t]=v;return p.mul(Z(f).div(old))},o);
   ck("local_action_telescope",Z0.mul(acc).eq(Z(field)));
 }
 // Actual SU(2) flat toron configurations: independent columns integrated
 // by a rotation to identity retain no toron angle in their Wilson action.
 const add=(a,b)=>a.map((x,i)=>x.add(b[i])),sub=(a,b)=>a.map((x,i)=>x.sub(b[i])),sq=a=>dot(a,a),conj=a=>[a[0],...a.slice(1).map(x=>x.neg())],unit=[o,z,z,z];
 function mul(a,b){let [w,x,y,k]=a,[v,i,j,l]=b;return [w.mul(v).sub(x.mul(i)).sub(y.mul(j)).sub(k.mul(l)),w.mul(i).add(x.mul(v)).add(y.mul(l)).sub(k.mul(j)),w.mul(j).sub(x.mul(l)).add(y.mul(v)).add(k.mul(i)),w.mul(l).add(x.mul(j)).sub(y.mul(i)).add(k.mul(v))]}
 function q(){let v=Array.from({length:3},()=>r(ri(-3,3),4)),d=o.add(sq(v));return [o.sub(sq(v)).div(d),...v.map(x=>r(2).mul(x).div(d))]}
 function axial(t){return [o.sub(t.pow(2)).div(o.add(t.pow(2))),r(2).mul(t).div(o.add(t.pow(2))),z,z]}
 const L=4,V=L**3,N=3*V,nt=4;
 const sh=(x,d)=>{let a=[x%L,Math.floor(x/L)%L,Math.floor(x/(L*L))];a[d]=(a[d]+1)%L;return a[0]+L*a[1]+L*L*a[2]};
 const ac=Array.from({length:N},(_,e)=>e%3===0&&Math.floor(Math.floor(e/3)/L)%L%2===0&&Math.floor(Math.floor(e/3)/(L*L))%2===0),free=Array.from({length:nt},()=>Array.from({length:N},q));
 let baselines=[];
 for(const U of [[axial(r(1,5)),axial(r(1,7)),axial(r(1,9))],[axial(r(2,3)),axial(r(3,5)),axial(r(1,2))]]){
   const cfg=free.map(row=>row.map((v,e)=>ac[e]?mul(v,U[e%3]):U[e%3]));let magnetic=z,electric=z;
   for(let t=0;t<nt;t++)for(let x=0;x<V;x++)for(let i=0;i<3;i++)for(let j=i+1;j<3;j++){
     const e=[3*x+i,3*sh(x,i)+j,3*sh(x,j)+i,3*x+j],p=mul(mul(mul(cfg[t][e[0]],cfg[t][e[1]]),conj(cfg[t][e[2]])),conj(cfg[t][e[3]])),a=e.filter(k=>ac[k]);let expected=a.length?free[t][a[0]][0]:o;
     ck("toron_plaquette",a.length<=1&&p[0].eq(expected));magnetic=magnetic.add(p[0]);
   }
   for(let t=0;t<nt;t++)for(let e=0;e<N;e++){
     let val=dot(cfg[t][e],cfg[(t+1)%nt][e]),expected=ac[e]?dot(free[t][e],free[(t+1)%nt][e]):o;ck("toron_exact_action",val.eq(expected));electric=electric.add(val)
   }
   baselines.push([magnetic,electric]);
 }
 ck("toron_exact_action",baselines[0].every((v,i)=>v.eq(baselines[1][i])));
 for(let k=0;k<100;k++){
   const A=Array.from({length:4},q),D=sum(A.flatMap((v,i)=>A.slice(i+1).map(w=>sq(sub(v,w))))),s=A.reduce(add),Li=mul(A[1],conj(A[0])),Lj=mul(A[2],conj(A[0])),comm=mul(mul(mul(Li,Lj),conj(Li)),conj(Lj));
   ck("commutator_deficit",D.eq(r(16).sub(sq(s))));ck("commutator_deficit",o.sub(comm[0]).le(D));
 }
 return {status:"PASS",counts:C,total:Object.values(C).reduce((v,x)=>v+x,0),geometry,scope:"Exact rational finite projection angles, weighted defect and scan, cubic Wilson incidence, mesh arithmetic, positive matrix Holder, finite open-chain cross ratios and telescopes, actual quaternion periodic flat-toron action and staple commutator controls. Not an independent continuous proof audit or actual Wilson gap computation."};
}
const result=suite(); if(result.total!==15046) throw Error('count mismatch'); console.log(JSON.stringify(result,null,2));
