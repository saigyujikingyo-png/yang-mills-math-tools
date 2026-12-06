function suite(){
 class R {
 constructor(a,b=1){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero");if(b<0n){a=-a;b=-b}let x=a<0n?-a:a,y=b;while(y)[x,y]=[y,x%y];this.n=a/x;this.d=b/x}
 add(v){return new R(this.n*v.d+v.n*this.d,this.d*v.d)}
 sub(v){return new R(this.n*v.d-v.n*this.d,this.d*v.d)}
 mul(v){return new R(this.n*v.n,this.d*v.d)}
 div(v){return new R(this.n*v.d,this.d*v.n)}
 pow(k){return new R(this.n**BigInt(k),this.d**BigInt(k))}
 neg(){return new R(-this.n,this.d)}
 eq(v){return this.n===v.n&&this.d===v.d}
 le(v){return this.n*v.d<=v.n*this.d}
 }
 const r=(a,b=1)=>new R(a,b),z=r(0),o=r(1),sum=a=>a.reduce((s,x)=>s.add(x),z),dot=(a,b)=>sum(a.map((x,i)=>x.mul(b[i]))),sq=a=>dot(a,a),sub=(a,b)=>a.map((x,i)=>x.sub(b[i])),sc=(a,b)=>a.map(x=>x.mul(b));
 const C={pair_tail_identity:0,weighted_time_shift:0,scalar_absorption:0,actual_plaquette:0,tree_transport:0,reference_mismatch:0,mask_geometry:0,retained_count:0,flat_gauge_control:0,dirichlet:0,riccati:0,finite_label_support:0,empty_labels:0,label_count:0};
 const ck=(k,v)=>{if(!v)throw Error(k+" #"+C[k]);C[k]++};
 let seed=901292;function ri(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%9-4}
 const cj=a=>[a[0],...a.slice(1).map(x=>x.neg())],unit=[o,z,z,z];
 function mul(a,b){let [w,x,y,k]=a,[v,i,j,l]=b;return [w.mul(v).sub(x.mul(i)).sub(y.mul(j)).sub(k.mul(l)),w.mul(i).add(x.mul(v)).add(y.mul(l)).sub(k.mul(j)),w.mul(j).sub(x.mul(l)).add(y.mul(v)).add(k.mul(i)),w.mul(l).add(x.mul(j)).sub(y.mul(i)).add(k.mul(v))]}
 function q(v){let s=sq(v),d=o.add(s);return [o.sub(s).div(d),...v.map(x=>r(2).mul(x).div(d))]}
 const d2=(a,b)=>sq(sub(a,b)),qr=den=>q(Array.from({length:3},()=>r(ri(),den)));
 const transport=(U,V,q)=>mul(mul(U,q),cj(V));
 // True stationary finite reversible symmetric pair; event need not
 // define a positive-semidefinite restricted operator.
 const p=[r(1,3),r(1,3),r(1,3)],P=Array.from({length:3},(_,i)=>Array.from({length:3},(_,j)=>i===j?r(1,2):r(1,4)));
 for(let rep=0;rep<30;rep++){
  let w=Array.from({length:3},()=>r(ri(),3)),E=Array.from({length:3},(_,i)=>Array.from({length:3},(_,j)=>(i+j+rep)%3===0));
  let W=z,X=z,D=z,F=z,shift=z;
  for(let i=0;i<3;i++)for(let j=0;j<3;j++){let m=p[i].mul(P[i][j]);if(E[i][j]){W=W.add(m.mul(w[i].pow(2)));X=X.add(m.mul(w[i]).mul(w[j]));D=D.add(m.mul(w[i].sub(w[j]).pow(2)).div(r(2)))}
   let h=r(j);F=F.add(m.mul(w[i].pow(2)).mul(h));shift=shift.add(m.mul(r(2).mul(w[j].pow(2)).mul(h).add(r(4).mul(w[i].sub(w[j]).pow(2)))))}
  ck("pair_tail_identity",W.eq(X.add(D)));ck("weighted_time_shift",F.le(shift));
 }
 for(let B=2;B<=48;B++){
  let rr=r(1,32*B),mu=r(1,B*B),m=mu.div(r(4)),c=o.sub(mu.div(r(128))),l=r(1,4*B);
  ck("riccati",m.le(mu.div(r(2)).sub(r(80).mul(rr.pow(2)))));
  ck("riccati",o.le(c.sub(l).mul(m.add(c).add(l))));
  ck("riccati",o.add(l).le(m.add(c).add(l)));
  ck("riccati",r(4*B,4*B+1).pow(4*B).le(r(1,2)));
  for(let rep=0;rep<5;rep++){let v=[z,...Array.from({length:B-1},()=>r(ri(),4))],E=sum(v.slice(1).map((x,i)=>x.sub(v[i]).pow(2)));ck("dirichlet",sq(v).le(r(B*B).mul(E)))}
 }
 for(let j=0;j<=30;j++)for(let ell of [1,2,5,12])for(let s of [2,8,20]){
  const x=r(j,30),u=x.pow(2*ell),S=s+2*ell,D=o.sub(x.pow(S)),c=r(10,3);
  ck("scalar_absorption",o.sub(u).add(c.mul(u).mul(o.sub(x.pow(s)))).le(c.mul(D)));
  ck("scalar_absorption",r(2*ell).mul(u).mul(o.sub(x)).le(D));
 }
 const results=[];
 for(const [L,B,T,flat] of [[4,2,3,true],[5,3,3,true],[4,3,2,false],[5,4,2,false]]){
  const Y=4,Z=4,V=L*Y*Z,idx=(x,y,k)=>((k+Z)%Z)*L*Y+((y+Y)%Y)*L+(x+L)%L;
  const sh=(v,d)=>{let x=v%L,y=Math.floor(v/L)%Y,k=Math.floor(v/(L*Y));return idx(x+(d===0?1:0),y+(d===1?1:0),k+(d===2?1:0))};
  const g=Array.from({length:V},()=>qr(16)),eta=r(1,512),rad=r(1,32*B),pert=q([r(1,2048),z,z]),G=[],H=[];
  for(let t=0;t<T+2;t++){
   const a=Array.from({length:V},(_,v)=>Array.from({length:3},(_,d)=>flat?mul(g[v],cj(g[sh(v,d)])):qr(32)));
   G.push(a);H.push(a.map((u,v)=>u.map((b,d)=>flat?b:mul(b,pert))));
  }
  const anchors=[];for(let x=0;x<L;x+=B)anchors.push(x);
  const Nn=[],errors=[];let Vsum=z,Esum=z,DD=z;
  for(let t=0;t<T+2;t++){
   let n=Array(V),e=Array(V);
   for(let v=0;v<V;v++){
    for(let d=0;d<3;d++)ck("reference_mismatch",d2(G[t][v][d],H[t][v][d]).le(eta.pow(2)));
    if(t===0||t===T+1)n[v]=H[t][v][2];
   }
   if(t>0&&t<=T){
    for(let k=0;k<Z;k++)for(let y=0;y<Y;y++)for(let x0 of anchors){
     let u=idx(x0,y,k);n[u]=H[t][u][2];
     for(let x=x0+1;x<Math.min(x0+B,L);x++){
      let v=idx(x,y,k),a=idx(x-1,y,k);n[v]=transport(cj(H[t][a][0]),cj(H[t][sh(a,2)][0]),n[a])
     }
    }
    for(let v=0;v<V;v++)for(let d=0;d<2;d++){
     let u=sh(v,d),a=G[t][v][d],b=G[t][sh(v,2)][d],pl=mul(mul(mul(a,G[t][u][2]),cj(b)),cj(G[t][v][2]));
     let de=d2(G[t][v][2],transport(a,b,G[t][u][2]));
     ck("actual_plaquette",de.eq(r(2).mul(o.sub(pl[0]))));Vsum=Vsum.add(de.div(r(2)));
    }
    // Include all remaining horizontal plaquettes in true total magnetic energy.
    for(let v=0;v<V;v++){let pl=mul(mul(mul(G[t][v][0],G[t][sh(v,0)][1]),cj(G[t][sh(v,1)][0])),cj(G[t][v][1]));Vsum=Vsum.add(o.sub(pl[0]))}
   }
   for(let v=0;v<V;v++){ck("tree_transport",sq(n[v]).eq(o));e[v]=d2(G[t][v][2],n[v])}
   Nn.push(n);errors.push(e);
   if(t<T+1)for(let v=0;v<V;v++)for(let d=0;d<3;d++)Esum=Esum.add(o.sub(dot(G[t][v][d],G[t+1][v][d])));
  }
  DD=Vsum.add(Esum);let E=sum(errors.flat());
  ck("tree_transport",E.le(r(4*B*B).mul(DD).add(r(8*B*B*V*(T+2)).mul(eta.pow(2)))));
  let keep=Array.from({length:T+2},(_,t)=>Array.from({length:V},(_,v)=>t===0||t===T+1||anchors.includes(v%L)));
  let good=errors.map(a=>a.map(v=>v.le(rad.pow(2).div(r(4))))),Delt=z,edges=[];
  for(let t=1;t<=T;t++)for(let v=0;v<V;v++)for(let d=0;d<2;d++){
   let u=sh(v,d),delta=d2(Nn[t][v],transport(H[t][v][d],H[t][sh(v,2)][d],Nn[t][u]));
   Delt=Delt.add(delta);edges.push([t,v,t,u,delta]);
  }
  for(let t=0;t<=T;t++)for(let v=0;v<V;v++){let delta=d2(Nn[t][v],Nn[t+1][v]);Delt=Delt.add(delta);edges.push([t,v,t+1,v,delta])}
  ck("reference_mismatch",Delt.le(r(24).mul(E).add(r(8).mul(DD)).add(r(32*V*T).mul(eta.pow(2)))));
  for(let t=1;t<=T;t++)for(let v=0;v<V;v++)if(!good[t][v])keep[t][v]=true;
  for(const [t,v,u,w,delta] of edges){if(!good[t][v]||!good[u][w]||!delta.le(rad.pow(2))){keep[t][v]=true;keep[u][w]=true}}
  let K=0;for(let t=1;t<=T;t++)for(let v=0;v<V;v++)if(keep[t][v])K++;
  for(const [t,v,u,w,delta] of edges)if(!keep[t][v]||!keep[u][w])ck("mask_geometry",good[t][v]&&good[u][w]&&delta.le(rad.pow(2)));
  let anchorCount=anchors.length*Y*Z*T;
  ck("retained_count",r(K).le(r(anchorCount).add(r(28).mul(E).add(r(2).mul(Delt)).div(rad.pow(2)))));
  ck("retained_count",r(K,V*T).le(r(2,B).add(r(2**21*B**4).mul(DD.div(r(V*T)).add(eta.pow(2))))));
  if(flat){ck("flat_gauge_control",E.eq(z)&&DD.eq(z)&&K===anchorCount)}
  results.push({L,B,T,flat,vertical_variables:V*T,retained:K});
 }
 // An exact finite mask cylinder check: anchor determines chart;
 // flags determine free sites; cells of retained variables never
 // change the chart or the mask. The model uses 4 raw states.
 let groups=new Map;
 for(let code=0;code<4**5;code++){
  let a=[],k=code;for(let j=0;j<5;j++){a.push(k%4);k=Math.floor(k/4)}
  let anchor=a[0],flags=a.map((v,i)=>i===0||v===anchor||v===(anchor+1)%4),mask=flags.map((v,i)=>i>0&&i<4&&v&&flags[i-1]&&flags[i+1]);
  let cell=v=>v>>1,lab=JSON.stringify([anchor,flags,a.map((v,i)=>mask[i]?null:cell(v))]);
  let a0=groups.get(lab)||[];a0.push({a,mask,flags});groups.set(lab,a0);
 }
 for(let rows of groups.values()){
  let s=rows[0],num=1;
  for(let i=0;i<5;i++){let poss=new Set(rows.map(v=>v.a[i]));num*=poss.size}
  ck("finite_label_support",num===rows.length&&rows.every(v=>v.mask.every((b,i)=>b===s.mask[i])));
  if(s.mask.every(x=>!x))ck("empty_labels",rows.length>=1);
 }
 for(let n=1;n<=10;n++)for(let k=0;k<=n;k++){
   let M=3,ct=0;for(let mask=0;mask<(1<<n);mask++){let j=mask.toString(2).replace(/0/g,"").length;if(j<=k)ct+=M**j}
   ck("label_count",ct<=2**n*M**k);
 }
 return {status:"PASS",counts:C,total:Object.values(C).reduce((a,b)=>a+b,0),actual_geometry:results,mask_labels:groups.size,scope:"Exact finite reversible pair and time shift algebra, positive scalar propagation, actual rational quaternion Wilson plaquettes and rounded transported anchors on periodic lattices, mask guard/count, flat gauge controls, Dirichlet and Riccati constants, finite conditional support and label count. No Wilson equilibrium sampling, continuous proof audit, physical mass gap or continuum construction."}
}
const result=suite();if(result.total!==9744)throw Error('count mismatch');console.log(JSON.stringify(result,null,2));
