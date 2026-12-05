function suite(){
 class R{constructor(a,b=1){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero");if(b<0n){a=-a;b=-b}let x=a<0n?-a:a,y=b;while(y)[x,y]=[y,x%y];this.n=a/x;this.d=b/x}add(v){return new R(this.n*v.d+v.n*this.d,this.d*v.d)}sub(v){return new R(this.n*v.d-v.n*this.d,this.d*v.d)}mul(v){return new R(this.n*v.n,this.d*v.d)}div(v){return new R(this.n*v.d,this.d*v.n)}pow(k){return new R(this.n**BigInt(k),this.d**BigInt(k))}neg(){return new R(-this.n,this.d)}eq(v){return this.n===v.n&&this.d===v.d}le(v){return this.n*v.d<=v.n*this.d}}
 const r=(a,b=1)=>new R(a,b),z=r(0),o=r(1),sum=a=>a.reduce((v,x)=>v.add(x),z),dot=(a,b)=>sum(a.map((x,i)=>x.mul(b[i]))),tr=A=>A[0].map((_,j)=>A.map(row=>row[j])),mm=(A,B)=>{let bt=tr(B);return A.map(row=>bt.map(c=>dot(row,c)))},mv=(A,v)=>A.map(row=>dot(row,v)),eye=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?o:z)),diag=p=>p.map((v,i)=>p.map((_,j)=>i===j?v:z)),outer=(a,b)=>a.map(x=>b.map(y=>x.mul(y))),sc=(A,k)=>A.map(row=>row.map(x=>x.mul(k))),ma=(A,B)=>A.map((row,i)=>row.map((x,j)=>x.add(B[i][j]))),ms=(A,B)=>A.map((row,i)=>row.map((x,j)=>x.sub(B[i][j]))),mp=(A,k)=>{let B=eye(A.length);for(let i=0;i<k;i++)B=mm(B,A);return B},trace=A=>sum(A.map((row,i)=>row[i])),eqm=(A,B)=>A.every((row,i)=>row.every((x,j)=>x.eq(B[i][j])));
 function psd(A){if(!eqm(A,tr(A)))return false;let B=A.map(row=>row.slice());for(let k=0;k<B.length;k++){if(!z.le(B[k][k]))return false;if(B[k][k].eq(z)){if(B[k].slice(k).some(x=>!x.eq(z)))return false;continue}for(let i=k+1;i<B.length;i++)for(let j=k+1;j<B.length;j++)B[i][j]=B[i][j].sub(B[i][k].mul(B[k][j]).div(B[k][k]))}return true}
 const C={reversible_kernel:0,carrier_cross_ratio:0,separator_covariance:0,stationary_marginal:0,reversal:0,loss_price:0,nested_observation:0,relative_law:0,spatial_geometry:0,pin_count:0,center_intertwining:0,hybrid:0,ribbon_action:0,twist_trace:0};
 const ck=(k,b)=>{if(!b)throw Error(k+" #"+C[k]);C[k]++};
 let seed=12057274;function rng(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed}const ri=(a,b)=>a+(rng()>>>8)%(b-a+1);
 function kernel(n,g,u){let m=1<<n,J=Array.from({length:m},(_,x)=>Array.from({length:m},(_,y)=>{let w=u[x].mul(u[y]);for(let j=0;j<n;j++)if(((x^y)>>j&1)===0)w=w.mul(r(g));return w})),raw=J.map(sum),p=raw.map(v=>v.div(sum(raw))),P=J.map((row,i)=>row.map(v=>v.div(raw[i])));ck("reversible_kernel",psd(J)&&P.every(row=>sum(row).eq(o))&&eqm(mm(diag(p),P),mm(tr(P),diag(p))));return {P,p}}
 for(const n of [2,3]){const g=3,{P}=kernel(n,g,Array.from({length:1<<n},()=>r(ri(1,40))));for(const lag of [1,2,3]){let T=mp(P,lag);for(let a=0;a<1<<(n-1);a++)for(let b=0;b<1<<(n-1);b++){let x=2*a,y=2*b,v=T[x][y].mul(T[x+1][y+1]).div(T[x][y+1].mul(T[x+1][y]));ck("carrier_cross_ratio",r(1,9).le(v)&&v.le(r(9)))}}}
 const {P,p}=kernel(2,3,[r(4),o,o,r(4)]),n=6,s=4,theta=r(1,2),Dphys=mm(diag(p),ms(eye(4),mp(P,s)));
 let prior=null;
 for(const pins of [[2,4],[2,3,4]]){
   let G=sc(eye(4),z),H=sc(eye(4),z),mass0=z,rx0=Array(4).fill(z),ry0=Array(4).fill(z);
   for(let code=0;code<1<<pins.length;code++){
     let M=eye(4);for(let t=2;t<=n-1;t++){M=mm(M,P);const j=pins.indexOf(t);if(j>=0)M=mm(M,diag(Array.from({length:4},(_,x)=>(x>>1&1)===(code>>j&1)?o:z)))}
     for(let x0=0;x0<4;x0++)for(let xn=0;xn<4;xn++){
       const J=M.map((row,x)=>row.map((v,y)=>p[x0].mul(P[x0][x]).mul(v).mul(P[y][xn]))),mass=sum(J.flat()),rx=J.map(sum),ry=tr(J).map(sum),px=rx.map(v=>v.div(mass)),py=ry.map(v=>v.div(mass)),Jc=sc(J,o.div(mass)),cov=ms(mm(mm(Jc,diag(py.map(v=>o.div(v)))),tr(Jc)),outer(px,px));
       ck("separator_covariance",psd(ms(sc(ms(diag(px),outer(px,px)),theta.pow(2*(pins.length-1))),cov)));
       G=ma(G,sc(outer(rx,rx),o.div(mass)));H=ma(H,sc(outer(ry,ry),o.div(mass)));mass0=mass0.add(mass);rx0=rx0.map((v,i)=>v.add(rx[i]));ry0=ry0.map((v,i)=>v.add(ry[i]));
       if(code===0&&x0===0&&xn===0){
         let w=Jc.map((row,i)=>row.map((v,j)=>v.mul(r(7+(i+j)%3,8)))),A=sc(w,o.div(sum(w.flat()))),a=A.map(sum),b=tr(A).map(sum),varp=(f,p)=>sum(f.map((x,i)=>x.pow(2).mul(p[i]))).sub(dot(f,p).pow(2));
         for(let i=0;i<4;i++)for(let j=0;j<4;j++){let v=A[i][j].div(Jc[i][j]);ck("relative_law",r(7,9).le(v)&&v.le(r(9,7)))}
         for(let rep=0;rep<6;rep++){let f=Array.from({length:4},()=>r(ri(-3,3))),h=Array.from({length:4},()=>r(ri(-3,3)));let D=sum(A.flatMap((row,i)=>row.map((v,j)=>v.mul(f[i].sub(h[j]).pow(2)))));ck("relative_law",o.sub(theta.pow(pins.length-1)).mul(r(7,9).pow(2)).mul(varp(f,a).add(varp(h,b))).le(D))}
       }
     }
   }
   ck("stationary_marginal",mass0.eq(o)&&rx0.every((v,i)=>v.eq(p[i]))&&ry0.every((v,i)=>v.eq(p[i])));
   ck("reversal",eqm(G,H));let D=ms(diag(p),G);
   ck("loss_price",psd(ms(sc(Dphys,o.div(o.sub(theta.pow(pins.length-1)))),D)));
   if(prior)ck("nested_observation",psd(ms(prior,D)));prior=D;
 }
 const geometry=[];
 for(const L of [4,6,8]){
   const V=L**3,N=3*V,sh=(v,d)=>{let a=[v%L,Math.floor(v/L)%L,Math.floor(v/(L*L))];a[d]=(a[d]+1)%L;return a[0]+L*a[1]+L*L*a[2]},act=Array.from({length:N},(_,e)=>e%3===0&&Math.floor(Math.floor(e/3)/(L*L))%2===0),A=Array.from({length:N},()=>new Set),comp=e=>{let v=Math.floor(e/3);return v%L+L*Math.floor(v/(L*L))};
   for(let v=0;v<V;v++)for(let i=0;i<3;i++)for(let j=i+1;j<3;j++){let f=[3*v+i,3*sh(v,i)+j,3*sh(v,j)+i,3*v+j].filter(e=>act[e]);for(const e of f)for(const d of f)if(e!==d){A[e].add(d);ck("spatial_geometry",comp(e)===comp(d))}}
   let active=act.filter(Boolean).length,carriers=act.filter((v,e)=>v&&Math.floor(Math.floor(e/3)/L)%L===0).length;
   for(let e=0;e<N;e++)if(act[e])ck("spatial_geometry",A[e].size===2);
   ck("spatial_geometry",active===V/2&&carriers===L*L/2);
   for(const p of [2,4,8]){let reads=0;for(let t=0;t<=32;t++)for(let e=0;e<N;e++)if(t===0||t===32||!act[e]||(t%p===0&&Math.floor(Math.floor(e/3)/L)%L!==0))reads++;ck("pin_count",reads===(N-active)*31+(active-carriers)*(32/p-1)+2*N)}
   geometry.push({L,active,carriers,component_size:L});
 }
 {
   let Z=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>j===(i^3)?o:z)),Q=[[o,o,z,z],[z,z,o,o]],m=Q.map(row=>dot(row,p)),J=tr(Q),Qn=Q.map((row,i)=>row.map((v,j)=>v.mul(p[j]).div(m[i]))),Zl=[[z,o],[o,z]];
   ck("center_intertwining",eqm(mm(Z,P),mm(P,Z))&&eqm(mm(Qn,Z),mm(Zl,Qn))&&eqm(mm(Z,J),mm(J,Zl)));
 }
 {
   const I=eye(4),P=ma(sc(I,r(1,8)),sc(outer([o,o,o,o],[o,o,o,o]),r(1,16))),B=diag([z,z,z,o]),EB=ms(I,B),v=[o,r(2),o,o],E=sc(outer(v,v),o.div(dot(v,v))),u=mv(EB,v),Rr=sc(outer(u,u),o.div(dot(u,u))),O=ms(I,Rr),theta2=r(9,64),kappa2=dot(mv(P,[z,z,z,o]),mv(P,[z,z,z,o]));
   ck("hybrid",eqm(mm(E,mm(EB,O)),sc(I,z)));ck("hybrid",psd(ms(sc(I,theta2.add(kappa2)),mm(O,mm(mp(P,2),O)))));
 }
 const conj=a=>[a[0],...a.slice(1).map(x=>x.neg())],unit=[o,z,z,z];
 function mul(a,b){let [w,x,y,k]=a,[v,i,j,l]=b;return [w.mul(v).sub(x.mul(i)).sub(y.mul(j)).sub(k.mul(l)),w.mul(i).add(x.mul(v)).add(y.mul(l)).sub(k.mul(j)),w.mul(j).sub(x.mul(l)).add(y.mul(v)).add(k.mul(i)),w.mul(l).add(x.mul(j)).sub(y.mul(i)).add(k.mul(v))]}
 function q(){let v=Array.from({length:3},()=>r(ri(-3,3),4)),d=o.add(dot(v,v));return [o.sub(dot(v,v)).div(d),...v.map(x=>r(2).mul(x).div(d))]}
 function axial(t){return [o.sub(t.pow(2)).div(o.add(t.pow(2))),r(2).mul(t).div(o.add(t.pow(2))),z,z]}
 const Ad=(h,x)=>mul(mul(h,x),conj(h));
 for(let rep=0;rep<16;rep++){
   const U1=axial(r(1,4)),U2=axial(r(2,5)),U3=axial(r(3,7)),a=q(),b=q(),x=mul(a,U1),y=mul(b,U1);
   ck("ribbon_action",mul(mul(mul(x,U2),conj(y)),conj(U2))[0].eq(dot(a,Ad(U2,b))));
   ck("ribbon_action",mul(mul(mul(x,U3),conj(U1)),conj(U3))[0].eq(a[0]));
   ck("ribbon_action",dot(x,unit).add(dot(x,unit.map(v=>v.neg()))).eq(z));
 }
 for(const theta of [r(1,5),r(1,2),r(3,4)])for(const L of [4,8,16]){
   const P=[[o.add(theta).div(r(2)),o.sub(theta).div(r(2))],[o.sub(theta).div(r(2)),o.add(theta).div(r(2))]],U=[[z,o],[o,z]],F=mm(ms(eye(2),U),mp(P,L/2)),def=trace(mp(P,L)).sub(trace(mm(mp(P,L),U)));
   ck("twist_trace",def.eq(trace(mm(tr(F),F)).div(r(2)))&&!def.eq(z));ck("twist_trace",def.div(trace(mp(P,L))).le(r(2).mul(theta.pow(L-1)).mul(trace(P))));
 }
 return {status:"PASS",counts:C,total:Object.values(C).reduce((a,b)=>a+b,0),geometry,scope:"Small exact finite binary conditional kernel/covariance and loss checks, nested observations, relative law, real spatial incidence, center symmetry, hybrid algebra, actual quaternion ribbon and finite twisted-trace controls. Not continuous Wilson sampling or a proof of collective gap."};
}
const result=suite();if(result.total!==1575)throw Error('count mismatch');console.log(JSON.stringify(result,null,2));
