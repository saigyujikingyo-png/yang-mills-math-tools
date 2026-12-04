// Finite thermal diagnostic. Node >=18. Actual executed function.
function pilot(){
 const dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2]+a[3]*b[3],add=(a,b)=>[a[0]+b[0],a[1]+b[1],a[2]+b[2],a[3]+b[3]],sc=(a,t)=>[a[0]*t,a[1]*t,a[2]*t,a[3]*t],bar=a=>[a[0],-a[1],-a[2],-a[3]],norm=a=>Math.sqrt(dot(a,a)),id=[1,0,0,0],zero=()=>[0,0,0,0];
 const mul=(a,b)=>[a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3],a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1],a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0]];
 function rng(seed){let s=seed>>>0;return ()=>{s^=s<<13;s^=s>>>17;s^=s<<5;return ((s>>>0)+.5)/4294967296}}
 function gauss(U){return Math.sqrt(-2*Math.log(U()))*Math.cos(2*Math.PI*U())}
 function gaussian4(U){return Array.from({length:4},()=>gauss(U))}
 function unit(k,U){let a=Array.from({length:k},()=>gauss(U));let r=Math.sqrt(a.reduce((s,v)=>s+v*v,0));return a.map(v=>v/r)}
 function vmf(h,U){let r=norm(h);if(!r)return unit(4,U);let t;
   if(r<1){while(true){let v=unit(4,U);if(U()<Math.exp(r*(v[0]-1)))return mul(sc(h,1/r),v)}}
   while(true){let y=(gauss(U)**2+gauss(U)**2+gauss(U)**2)/(2*r);if(y<2&&U()<Math.sqrt(1-y/2)){t=1-y;break}}
   let v=unit(3,U),s=Math.sqrt(Math.max(0,1-t*t));return mul(sc(h,1/r),[t,s*v[0],s*v[1],s*v[2]])
 }
 function moments(h){let r=norm(h),ax=r?sc(h,1/r):id;if(r<1e-7){let tan=.25-r*r/96,u=r*tan;return {m:sc(ax,u),axis:ax,tan,rad:.25-r*r/32,adj:r*r/24}}
  let s=r*r/4,z=1,t=1,H=.5;
  for(let k=1;k<10000;k++){let rat=s/(k*(k+1));t*=rat;z+=t;H+=t/(k+2);if(z>1e100){z*=1e-100;t*=1e-100;H*=1e-100}if(rat<1&&t<1e-16*z)break}
  let tan=.5*H/z,u=r*tan,rad=1-u*u-3*tan,v=1-4*tan;
  if(rad< -1e-10||v< -1e-10)throw Error("moment");
  return {m:sc(ax,u),axis:ax,tan,rad:Math.max(0,rad),adj:Math.max(0,v)};
 }
 const quad=(m,l)=>m.tan*dot(l,l)+(m.rad-m.tan)*dot(l,m.axis)**2;
 function geom(shape){let stride=shape.map((_,i)=>shape.slice(0,i).reduce((a,b)=>a*b,1)),V=shape.reduce((a,b)=>a*b,1),D=shape.length,plus=[],minus=[],par=new Int8Array(V);
  for(let j=0;j<D;j++){let p=new Int32Array(V),m=new Int32Array(V);for(let x=0;x<V;x++){let c=Math.floor(x/stride[j])%shape[j];p[x]=x+(c===shape[j]-1?-(shape[j]-1):1)*stride[j];m[x]=x+(c===0?shape[j]-1:-1)*stride[j];par[x]=(par[x]+c)%2}plus.push(p);minus.push(m)}
  const edge=(mu,x)=>mu*V+x;let ps=[],incident=Array.from({length:D*V},()=>[]);
  for(let mu=0;mu<D;mu++)for(let nu=mu+1;nu<D;nu++)for(let x=0;x<V;x++){let e=[edge(mu,x),edge(nu,plus[mu][x]),edge(mu,plus[nu][x]),edge(nu,x)],pl={e,mu,nu};ps.push(pl);for(let j=0;j<4;j++)incident[e[j]].push({pl,j})}
  return {shape,stride,V,D,plus,minus,par,edge,ps,incident}
 }
 const val=(v)=>mul(mul(mul(v[0],v[1]),bar(v[2])),bar(v[3]))[0];
 function coeff(v,j){return Array.from({length:4},(_,i)=>{let a=v.slice();a[j]=Array.from({length:4},(_,k)=>k===i?1:0);return val(a)})}
 function action(U,g){return g.ps.reduce((s,p)=>s+val(p.e.map(e=>U[e])),0)}
 function staple(U,g,e){let h=zero();for(let {pl,j} of g.incident[e])h=add(h,coeff(pl.e.map(a=>U[a]),j));return h}
 function sweep(U,g,beta,R){for(let mu=0;mu<g.D;mu++)for(let p=0;p<2;p++)for(let x=0;x<g.V;x++)if(g.par[x]===p){let e=g.edge(mu,x);U[e]=vmf(sc(staple(U,g,e),beta),R)}}
 let sg=geom([4,4,4]),g=geom([4,4,4,8]),N=sg.V,ps=sg.ps.filter(p=>p.nu===2),scoef=p=>p.mu===0?1/Math.sqrt(N):-1/Math.sqrt(N);
 // Local temporal gauge across three slices. The temporal seam from t-1 to t and t to t+1 is set to identity.
 function slices(U,t){let out=[],G=Array.from({length:N},()=>id);for(let dt=-1;dt<=1;dt++){let k=(t+dt+8)%8;let s=Array.from({length:3*N},(_,e)=>{let mu=Math.floor(e/N),v=e%N;return mul(mul(G[v],U[g.edge(mu,v+N*k)]),bar(G[sg.plus[mu][v]]))});out.push(s);G=G.map((v,i)=>mul(v,U[g.edge(3,i+N*k)]))}return out}
 function measure(U,t,beta,R){
  let [u,x,y]=slices(U,t),M=ps.reduce((s,p)=>s+scoef(p)*val(p.e.map(e=>x[e])),0);
  let sf=Math.sqrt(beta),h=x.map((v,i)=>add(sc(u[i],beta),sc(add(gaussian4(R),sc(add(v,y[i]),sf)),sf))),maxQ=0;
  for(let p of sg.ps){let [e1,e2,e3,e4]=p.e,a=x[e1],b=x[e2],c=x[e4],d=x[e3],Q=add(gaussian4(R),sc(add(mul(a,b),mul(c,d)),sf)),r=norm(Q),qhat=r?sc(Q,1/r):id,amp=Math.sqrt(sf*r);maxQ=Math.max(maxQ,r);
   for(let [i,j] of [[e1,e2],[e4,e3]]){let v=x[i],w=x[j],Tw=mul(qhat,bar(w)),R0=add(gaussian4(R),sc(add(v,Tw),amp));h[i]=add(h[i],sc(R0,amp));h[j]=add(h[j],sc(bar(mul(bar(qhat),R0)),amp));}
  }
  let ms=h.map(moments),mean=0,hi=0,l=Array.from({length:3*N},zero);
  for(let p of ps){let m=p.e.map(e=>ms[e]),vv=m.map(z=>z.m),cm=val(vv),pvar=(1+m.reduce((s,z)=>s*z.adj,1)*(4*val(m.map(z=>z.axis))**2-1))/4-cm*cm,first=0,k=scoef(p);
    mean+=k*cm;
    for(let j=0;j<4;j++){let c=coeff(vv,j);first+=quad(m[j],c);l[p.e[j]]=add(l[p.e[j]],sc(c,k))}
    if(pvar-first < -1e-9)throw Error("negative higher ANOVA");
    hi+=k*k*Math.max(0,pvar-first)
  }
  let lo=l.reduce((s,v,i)=>s+quad(ms[i],v),0),aux=lo+hi;
  let loc=Array.from({length:3*N},zero);for(let p of ps){let vv=p.e.map(e=>x[e]);for(let j=0;j<4;j++)loc[p.e[j]]=add(loc[p.e[j]],sc(coeff(vv,j),scoef(p)))}
  let cvar=loc.reduce((s,l,e)=>s+quad(moments(sc(add(add(staple(x,sg,e),u[e]),y[e]),beta)),l),0)/6;
  let xp=h.map(v=>vmf(v,R)),Mp=ps.reduce((s,p)=>s+scoef(p)*val(p.e.map(e=>xp[e])),0);
  return {M,mean,aux,lo,hi,cvar,diff:.5*(M-Mp)**2,centered:(M-mean)**2,new_centered:(Mp-mean)**2,maxQ};
 }
 let control=0,R0=rng(17501204),U0=Array.from({length:g.D*g.V},()=>unit(4,R0));for(let i=0;i<24;i++){let e=Math.floor(R0()*U0.length),h=staple(U0,g,e),old=U0[e],v=unit(4,R0),a=action(U0,g);U0[e]=v;let err=Math.abs(action(U0,g)-a-dot(h,add(v,sc(old,-1))));control=Math.max(control,err);if(err>1e-9)throw Error("staple")}
 const cols=["M","mean","aux","lo","hi","cvar","diff","centered","new_centered","maxQ"],rows=[];
 for(let bi=0;bi<3;bi++){let beta=[2.299188,4,8][bi];for(let ci=0;ci<2;ci++){let seed=17501204+bi*10000+ci,R=rng(seed),U=Array.from({length:g.D*g.V},()=>ci===0?id.slice():unit(4,R));for(let k=0;k<48;k++)sweep(U,g,beta,R);let readings=[],pl=[];
   for(let f=0;f<10;f++){for(let k=0;k<3;k++)sweep(U,g,beta,R);pl.push(action(U,g)/g.ps.length);for(let t of [0,4])readings.push(measure(U,t,beta,R))}
   let avg=Object.fromEntries(cols.map(k=>[k,readings.reduce((s,x)=>s+x[k],0)/readings.length]));avg.M2=readings.reduce((s,x)=>s+x.M*x.M,0)/readings.length;avg.plaquette=pl.reduce((s,x)=>s+x,0)/pl.length;rows.push({beta,seed,start:ci===0?"cold":"hot",burn:48,frames:10,stride:3,time_origins:[0,4],average:avg,readings});
 }}
 const aggregate=[2.299188,4,8].map(beta=>{let a=rows.filter(x=>x.beta===beta),m=Object.fromEntries(Object.keys(a[0].average).map(k=>[k,a.reduce((s,x)=>s+x.average[k],0)/a.length]));return {beta,...m,aux_to_color:m.aux/m.cvar,higher_order_share:m.hi/m.aux,aux_to_raw_second:m.aux/m.M2}});
 return {geometry:[4,4,4,8],completed_chains:rows.length,retained_configurations:60,central_readouts:120,max_staple_difference_error:control,aggregate,chains:rows,scope:"Executed floating-point finite periodic SU(2) Wilson diagnostic, sequential exact-in-ideal-arithmetic link heatbaths, local temporal gauge and two Gaussian magnetic stages plus one electric seam. Analytic conditional variance for raw shear with all overlap costs, not propagated states, not rigorous equilibration or finite-precision proof, not physical vacuum."}
}
console.log(JSON.stringify(pilot(),null,2));
