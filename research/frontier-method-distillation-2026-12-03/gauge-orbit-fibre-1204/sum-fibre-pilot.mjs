// Node >=18; actual executed binary64 diagnostic.
function pilot(){
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0),add=(a,b)=>a.map((x,i)=>x+b[i]),sc=(a,t)=>a.map(x=>x*t),bar=a=>[a[0],-a[1],-a[2],-a[3]],mul=(a,b)=>[a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3],a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1],a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0]],id=[1,0,0,0],zero=()=>[0,0,0,0],norm=x=>Math.sqrt(dot(x,x));
function rng(seed){let s=seed>>>0;return()=>{s^=s<<13;s^=s>>>17;s^=s<<5;return ((s>>>0)+.5)/4294967296}}
const gauss=R=>Math.sqrt(-2*Math.log(R()))*Math.cos(2*Math.PI*R()),unit=(n,R)=>{let a=Array.from({length:n},()=>gauss(R));return sc(a,1/norm(a))};
function vmf(h,R){let r=norm(h);if(r<1){while(true){let x=unit(4,R);if(R()<Math.exp(r?dot(h,x)-r:0))return x;}}let t;while(true){let y=(gauss(R)**2+gauss(R)**2+gauss(R)**2)/(2*r);if(y<2&&R()<Math.sqrt(1-y/2)){t=1-y;break}}let v=unit(3,R);return mul(sc(h,1/r),[t,...sc(v,Math.sqrt(Math.max(0,1-t*t)))])}
function geom(shape){let stride=shape.map((_,i)=>shape.slice(0,i).reduce((a,b)=>a*b,1)),N=shape.reduce((a,b)=>a*b,1),D=shape.length,plus=[],par=new Int8Array(N);for(let j=0;j<D;j++){let p=new Int32Array(N);for(let x=0;x<N;x++){let c=Math.floor(x/stride[j])%shape[j];p[x]=x+(c===shape[j]-1?-(shape[j]-1):1)*stride[j];par[x]=(par[x]+c)%2}plus.push(p)}const edge=(mu,x)=>mu*N+x;let ps=[],inc=Array.from({length:D*N},()=>[]);for(let mu=0;mu<D;mu++)for(let nu=mu+1;nu<D;nu++)for(let x=0;x<N;x++){let e=[edge(mu,x),edge(nu,plus[mu][x]),edge(mu,plus[nu][x]),edge(nu,x)],p={e,mu,nu};ps.push(p);for(let j=0;j<4;j++)inc[e[j]].push({p,j})}return {D,N,plus,par,ps,inc,edge}}
const val=v=>mul(mul(mul(v[0],v[1]),bar(v[2])),bar(v[3]))[0];
function coeff(v,j){return Array.from({length:4},(_,i)=>{let x=v.slice();x[j]=Array.from({length:4},(_,k)=>i===k?1:0);return val(x)})}
function staple(U,g,e){let h=zero();for(let {p,j} of g.inc[e])h=add(h,coeff(p.e.map(k=>U[k]),j));return h}
function sweep(U,g,b,R){for(let mu=0;mu<g.D;mu++)for(let p=0;p<2;p++)for(let x=0;x<g.N;x++)if(g.par[x]===p){let e=g.edge(mu,x);U[e]=vmf(sc(staple(U,g,e),b),R)}}
const action=(U,g)=>g.ps.reduce((a,p)=>a+val(p.e.map(k=>U[k])),0);
function m4(h){let r=norm(h);if(r<1e-5){let a=.25-r*r/96;return {axis:r?sc(h,1/r):id,tan:a,ax:.25-r*r/32}}let s=r*r/4,t=1,z=1,H=.5;for(let k=1;k<20000;k++){let rat=s/(k*(k+1));t*=rat;z+=t;H+=t/(k+2);if(z>1e100){z*=1e-100;t*=1e-100;H*=1e-100}if(rat<1&&t<1e-16*z)break}let tan=.5*H/z,u=r*tan;return {axis:sc(h,1/r),tan,ax:Math.max(0,1-u*u-3*tan)}}
function m3(r){if(r<.001){let t=1/3-r*r/45+2*r**4/945;return {tan:t,ax:1/3-r*r/15+2*r**4/189,u:r*t}}let u=1+2/Math.expm1(2*r)-1/r;let ep=Math.exp(-2*r);return {tan:u/r,ax:1/(r*r)-4*ep/(1-ep)**2,u}}
const g=geom([4,4,4,8]),sg=geom([4,4,4]),N=sg.N,ps=sg.ps.filter(p=>p.nu===2),weight=p=>(p.mu===0?1:-1)/Math.sqrt(N),M=X=>ps.reduce((s,p)=>s+weight(p)*val(p.e.map(e=>X[e])),0);
function slices(U,t){let out=[],G=Array.from({length:N},()=>id);for(let dt=-1;dt<=2;dt++){let k=(t+dt+8)%8;out.push(Array.from({length:3*N},(_,e)=>{let mu=Math.floor(e/N),v=e%N;return mul(mul(G[v],U[g.edge(mu,v+N*k)]),bar(G[sg.plus[mu][v]]))}));G=G.map((v,i)=>mul(v,U[g.edge(3,i+N*k)]))}return out}
function basis(normal,axis){let b=[normal];if(axis)b.push(axis);for(let j=0;j<4&&b.length<4;j++){let v=Array.from({length:4},(_,i)=>i===j?1:0);for(let u of b)v=add(v,sc(u,-dot(v,u)));if(norm(v)>1e-9)b.push(sc(v,1/norm(v)))}return b}
let maxGeometry=0,maxAction=0;
function measure(U,t,beta,R){
let [prev,X,Y,next]=slices(U,t),raw=M(X),rawY=M(Y),l=Array.from({length:3*N},zero),fvar=new Float64Array(6),cvar=new Float64Array(6),check=0,dc=0,rhoavg=0;
for(let p of ps){let q=p.e.map(e=>X[e]);for(let j=0;j<4;j++)l[p.e[j]]=add(l[p.e[j]],sc(coeff(q,j),weight(p)))}
let draws=Array.from({length:6},()=>X.slice());
for(let e=0;e<X.length;e++){
 let A=sc(add(staple(X,sg,e),prev[e]),beta),B=sc(add(staple(Y,sg,e),next[e]),beta),S=add(X[e],Y[e]),sn=norm(S),normal=sc(S,1/sn),rho=Math.sqrt(Math.max(0,1-sn*sn/4)),proj=v=>add(v,sc(normal,-dot(v,normal))),h=sc(proj(add(A,sc(B,-1))),rho),r=norm(h),H=m3(r),axis=r>1e-12?sc(h,1/r):basis(normal)[1],lp=proj(l[e]),p=2*Math.floor(e/N)+sg.par[e%N];
 rhoavg+=rho*rho;
 fvar[p]+=rho*rho*(H.tan*dot(lp,lp)+(H.ax-H.tan)*dot(lp,axis)**2);
 let old=m4(add(A,sc(Y[e],beta)));cvar[p]+=old.tan*dot(l[e],l[e])+(old.ax-old.tan)*dot(l[e],old.axis)**2;
 let b=basis(normal,axis),u=R(),z=r<1e-8?2*u-1:r<300?-1+Math.log1p(u*Math.expm1(2*r))/r:1+Math.log(u+(1-u)*Math.exp(-2*r))/r,angle=2*Math.PI*R(),rad=Math.sqrt(Math.max(0,1-z*z)),v=add(sc(axis,z),add(sc(b[2],rad*Math.cos(angle)),sc(b[3],rad*Math.sin(angle)))),xp=add(sc(S,.5),sc(v,rho)),yp=add(sc(S,.5),sc(v,-rho));
 maxGeometry=Math.max(maxGeometry,Math.abs(dot(xp,xp)-1),Math.abs(dot(yp,yp)-1),norm(add(add(xp,yp),sc(S,-1))));
 draws[p][e]=xp;
 let mean=add(sc(S,.5),sc(axis,rho*H.u));check+=dot(l[e],add(X[e],sc(mean,-1)));
}
for(let p=0;p<6;p++)dc+=.5*(raw-M(draws[p]))**2/6;
return {raw,raw2:raw*raw,pairHalfDifference:.5*(raw-rawY)**2,centralColor:cvar.reduce((s,x)=>s+x,0)/6,sumFiber:fvar.reduce((s,x)=>s+x,0)/6,redrawHalfDifference:dc,meanRho2:rhoavg/X.length};
}
let R0=rng(19251204),U0=Array.from({length:g.D*g.N},()=>unit(4,R0));for(let i=0;i<16;i++){let e=Math.floor(R0()*U0.length),old=U0[e],v=unit(4,R0),a=action(U0,g),h=staple(U0,g,e);U0[e]=v;maxAction=Math.max(maxAction,Math.abs(action(U0,g)-a-dot(h,add(v,sc(old,-1)))))}
if(maxAction>1e-9)throw Error("action check");
let rows=[];for(let [bi,beta] of [2.299188,4,8].entries())for(let ci=0;ci<2;ci++){let seed=19251204+10000*bi+ci,R=rng(seed),U=Array.from({length:g.D*g.N},()=>ci===0?id.slice():unit(4,R));for(let j=0;j<36;j++)sweep(U,g,beta,R);let reads=[],pla=[];for(let f=0;f<8;f++){for(let j=0;j<3;j++)sweep(U,g,beta,R);pla.push(action(U,g)/g.ps.length);for(let t of [0,4])reads.push(measure(U,t,beta,R))}let avg=Object.fromEntries(Object.keys(reads[0]).map(k=>[k,reads.reduce((s,x)=>s+x[k],0)/reads.length]));avg.plaquette=pla.reduce((s,x)=>s+x,0)/pla.length;rows.push({beta,seed,start:ci===0?"cold":"hot",burn:36,frames:8,stride:3,time_origins:[0,4],average:avg,readings:reads});}
if(maxGeometry>1e-10)throw Error("geometry check");
return {geometry:[4,4,4,8],completed_chains:rows.length,retained_configurations:48,central_readouts:96,maxGeometry,maxAction,aggregate:[2.299188,4,8].map(beta=>{let rs=rows.filter(x=>x.beta===beta),a=Object.fromEntries(Object.keys(rs[0].average).map(k=>[k,rs.reduce((s,r)=>s+r.average[k],0)/rs.length]));return {beta,...a,sum_to_central:a.sumFiber/a.centralColor,redraw_to_analytic:a.redrawHalfDifference/a.sumFiber}}),chains:rows,scope:"Actual finite thermal Wilson binary64 diagnostic, true local temporal gauge, exact-in-ideal-arithmetic original link heatbath and fixed-sum S² conditional redraw. Raw equal-time magnetic shear only. Not rigorous equilibration, confidence intervals, numerical certificate, ordinary Perron vacuum or propagated physical state."};
}
console.log(JSON.stringify(pilot(),null,2));
