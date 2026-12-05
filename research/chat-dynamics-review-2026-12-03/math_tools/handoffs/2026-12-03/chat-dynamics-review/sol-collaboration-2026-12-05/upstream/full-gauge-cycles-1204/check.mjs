// Node >=18; exact finite checks.
function check(){
  const counts={geometry:0,loop_energy:0,pair_coercivity:0,full_ward:0,cycle_tensor:0,cycle_support:0,swap:0,constant:0}; function ok(k,b){if(!b)throw Error(k+" "+counts[k]);counts[k]++}
  function gcd(a,b){a=a<0n?-a:a;while(b)[a,b]=[b,a%b];return a}
  class Q{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero");if(d<0n){n=-n;d=-d}let g=gcd(n,d);this.n=n/g;this.d=d/g}a(x){return new Q(this.n*x.d+x.n*this.d,this.d*x.d)}s(x){return new Q(this.n*x.d-x.n*this.d,this.d*x.d)}m(x){return new Q(this.n*x.n,this.d*x.d)}v(x){return new Q(this.n*x.d,this.d*x.n)}p(k){return new Q(this.n**BigInt(k),this.d**BigInt(k))}eq(x){return this.n===x.n&&this.d===x.d}le(x){return this.n*x.d<=x.n*this.d}}
  const q=n=>new Q(n),Z=q(0),O=q(1),sum=x=>x.reduce((a,b)=>a.a(b),Z),add=(a,b)=>a.map((x,i)=>x.a(b[i])),sub=(a,b)=>a.map((x,i)=>x.s(b[i])),scale=(a,b)=>a.map(x=>x.m(b)),dot=(a,b)=>sum(a.map((x,i)=>x.m(b[i]))),norm=a=>dot(a,a),bar=a=>[a[0],...a.slice(1).map(x=>Z.s(x))],mul=(a,b)=>[a[0].m(b[0]).s(a[1].m(b[1])).s(a[2].m(b[2])).s(a[3].m(b[3])),a[0].m(b[1]).a(a[1].m(b[0])).a(a[2].m(b[3])).s(a[3].m(b[2])),a[0].m(b[2]).s(a[1].m(b[3])).a(a[2].m(b[0])).a(a[3].m(b[1])),a[0].m(b[3]).a(a[1].m(b[2])).s(a[2].m(b[1])).a(a[3].m(b[0]))],cross=(a,b)=>[a[1].m(b[2]).s(a[2].m(b[1])),a[2].m(b[0]).s(a[0].m(b[2])),a[0].m(b[1]).s(a[1].m(b[0]))],basis=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>q(i===j?1:0)));
  // Actual lattice incidence of the three rooted edge-disjoint loops.
  for(let L of [4,6,8]){
    const step=(v,d)=>v.map((x,i)=>(x+(Math.abs(d)===i+1?Math.sign(d):0)+L)%L),key=(v,d)=>`${(d>0?v:step(v,d)).join(",")}:${Math.abs(d)}`,occ=new Map();
    for(let x=0;x<L;x++)for(let y=0;y<L;y++)for(let z=0;z<L;z++){let all=[];for(let [i,j] of [[1,2],[-1,3],[-2,-3]]){let v=[x,y,z];for(let d of [i,j,-i,-j]){let e=key(v,d);all.push(e);occ.set(e,(occ.get(e)||0)+1);v=step(v,d)}ok("geometry",v.join(",")===[x,y,z].join(","))}ok("geometry",new Set(all).size===12)}
    for(let n of occ.values())ok("geometry",n<=12);
  }
  const units=basis.concat(basis.map(x=>scale(x,q(-1)))),unitSet=units.concat(Array.from({length:12},(_,i)=>{let a=units[i%8],b=units[(i+1+(i%3))%8];if(!dot(a,b).eq(Z))b=basis[((i%4)+1)%4];return add(scale(a,new Q(3,5)),scale(b,new Q(4,5)))}));
  // Exact quaternion loop transport with nonunit link radii.
  for(let seed=1;seed<=96;seed++){
    let xi=Array.from({length:4},(_,i)=>[Z,...[0,1,2].map(j=>q((seed*(j+2)+3*i+j*i)%9-4))]),us=Array.from({length:4},(_,i)=>unitSet[(seed*3+i*5)%unitSet.length]),rs=Array.from({length:4},(_,i)=>1+(seed*(i+1)+i*i)%7),m=Math.min(...rs),U=us.reduce(mul),b=scale(U.slice(1),q(m)),energy=Z;
    for(let i=0;i<4;i++){ok("loop_energy",norm(us[i]).eq(O));let z=scale(us[i],q(rs[i]));energy=energy.a(norm(sub(mul(xi[i],z),mul(z,xi[(i+1)%4]))))}
    ok("loop_energy",norm(cross(xi[0].slice(1),b)).le(energy));
  }
  // Exact two-vector coercivity using PSD principal minors.
  function det3(A){return A[0][0].m(A[1][1].m(A[2][2]).s(A[1][2].m(A[2][1]))).s(A[0][1].m(A[1][0].m(A[2][2]).s(A[1][2].m(A[2][0])))).a(A[0][2].m(A[1][0].m(A[2][1]).s(A[1][1].m(A[2][0]))))}
  function psd3(A){return A.every((r,i)=>Z.le(r[i]))&&[[0,1],[0,2],[1,2]].every(([i,j])=>Z.le(A[i][i].m(A[j][j]).s(A[i][j].p(2))))&&Z.le(det3(A))}
  for(let seed=1;seed<=192;seed++){
    let a=[0,1,2].map(i=>q((seed*(i+1)+i*i)%11-5)),b=[0,1,2].map(i=>q((seed*5+i*i*3+i*seed)%13-6));if(norm(a).le(norm(b)))[a,b]=[b,a];let s=norm(a).a(norm(b));if(s.eq(Z))continue;let l=norm(cross(a,b)).v(s),A=a.map((x,i)=>a.map((_,j)=>(i===j?s.s(l):Z).s(a[i].m(a[j])).s(b[i].m(b[j]))));ok("pair_coercivity",psd3(A));if(!norm(a).eq(Z))ok("pair_coercivity",norm(cross(a,b)).v(norm(a).m(q(2))).le(l));
  }
  // Full gauge Ward identity on polynomial h=(sum_e |z_e|²) Re(z0 z1 z2 z3).
  for(let seed=1;seed<=12;seed++){
    let z=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>q((seed*(j+1)+i*i+3*i*j)%13-6))),flat=z.flat(),B=z.reduce(mul)[0],r=norm(flat);
    const evalB=(i,a,j,b)=>{let y=z.slice();if(i>=0)y[i]=basis[a];if(j>=0)y[j]=basis[b];return y.reduce(mul)[0]};
    let cB=flat.map((_,i)=>evalB(Math.floor(i/4),i%4,-1,0)),H=flat.map((x,i)=>flat.map((y,j)=>Math.floor(i/4)===Math.floor(j/4)?Z:evalB(Math.floor(i/4),i%4,Math.floor(j/4),j%4)));
    let c=add(scale(cB,r),scale(flat,q(2).m(B))),T=H.map((row,i)=>row.map((v,j)=>r.m(v).a(q(2).m(flat[i].m(cB[j]).a(cB[i].m(flat[j])))).a(i===j?q(2).m(B):Z))),DcNorm=Z;
    function A(x,v,k){let xx=Array.from({length:4},(_,i)=>x.slice(i*4,i*4+4)),a=Array.from({length:4},()=>basis[0].map(()=>Z));a[v]=mul(basis[k],xx[v]);let e=(v+3)%4;a[e]=scale(mul(xx[e],basis[k]),q(-1));return a.flat()}
    for(let v=0;v<4;v++)for(let k=1;k<=3;k++){let az=A(flat,v,k),ac=A(c,v,k);ok("full_ward",dot(c,az).eq(Z));ok("full_ward",T.map(row=>dot(row,az)).every((x,i)=>x.eq(ac[i])));DcNorm=DcNorm.a(norm(ac))}
    ok("full_ward",DcNorm.eq(q(6).m(norm(c))));
  }
  // Exact full SU(2) four-cycle tensor averaging: Q8 integrates all degree-two
  // moments in each vertex variable, exactly the needed Haar degrees.
  const ui=units.map(a=>a.map(x=>x.n)),mi=(a,b)=>[a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3],a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1],a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0]],bi=a=>[a[0],-a[1],-a[2],-a[3]];
  let co=Array.from({length:256},(_,i)=>[0,1,2,3].map(k=>(i>>(2*k))&3)),bC=co.map(ix=>ix.map(i=>ui[i]).reduce(mi)[0]);ok("cycle_tensor",bC.reduce((s,x)=>s+x*x,0n)===64n);
  for(let seed of [3,7,11]){
    let s=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>BigInt((seed*(i+1)+i*j+3*j*j)%9-4))),B=s.reduce(mi)[0],v=Array(256).fill(0n);
    for(let a of ui)for(let b of ui)for(let c of ui)for(let d of ui){let g=[a,b,c,d],x=s.map((u,i)=>mi(mi(g[i],u),bi(g[(i+1)%4])));for(let k=0;k<256;k++){let p=co[k];v[k]+=x[0][p[0]]*x[1][p[1]]*x[2][p[2]]*x[3][p[3]]}}
    for(let k=0;k<256;k++)ok("cycle_tensor",v[k]===64n*B*bC[k]); // 4096/64 =64
  }
  // Graph-support expansion in a Z2 finite comparison on a 4-cycle:
  // nonempty proper supports have a leaf and their exact signed average is zero.
  for(let mask=1;mask<16;mask++){let s=0;for(let g=0;g<16;g++){let a=1;for(let i=0;i<4;i++)if(mask>>i&1)a*=((g>>i)&1)==((g>>((i+1)%4))&1)?1:-1;s+=a}ok("cycle_support",s===(mask===15?16:0))}
  for(let n=1;n<=16;n++){let p=new Q(n,17),v=O.s(p),lam=p.s(v).p(2),d=O.s(lam);
    // latent fair binary Z, X,Y conditionally iid with p or 1-p.
    // w(X)=X centred unit; Q_S is S/2 by exchange.
    let ell=d.v(q(2));ok("swap",ell.le(d));ok("swap",O.s(ell).eq(O.a(lam).v(q(2))));
    // exact conditional symmetric/antisymmetric decomposition after an arbitrary garbling of Z
    for(let j=1;j<=8;j++){let chance=new Q(j,9),ps=[p.m(p),p.m(v),v.m(p),v.m(v)],rs=[v.m(v),v.m(p),p.m(v),p.m(p)],post=ps.map((x,i)=>chance.m(x).a(O.s(chance).m(rs[i]))),X=[O,O,q(-1),q(-1)],Y=[O,q(-1),O,q(-1)],sp=X.map((x,i)=>x.a(Y[i]).v(q(2))),sm=X.map((x,i)=>x.s(Y[i]).v(q(2))),mean=a=>sum(post.map((x,i)=>x.m(a[i]))),varr=a=>mean(a.map(x=>x.p(2))).s(mean(a).p(2));
      ok("swap",mean(sm).eq(Z));ok("swap",mean(sp.map((x,i)=>x.m(sm[i]))).eq(Z));ok("swap",varr(X).eq(varr(sp).a(varr(sm))));ok("swap",varr(sm).eq(d.v(q(2))));
    }
  }
  // Safe rational arithmetic behind the new small-ball constants.
  ok("constant",q(192).le(q(256)));ok("constant",q(256).m(q(4)).m(new Q(3,2)).eq(q(1536)));ok("constant",q(12).le(q(4).p(2)));ok("constant",q(4).m(q(1536)).eq(q(6144)));
  return {counts,total:Object.values(counts).reduce((s,x)=>s+x,0),failures:0,scope:"Exact lattice incidence, quaternion loop inequality, pair PSD, full Ward polynomial identity, true four-cycle Haar moments via Q8 degree-two design, finite support/swap controls. Not proof of Gaussian analytic tail or uniform Wilson mass."};
}
console.log(JSON.stringify(check(),null,2));
