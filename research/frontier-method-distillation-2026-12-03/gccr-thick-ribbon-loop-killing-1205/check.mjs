function suite(){
 class R{constructor(a,b=1){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero");if(b<0n){a=-a;b=-b}let x=a<0n?-a:a,y=b;while(y)[x,y]=[y,x%y];this.n=a/x;this.d=b/x}add(v){return new R(this.n*v.d+v.n*this.d,this.d*v.d)}sub(v){return new R(this.n*v.d-v.n*this.d,this.d*v.d)}mul(v){return new R(this.n*v.n,this.d*v.d)}div(v){return new R(this.n*v.d,this.d*v.n)}pow(k){return new R(this.n**BigInt(k),this.d**BigInt(k))}eq(v){return this.n===v.n&&this.d===v.d}le(v){return this.n*v.d<=v.n*this.d}}
 const r=(a,b=1)=>new R(a,b),z=r(0),o=r(1),sum=a=>a.reduce((s,v)=>s.add(v),z),prod=a=>a.reduce((s,v)=>s.mul(v),o);
 const fac=n=>{let v=1n;for(let i=2;i<=n;i++)v*=BigInt(i);return v},df=n=>{let v=1n;for(let i=n;i>1;i-=2)v*=BigInt(i);return v},D=n=>2n**BigInt(n)*fac(n+1);
 const C={sphere_tensor_coefficients:0,field_coefficients:0,ghost_moment:0,split_ratio:0,loop_partition_identity:0,split_cycle_or_path:0,preimage_count:0,conditional_killing:0,tail_constants:0,geometry:0};
 const ck=(k,b)=>{if(!b)throw Error(k+" #"+C[k]);C[k]++};
 let seed=12057577;function rng(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed}const ri=(a,b)=>a+(rng()>>>8)%(b-a+1);
 // A matching array uses -1 for a field termination.
 const memo=new Map();
 function matches(d){if(memo.has(d))return memo.get(d);let out=[];function go(a){let i=a.indexOf(-2);if(i<0){out.push(a.slice());return}a[i]=-1;go(a);a[i]=-2;for(let j=i+1;j<d;j++)if(a[j]===-2){a[i]=j;a[j]=i;go(a);a[i]=a[j]=-2}}go(Array(d).fill(-2));memo.set(d,out);return out}
 const pairs=a=>a.filter((v,i)=>v>i).length;
 function moment(count){if(count.some(v=>v%2))return z;return r(count.map(v=>df(v-1)).reduce((a,b)=>a*b,1n),D(count.reduce((a,b)=>a+b,0)/2))}
 function coefficient(d,k,l){let u=d-2*k;if(l<u||(l-u)%2)return z;let m=(l-u)/2;return r(1,2n**BigInt(m)*fac(m)*D(d-k+m))}
 function term(d,k,h,m){return r(h).pow(d-2*k+2*m).div(r(2n**BigInt(m)*fac(m)*D(d-k+m)))}
 function a(d,k,h,M){return sum(Array.from({length:M+1},(_,m)=>term(d,k,h,m)))}
 function aField(d,k,h,H){return sum(Array.from({length:H+1},(_,l)=>coefficient(d,k,l).mul(r(h).pow(l))))}
 for(let d=0;d<=7;d++)for(let rep=0;rep<22;rep++){
   let inds=Array.from({length:d},()=>rep%3===0?0:ri(0,3)),counts=Array(4).fill(0);for(let i of inds)counts[i]++;
   for(let l=0;l<=8;l++){let cnt=counts.slice();cnt[0]+=l;let direct=moment(cnt).div(r(fac(l))),expansion=sum(matches(d).filter(M=>M.every((j,i)=>j<0?inds[i]===0:inds[i]===inds[j])).map(M=>coefficient(d,pairs(M),l)));
     ck("sphere_tensor_coefficients",direct.eq(expansion))}
 }
 for(let d=0;d<=12;d++)for(let k=0;k<=Math.floor(d/2);k++)for(let m=1;m<=4;m++){
   const h=3,w=term(d,k,h,m),prev=term(d,k,h,m-1);
   ck("field_coefficients",w.mul(r(2*m*(4+2*(d-k+m-1)))).eq(prev.mul(r(h*h))));
 }
 for(const h of [2,4,8,16])for(let d=1;d<=16;d++)for(let k=0;k<=Math.floor(d/2);k++){
   const M=7,ws=Array.from({length:M+1},(_,m)=>term(d,k,h,m)),A=sum(ws),em2=sum(ws.map((v,m)=>v.mul(r(m*m)))).div(A);
   ck("ghost_moment",em2.le(r(h*h,4)));
   if(k>0){
     const ap=a(d,k-1,h,M),ratio=ap.div(A);
     ck("split_ratio",ratio.eq(sum(ws.map((v,m)=>v.mul(r(h*h,4+2*(d-k+m))))).div(A)));
     ck("split_ratio",r(h*h,4+2*d+h).le(ratio));
   }
 }
 // All pairings for small fixed multigraph occupations.
 function graph(edges){let n=1+Math.max(...edges.flatMap(e=>e.slice(0,2))),st=Array.from({length:n},()=>[]),ends=[];for(let i=0;i<edges.length;i++){let [u,v,tw]=edges[i],a=2*i,b=a+1;ends.push({v:u,j:st[u].length,opp:b,tw},{v:v,j:st[v].length,opp:a,tw});st[u].push(a);st[v].push(b)}return {n,st,ends,edges}}
 function allMatch(g){let out=[];function rec(a){if(a.length===g.n){out.push(a.slice());return}for(const M of matches(g.st[a.length].length))rec([...a,M])}rec([]);return out}
 function stats(g,M){let seen=new Set,loops=0,odd=0;for(let k=0;k<g.ends.length;k++){if(seen.has(k))continue;let todo=[k],unmatched=0,tw=0;while(todo.length){let i=todo.pop();if(seen.has(i))continue;seen.add(i);let e=g.ends[i];if(!seen.has(e.opp))tw^=e.tw;todo.push(e.opp);let j=M[e.v][e.j];if(j<0)unmatched++;else todo.push(g.st[e.v][j])}if(!unmatched){loops++;odd+=tw}else if(unmatched!==2)throw Error("path ends") }return {loops,odd}}
 const cases=[[[0,1,0],[1,2,0],[2,3,0],[3,0,1]],[[0,1,0],[0,1,0],[1,2,0],[2,3,0],[3,0,1]],[[0,1,0],[1,2,0],[1,2,0],[2,3,0],[3,0,1]],[[0,1,0],[1,2,0],[2,3,0],[3,0,1],[0,2,0]],[[0,1,0],[1,2,0],[2,3,1]]];
 const sizes=[];
 for(const edges of cases){
   const g=graph(edges),ms=allMatch(g),h=2,H=4,Mmax=3,weight=(M,fieldCut)=>prod(M.map(A=>fieldCut?aField(A.length,pairs(A),h,H):a(A.length,pairs(A),h,Mmax))).mul(r(4).pow(stats(g,M).loops));
   let Z=z,Zt=z;
   for(const M of ms){const w=weight(M,true);Z=Z.add(w);if(!stats(g,M).odd)Zt=Zt.add(w)}
   // Direct colored expansion with consistent FIELD-degree cutoff.
   let direct=z,directTw=z;
   for(let code=0;code<4**edges.length;code++){
     let cnt=Array.from({length:g.n},()=>Array(4).fill(0)),sign=1;
     for(let i=0;i<edges.length;i++){let [x,y,t]=edges[i],c=(code>>(2*i))&3;cnt[x][c]++;cnt[y][c]++;if(t&&c>=2)sign=-sign}
     let w=prod(cnt.map(a=>sum(Array.from({length:H+1},(_,l)=>{let b=a.slice();b[0]+=l;return moment(b).mul(r(h).pow(l)).div(r(fac(l)))}))));
     direct=direct.add(w);directTw=directTw.add(w.mul(r(sign)));
   }
   ck("loop_partition_identity",Z.eq(direct)&&Zt.eq(directTw)&&Zt.le(Z));
   for(const M of ms)for(let v=0;v<g.n;v++){
     for(let i=0;i<M[v].length;i++)if(M[v][i]>i){
       let j=M[v][i],M2=M.map(a=>a.slice());M2[v][i]=M2[v][j]=-1;let l=stats(g,M).loops,l2=stats(g,M2).loops;
       ck("split_cycle_or_path",(l2===l||l2===l-1));
       let ratio=a(M[v].length,pairs(M2[v]),h,Mmax).div(a(M[v].length,pairs(M[v]),h,Mmax));
       ck("split_cycle_or_path",weight(M,false).mul(ratio).div(r(4)).le(weight(M2,false)));
     }
   }
   // Conditional on every other vertex matching (stronger than past revealed vertices),
   // sum incoming-stub survival/termination weights and bound preimages.
   for(let v=0;v<g.n;v++){
     let groups=new Map;for(let M of ms){let key=JSON.stringify(M.filter((_,i)=>i!==v));if(!groups.has(key))groups.set(key,[]);groups.get(key).push(M)}
     for(let arr of groups.values())for(let i=0;i<g.st[v].length;i++){
       const d=g.st[v].length,un=arr.filter(M=>M[v][i]<0),pa=arr.filter(M=>M[v][i]>=0),uw=sum(un.map(M=>weight(M,false))),pw=sum(pa.map(M=>weight(M,false))),rat=r(h*h,4+2*d+h);
       const map=new Map;for(let M of pa){let j=M[v][i],a=M[v].slice();a[i]=a[j]=-1;let key=JSON.stringify(a);map.set(key,(map.get(key)||0)+1)}
       ck("preimage_count",[...map.values()].every(n=>n<=d-1));
       ck("conditional_killing",rat.mul(pw).le(r(4*(d-1)).mul(uw)));
     }
   }
   sizes.push({edges:edges.length,matchings:ms.length});
 }
 // Constants and actual graph incidence for thick periodic ribbons.
 for(let b=1;b<=64;b++){
   const K=48*b,ratio=r(4*b*b,4+2*K+2*b),kill=ratio.div(ratio.add(r(4*K)));
   ck("tail_constants",r(1,5000).le(kill));
   ck("tail_constants",r(17*b).le(r(K,2).sub(r(7*b))));
 }
 for(const L of [4,6,8])for(const T of [4,5,8]){
   const edges=[],idx=(x,t)=>((x+L)%L)*T+(t+T)%T;
   for(let x=0;x<L;x++)for(let t=0;t<T;t++){edges.push([idx(x,t),idx(x+1,t),x===L-1?1:0]);edges.push([idx(x,t),idx(x,t+1),0])}
   let G=graph(edges);ck("geometry",G.n===L*T&&G.edges.length===2*L*T&&G.st.every(a=>a.length===4));ck("geometry",G.edges.filter(e=>e[2]).length===T);
 }
 return {status:"PASS",counts:C,total:Object.values(C).reduce((a,b)=>a+b,0),fixed_multigraph_cases:sizes,scope:"Exact rational S^3 field-moment coefficients, finite partial matchings and direct colored expansion with consistent finite field cutoff, cycle/path splitting, conditional kill and multiplicities, arithmetic and thick ribbon incidence. No claim of exact infinite series numerical evaluation, continuous proof audit, Wilson production, or physical mass lower."}
}
const result=suite();if(result.total!==5299)throw Error('count mismatch');console.log(JSON.stringify(result,null,2));
