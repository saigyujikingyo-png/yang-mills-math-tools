// Node >=18. Exact finite controls; not an analytical proof verifier.
function run(){
const counts={geometry_cases:0,reservoir_conflict_pairs_checked:0,pair_blocks_checked:0,product_fibre_checks:0,conditional_rejection_checks:0,trace_purity_checks:0,trace_backwards_checks:0,chebyshev_grid_checks:0};
let report=[];
for(const [b,nc] of [[4,3],[5,3],[6,3],[8,3]]){
 let L=b*nc,V=L**3,ne=3*V;const id=(x,y,z,d)=>3*((((z+L)%L)*L+(y+L)%L)*L+(x+L)%L)+d;const step=(p,d)=>p.map((x,i)=>(x+(i===d?1:0))%L),edge=(p,d)=>id(...p,d);
 let active=new Uint8Array(ne),pathEdge=new Uint8Array(ne),blocks=[],paths=[];
 for(let z=0;z<L;z+=b)for(let y=0;y<L;y+=b)for(let x=0;x<L;x+=b)for(let d=0;d<3;d++){
  let p=[x,y,z],ls=[];for(let j=0;j<b;j++){let e=edge(p,d);if(pathEdge[e])throw Error("duplicate path edge");pathEdge[e]=1;ls.push(e);if(j>0&&j<b-1)active[e]=1;p=step(p,d)}
  paths.push(ls);for(let j=0;j<b-1;j++)blocks.push([ls[j],ls[j+1]]);
 }
 for(let e=0;e<ne;e++)if(!pathEdge[e])blocks.push([e]);
 let adj=Array.from({length:ne},(_,i)=>new Set([i]));
 for(let z=0;z<L;z++)for(let y=0;y<L;y++)for(let x=0;x<L;x++)for(let d=0;d<3;d++)for(let f=d+1;f<3;f++){
  let p=[x,y,z],sq=[edge(p,d),edge(p,f),edge(step(p,d),f),edge(step(p,f),d)];
  for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){
   counts.reservoir_conflict_pairs_checked++;if(active[sq[i]]&&active[sq[j]])throw Error("reservoir conflict");
   adj[sq[i]].add(sq[j]);adj[sq[j]].add(sq[i]);
  }
 }
 let memberships=Array.from({length:ne},()=>[]);blocks.forEach((bl,i)=>bl.forEach(e=>memberships[e].push(i)));let mx=0,colors=new Int16Array(blocks.length).fill(-1),maxcolor=0;
 blocks.forEach((bl,i)=>{let near=new Set();for(let e of bl)for(let f of adj[e])for(let j of memberships[f])if(j!==i)near.add(j);
 if(near.size>51)throw Error("degree");mx=Math.max(mx,near.size);let used=new Set([...near].map(j=>colors[j]));let c=0;while(used.has(c))c++;colors[i]=c;maxcolor=Math.max(maxcolor,c+1);counts.pair_blocks_checked++;});
 report.push({b,L,paths:paths.length,internal_edges:active.reduce((a,v)=>a+v,0),blocks:blocks.length,actual_max_conflict_degree:mx,greedy_colors:maxcolor});counts.geometry_cases++;
}
// Q8 representation +/-1,+/-i,+/-j,+/-k; exact group algebra.
function mul(a,b){let s=(a>=4?-1:1)*(b>=4?-1:1),x=a%4,y=b%4;if(x===0)return y+(s<0?4:0);if(y===0)return x+(s<0?4:0);if(x===y)return s>0?4:0;let z=6-x-y;if((x===1&&y===2)||(x===2&&y===3)||(x===3&&y===1)){}else s=-s;return z+(s<0?4:0)}
function inv(a){for(let b=0;b<8;b++)if(mul(a,b)===0&&mul(b,a)===0)return b;throw Error("inverse")}
for(let x=0;x<8;x++)for(let y=0;y<8;y++)for(let z=0;z<8;z++)for(let g=0;g<8;g++){
 const c=mul(mul(x,y),z),xx=mul(x,g),yy=mul(inv(g),y);
 if(mul(mul(xx,yy),z)!==c||mul(xx,yy)!==mul(x,y))throw Error("product");counts.product_fibre_checks++;
}
for(let seed=1;seed<=12;seed++){
 const w=[0,1,2].map(j=>Array.from({length:8},(_,i)=>BigInt(1+(seed*(i+3)+7*j*i+j*j)%13)));
 for(let p=0;p<8;p++){
  let direct=0n,proposed=0n;
  for(let x=0;x<8;x++)for(let y=0;y<8;y++){
   let z=mul(inv(mul(x,y)),p);if(mul(mul(x,y),z)!==p)throw Error("solve");
   proposed+=w[0][x]*w[1][y]*w[2][z];
   for(let k=0;k<8;k++)if(mul(mul(x,y),k)===p)direct+=w[0][x]*w[1][y]*w[2][k];
   counts.conditional_rejection_checks++;
  }if(direct!==proposed)throw Error("conditional law");
 }
}
function gcd(a,b){a=a<0n?-a:a;while(b){[a,b]=[b,a%b]}return a}
class Q{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(d===0n)throw Error("zero");if(d<0n){n=-n;d=-d}let g=gcd(n,d);this.n=n/g;this.d=d/g}a(b){return new Q(this.n*b.d+b.n*this.d,this.d*b.d)}s(b){return new Q(this.n*b.d-b.n*this.d,this.d*b.d)}m(b){return new Q(this.n*b.n,this.d*b.d)}v(b){return new Q(this.n*b.d,this.d*b.n)}p(k){return new Q(this.n**BigInt(k),this.d**BigInt(k))}le(b){return this.n*b.d<=b.n*this.d}eq(b){return this.n===b.n&&this.d===b.d}}
const q=n=>new Q(n),O=q(1),Z=q(0),sum=a=>a.reduce((x,y)=>x.a(y),Z);
for(let seed=1;seed<=40;seed++){
 let ev=Array.from({length:7},(_,i)=>new Q(1+(seed*3+7*i+i*i)%18,20)),S=j=>sum(ev.map(x=>x.p(j))),u=j=>O.s(O.a(S(2*j)).v(O.a(S(j)).p(2)));
 for(let j=1;j<=12;j++){let s=S(j),uj=u(j);if(!uj.v(q(2)).le(s)||!s.le(uj.v(q(2).m(O.s(uj).p(2)))))throw Error("purity");counts.trace_purity_checks+=2;
  for(let b=1;b<=4;b++){let v=u(j+b),r=S(j+b).v(s);if(!r.le(v.v(uj.m(O.s(v).p(2))))||!v.m(O.s(uj).p(2)).v(uj).le(r))throw Error("ratio");counts.trace_purity_checks+=2;
    for(let k=1;k<=j;k++){if(!S(j+b).v(S(k)).p(b).le(r.p(j+b-k)))throw Error("convexity");counts.trace_backwards_checks++}
  }
 }
}
function T(n,x){let a=O,b=x;if(n===0)return a;for(let i=1;i<n;i++)[a,b]=[b,q(2).m(x).m(b).s(a)];return b}
for(let D=1;D<=8;D++)for(let cap of [new Q(1,4),new Q(1,2),new Q(3,4)]){let den=T(D,q(2).v(cap).s(O)).p(2),delta=O.v(den);for(let i=0;i<=40;i++){let x=cap.m(new Q(i,40)),p=T(D,q(2).m(x).v(cap).s(O)).p(2).v(den);if(!Z.le(p)||!p.le(delta))throw Error("chebyshev");counts.chebyshev_grid_checks++}}
return {counts,geometry:report,total_finite_assertions:Object.values(counts).reduce((a,b)=>a+b,0),failures:0,scope:"Exact finite spatial incidence checks, Q8 group/disintegration toy checks, rational positive-spectrum and Chebyshev grid controls. No Wilson path simulation, no proof of uniform fibre gap, no full trace ratio data."};
}
console.log(JSON.stringify(run(),null,2));
