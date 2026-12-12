// Independent portable check. Node 20+ or a modern JS runtime. No reads or writes.
function check(b,t){ if(!b) throw Error(t) }
const tab=(n,f)=>Array.from({length:n},(_,i)=>f(i))
const sum=a=>a.reduce((s,v)=>s+v,0n)
const dot=(x,y)=>sum(x.map((v,i)=>v*y[i]))
const trans=x=>tab(x[0].length,i=>x.map(row=>row[i]))
const gram=(x,y=x)=>x.map(v=>y.map(w=>dot(v,w)))
const mul=(a,b)=>gram(a,trans(b))
const trace=x=>sum(x.map((v,i)=>v[i]))
const Q=10n**32n
const display=(x,y,dir=0)=>{
  const t=(x*Q+(dir<0?0n:dir>0?y-1n:y/2n))/y
  return String(t/Q)+'.'+String(t%Q).padStart(32,'0')
}
const num=(x,y)=>Number(display(x,y))
const bound=(x,y,m=1n)=>[m*x*Q/y,(m*x*Q+y-1n)/y]
const add=([x,y],[a,b])=>[x+a,y+b]
function seed(n,k,large=false){
  check(Number.isSafeInteger(k)&&Number.isSafeInteger(n)&&n>0&&n<=8192&&k>=0&&k<=n,'require integers 0 <= successes <= trials <= 8192')
  const N=BigInt(n),K=BigInt(k),a=large?707600n:707988n,d=1000000n
  if(d*K<=a*N)return false
  let term=a**N,s=term
  for(let j=N;j>K;j--){
    const x=term*j*(d-a),y=a*(N-j+1n)
    check(x%y===0n,'binomial')
    term=x/y;s+=term
  }
  return 20n*s<=d**N
}
function constants(){
  // Machin's formula and log(2)=2 atanh(1/3). Directed rounding.
  function atan(n){
    let l=0n,h=0n
    for(let k=0n;k<32n;k++){
      const t=Q/((2n*k+1n)*n**(2n*k+1n))
      if(k%2n===0n){l+=t;h+=t+1n}else{l-=t+1n;h-=t}
    }
    return [l,h+Q/(65n*n**65n)+1n]
  }
  const [x,y]=atan(5n),[u,v]=atan(239n)
  const piL=16n*x-4n*v,piH=16n*y-4n*u
  let logL=0n
  for(let k=0n;k<40n;k++)logL+=2n*Q/((2n*k+1n)*3n**(2n*k+1n))
  const logH=logL+40n+18n*Q/(8n*81n*3n**81n)+1n
  check(piL*piL*10000n>142388n*logH*Q,'pi^2/log2')
  let s=1n,f=1n
  for(let k=1n;k<=55n;k++){s=s*k*10000n+142388n**k;f*=k*10000n}
  const e=262n,w=100000000n,a=22063502n,b=22063619n,z=2n**20n
  check(s>1526976n*f && (1526976n-1n)*e>4n*w,'Poisson remainder')
  check(a*(w+e)*piH<=logL*w*w && b*(w-e)*piL>=logH*w*w,'dyadic constants')
  check(((w*w*logH-a*(w-e)*piL)*z+4n*a*w*logH)*10000000n<61n*w*w*logH*z,'uniform error')
  check(a*(6n*z-4n)*707988n*100000n>93724n*z*w*1000000n,'seed 12')
  check(a*(6n*z-4n)*707600n*100000n>93672n*z*w*1000000n,'large seed')
  check(4n*736107n*Q*100000n>93724n*piH*1000000n,'continuous prior')
  check(983926605n**4n*100000n>93724n*10n**36n,'posterior threshold')
  check(seed(1024,750)&&!seed(1024,749)&&seed(1024,749,true)&&!seed(1024,748,true),'fixed sample sizes')
  const bad=[[0n,4n],[1n,3n]]
  check(piH<4n*Q && dot([1n,4n],trans(bad)[0])===4n && mul(bad,bad)[0][1]===12n,'negative eigenvalue')
  return {tilts:21,idealAbsErrorBelow:'0.0000061',sufficient12:'0.707988',sufficientLarge:'0.707600'}
}
function examine(a,r,s,[l,h]){
  // u=r/a^2, v=s/a^3. H bracketed using denominator Q.
  check(l>0n && h<=Q && l<=h,'H range')
  check(h**4n*a**2n<=r*Q**4n,'H^4 <= u')
  check(2n*r**2n*Q<=l*a*(a*r+s),'2u^2 <= H(u+v)')
  check(s**2n<=r**3n,'v <= u^(3/2)')
  return {Hlo:display(l,Q),Hhi:display(h,Q),u:display(r,a*a),v:display(s,a**3n)}
}
function table(k){
  const B=gram(k),C=mul(B,B),a=trace(B),r=trace(C),s=trace(mul(C,B))
  const row=k.map(x=>dot(x,x)),col=trans(k).map(x=>dot(x,x))
  let h=[0n,0n]
  k.forEach((line,i)=>line.forEach((v,j)=>{
    const p=a*v*v,q=row[i]*col[j]
    if(p+q>0n)h=add(h,bound(2n*p*q,a*a*(p+q)))
  }))
  if(r===a*a)h=[Q,Q]
  return examine(a,r,s,h)
}
function exchange(k){
  const B=gram(k),mass=trace(B)**2n,cross=trace(mul(B,B)),d=new Map()
  for(const x of k)for(const y of k){
    const g=new Map()
    x.forEach((v,i)=>{
      const key=String(v)+'/'+String(y[i])
      if(!g.has(key))g.set(key,[v,y[i],0n])
      g.get(key)[2]++
    })
    for(const [v,w,l] of g.values())for(const [r,s,h] of g.values()){
      const a=v*s,b=w*r,key=String(a)+'/'+String(b)
      if(!d.has(key))d.set(key,[a,b,0n])
      d.get(key)[2]+=l*h
    }
  }
  const pairs=[...d.values()]
  check(sum(pairs.map(([a,b,c])=>c*a*a))===mass&&sum(pairs.map(([a,b,c])=>c*b*b))===mass,'normalization')
  check(sum(pairs.map(([a,b,c])=>a*b*c))===cross,'swap affinity')
  check(sum(pairs.map(([a,b,c])=>c*(b>=a?a*a:2n*a*b-b*b)))===cross,'one step integral')
  const den=2n**20n,weights=tab(21,j=>j===0?2n*den:4n*den/2n**BigInt(j))
  check(sum(weights)===6n*den-4n,'prior weights')
  let lo=0n,hi=0n
  for(let j=0;j<=20;j++){
    const r=4n**BigInt(j)
    let h=[0n,0n]
    for(const [a,b,c] of pairs)if(a*b!==0n)h=add(h,bound(a*a*r*b*b,mass*(a*a+r*b*b),c))
    lo+=h[0]*weights[j];hi+=h[1]*weights[j]
  }
  const left=22063502n*lo,div=Q*den*100000000n
  check(left*mass<=cross*div && (cross*div-left*mass)*10000000n<61n*mass*div,'21 priors')
  check(22063619n*(hi+4n*Q)*mass>=cross*div,'upper estimate')
  return {classes:d.size,idealBitLo:display(lo,Q*sum(weights),-1),idealBitHi:display(hi,Q*sum(weights),1),certified:display(left,div,-1)}
}
function three(k){
  const A=gram(k),a=trace(A),four=trace(mul(A,A)),units=10n**27n,roots=new Map()
  function term(w){
    if(roots.has(w))return roots.get(w)
    const n=w*w*units**3n
    let r=0n
    if(n){
      r=1n<<BigInt(Math.ceil(n.toString(2).length/3))
      for(;;){
        const s=(2n*r+n/(r*r))/3n
        if(s>=r)break
        r=s
      }
    }
    check(r**3n<=n&&(r+1n)**3n>n,'integer cube root')
    roots.set(w,r);return r
  }
  let l=0n,h=0n
  for(let i=0;i<k.length;i++)for(let j=0;j<=i;j++)for(let m=0;m<=j;m++){
    const c=(i===j?(m===j?1n:3n):(m===j?3n:6n))
    let y=0n
    for(let t=0;t<k[0].length;t++)y+=term(k[i][t]*k[j][t]*k[m][t])
    l+=c*y**3n;h+=c*(y+BigInt(k[0].length))**3n
  }
  const den=(a*units)**3n
  check(l*(a*a)**3n>=den*(2n*four-a*a)**3n,'triple lower')
  check(h*h*a**6n<=den**2n*four**3n,'triple upper')
  return {G3lower:display(l,den,-1),G3upper:display(h,den,1),cubeClasses:roots.size}
}
function projective(r){
  for(let p=2n;p*p<=r;p++)check(r%p!==0n,'prime')
  const n=r*r+r+1n,d=r+1n,b=1n+BigInt(Math.ceil(Math.sqrt(Number(r))))
  check((b-1n)**2n>=r&&(b-2n)**2n<r,'square root')
  const hs=n*(n-d+2n*b+b*b)+2n*(n+b)+1n
  const l=(n-d+b)**4n,den=hs*hs
  const c=(n+1n)**2n*b*b+(2n*(n+1n)*b+n*b*b)*d*d
  const capD=d*d*n*(n-d)
  const rect=Math.min(1,num(c,capD))
  const rev=(1-1/Number(n))**2*(-Math.log(rect))-Math.log(2)
  if(r===65537n)check(l*100000n>99993n*den&&c*30000n<capD&&rev>9.6,'projective bounds')
  if(r===3n){
    const s=Number(r),pts=[]
    for(let i=0;i<s;i++)for(let j=0;j<s;j++)pts.push([1,i,j])
    for(let i=0;i<s;i++)pts.push([0,1,i])
    pts.push([0,0,1])
    const A=pts.map(x=>pts.map(y=>BigInt(x.reduce((a,v,i)=>a+v*y[i],0)%s===0)))
    check(gram(A).every((row,i)=>row.every((v,j)=>v===1n+(i===j?r:0n))),'projective plane')
  }
  return {order:Number(r),purityLower:num(l,den),rectCap:rect,reverseKLAtLeast:Math.max(0,rev)}
}
function sharp(r){
  const n=r**6n-1n,d=r**5n,g=n/(r-1n),u=r**6n,b=r**3n*u
  const lp=(g-1n-r**3n)/2n,lm=(g-1n+r**3n)/2n,other=(n-g)/2n
  function tp(k){
    let pair=0n
    for(let j=0n;j<=k;j+=2n){
      let c=1n
      for(let h=1n;h<=j;h++)c=c*(k+1n-h)/h
      pair+=2n*c*b**(k-j)*(d*u*u)**(j/2n)
    }
    return (b+d*u+n)**k+lp*(b+r*r*u)**k+lm*(b-r*r*u)**k+other*pair
  }
  const r2=(b+1n)**2n+d*(u+1n)**2n+(n-d-1n)
  check(n*r2===tp(2n),'spectrum')
  const term=(k,f)=>bound(2n*k*k,n*k*k+r2,f)
  const out=examine(n*r2,tp(4n),tp(6n),add(add(term(b+1n,1n),term(u+1n,d)),term(1n,n-d-1n)))
  if(r===2n){
    const pairing=(x,y)=>{let s=0;for(let i=0;i<6;i++)s^=(x>>i)&(y>>(i^1))&1;return s}
    const t=table(tab(63,i=>tab(63,j=>1n+(i===j?b:0n)+u*BigInt(pairing(i+1,j+1)))))
    check(out.u===t.u&&out.v===t.v&&+out.Hlo===+t.Hlo,'incidence check')
  }
  return {r:Number(r),rH:Number(r)*Number(out.Hlo),r4u:num(r**4n*tp(4n),(n*r2)**2n)}
}
function centre(r){
  const n=r**3n,za=r**2n+n-1n,zb=n,za2=r**4n+n-1n,zb2=n
  const p=za+zb,other=za-zb,p2=za2+zb2
  const a=p*p*za2,b=za*za*p2,c=p*p+other*other
  check(c===2n*(za*za+zb*zb),'sector Parseval')
  const gn=p2*4n*za*za,gd=2n*za2*c
  check(a*(za*za+zb*zb)*gn===b*p*p*gd && a<4n*b,'centre correction')
  if(r===65536n)check(1000n*b<251n*a,'one log D fails')
  return {r:Number(r),fullToNeutral:num(b,a)}
}
function archive(){
  // Public audit51/data.json, pinned in REUSE.md.
  const data={"sha":["46da4f1aaebd0d86439ee92a252ad914d4804ff560bc667bc27338f23fdde8d0","a2ea9752c54d26c9f0a9cbe5dc3d5c553ecbce88a7fbe0531831859f23c955b3","e55fa193b6f6032d53232d7882a3afaa17a4e1b5390070e1a970a17aaf547b9e","fcce8a1429e10d4e6bc9d639f23c3fb940da698181db4c4e444a25b8eedb1804"],"banks":{"mixed_paired_spatial_affinity_data":"b1776b2b5d8ae88108193ed0dafa3097f3aa558124e3ef3aa450a1f53a0b78bd","mixed_paired_spatial_affinity_clone_data":"ed7585d0561c4ee8331bc1897066bfda58d846f843ada0ba4eb95b9ca4de7375","mixed_paired_spatial_coupled_probe_data":"1d9faf3192cb809f2299db4e9be4a6f91bf5defcddbe08cf6c1c19de467a013f"},"roots":[[0,3131,-0.000390563955147878,0.0004326505277286926,0.000005774339597058408,-0.0000034942429477973074],[1,2934,0.0000556382362261876,-0.00007544309165703078,-0.000001260640963137983,-1.168596314097192e-8],[2,851,0.0000066691986283276985,0.0014223378821771515,-7.685046166001017e-8,2.3320540854358189e-7],[3,1297,-0.0005470249648606327,0.0003175847586433815,-0.0000054396278957383455,-4.090074740347896e-7],[4,324,0.0000025351943326973297,-0.00015896801766537998,-1.5962860347285733e-7,2.9029130016693944e-9],[5,1795,0.0006024938318197788,0.0012981852560581876,-0.00004918545115937043,-1.5440895029286696e-7],[6,805,0.002216371423182154,0.0022971119144789163,0.000036652823189834136,3.1469561880931427e-7],[7,3389,0.00011178559949266471,-0.0001247206848205958,1.0417878629371361e-7,-1.1422234344543936e-8],[8,2993,0.0002299838549551021,-0.0011553269411082939,-0.00000403914848777044,-0.000035037040923032456],[9,2780,0.00017430716937989922,0.0011312868659815248,-2.571953970711891e-7,-7.168253738690579e-7],[10,3172,-0.0020088779032850696,-0.0013233263152678666,-0.00002890111577393513,0.00000632353294906748],[11,764,-0.00023935927996219424,0.0004325951250070004,3.947940117621687e-7,-9.826619376395484e-8],[12,3413,-0.00009444430364203043,-0.0000795495687446014,1.8941404851659197e-8,2.47679962716201e-8],[13,2844,0.0007180674305931528,0.00045487934995825177,-4.921683737677931e-7,4.583839095627038e-7],[14,2788,-0.00026871878013228796,-0.00014459951410079056,3.1149672538889785e-7,-2.221262552078788e-7],[15,2897,-0.0007064645152746693,-0.0003336923036275762,0.000002958029883433467,-0.00000502740921094748],[16,3229,-0.00003906909435247259,-0.00015722731338118026,-5.975751405894221e-9,6.485406196481439e-8],[17,1099,-0.0006375768945601508,-0.00042564334433642647,0.0000021044173908781838,0.0000028487498395788115],[18,557,-0.00020555644163145896,0.00007318560817990936,-8.777611877712164e-8,-1.1145231642427498e-7],[19,1371,0.000053018121416672783,0.0009183303088839391,-0.000002729300981463797,0.000004361533120029596],[20,2395,0.0009714402301278369,-0.0007835998945499308,-0.000002621140413012305,0.000006876075511556257],[21,2588,0.00028760504944509176,-0.0001578185398274879,2.1580457897271823e-7,-0.0000027291440656100085],[22,2985,0.0007920576059580927,-0.000565979263189933,3.492821716078393e-7,0.0000045460186713433455],[23,2317,0.0005543434537686629,-0.0007402284050259831,0.0000022954097845704784,0.000006262689547096417]],"chains":[[[166,172,42,4],[142,180,58,4],[204,146,34,0],[174,168,40,2],[172,170,42,0],[194,152,34,4],[138,186,54,6],[214,136,30,4],[150,182,40,12],[170,168,44,2],[156,174,50,4],[180,156,46,2],[186,154,42,2],[162,148,64,10],[236,128,20,0],[212,148,24,0]],[[252,322,178,16],[280,362,110,16],[466,259,38,5],[457,238,65,8],[287,327,139,15],[379,304,83,2],[363,336,65,4],[324,335,102,7],[406,276,82,4],[436,292,40,0],[347,328,87,6],[378,318,70,2],[400,312,54,2],[359,336,69,4],[353,322,89,4],[320,330,110,8]],[[226,350,164,28],[246,392,110,20],[442,278,40,8],[440,228,92,8],[224,334,180,30],[356,308,96,8],[354,314,96,4],[258,400,100,10],[376,290,96,6],[426,294,48,0],[316,350,96,6],[328,364,70,6],[402,316,50,0],[360,336,68,4],[314,340,106,8],[282,350,120,16]]],"equal":[14,12,66,69,24,42,31,27,46,51,29,34,42,34,32,25]}
  const r=data.roots.map(([i,rank,a,b,c,d],j)=>{
    check(i===j&&rank>=0&&rank<=3457,'root list')
    return ((a+b)/2+c+d)/2
  })
  const mean=r.reduce((a,b)=>a+b,0)/24
  const se=Math.sqrt(r.reduce((s,a)=>s+(a-mean)**2,0)/(23*24))
  const upper=3457*(mean+1.713871527747*se)
  check(Math.abs(upper-.568582712)<1e-8,'old budget')
  function labels(skip=-1){
    const keep=a=>a.filter((_,i)=>i!==skip)
    const n=BigInt(skip<0?16:15)
    const raw=tab(4,i=>sum(keep(data.chains[0]).map(row=>BigInt(row[i]))))
    const d=n*384n,hits=sum(keep(data.equal).map(x=>BigInt(x)))
    const cap=num(raw[0]**2n*n*192n,d*d*8n*hits)
    const pop=i=>(i&1)+((i>>1)&1)+((i>>2)&1),counts=[1n,3n,3n,1n]
    const prob=tab(8,i=>tab(8,j=>raw[pop(i^j)]*3n/counts[pop(i^j)])),norm=24n*d
    check(sum(prob.flat())===norm,'orbit counts')
    const k=prob.map(row=>row.map(v=>Math.sqrt(num(v,norm))))
    let h=[0n,0n]
    for(const p of prob.flat())h=add(h,bound(2n*p,64n*p+norm))
    const H=num(h[0],Q)
    let coarse=0
    for(const row of k)for(const col of k)coarse+=row.reduce((s,x,i)=>s+x*col[i],0)**2
    const out={hist:raw.map(Number),longSame:Number(hits),H,H4:H**4,coarse,cap}
    if(skip<0){
      let b=0n
      for(let i=0;i<8;i++)for(let j=0;j<8;j++)for(let l=0;l<8;l++)for(let f=0;f<8;f++){
        const a=prob[i][j]*prob[l][f],c=prob[i][f]*prob[l][j]
        for(let t=0;t<=20;t++){
          const r=4n**BigInt(t)
          b+=Q*(t===0?2n:4n)*a*r*c/((2n**BigInt(t))*norm**2n*(a+r*c))
        }
      }
      out.coarseBit=num(b*2n**20n,Q*(6n*2n**20n-4n))
      out.coarseBitLower=num(22063502n*b,100000000n*Q)
      check(out.coarseBitLower<coarse&&coarse-out.coarseBitLower<.0000061,'coarse estimate')
    }
    return out
  }
  const obs=labels(),del=tab(16,j=>labels(j))
  check(obs.longSame===578&&obs.cap===.1435546875&&Math.abs(obs.coarse-.5947964)<1e-7,'four points')
  const contrast=del.map(o=>o.H4-o.cap),avg=contrast.reduce((a,b)=>a+b)/16
  const jack=Math.sqrt(15/16*contrast.reduce((s,a)=>s+(a-avg)**2,0))
  return {prefix265:{mean,se,upper,excess:upper/.03243},winding51:{...obs,minLeaveOne:Math.min(...contrast),maxLeaveOne:Math.max(...contrast),jack}}
}
// Equal nominal arcs, with a total empty length removed only at one kind of join.
function arcBounds(powers){
  const gcd=(a,b)=>b===0n?a:gcd(b,a%b)
  const reduced=(n,d)=>{const g=gcd(n,d);return [n/g,d/g]}
  const step=(a,b)=>reduced(a[0]*b[0],a[1]*b[1])
  const ratio=(x,y)=>x[0]*y[1]<=y[0]*x[1]?x:y
  const ones=n=>tab(n,()=>tab(n,()=>1n))
  function test(R,d){
    const t=16*d,p=2*Math.ceil(R/(8*d)),m=p/2,r=4*d*p-R
    const k=Math.floor(r/m),e=r-k*m,joins=tab(m,i=>2*d-k-(i===0?e:0))
    check(t<=R && joins.every(a=>a>=0) && joins.reduce((a,b)=>a+b)+6*d*m===R,'padded geometry')
    const Z=trace(powers[R]),D=powers[R].map((row,i)=>row[i]),K=powers[2*d],F=K.length
    const mass=D.reduce((a,b)=>a*b/gcd(a,b),1n)
    const G=K.map((row,i)=>row.map((a,j)=>(a*Z)**2n*(mass/D[i])*(mass/D[j])))
    const spectral=l=>{
      let v=ones(F),hi=null
      for(let q=0;q<9;q++){
        const z=mul(mul(powers[l],v),K)
        const y=z.map((row,i)=>row.map((a,j)=>a*G[i][j]))
        let u=[0n,1n]
        for(let i=0;i<F;i++)for(let j=0;j<F;j++){
          if(y[i][j]*u[1]>u[0]*v[i][j]) u=[y[i][j],v[i][j]]
        }
        for(let i=0;i<F;i++)for(let j=0;j<F;j++) check(y[i][j]*u[1]<=u[0]*v[i][j],'positive vector')
        const f=reduced(u[0],u[1]*mass**2n)
        hi=hi===null?f:ratio(hi,f)
        // Use a fresh, strictly positive 32-decimal vector. Only the row tests certify.
        const Y=y.flat().reduce((a,b)=>a>b?a:b)
        v=y.map(a=>a.map(b=>1n+b*Q/Y))
      }
      return hi
    }
    const cache=new Map([...new Set(joins)].map(l=>[l,spectral(l)]))
    const [n,h]=joins.map(l=>cache.get(l)).reduce(step,[1n,Z])
    // exp(2 Lambda) <= (n/h)^(1/m). J uses the ordinary R-circle normalization.
    const a=trace(powers[t])*trace(powers[2*R-t]),b=Z*Z,z=BigInt(m)
    check(a**z*h<=b**z*n && n>=h,'homogeneous arc bound')
    let low=Q,high=2n*Q
    while(high**z*h<n*Q**z)high*=2n
    while(low+1n<high){const mid=(low+high)/2n;if(mid**z*h>=n*Q**z)high=mid;else low=mid}
    return {R,t,p,joins,expJlower:display(a,b,-1),expJupper:display(a,b,1),exp2CostUpper:display(high,Q)}
  }
  return [[32,1],[34,1],[38,1],[40,1],[46,1],[64,2],[68,2],[72,2]].map(x=>test(...x))
}

function pressure83(powers,groups){
  for(const group of groups){
    let bag=new Set(group.map(g=>g.join(',')))
    check(bag.size===group.length,'distinct maps')
    for(const g of group){
      check(new Set(g).size===32,'bijective')
      for(const h of group)check(bag.has(g.map(i=>h[i]).join(',')),'closed action')
      for(let i=0;i<32;i++)for(let j=0;j<32;j++)check(powers[1][g[i]][g[j]]===powers[1][i][j],'common symmetry')
    }
  }
  // Short and long arcs have lengths b and c=R-b in original lattice steps.
  const root=n=>{let u=1n;while(u*u<n)u*=2n;let l=u/2n;while(l+1n<u){const m=(l+u)/2n;if(m*m<n)l=m;else u=m}return u}
  const close=x=>display(x,Q)
  const ceild=(n,d)=>(n+d-1n)/d
  const logs=(n,d)=>{
    check(n>=d && 2n*n<5n*d,'log range')
    const lo=(n-d)*Q/(n+d),hi=ceild((n-d)*Q,n+d)
    let a=lo,b=hi,v=0n,w=0n
    for(let i=1n;i<127n;i+=2n){
      v+=2n*a/i; w+=ceild(2n*b,i)
      a=a*lo*lo/(Q*Q);b=ceild(b*hi*hi,Q*Q)
    }
    w+=ceild(2n*b*Q*Q,127n*(Q*Q-hi*hi))
    return [v,w]
  }
  function pair(R,t){
    const b=t/2,c=R-b,Z=trace(powers[R]),D=powers[R].map((r,i)=>r[i])
    function cost(k){
      const a=powers[k],h=powers[R-k]
      let v=[-Q,-Q],total=0n
      for(let i=0;i<a.length;i++){
        let row=0n
        for(let j=0;j<a.length;j++){
          const l=a[i][j]*h[j][i]
          row+=l;v=add(v,bound(l*l,D[i]*D[j]))
        }
        check(row===D[i],'one-circle marginal');total+=row
      }
      check(total===Z,'normalization')
      return v
    }
    const x=cost(b),y=cost(R/2),u=trace(powers[t])*trace(powers[2*R-t]),v=Z*Z
    check(x[0]>y[1] && x[0]*u>(u-v)*Q,'angle')
    const eta=root(y[1]*Q)
    const [jl,jh]=logs(u,v)
    check(eta<Q && eta**2n>=y[1]*Q,'midpoint')
    const hi=ceild((x[1]-y[0])*Q*Q,(Q-eta)**2n)
    check((x[0]-y[1])*Q*Q>jh*(Q-root(y[0]*Q)+1n)**2n,'departure')
    const grp=groups.map(group=>{
      const r=BigInt(group.length),orbits=tab(32,j=>group.map(g=>g[j]))
      const get=k=>{
        let v=[-Q,-Q]
        for(let i=0;i<32;i++)for(let j=0;j<32;j++){
          const entry=l=>sum(orbits[j].map(h=>powers[l][i][h]**2n))
          v=add(v,bound(entry(k)*entry(R-k),r*r*D[i]*D[j]))
        }
        return v
      }
      const a=get(b),d=get(R/2)
      check(d[0]>=0n && a[0]>d[1]&&a[0]*u>(u-v)*Q,'sector compression')
      check(a[1]-d[0]<x[0]-y[1]&&d[1]<y[0],'strict symmetry improvement')
      const rlo=root(d[0]*Q),rhi=root(d[1]*Q),z=ceild((a[1]-d[0])*Q**2n,(Q-rhi)**2n)
      check((a[0]-d[1])*Q**2n>jh*(Q-rlo+1n)**2n&&z<hi,'sector departure')
      return {size:group.length,xiUpper:close(a[1]),midUpper:close(d[1]),Jupper:close(z)}
    })
    const succ=x[1]<Q?close(Q-x[1]):null
    return {R,t,grp,chiUpper:close(x[1]),midChiUpper:close(y[1]),midNormUpper:close(eta),expNegJlower:succ,Jlo:close(jl),Jhi:close(jh),departureUpper:close(hi)}
  }
  // Two conditional copies. All weights here refer to rows [a,b],[b,a].
  const a=200001n,b=200000n,c=31n,d=1n,s=a+b+c+d
  const h=c+d,correct=(a-b)+(c-d)
  const cap=2n*(h*(a*a+b*b)+(a+b)*(a*a-b*b))
  check(correct*(a*a+b*b)<cap && (a-b)*s+(c-d)*s>0n,'replica bound')
  const abs=x=>x<0n?-x:x
  const law=[]
  for(const [u,v] of [[a,b],[c,d]]){
    const B=[[u,v],[v,u]],row=B.map(sum),col=trans(B).map(sum),tot=sum(row)
    let imbalance=0n,top=0n
    for(let i=0;i<2;i++)for(let j=0;j<2;j++){
      imbalance+=abs(B[i][j]*tot-row[i]*col[j])
      let marginal=0n,redistributed=0n
      for(let k=0;k<2;k++)for(let h=0;h<2;h++){
        const raw=B[i][j]*B[k][h],cross=B[k][j]*B[i][h]
        check(raw*v*v<=cross*u*u&&cross*v*v<=raw*u*u,'two-copy ratio')
        if(raw*v*v===cross*u*u)top++
        marginal+=raw;redistributed+=cross
      }
      check(marginal===B[i][j]*tot && redistributed===row[i]*col[j],'both marginals')
    }
    check(imbalance===4n*(u+v)*(u-v)&&top===2n,'marginal variation')
    law.push(imbalance/(2n*tot))
  }
  check(law[0]+law[1]===correct,'averaged variation')
  const cells=[]
  for(const [beta,lim] of [[2299188n,2673n],[2510363n,3187n]]){
    const A=6914n*beta*beta*(2n*7404n+6n)**2n, H=10n**12n*7404n**4n
    check(A<H,'small exponent')
    const s=2n*A*(3n*H-A)+3n*A*A,rat=2n*H*(3n*H-A)
    check(1000000n*s<lim*rat,'bin accuracy')
    cells.push({beta:Number(beta)/1e6,diameter:'1/7404',M:3457,expOmegaMinusOneUpper:display(s,rat,1)})
  }
  check(correct*((a+b)**2n+h**2n)>s*((a-b)*(a+b)+(c-d)*h),'bias on pin')
  const copies={tv:display(correct,s),upper:display(cap,s*(a*a+b*b),1),
    rareTV:display(c-d,h),wrongSquaredCondition:display((a-b)*(a+b)+(c-d)*h,(a+b)**2n+h**2n)}
  // A strictly positive 160001 x 160001 matrix evaluated by its five orbits.
  function obstruction(){
    const n=16n,m=10000n,N=n*m,k=10n**12n,L=10n*k+2n,R=7n*k+1n+N
    const p=[{A:1n,B:0n,C:1n,u:1n,v:1n}]
    for(let i=1;i<=22;i++){
      const {A,B,C,u,v}=p[i-1]
      p.push({A:L*A+N*B,B:A+R*B,C:N*B+R*C,u:u*(6n*k+1n),v:v*(k+1n)})
      check(p[i].B===L*B+C,'symmetric')
    }
    function at(i,x,y){
      const {C,u,v}=p[i],r=n*x-1n,s=m*y-1n
      const t=C+r*u+s*v+r*s
      check(t>0n&&t%N===0n,'orbit positivity');return t/N
    }
    const z=i=>p[i].A+N*at(i,1n,1n)
    const D=p[12].A,E=at(12,1n,1n)
    let b=add(bound((p[1].A*p[11].A)**2n,D*D),bound((p[1].B*p[11].B)**2n,D*E,2n*N))
    let diag=p[1].B*p[11].B
    for(const i of [0n,1n])for(const j of [0n,1n]){
      const w=(i?1n:n-1n)*(j?1n:m-1n),v=at(1,i,j)*at(11,i,j)
      diag+=w*v
      b=add(b,bound(v*v,E*E,w*N))
    }
    check(diag===E&&D===p[1].A*p[11].A+N*p[1].B*p[11].B,'orbit diagonal')
    check(b[1]<44n*Q && z(2)*z(22)>97n*z(12)**2n,'wrong global shortcut')
    return {onePlusChiUpper:display(b[1],Q,1),expJLower:display(z(2)*z(22),z(12)**2n,-1)}
  }
  return {copies,cells,obstruction:obstruction(),cases:[[8,2],[8,4],[12,4],[20,4],[24,8],[24,12],[36,4],[36,18]].map(x=>pair(...x))}
}

function run(){
  let count=0,state=836501
  function rand(){state=(Math.imul(state,1664525)+1013904223)>>>0;return state}
  for(let n=2;n<=8;n++)for(let m=2;m<=7;m++)for(let i=0;i<12;i++){
    const k=tab(n,()=>tab(m,()=>BigInt(rand()%19)))
    k[0][0]=1n;table(k);count++
  }
  const blind=table(tab(12,i=>tab(12,j=>i===j?1001n:1n))),erased=table([[1n]])
  check(+blind.u<.084&&+erased.Hlo===1,'erasure')
  // 2 x 2 spatial torus, both orientations represented by positive links.
  const e=tab(8,k=>[k>>1,(k>>1)^(k%2===0?2:1)])
  const vs=tab(32,i=>tab(8,k=>k<3?1:1-2*((i>>(k-3))&1)))
  const gs=tab(8,j=>{const s=tab(4,i=>i===0?1:1-2*((j>>(i-1))&1));return e.map(([a,b])=>s[a]*s[b])})
  check(new Set(vs.flatMap(v=>gs.map(g=>g.map((x,i)=>x*v[i]).join(',')))).size===256,'tree')
  const mags=vs.map(v=>tab(4,i=>v[2*i]*v[2*i+1]*v[2*(i^2)+1]*v[2*(i^1)]).reduce((a,b)=>a+b))
  const exps=vs.map((v,i)=>vs.map((w,j)=>gs.map(g=>{
    const score=g.map((x,k)=>x*v[k]*w[k]).reduce((a,b)=>a+b)+(mags[i]+mags[j])/2
    check(score>=-12&&score<=12&&score%2===0,'Z2 exponent')
    return (score+12)/2
  })))
  const kernel=x=>{const t=tab(13,i=>x**BigInt(i));return exps.map(row=>row.map(arr=>sum(arr.map(i=>t[i]))))}
  function polys(){
    const pair=x=>{
      const a=gram(kernel(x)),b=gram(a)
      return [sum(b.map(row=>dot(row,row))),trace(b)**2n]
    }
    // At y=1 each trace of length n is 256^n. All coefficients at X=y-1
    // are bounded by 2^(64+96)=2^160. Read them independently in base 2^161.
    const base=1n<<161n
    const [v,w]=pair(1n+base).map(a=>tab(97,i=>(a>>BigInt(161*i))&(base-1n)))
    check(v[0]===2n**64n&&w.every(x=>x>0n),'denominators')
    check(v[0]===w[0]&&v[96]*4n===w[96],'endpoints')
    const sign=x=>x<0n?'-':x>0n?'+':'0'
    const signs=v.slice(1).map((x,i)=>sign(x*w[i]-v[i]*w[i+1])).join('')
    check(signs==='0'.repeat(7)+'-'.repeat(86)+'0'.repeat(3),'monotonicity')
    const poly=v.map((x,i)=>100000n*x-93724n*w[i])
    check(poly.map(sign).join('')==='+'.repeat(50)+'-'.repeat(47),'one crossing')
    const at=(p,x)=>p.reduceRight((a,z)=>a*x+z,0n)
    for(let i=0n;i<=96n;i++){
      const [l,r]=pair(i+1n)
      check(l===at(v,i)&&r===at(w,i),'97-point verification')
    }
    const unit=10n**15n,lower=2700486720301871n
    const cut=j=>sum(poly.map((z,i)=>z*(j-unit)**BigInt(i)*unit**BigInt(96-i)))
    check(cut(lower)>0n && cut(lower+1n)<0n,'threshold bracket')
    return {degree:96,evaluations:97,adjacentRatioSigns:signs,thresholdSigns:poly.map(sign).join(''),low:display(lower,unit),high:display(lower+1n,unit)}
  }
  // Orbital maps for two centre sheets, translations, and exchange of the axes.
  const orbits=new Map()
  vs.forEach((v,i)=>gs.forEach(g=>orbits.set(g.map((x,j)=>x*v[j]).join(','),i)))
  const maps=tab(32,n=>vs.map(v=>{
    const tr=(n>>2)&3,sw=(n>>4)&1
    const out=tab(8,k=>{
      const site=k>>1,axis=k&1
      const s=(sw?((site&1)<<1)|((site&2)>>1):site)^tr
      const sign=((n>>(axis))&1)&&((site>>(1-axis))&1)?-1:1
      return sign*v[2*s+(axis^sw)]
    })
    return orbits.get(out.join(','))
  }))
  const T=kernel(3n),powers=[tab(32,i=>tab(32,j=>BigInt(i===j)))]
  while(powers.length<=112)powers.push(mul(T,powers.at(-1)))
  const circles=[4,8,12,20,24].map(time=>{
    const k=powers[time/2],out=table(k)
    check(display(trace(powers[time*2]),trace(powers[time])**2n)===out.u,'Z2 pair')
    check(display(trace(powers[time*3]),trace(powers[time])**3n)===out.v,'Z2 triple')
    return {time,...out,...exchange(k),...three(k)}
  })
  const closure=-Math.log(Number(circles[0].u))+11/12*Math.log(Number(circles[2].u))
  check(Math.abs(closure-.162222375127)<1e-10,'round 61')
  return {integerTables:count,uniform:exchange([[1n]]),corners:exchange([[9n,1n],[1n,9n]]),blind,erased,grid:constants(),data:archive(),
    sectors:[2n,4n,8n,64n,65536n].map(centre),projective:[3n,31n,257n,65537n].map(projective),
    arcs:arcBounds(powers),oneCircle:pressure83(powers,[maps.slice(0,4),maps]),Z2:circles,polynomials:polys(),C12_4:closure,incidence:[2n,4n,16n,256n,4096n,65536n].map(sharp)}
}
function main(args){
  if(args.length===0)return run()
  check(args.length===3&&['12','large'].includes(args[0]),'usage: node check.mjs [12|large trials successes]')
  const [design,n,k]=args
  return {design,trials:Number(n),successes:Number(k),passed:seed(Number(n),Number(k),design==='large'),scope:'Preselected size and design, iid equilibrium roots, full endpoint labels, independent 21-prior bits, one-sided 0.05. No inference for arbitrary chains or coarse reports.'}
}
console.log(JSON.stringify(main(process.argv.slice(2)),null,2))
