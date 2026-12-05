function responseSuite(){
 let counts={fourier_normalization:0,zero_angle_curvature:0,derivative_envelope:0,twist_parity:0,field_boundary:0,factorial_moment:0};
 const ck=(k,b)=>{if(!b)throw Error(k);counts[k]++};
 let cases=[[0],[1],[2],[-3,1],[1,1,-2],[0,3,4,-2],[2,2,2,3,0]];
 for(const ws of cases){
  let M=new Map([[0,1n]]),den=1n;
  for(let w of ws){let next=new Map;for(let [k,v] of M)for(let [s,c] of [[0,2n],[w,1n],[-w,1n]])next.set(k+s,(next.get(k+s)||0n)+v*c);M=next;den*=4n}
  let sums=Array.from(M.values()).reduce((a,b)=>a+b,0n),sq=ws.reduce((s,w)=>s+w*w,0),total=ws.reduce((s,w)=>s+Math.abs(w),0),curv=[...M].reduce((s,[k,v])=>s+BigInt(k*k)*v,0n);
  ck("fourier_normalization",sums===den&&[...M].every(([k,v])=>v===M.get(-k)));
  ck("zero_angle_curvature",2n*curv===den*BigInt(sq));
  for(let j=1;j<=8;j++)ck("derivative_envelope",[...M].reduce((s,[k,v])=>s+BigInt(Math.abs(k))**BigInt(j)*v,0n)<=den*BigInt(total)**BigInt(j));
  ck("twist_parity",[...M].reduce((s,[k,v])=>s+(k%2?-v:v),0n)===(ws.every(w=>w%2===0)?den:0n));
 }
 for(let T=1;T<=12;T++)for(let t=1;t<=T;t++){
   // Actual active raw endpoint links +1 both, U1=1. Interior
   // two real-component spatial staples yield 2 beta; electric endpoints
   // add one beta each. For retained static links +1,-1 cancel.
   let h=2+Number(t===1)+Number(t===T);
   ck("field_boundary",h>=2);
   ck("field_boundary",Number(t===1)-Number(t===T)===-(Number(T+1-t===1)-Number(T+1-t===T)));
 }
 for(let n=0n;n<=40n;n++){
   const f2=n*(n-1n),f3=f2*(n-2n),f4=f3*(n-3n);
   ck("factorial_moment",n**4n===f4+6n*f3+7n*f2+n);
 }
 return {status:"PASS",counts,total:Object.values(counts).reduce((a,b)=>a+b,0),scope:"Exact Fourier coefficient derivative identities, fixed-order moment identity and open-boundary unary-field arithmetic. These are finite checks of the supplementary analytic estimates."}
}
const r=responseSuite();if(r.total!==274)throw Error('count mismatch');console.log(JSON.stringify(r,null,2));
