function suite2(){
 class R{constructor(a,b=1){a=BigInt(a);b=BigInt(b);if(!b)throw Error("0");if(b<0n){a=-a;b=-b}let x=a<0n?-a:a,y=b;while(y)[x,y]=[y,x%y];this.n=a/x;this.d=b/x}add(v){return new R(this.n*v.d+v.n*this.d,this.d*v.d)}sub(v){return new R(this.n*v.d-v.n*this.d,this.d*v.d)}mul(v){return new R(this.n*v.n,this.d*v.d)}div(v){return new R(this.n*v.d,this.d*v.n)}eq(v){return this.n===v.n&&this.d===v.d}le(v){return this.n*v.d<=v.n*this.d}}
 const r=(a,b=1)=>new R(a,b),z=r(0),o=r(1),sum=a=>a.reduce((s,x)=>s.add(x),z),dot=(a,b)=>sum(a.map((x,i)=>x.mul(b[i]))),tr=A=>A[0].map((_,i)=>A.map(row=>row[i])),mm=(A,B)=>{let bt=tr(B);return A.map(row=>bt.map(c=>dot(row,c)))},diag=a=>a.map((v,i)=>a.map((_,j)=>i===j?v:z)),sc=(A,k)=>A.map(row=>row.map(x=>x.mul(k))),ms=(A,B)=>A.map((row,i)=>row.map((v,j)=>v.sub(B[i][j]))),I=diag([o,o]),eq=(A,B)=>A.every((row,i)=>row.every((v,j)=>v.eq(B[i][j])));
 function psd(A){if(!eq(A,tr(A)))return false;let B=A.map(row=>row.slice());for(let k=0;k<B.length;k++){if(!z.le(B[k][k]))return false;if(B[k][k].eq(z)){if(B[k].slice(k).some(v=>!v.eq(z)))return false;continue}for(let i=k+1;i<B.length;i++)for(let j=k+1;j<B.length;j++)B[i][j]=B[i][j].sub(B[i][k].mul(B[k][j]).div(B[k][k]));}return true}
 const C={valid_omission:0,relative_return:0,schur_price:0,small_target:0},ck=(k,v)=>{if(!v)throw Error(k+" "+C[k]);C[k]++};
 for(let i=1;i<=8;i++)for(let j=1;j<=6;j++){
  let delta=r(1,4*i),d1=r(1,2+j),d2=r(2,3+j),b1=r(1,4*i),b2=r(1,6*i);
  let A=diag([delta.sub(b1.mul(b1)),delta.sub(b2.mul(b2))]),D=diag([d1.mul(d1),d2.mul(d2)]),F=mm(diag([b1,b2]),mm([[r(3,5),r(4,5)],[r(-4,5),r(3,5)]],diag([d1,d2]))),K=ms(I,D);
  let full=[...K.map((row,k)=>[...row,...tr(F)[k]]),...A.map((row,k)=>[...F[k],...row])];
  let I4=diag([o,o,o,o]),O=diag([z,z,o,o]);
  ck("valid_omission",psd(full)&&psd(ms(ms(I4,full),sc(O,o.sub(delta)))));
  for(const q of [r(3,4),r(7,8),r(99,100),o]){
   let Rr=diag([o.div(q.sub(A[0][0])),o.div(q.sub(A[1][1]))]),ret=mm(tr(F),mm(Rr,F)),S=ms(ms(sc(I,q),K),ret),bound=ms(sc(D,o.sub(delta.div(q))),sc(I,o.sub(q)));
   ck("relative_return",psd(ms(sc(D,delta.div(q)),ret)));
   ck("schur_price",psd(ms(S,bound)));
   if(psd(bound))ck("small_target",psd(S));
  }
 }
 return {status:"PASS",counts:C,total:Object.values(C).reduce((a,b)=>a+b,0),scope:"Exact rational noncommuting block controls for near-one omitted-loss bound, relative full Schur return and target-energy comparison. Not original Wilson gap evidence."};
}
const result=suite2();if(result.total!==528)throw Error('count mismatch');console.log(JSON.stringify(result,null,2));
