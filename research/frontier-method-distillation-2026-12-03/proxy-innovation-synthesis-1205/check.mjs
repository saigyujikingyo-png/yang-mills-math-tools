function suite(){
  function gcd(a,b){if(a<0n)a=-a;while(b){[a,b]=[b,a%b]}return a||1n}
  class R{constructor(a,b=1){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero");if(b<0n){a=-a;b=-b}let g=gcd(a,b);this.n=a/g;this.d=b/g}add(x){return new R(this.n*x.d+x.n*this.d,this.d*x.d)}sub(x){return new R(this.n*x.d-x.n*this.d,this.d*x.d)}mul(x){return new R(this.n*x.n,this.d*x.d)}div(x){return new R(this.n*x.d,this.d*x.n)}pow(k){return new R(this.n**BigInt(k),this.d**BigInt(k))}eq(x){return this.n===x.n&&this.d===x.d}le(x){return this.n*x.d<=x.n*this.d}neg(){return new R(-this.n,this.d)}num(){return Number(this.n)/Number(this.d)}}
  const r=(a,b=1)=>new R(a,b),z=r(0),o=r(1),sum=xs=>xs.reduce((a,b)=>a.add(b),z);
  const c={conditional_product:0,local_channel_cap:0,proxy_and_noise:0,conditional_ANOVA:0,priced_tensor_sectors:0,colour_noise_partition:0,exact_physical_budget:0,proxy_to_original:0,counterexample:0,radial_Poincare_arithmetic:0};
  function ck(k,v){if(!v)throw Error(k+" failed #"+c[k]);c[k]++}
  const n=4,N=16,full=15,all=Array.from({length:N},(_,i)=>i),colors=[5,10],bit=(x,i)=>(x>>i)&1,subsets=A=>all.filter(B=>(B&A)===B);
  const pcount=x=>{let k=0;while(x){x&=x-1;k++}return k};
  let seed=120542;function rng(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed}const ri=(a,b)=>a+rng()%(b-a+1);
  function norm(f,p){return sum(f.map((v,i)=>v.pow(2).mul(p[i])))}
  function cond(f,p,A){let d=all.map(()=>z),v=all.map(()=>z);for(let i=0;i<N;i++){let k=i&A;d[k]=d[k].add(p[i]);v[k]=v[k].add(p[i].mul(f[i]))}return all.map(i=>d[i&A].eq(z)?z:v[i&A].div(d[i&A]))}
  function anova(f,p,J){let g=all.map(()=>z);for(const A of subsets(J)){const h=cond(f,p,A),sign=(pcount(J^A)%2)?-1:1;g=g.map((x,i)=>x.add(h[i].mul(r(sign))))}return g}
  function calc(p,eta,h){
    const noise=all.map(g=>Array.from({length:n},(_,i)=>bit(g,i)?eta[i]:o.sub(eta[i])).reduce((a,b)=>a.mul(b),o));
    const F=all.map(s=>sum(noise.map((p,g)=>p.mul(h[s^g]))));
    const Pz=all.map(y=>sum(p.map((q,s)=>q.mul(noise[s^y]))));
    const Nall=sum(p.map((q,s)=>q.mul(norm(all.map(g=>h[s^g].sub(F[s])),noise))));
    ck("proxy_and_noise",Nall.eq(norm(h,Pz).sub(norm(F,p))));
    let Ncolor=z,Qtotal=z,Qweak=z,Ncross=z;
    for(const s of all){
      const hg=all.map(g=>h[s^g]);let V=z,one=z,mix=z;
      for(const J of all.slice(1)){let v=norm(anova(hg,noise,J),noise);V=V.add(v);if(colors.some(I=>(J&I)===J))one=one.add(v);else mix=mix.add(v)}
      ck("colour_noise_partition",V.eq(norm(hg,noise).sub(F[s].pow(2))));
      const direct=sum(colors.map(I=>norm(cond(hg,noise,I).map(v=>v.sub(F[s])),noise)));
      ck("colour_noise_partition",one.eq(direct));Ncolor=Ncolor.add(p[s].mul(one));Ncross=Ncross.add(p[s].mul(mix));
    }
    ck("colour_noise_partition",Nall.eq(Ncolor.add(Ncross)));
    let paid=z;
    for(const I of colors){
      const O=full^I;
      for(const b of subsets(O)){
        const xs=all.filter(s=>(s&O)===b),PB=sum(xs.map(s=>p[s]));
        const pin=all.map(s=>(s& O)===b?p[s].div(PB):z);
        const pe=Array.from({length:n},(_,i)=>sum(xs.filter(s=>bit(s,i)).map(s=>pin[s])));
        for(const s of xs){let pp=o;for(let i=0;i<n;i++)if(bit(I,i))pp=pp.mul(bit(s,i)?pe[i]:o.sub(pe[i]));ck("conditional_product",pp.eq(pin[s]))}
        const hp=all.map(s=>sum(noise.map((q,g)=>q.mul(h[(s&I)|(b&O)^(g&O)]))));
        // Above hp uses only the noisy visible coordinates of I and
        // averages noise of the fixed exterior O; I and O disjoint.
        const f2=all.map(s=>sum(noise.map((q,g)=>q.mul(hp[s^g]))));
        for(const s of xs)ck("proxy_and_noise",f2[s].eq(F[s]));
        let Q=z,Q0=z,vari=z;
        const local=Array.from({length:n},(_,i)=>{
          const a=pe[i],e=eta[i],v=e.add(o.sub(r(2).mul(e)).mul(a));
          if(!bit(I,i))return {rr:o,cap:o};
          const cap=o.sub(r(2).mul(e)).pow(2),rr=cap.mul(a).mul(o.sub(a)).div(v.mul(o.sub(v)));
          ck("local_channel_cap",rr.le(cap));return {rr,cap}
        });
        const pOut=all.map(y=>sum(xs.map(s=>pin[s].mul(sum(noise.filter((_,g)=>(g&I)===((s^y)&I)).map(v=>v))))));
        // pOut has repeated O labels; restrict them to the fixed exterior.
        const pout=pOut.map((p,y)=>(y&O)===b?p:z);
        ck("proxy_and_noise",sum(pout).eq(o));
        const noiseVar=norm(hp,pout).sub(norm(F,pin));
        for(const J of subsets(I).slice(1)){
          const v=norm(anova(F,pin,J),pin),u=norm(anova(hp,pout,J),pout);
          const rr=local.reduce((a,x,i)=>bit(J,i)?a.mul(x.rr):a,o);
          const cap=local.reduce((a,x,i)=>bit(J,i)?a.mul(x.cap):a,o);
          ck("priced_tensor_sectors",v.eq(rr.mul(u)));
          Q=Q.add(o.div(rr).sub(o).mul(v));Q0=Q0.add(o.div(cap).sub(o).mul(v));vari=vari.add(v);
        }
        ck("conditional_ANOVA",vari.eq(norm(F,pin).sub(sum(xs.map(s=>pin[s].mul(F[s]))).pow(2))));
        ck("priced_tensor_sectors",Q.eq(noiseVar));ck("priced_tensor_sectors",Q0.le(Q));
        paid=paid.add(PB.mul(noiseVar));Qtotal=Qtotal.add(PB.mul(Q));Qweak=Qweak.add(PB.mul(Q0));
      }
    }
    ck("colour_noise_partition",paid.eq(Ncolor));ck("colour_noise_partition",Qtotal.eq(Ncolor));ck("colour_noise_partition",Qweak.add(Ncross).le(Nall));
    return {F,Pz,Nall,Ncross,Qtotal,Qweak,p};
  }
  const links=[[0,1],[1,2],[2,3],[3,0]];
  for(let trial=0;trial<12;trial++){
    const weights=links.map(()=>r(ri(2,9),ri(1,5))),fields=Array.from({length:n},()=>r(ri(1,9),ri(1,5)));
    const p0=all.map(s=>links.reduce((v,[i,j],k)=>bit(s,i)===bit(s,j)?v.mul(weights[k]):v,o).mul(fields.reduce((v,x,i)=>bit(s,i)?v.mul(x):v,o)));
    const den=sum(p0),p=p0.map(q=>q.div(den)),eta=Array.from({length:n},()=>r(ri(1,3),9));
    const w=all.map(()=>r(ri(-5,5))),center=sum(p.map((q,s)=>q.mul(w[s]))),f=w.map(v=>v.sub(center));
    const noise=all.map(g=>Array.from({length:n},(_,i)=>bit(g,i)?eta[i]:o.sub(eta[i])).reduce((a,b)=>a.mul(b),o));
    const Pz=all.map(y=>sum(p.map((q,s)=>q.mul(noise[s^y]))));
    const h=all.map(y=>sum(p.map((q,s)=>q.mul(noise[s^y]).mul(f[s]))).div(Pz[y]));
    const a=calc(p,eta,h),E=norm(f.map((v,i)=>v.sub(a.F[i])),p),loss=norm(f,p).sub(norm(h,Pz));
    ck("exact_physical_budget",loss.eq(E.add(a.Nall)));
    ck("exact_physical_budget",loss.eq(E.add(a.Qtotal).add(a.Ncross)));
    ck("exact_physical_budget",norm(a.F,p).eq(norm(h,Pz).sub(a.Nall)));
    ck("exact_physical_budget",E.le(loss));ck("exact_physical_budget",a.Qweak.add(a.Ncross).add(E).le(loss));
    // unweighted conditional colour variation of f obeys triangle/Cauchy;
    // proxy Q uses a uniform BSC cap.
    let A=z,B=z;
    for(const I of colors){A=A.add(norm(f.map((v,s)=>v.sub(cond(f,p,full^I)[s])),p));B=B.add(norm(a.F.map((v,s)=>v.sub(cond(a.F,p,full^I)[s])),p))}
    ck("proxy_to_original",A.le(r(3).mul(B.add(E))));
  }
  const controls=[];
  for(const q of [2,4,8,16,32]){
    const w=all.map(s=>r(q).pow(links.filter(([i,j])=>bit(s,i)===bit(s,j)).length)),p=w.map(v=>v.div(sum(w))),eta=Array.from({length:n},()=>r(1,9));
    const h=all.map(x=>r(2*pcount(x)-n,n)),a=calc(p,eta,h);
    ck("counterexample",a.Ncross.eq(z));
    const v=norm(a.F,p),bad=sum(p.filter((_,s)=>s!==0&&s!==full));
    ck("counterexample",bad.le(r(7,q*q)));ck("counterexample",r(2).mul(v).le(r(2))&&r(1,5).le(v));
    ck("counterexample",a.Qweak.le(r(8).mul(o.div(r(7,9).pow(2)).sub(o)).mul(bad)));
    controls.push({coupling_weight:q,proxy_variance:v.num(),uniform_priced_local_form:a.Qweak.num(),relative:a.Qweak.div(v).num()});
  }
  ck("counterexample",controls[4].relative<controls[0].relative/50);
  for(let k=-15;k<=15;k++){
    let t=r(k,16),u=o.sub(t.pow(2));ck("radial_Poincare_arithmetic",u.pow(2).div(o.add(t.pow(2))).le(u));
  }
  return {status:"PASS",counts:c,total:Object.values(c).reduce((a,b)=>a+b,0),controls,scope:"Exact finite rational controls of conditional product/noise ANOVA, posterior identities and a correlated positive binary model. Not a Wilson production run or verification of the continuous analytic theorem."};
}
const result=suite(); if(result.total!==3065) throw Error('count mismatch'); console.log(JSON.stringify(result,null,2));
