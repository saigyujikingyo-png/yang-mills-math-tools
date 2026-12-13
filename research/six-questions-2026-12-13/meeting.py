"""MEETING: infer purity from same-endpoint retained contrasts and a meeting probability."""
from fractions import Fraction as F
from spectrum import require, prob, rat, outward
from rank import PAIRS
from pathlib import Path
from argparse import ArgumentParser
import json

def cost_test(q,chi_upper,j,meet_lower,k=1):
    """Strictly certify u>=q also at equality, by monotonicity of w(1-chi/w)^j."""
    q=prob(q)
    c=prob(chi_upper)
    require(type(k)==int and type(j)==int and 1<=k<=j,"step order")
    a=prob(meet_lower)
    require(type(j)==int and 1<=j<=10**4,"positive step count <=10000")
    if c>1-q:return False
    if c==1-q:return a==1
    return (1-a)**k*(1-q)**(j-k)<=(1-q-c)**j

def predict(swap_lower,mix_lower,j,*,weight_loss=0,aspect_lower=None,
            cost_power=None,report_upper=None,precision=48):
    require(type(precision)==int and 8<=precision<=2048,"precision")
    require(type(j)==int and j>0,"step count")
    k=1 if cost_power is None else cost_power
    require(type(k)==int and 1<=k<=j<=10000,"positive powers in order")
    d=F(j,k)
    c=min(1,1-prob(swap_lower)+prob(weight_loss))
    a=prob(mix_lower)
    bound=max(F(0),a-d*c)
    lo,hi=bound,F(1)
    if cost_test(1,c,j,a,k):lo=hi
    else:
        for _ in range(precision):
            mid=(lo+hi)/2
            if cost_test(mid,c,j,a,k):lo=mid
            else:hi=mid
    cand=[m for m,t in PAIRS if cost_test(F(t),c,j,a,k)]
    lo=max([lo]+[F(t) for m,t in PAIRS if m in cand])
    limit=min(cand) if cand else None
    aspect=rat(aspect_lower) if aspect_lower is not None else None
    if aspect is not None:require(aspect>0,"aspect")
    out=dict(j=j,cost_power=k,first_cost_upper=c,mixing_TV_upper=1-a,
             direct=bound,jensen_lower=lo,required_aspect=limit,
             sufficient=None if aspect is None else bool(cand and aspect>=limit),
             claim="conditional on the same experiment, true conditional kernels, extraction and phase transfer")
    if report_upper is not None:
        # E_{pi P^k} K^2 loose upper from complete prior and coarse posterior
        hi=prob(report_upper)
        require(c+hi>=1 and hi>=lo,"input upper contradicts accepted lower")
        out.update(coarse_upper=hi,half_purity_refuted=(hi<F(1,2)))
    return out

def run(z):
    return [predict(**v) for v in z] if isinstance(z,list) else predict(**z)

if __name__=="__main__":
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("input",type=Path)
    parser.add_argument("--exact",action="store_true")
    a=parser.parse_args()
    result=run(json.loads(a.input.read_text()))
    print(json.dumps(result if a.exact else outward(result),default=str,indent=2))
