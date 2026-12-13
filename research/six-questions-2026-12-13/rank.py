"""Outward rational bounds for RACE (R1) improving OVERLAP (F4,F6), UNBOUNDED (F8-F10) and FINE inputs."""
import json
from pathlib import Path
import argparse
from fractions import Fraction as Q
from spectrum import rows, rat, prob, root, gram, matrix_power, log_hi, outward, require
from fine import PAIRS as INTEGER_ROWS
PAIRS=((9, "0.5"),)+INTEGER_ROWS

def rootn(x,n,places=32):
    """Upper bound by integer bisection of a nonnegative nth root."""
    require(x>=0 and type(n)==int and n>=1,"root")
    scale=10**places
    a=x.numerator*scale**n
    b=x.denominator
    l,r=0,1
    while b*r**n<a:r*=2
    while l<r:
        c=(l+r)//2
        if b*c**n<a:l=c+1
        else:r=c
    return Q(l,scale)

def moment_upper(joint_upper,h):
    p=rows(joint_upper)
    require(sum(map(sum,p))>=1,"joint upper matrix must have total >=1")
    c=[[root(x) for x in row] for row in p]
    b=matrix_power(gram(c),h)
    return min(Q(1),sum(b[i][i] for i in range(len(b))))

def growth(rank, fair_loss_upper, joint_upper, h=4, cutoff=2, *,
           nonnegative=False, max_tail_upper=None):
    k=rank
    require(type(k)==int and k>0 and type(h)==int and h>=4 and type(nonnegative)==bool,
            "rank, power and sign flags")
    R=rat(cutoff)
    require(R>1,"threshold >1")
    z=1-(1 if nonnegative else 2)*prob(fair_loss_upper)
    require(z>0,"insufficient signed overlap")
    a=2*(1-z)
    Mh=k**(h-1)*moment_upper(joint_upper,h)
    high_tail=Mh/R**(h-3)
    if max_tail_upper is not None:
        htail=rat(max_tail_upper)
        require(htail>=0,"negative tail")
        high_tail=min(high_tail,htail)
    bound=(a*R*(1+root(R))**2+high_tail)/z**8
    other=(a+4*rootn(a**(h-3)*(1+Mh)**2,h-1))/z**8
    return dict(z_lower=z,normalized_moment_upper=Mh,threshold=R,high_tail_upper=high_tail,
                direct=bound,interpolated=other,J_upper=log_hi(1+min(bound,other)))

def blocks(chi_upper=None,change_lower=None,*,E_upper=None):
    require((chi_upper is None)!=(change_lower is None),"one bridge input")
    chi=prob(chi_upper) if chi_upper is not None else 1-prob(change_lower)
    out={"chi_upper":chi,"unequal_loss_upper":min(Q(1),14*chi)}
    if E_upper is not None:
        E=rat(E_upper)
        require(E>=0,"negative dispersion")
        out["equal_loss_upper"]=min(Q(1),(2*root(226*chi)+root(32*E/9))**2)
    return out

def aspect(weights,loss_upper,*,aspect_lower=None,between_change_lower=None):
    """P>=sum w_i^2 (1-D_i)+2 sum_{i<j} w_i w_j a_ij.
    Off-diagonal a_ij may be true-root acceptance lower bounds under ordered labels.
    """
    w=list(map(prob,weights))
    d=list(map(prob,loss_upper))
    k=len(w)
    require(k and min(w)>0 and sum(w)==1 and len(d)==k,"groups")
    P=sum(x*x*(1-y) for x,y in zip(w,d))
    if between_change_lower is not None:
        a=rows(between_change_lower)
        require(len(a)==len(a[0])==k,"square matrix")
        P+=2*sum(w[i]*w[j]*max(a[i][j],a[j][i]) for i in range(k) for j in range(i))
    cand=[m for m,t in PAIRS if P>=Q(t)]
    needed=min(cand) if cand else None
    ok=None if aspect_lower is None else (bool(cand) and rat(aspect_lower)>=needed)
    return dict(purity_lower=P,required_aspect=needed,conditional_test_passed=ok,
                status="conditional on real shape, actual endpoints, same extraction and phase bridge")

def run(spec):
    require(type(spec)==dict,"object required")
    args=dict(spec)
    fun={"blocks":blocks,"growth":growth,"aspect":aspect}[args.pop("rule")]
    return fun(**args)

if __name__=="__main__":
    cmd=argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("input",type=Path)
    cmd.add_argument("--exact",action="store_true")
    a=cmd.parse_args()
    x=json.loads(a.input.read_text())
    r=[run(v) for v in x] if type(x)==list else run(x)
    print(json.dumps(r if a.exact else outward(r),default=str,indent=2))
