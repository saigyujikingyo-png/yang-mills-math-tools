"""Schur return coefficients of a positive transfer, with exact and original-Wilson controls."""

import argparse
import json
from fractions import Fraction as F
from pathlib import Path


def returns(moments):
    if not moments or moments[0] != 1:
        raise ValueError("normalized moments must start at one")
    result = [F(0)]
    for n in range(1,len(moments)):
        result.append(moments[n]-sum(result[i]*moments[n-i] for i in range(1,n)))
    return result


def validate(moments):
    if not moments or moments[0]!=1:
        raise ValueError("The first moment must be one")
    n=len(moments)-1
    m=n//2
    if n%2:
        blocks=[(m,lambda j:moments[j+1]),(m,lambda j:moments[j]-moments[j+1])]
    else:
        blocks=[(m,lambda j:moments[j]),(m-1,lambda j:moments[j+1]-moments[j+2])]
    for degree,entry in blocks:
        a=[[entry(i+j) for j in range(degree+1)] for i in range(degree+1)]
        while a:
            pivot=a[0][0]
            if pivot<0 or (not pivot and any(a[0])):
                raise ValueError("The prefix violates a Hausdorff moment positivity block")
            a=[[a[i][j]-(a[i][0]*a[0][j]/pivot if pivot else 0)
                for j in range(1,len(a))] for i in range(1,len(a))]


def prefix(moments,z,error,errors=None):
    validate(moments)
    if len(moments)<2 or z<=1 or error<0:
        raise ValueError("Need at least two moments, a radius > 1 and nonnegative absolute error")
    u=returns(moments)
    n=len(u)-1
    errors=[error]*n if errors is None else list(errors)
    if len(errors)!=n or min(errors)<0:
        raise ValueError("Provide one nonnegative error for each moment after c0")
    total=sum(z**j*u[j] for j in range(1,n+1))
    weight=sum(z**j for j in range(1,n+1))
    weighted_error=sum(z**j*e for j,e in enumerate(errors,1))
    reciprocal=1/(1+total)
    bound=max(F(0),(F(1,2)-reciprocal-weighted_error)/(weight-n))
    return {"return_coefficients":[str(x) for x in u[1:]],"weighted_prefix":str(total),
            "radius":str(z),"moment_errors":[str(e) for e in errors],"weighted_error":str(weighted_error),
            "reciprocal_floor":str(max(F(0),reciprocal-weighted_error)),"open_tail_lower":str(bound),
            "open_tail_approx":float(bound)}


def bridge(z,slack,floor):
    """Conditional on a common reciprocal floor along unbounded orders of the same physical source."""
    if not (z>1 and 0<slack<=1 and 0<floor<=1):
        raise ValueError("Need radius > 1, Ward slack and reciprocal floor in (0,1]")
    budget=1/floor-1
    radius=z if budget<=1 else 1+slack*(z-1)/(budget-1+slack)
    return {"assumed_Ward_slack_lower":str(slack),"assumed_unbounded_prefix_floor":str(floor),
            "return_sum_upper":str(budget),"physical_radius_lower":str(radius),
            "transfer_endpoint_upper":str(1/radius)}


def sharp_prefix(scale):
    """Positive four-atom spectra attaining the limiting order-three Lipschitz constant."""
    from math import prod
    if scale <= 4:
        raise ValueError("scale must be an integer greater than four")
    nodes = [1-F(i,scale) for i in range(1,5)]
    direction = []
    for x in nodes:
        def cardinal(t):
            return prod((t-y)/(x-y) for y in nodes if y != x)
        direction.append(cardinal(F(0))-cardinal(F(-1)))
    eps = 1/(4*max(map(abs,direction)))
    def moments(sign):
        weights = [F(1,4)+sign*eps*w/2 for w in direction]
        assert min(weights) >= F(1,8) and sum(weights) == 1
        return [sum(w*x**k for w,x in zip(weights,nodes,strict=True)) for k in range(4)]
    plus, minus = moments(1), moments(-1)
    assert [x-y for x,y in zip(plus,minus,strict=True)] == [0,eps,-eps,eps]
    ratio = (returns(plus)[3]-returns(minus)[3])/eps
    assert ratio <= 4
    return {"scale":scale,"nodes":[str(x) for x in nodes],"moment_error":str(eps),
            "return3_ratio":str(ratio),"return3_ratio_approx":float(ratio)}


def block_control():
    """Exact noncommuting two-source example for the common Ward compression bound."""
    def positive(matrix):
        a = matrix
        while a:
            if a[0][0] <= 0:
                return False
            a = [[a[i][j]-a[i][0]*a[0][j]/a[0][0] for j in range(1,len(a))]
                 for i in range(1,len(a))]
        return True
    def defect(x, matrix):
        return [[x*int(i==j)-entry for j,entry in enumerate(row)] for i,row in enumerate(matrix)]
    top = [[F(1,2),F(1,12)],[F(1,12),F(1,3)]]
    b = [F(1,8),F(1,10)]
    d, delta = F(1,4), F(2,5)
    transfer = [[*row, b[i]] for i,row in enumerate(top)] + [[*b,d]]
    second = [[x*y for y in b] for x in b]
    commutator = sum(top[0][i]*second[i][1]-second[0][i]*top[i][1] for i in range(2))
    total = [[top[i][j]+second[i][j]/(1-d) for j in range(2)] for i in range(2)]
    endpoint = 1-delta*(1-d)
    assert commutator != 0 and positive(transfer) and positive(defect(1,transfer))
    assert positive(defect(1-delta,total)) and positive(defect(endpoint,transfer))
    green_inverse = defect(1,total)
    det = green_inverse[0][0]*green_inverse[1][1]-green_inverse[0][1]**2
    trace_green = (green_inverse[0][0]+green_inverse[1][1])/det
    from_diagonals = 1/(trace_green-1)
    assert positive(defect(1-from_diagonals,total))
    assert 1-F(1,2)*(1-F(1,3)) == F(2,3)
    return {"return_block_dimension":2, "commutator_01":str(commutator), "d":str(d),
            "joint_Ward_slack_lower":str(delta), "transfer_top_upper":str(endpoint),
            "joint_Ward_slack_from_diagonal_Green_only":str(from_diagonals)}


def exact_checks():
    examples = []
    N=14
    for x in (F(0),F(1,5),F(1,2),F(4,5)):
        for y in (F(1,10),F(3,5),F(19,20)):
            for p in (F(1,5),F(1,2),F(4,5)):
                c=[p*x**n+(1-p)*y**n for n in range(N+1)]
                validate(c)
                d=(1-p)*x+p*y
                b2=p*(1-p)*(x-y)**2
                u=returns(c)
                assert u[2:]==[b2*d**n for n in range(N-1)]
                assert sum(u)<1 and min(u)>=0
                assert 1-u[1]-b2/(1-d)==1/(p/(1-x)+(1-p)/(1-y))
                examples.append((c,u))
                for z in (F(5,4),F(2)):
                    q=p*int(x>1/z)+(1-p)*int(y>1/z)
                    assert F(prefix(c,z,F(0))["open_tail_lower"])<=q
                    for k in range(1,N+1):
                        if c[k]*z**k>1:
                            assert sum(z**j*u[j] for j in range(1,k+1))>1
    tested=0
    for i,(c,u) in enumerate(examples):
        for v,w in examples[:i]:
            eps=max(abs(a-b) for a,b in zip(c,v))
            assert max(abs(a-b) for a,b in zip(u,w)) <= (1+sum(u))*(1+sum(w))*eps
            z=F(6,5)
            pu=sum(z**k*e for k,e in enumerate(u))
            pv=sum(z**k*e for k,e in enumerate(w))
            assert abs(1/(1+pu)-1/(1+pv))<=sum(z**k*abs(a-b) for k,(a,b) in enumerate(zip(c,v)))
            tested+=1
    # Endpoint counterexample. p=5, with mass 6 E^5 dE in (0,1), the
    # limiting Ward slack can be strict while every exponentially weighted return series diverges.
    print(f"{len(examples)} two-state rational spectra, {tested} prefix perturbation pairs, order {N}")
    print("example c=(1/2)(1/4)^j+(1/2)(3/4)^j")
    example=[(F(1,4)**k+F(3,4)**k)/2 for k in range(5)]
    assert max(F(3,2)**k*example[k] for k in range(1,5))<1
    assert prefix(example,F(3,2),F(0))["open_tail_lower"]=="616/278375"
    for x in (F(3,4),F(7,8)):
        z=F(3,2)
        assert F(bridge(z,1-x,1/(1+z*x))["transfer_endpoint_upper"])==x
    for z in (F(1),F(5,4),F(4,3)):
        print(f"return sum at z={z}: {z/2+z*z/(16*(1-z/2))}")


def ultrathin():
    from math import log,sqrt
    from scipy.special import kve
    def log_f(s):
        r=sqrt(1+s)
        return log(kve(1,2*r))-2*r-log(r)-log(kve(1,2))+2
    for s in (16,256,4096,65536):
        ratio=log_f(2*s)-2*log_f(s)
        print(f"s={s} log(dyadic overlap)/sqrt(s)={ratio/sqrt(s):.9f}")
    print("limit:",4-2*sqrt(2))
    print("for h=1, m0=log(2), support X<=1/2 gives u_(j+2)<=Var(X)*2^(-j)")


def box(data_dir):
    import hashlib
    from math import ceil,floor
    import numpy as np
    from scipy.stats import t as student

    archive=data_dir/"fifth-chains.npz"
    assert hashlib.sha256(archive.read_bytes()).hexdigest()=="3bdb0db5f1653ccb9419f9735e71de5d0ba7704734c28a6da05566d5a7dcb850"
    seam=data_dir/"midpoint-purity-ladders.zip"
    assert hashlib.sha256(seam.read_bytes()).hexdigest()=="81efdf2700a780002d69966fa60f7164a4eecaea1859156c85fd07de7a269697"
    # Both sides at 0..3 on both circles. Compute within-chain differences before the endpoint.
    crit=float(student.ppf(1-.035/16,15))
    ends={}
    with np.load(archive,allow_pickle=False) as ar:
        for N in (24,48):
            means=ar[f"circle{N}"].mean(axis=1)
            assert means.shape==(16,22)
            zero=means[:,6]-2*means[:,7]+means[:,8]
            for j,x in enumerate((zero,*means[:,17:20].T)):
                mu=x.mean()
                width=crit*x.std(ddof=1)/4
                ends[N,j]=F(floor(10**12*(mu-width)),10**12),F(ceil(10**12*(mu+width)),10**12)
    rho=F(803729,10**6)
    l8=F(583473,10**6)
    x=rho**8
    assert (1+2*x*x)/(1+2*x)**2<l8
    l24=1-(1-l8)**3/(3*l8-1)**2
    alpha=F(2,25)
    assert 1-2*alpha*l24>0 and (1-2*alpha*l24)**2<2*l24-1
    unnorm={j:(max(F(0),ends[48,j][0]-alpha*ends[24,j][1]),ends[48,j][1]) for j in range(4)}
    assert unnorm[0][0]>0
    c=[(F(1),F(1))]+[(lo/unnorm[0][1],hi/unnorm[0][0]) for j,(lo,hi) in unnorm.items() if j]
    lo=F(0)
    u1=c[1]
    u2=max(lo,c[2][0]-u1[1]**2),min(c[2][1]-u1[0]**2,u1[1]*(rho-u1[0]))
    u3=max(lo,c[3][0]-2*u1[1]*c[2][1]+u1[0]**3),min(rho*u2[1],c[3][1]-2*u1[0]*c[2][0]+u1[1]**3)
    assert all(lo<=hi for lo,hi in (u1,u2,u3))
    def record(bounds):
        return {"exact":[str(v) for v in bounds],"approx":[float(v) for v in bounds]}
    weighted={}
    for z in (F(1),F(6,5),F(123,100)):
        assert z*rho<1
        # D on the cyclic shear subspace is bounded by rho. All inequalities are integrated on this ONE box vacuum.
        bound=min(z*rho,z*u1[1]+z**2*u2[1]/(1-z*rho),
                  z*u1[1]+z**2*u2[1]+z**3*u3[1]/(1-z*rho))
        weighted[str(z)]={"upper":str(bound),"upper_approx":float(bound)}
    return {"working_tails":{"shear_16_one_sided":.035,"purity":.015},"critical":crit,
            "rho":str(rho),"moments":[record(b) for b in c[1:]],"return_coefficients":[record(b) for b in (u1,u2,u3)],
            "weighted_sums":weighted}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("task",choices=("check","thin","box","prefix","bridge","sharp","block"))
    parser.add_argument("--scale",type=int,default=1000)
    parser.add_argument("--moments",nargs="+",type=F)
    parser.add_argument("--radius",type=F,default=F(3,2))
    parser.add_argument("--error",type=F,default=F(0))
    parser.add_argument("--errors",nargs="+",type=F,help="one absolute error per positive-order moment")
    parser.add_argument("--slack",type=F,default=F(1,4))
    parser.add_argument("--reciprocal-floor",type=F,default=F(8,17))
    parser.add_argument("--data",type=Path,default=Path(__file__).resolve().parents[3]/"frontier_2026")
    args=parser.parse_args()
    if args.task=="check":
        exact_checks()
    elif args.task=="sharp":
        print(json.dumps(sharp_prefix(args.scale),indent=2))
    elif args.task=="block":
        print(json.dumps(block_control(),indent=2))
    elif args.task=="thin":
        ultrathin()
    elif args.task=="prefix":
        example=[(F(1,4)**n+F(3,4)**n)/2 for n in range(5)]
        print(json.dumps(prefix(args.moments or example,args.radius,args.error,args.errors),indent=2))
    elif args.task=="bridge":
        print(json.dumps(bridge(args.radius,args.slack,args.reciprocal_floor),indent=2))
    else:
        print(json.dumps(box(args.data),indent=2,allow_nan=False))
