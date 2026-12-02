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


def exact_checks():
    examples = []
    N=14
    for x in (F(0),F(1,5),F(1,2),F(4,5)):
        for y in (F(1,10),F(3,5),F(19,20)):
            for p in (F(1,5),F(1,2),F(4,5)):
                c=[p*x**n+(1-p)*y**n for n in range(N+1)]
                d=(1-p)*x+p*y
                b2=p*(1-p)*(x-y)**2
                u=returns(c)
                assert u[2:]==[b2*d**n for n in range(N-1)]
                assert sum(u)<1 and min(u)>=0
                assert 1-u[1]-b2/(1-d)==1/(p/(1-x)+(1-p)/(1-y))
                examples.append((c,u))
    tested=0
    for i,(c,u) in enumerate(examples):
        for v,w in examples[:i]:
            eps=max(abs(a-b) for a,b in zip(c,v))
            assert max(abs(a-b) for a,b in zip(u,w)) <= (1+sum(u))*(1+sum(w))*eps
            tested+=1
    # Endpoint counterexample. p=5, with mass 6 E^5 dE in (0,1), the
    # limiting Ward slack can be strict while every exponentially weighted return series diverges.
    # Sharp uniform coefficient bound: for c_j=x^j, the inverse kernel is 1-x z.
    print(f"{len(examples)} two-state rational spectra, {tested} prefix perturbation pairs, order {N}")
    print("example c=(1/2)(1/4)^j+(1/2)(3/4)^j")
    for z in (F(1),F(5,4),F(4,3)):
        print(f"return sum at z={z}: {z/2+z*z/(16*(1-z/2))}")


def ultrasthin():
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
    parser.add_argument("task",choices=("check","thin","box"))
    parser.add_argument("--data",type=Path,default=Path(__file__).resolve().parents[3]/"frontier_2026")
    args=parser.parse_args()
    if args.task=="check":
        exact_checks()
    elif args.task=="thin":
        ultrasthin()
    else:
        print(json.dumps(box(args.data),indent=2,allow_nan=False))
