"""Outward rational checks for a time-column comparison bound in anisotropic SU(2)."""

from fractions import Fraction as Q
from functools import lru_cache
from math import factorial


GRID = 10**22


def upper(x):
    return Q(-((-x*GRID).__floor__()), GRID)


def lower(x):
    return Q((x*GRID).__floor__(), GRID)


@lru_cache(maxsize=1024)
def exp_upper(x):
    """Positive Taylor series with a geometric bound on all omitted terms."""
    x = Q(x)
    if x < 0:
        raise ValueError("This bound uses a positive argument.")
    if x == 0:
        return Q(1)
    n = 0
    term = total = Q(1)
    while True:
        n += 1
        term *= x/n
        total += term
        ratio = x/(n+1)
        if ratio<1 and term*ratio/(1-ratio) < total/Q(10**32):
            return upper(total+term*ratio/(1-ratio))


@lru_cache(maxsize=4096)
def bessel(n, x):
    """Positive series interval for integer-order I_n(x)."""
    if n<0 or x<=0:
        raise ValueError("Expected integer n>=0 and x>0.")
    term = total = (x/2)**n/factorial(n)
    k = 0
    while True:
        ratio = x*x/(4*(k+1)*(n+k+1))
        if ratio<1 and term*ratio/(1-ratio) <= total/Q(10**32):
            return total, total + term*ratio/(1-ratio)
        term *= ratio
        k += 1
        total += term


def scaled_power(x,n,up):
    return (upper if up else lower)(x**n)


@lru_cache(maxsize=512)
def endpoint_ratio(beta_t, block, cutoff=24):
    """Upper bound on k^{*block}(+1)/k^{*block}(-1)."""
    beta_t=Q(beta_t)
    if beta_t<=0 or block<1 or cutoff<1:
        raise ValueError("Expected positive parameters.")
    fallback = exp_upper(2*beta_t)
    if block==1:
        return fallback
    i1lo,i1hi=bessel(1,beta_t)
    max_upper, min_lower = Q(1), Q(1)
    for n in range(1,cutoff+1):
        ilo,ihi=bessel(n+1,beta_t)
        ratio_lo,ratio_hi=lower(ilo/i1hi),min(Q(1),upper(ihi/i1lo))
        lo=scaled_power(ratio_lo,block,False)
        hi=scaled_power(ratio_hi,block,True)
        max_upper+=(n+1)**2*hi
        min_lower+=(n+1)**2*(lo if n%2==0 else -hi)
    # For n>=cutoff, I_(n+2)/I_(n+1) < 2x/(2x+2n+3).
    z=(2*beta_t/(2*beta_t+2*cutoff+3))**block
    d=cutoff+1
    tail=hi*(d*d*z/(1-z)+2*d*z/(1-z)**2+z*(1+z)/(1-z)**3)
    low=min_lower-tail
    if low<=0:
        return fallback
    return min(fallback,upper((max_upper+tail)/low))


def universal_block(beta_t):
    beta_t=Q(beta_t)
    if beta_t<=0:
        raise ValueError("Expected beta_t>0.")
    factor=2*beta_t/(2*beta_t+3)
    b=1
    power=factor
    while power>Q(1,32):
        power*=factor
        b+=1
    return b


def comparison(beta_t,beta_s,block,kappa,cutoff=24):
    """Return conservative upper bounds on the grouped TV coefficient and row sum."""
    t,s,k=map(Q,(beta_t,beta_s,kappa))
    if s<0 or k<0 or block<1:
        raise ValueError("Expected nonnegative couplings/rate and positive block length.")
    ratio=exp_upper(8*s*(block-1))*endpoint_ratio(t,block,cutoff)
    tau=upper((ratio-1)/(ratio+1))
    decay_den=1-tau*exp_upper(k*block)
    if decay_den<=0:
        return tau,None
    prefix=sum(exp_upper(k*j) for j in range(block))
    alpha=upper(12*s*(2*prefix/decay_den-1))
    return tau,alpha


def report():
    rows=[]
    for t in map(Q,("0.5","1","2.6","12","64")):
        b=universal_block(t)
        rows.append(("uniform",t,Q(1,100*b),b,Q(1,2*b)))
    rows.extend([
        ("character",Q("1"),Q(1,100),2,Q(1,10)),
        ("character",Q("2.6"),Q(1,200),4,Q(1,32)),
        ("character",Q("12"),Q(1,1200),20,Q(1,128)),
        ("character",Q("64"),Q(1,8000),105,Q(1,800)),
    ])
    for kind,t,s,b,k in rows:
        tau,alpha=comparison(t,s,b,k)
        if alpha is None or alpha>=1:
            raise ValueError(f"Insufficient witness: {(t,s,b,k,alpha)}")
        yield kind,t,s,b,k,tau,alpha


if __name__=="__main__":
    print("method,beta_t,beta_s,b,kappa,tau_upper,alpha_upper")
    for kind,t,s,b,k,tau,alpha in report():
        # Final columns are rational bounds, not nearest-rounded decimals.
        print(",".join(map(str,(kind,t,s,b,k,tau,alpha))))
