"""Exact periodic finite spectra, the finite transfer bound, and independent endpoints."""
from fractions import Fraction as F
from functools import lru_cache
import json


@lru_cache(maxsize=None)
def circle(x, j, period):
    return (x**j + x**(period-j))/(1+x**period)


def solve(matrix, rhs):
    a = [list(row)+[b] for row,b in zip(matrix,rhs,strict=True)]
    for k in range(len(a)):
        pivot = next(i for i in range(k,len(a)) if a[i][k])
        a[k],a[pivot] = a[pivot],a[k]
        a[k] = [v/a[k][k] for v in a[k]]
        for i in range(len(a)):
            if i != k:
                multiplier = a[i][k]
                a[i] = [s-multiplier*t for s,t in zip(a[i],a[k],strict=True)]
    return [row[-1] for row in a]


def rayleigh(nodes, d, p):
    denominator = sum(w*x**d*p(x)**2 for x,w in nodes)
    return sum(w*x**(d+1)*p(x)**2 for x,w in nodes)/denominator


def two_spins():
    a, y, q = F(1,8),F(15,16),F(1,4)
    period, n = 288,10
    delta = lambda z: circle(z,n+1,period)-q*circle(z,n,period)
    w = -delta(a)/delta(y)
    assert w>0
    spectral = []
    for x,weight in [(a,F(1)),(y,w)]:
        spectral.extend([(x,weight/(1+x**period)),(1/x,weight*x**period/(1+x**period))])
    scalar = rayleigh(spectral,n,lambda x:1)
    signed = rayleigh(spectral,2,lambda x:x-a)
    assert scalar == q and signed>=y
    return dict(period=period, lag=n, q=float(scalar), slow_kernel=float(y),
                slow_weight=float(w), signed_early_ratio=float(signed))


def spectral_bracket(W):
    g0,g1,g2,p2 = (W(j) for j in (2,3,4,5))
    def psd(r):
        a = r*g0-g1
        return a>0 and a*(r*g2-p2) >= (r*g1-g2)**2
    lo, hi = F(0), F(1)
    assert psd(hi)
    for _ in range(65):
        mid=(lo+hi)/2
        if psd(mid):
            hi=mid
        else:
            lo=mid
    return lo,hi


def matched_prefix():
    period, lags = 288,(2,3,4,10,11)
    xs = [F(k,20) for k in range(1,6)]
    y = F(15,16)
    matrix = [[circle(x,j,period) for x in xs] for j in lags]
    a = solve(matrix,[circle(y,j,period) for j in lags])
    epsilon = 1/(2*(1+max(abs(v) for v in a)))
    weights = [1-epsilon*v for v in a]
    assert min(weights)>F(1,2)
    old=lambda j:sum(circle(x,j,period) for x in xs)
    new=lambda j:sum(w*circle(x,j,period) for x,w in zip(xs,weights,strict=True))+epsilon*circle(y,j,period)
    assert all(old(j)==new(j) for j in lags)
    assert old(5)!=new(5) and old(11)<old(10)/4
    lower,upper=spectral_bracket(old),spectral_bracket(new)
    assert lower[1]<upper[0] or upper[1]<lower[0]
    return dict(period=period, identical_lags=lags, slow_weight=float(epsilon),
                weights=list(map(float,weights)), common_late_ratio=float(old(11)/old(10)),
                W5_shift=float(new(5)-old(5)),
                old_early_lambda=float(sum(lower)/2), new_early_lambda=float(sum(upper)/2))


def finite_constants():
    # Round both measured bounds outwards, for the intersected round-35 working event.
    ratio=F(21400)
    lam=F(11967,10**12)
    rows=[]
    for q,n in [(F(1,4),8),(F(1,2),20)]:
        u=F(3,4)
        A=q**(n+1)*n**n/F((n+1)**(n+1))
        factor=(1+u**2)/u**n
        rho=u+ratio*A*factor
        tolerance=(F(9,10)-rho)*lam/factor
        assert rho<F(9,10) and tolerance>0
        rows.append(dict(q=float(q), u=float(u), n=n, rho=float(rho),
                         target=.9, positive_delta_allowed=float(tolerance)))
    return rows


def thermal_tables():
    settings=[
        (4,8,".583473007",".803728741",".420",".898",".000000013838",".000005",
         ((".81",13),(".85",23),(".90",30))),
        (6,6,".675653956",".698840310",".256",".797",".000000011967",".0000026",
         ((".70",62),(".75",75),(".80",86),(".90",117))),
    ]
    tables={}
    for side,ell,pi,y,r,z,g,lower_step,prices in settings:
        pi,y,r,z,g,lower_step=map(F,(pi,y,r,z,g,lower_step))
        assert (1+2*y**(2*ell))/(1+2*y**ell)**2 < pi
        assert (1+r*r)/(1+r)**2 < pi and z**ell >= r
        assert lower_step**2*8*side**3 <= g
        def tail(k):
            assert k>=ell
            blocks, rem=divmod(k,ell)
            return r**blocks*z**rem
        def cap(j,k):
            e=4*side**3*(tail(286-j-k)+tail(284-j-k))
            return y**k+e/(g*lower_step**j)
        horizons={}
        for price,last in prices:
            p=F(price)
            assert all(cap(0,k)<p**k for k in range(1,last+1))
            assert cap(0,last+1)>=p**(last+1)
            horizons[price]=last
        first=cap(0,1)
        if side==4:
            assert first<F(".805305")
        else:
            assert first<F(".698840311")
            assert all(cap(j,1)<F(".699") for j in range(3))
        tables[str(side)]=dict(one_step=float(first), charged_horizons=horizons,
                              shifted_adjacent_bounds=[float(cap(j,1)) for j in range(4)])
    return tables


def report():
    return dict(scalar_counter=two_spins(), matched_five=matched_prefix(),
                wilson_conditional=finite_constants(), measured_thermal=thermal_tables())


if __name__=="__main__":
    print(json.dumps(report(),indent=2))
