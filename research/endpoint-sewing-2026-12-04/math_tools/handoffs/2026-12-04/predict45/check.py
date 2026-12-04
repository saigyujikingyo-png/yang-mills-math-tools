"""Frozen 4^3 Wilson inputs and outward-rounded bounds for two real endpoint planes."""
from functools import lru_cache
from fractions import Fraction as Fr
from hashlib import sha256
from itertools import product
from math import factorial, isqrt
from pathlib import Path
import sys

import numpy as np
from scipy.stats import t as student


DAY = Path(__file__).resolve().parents[1]
Q = 10**40


def fixed(value):
    exact = Fr(str(value)) * Q
    assert exact.denominator == 1
    return exact.numerator


def mul(*values):
    result = Q
    for x in values:
        result = (result*x+Q-1)//Q
    return result


def div(a, b):
    return (a*Q+b-1)//b


def sqrt_upper(a):
    return 1+isqrt(a*Q) if a else 0


def root8(a):
    return sqrt_upper(sqrt_upper(sqrt_upper(a)))


@lru_cache(maxsize=8192)
def powers(x, largest, upper=True):
    result = [Q]
    for _ in range(largest):
        result.append((result[-1]*x + (Q-1 if upper else 0))//Q)
    return result


R, PURITY = fixed(".420"), fixed(".583473007")


def allowed(t, u, rest):
    # Tail variables are eighth powers. Dropping additional splitting raises purity.
    denominator = Q+2*t+u+rest
    return Q*(Q**2+2*t*t+u*u+rest*rest) >= PURITY*denominator**2


def remaining(t, u):
    high = R-2*t-u
    if high < 0 or not allowed(t, u, 0):
        return -1
    low = 0
    for _ in range(16):
        mid = (low+high)//2
        if allowed(t,u,mid):
            low = mid
        else:
            high = mid
    return high


def box(s, bounds, spec):
    xl, xh, yl, yh = bounds
    size = 4*s
    xp, yp = powers(xh, size), powers(yh, size)
    xlo, ylo = powers(xl, size, False), powers(yl, size, False)
    rest = remaining(xlo[8], ylo[8])
    if rest < 0:
        return 0
    # Besides the top doublet and the top cyclic-invariant mode, all remaining
    # doublets cost at least twice their eighth power.
    dp = powers(min(xh,root8((rest+1)//2)), size)
    op = powers(min(yh,root8(rest)), size)
    trace = 2*xp[size]+yp[size]+mul(rest,max(dp[size-8],op[size-8]))

    def std(k):
        return 2*xp[k]+mul(rest,dp[k-8])

    def scalar(k):
        return yp[k]+mul(rest,op[k-8])

    def numerator(variance, sup, one_step):
        uu = mul(sup,sup)
        orbit_square = (2*uu+2)//3
        mass = mul(orbit_square,std(2*s))
        for v in range(8,2*s+1):
            twist = 2*mul(xp[2*s-v],variance+mul(orbit_square,scalar(v)))
            mass = min(mass,twist)
        ss = min(mul((uu+2)//3,std(size)),(mul(xp[2*s],mass)+1)//2)
        so = min((mul(yp[2*s],mass)+1)//2,mul(xp[2*s],orbit_square,scalar(2*s)))
        one = min(mul(variance,xp[2*s]),mul(one_step,xp[2*s-2]))
        return 2*one+min(mul(uu,trace),ss+2*so)

    varf, supf, varg, supg, oneg = spec
    bf, bg = numerator(varf,supf,varf), numerator(varg,supg,oneg)
    normf, normg = sqrt_upper(bf),sqrt_upper(bg)
    ef,eg = varf,varg

    def prediction(n, u, b, den, error):
        return div(n+mul(u,b,sqrt_upper((2*error+2)//3)),den)

    ef = min(ef,prediction(bf,supf,normf,Q,trace))
    eg = min(eg,prediction(bg,supg,normg,Q,trace))
    xm, ym = powers((xl+xh)//2,size), powers((yl+yh)//2,size)
    for v in range(4,2*s):
        power = 2*s-v
        a = max(xm[power],ym[power])
        b = xm[power]
        if a >= Q:
            continue
        ex = max(abs(b-xlo[power]),abs(b-xp[power]))
        ey = max(abs(a-ylo[power]),abs(a-yp[power]))
        ds = max(b,dp[power])
        do = max(a,op[power])
        error = (2*mul(xp[2*v],ex,ex)+mul(yp[2*v],ey,ey)
                 +mul(rest,max(mul(dp[2*v-8],ds,ds),mul(op[2*v-8],do,do))))
        ef = min(ef,prediction(bf,supf,normf,Q-a,error))
        eg = min(eg,prediction(bg,supg,normg,Q-a,error))
    direct = mul(normf,normg)+mul(sqrt_upper(trace),min(mul(supf,normg),mul(supg,normf)))
    return min(sqrt_upper(mul(ef,eg)),direct)


def cover(s, spec, threshold):
    # A box is accepted only on a certified upper bound, including every boundary.
    pending = [(0,fixed(".804"),0,fixed(".898"))]
    accepted = 0
    largest = 0
    while pending:
        b = pending.pop()
        price = box(s,b,spec)
        if price <= threshold:
            accepted += 1
            largest = max(largest,price)
            continue
        xl,xh,yl,yh = b
        assert max(xh-xl,yh-yl)>fixed(".000001"), (s, tuple(z/Q for z in b), price/Q, threshold/Q)
        if xh-xl >= yh-yl:
            k=(xl+xh)//2
            pending.extend([(xl,k,yl,yh),(k,xh,yl,yh)])
        else:
            k=(yl+yh)//2
            pending.extend([(xl,xh,yl,k),(xl,xh,k,yh)])
    return accepted,largest/Q


def raw_inputs():
    folder = DAY/"measure44"
    hashes = ("7a676e92b20e4db7967d22f325eb634fd996e51818dc93f3d7388c1d3efa349b",
              "e316bacf65640630d1d5bfa15f47dcf43dc4d95f68772fda79fc7b336ae6af19")
    means = []
    for name,n,h in zip(("","confirm-"),(32,96),hashes,strict=True):
        with np.load(folder/(name+"frames.npz"),allow_pickle=False) as archive:
            f=archive["frames"]
        assert f.shape==(32,n,100) and sha256(f.tobytes()).hexdigest()==h
        np.testing.assert_allclose(f[:,:,64:72]-f[:,:,72:80]/2,f[:,:,:8],atol=7e-16,rtol=0)
        c=np.array([1/256,-11/64,1.])
        csq=np.array([c[i]*c[j]*(1 if i==j else 2) for i in range(3) for j in range(i,3)])
        np.testing.assert_allclose(f[:,:,50:56]@csq,f[:,:,56],atol=2e-17,rtol=0)
        means.append(f.mean(axis=1))
    def interval(v,alpha=.001,onesided=False):
        half=student.ppf(1-alpha/(1 if onesided else 2),31)*v.std(ddof=1)/np.sqrt(32)
        return v.mean()-half,v.mean()+half
    def heat(n):
        return .420**(n//8)*.898**(n%8)
    def arc(a,b,j):
        return a*b*(heat(288-j)+heat(288))
    def rows(z):
        base=interval(z[:,:3]@c)[0]-1.5e-9*abs(c).sum()-sum(abs(c[j-1])*arc(12,16,j) for j in (1,2,3))
        def denom(p,one=False):
            return (interval(z[:,56],p,one)[1]+1e-9*abs(csq).sum())*(1+heat(288))
        w=interval(z[:,57])[1]+2.25e-9+arc(12,12,0)
        one=interval(z[:,59])[1]+2.25e-9+arc(12,12,2)
        j=interval(z[:,57]-z[:,59])[0]-4.5e-9-arc(12,12,0)-arc(12,12,2)
        return base,denom(.001),w,one,w-j,denom(.025,True)
    first, pool=rows(means[0]), rows((means[0]+3*means[1])/4)
    assert first[0]>3.7199e-5 and first[1]<5.516e-6 and first[2]<.146765 and first[4]<.004117
    assert pool[0]>4.6824e-5 and pool[1]<1.714e-6 and pool[2]<.14614 and pool[3]<.002257
    assert pool[5]<1.319e-7 and pool[0]**2/pool[2]<pool[5]
    print("first and equal-frame paired rows",first,pool)
    sys.path.insert(0,str(folder))
    from upstream import purity
    assert purity()["purity_lower_985"]>.583473007


def chart_inputs():
    sys.path.insert(0,str(DAY/"near-wall-bridge"))
    import matrix
    chart=matrix.calculate()["old_winding"]
    w,d,a = chart["wv"],chart["dv"],chart["vac"]
    assert a>Fr(".11735") and w<Fr("1.02854") and d<233689
    assert matrix.weighted_l1(chart["left"].T,[8,Fr(115,6),Fr(32,3)])<Fr("40.284")
    assert matrix.weighted_l1(chart["right"],[Fr("10.48")]*3)<1440108
    with np.load(DAY/"innovation41"/"frames.npz",allow_pickle=False) as archived:
        raw=archived["frames"][0]
    assert raw.shape==(32,32,54) and np.all(raw[:,:,51]==4)
    chains=raw[:,:,19:22].mean(axis=1)
    alpha=.0175/94
    critical=np.ceil(1e9*student.ppf(1-alpha/2,31))/1e9
    radius=critical*chains.std(axis=0,ddof=1)/np.sqrt(32)+1e-9
    qq,qh,hh=chains.mean(axis=0)+radius*np.array([1,-1,1])
    assert (qq-qh+hh/4)*(1+.42**36)<.692


def four_edges():
    # I_n via its positive series with an explicit ratio tail.
    beta, c = Fr("2.299188"), Fr(".73")
    @lru_cache(maxsize=None)
    def bess(n,r):
        term=(r/2)**n/factorial(n)
        total=term
        for j in range(1,37):
            term*=r*r/(4*j*(n+j))
            total+=term
        ratio=r*r/(4*37*(n+37))
        return total,total+term*ratio/(1-ratio)
    @lru_cache(maxsize=None)
    def coeff(n):
        v=c-Fr(n-1)/beta
        a,b=bess(n,beta)
        l,h=bess(n+1,beta)
        return (2*n/beta*(min(v*a,v*b)-h),2*n/beta*(max(v*a,v*b)-l))
    margin=coeff(1)[0]
    for n in range(2,13):
        a=bess(n,5*beta)[1]/bess(1,5*beta)[0]
        margin-=n*a**4*max(map(abs,coeff(n)))
    # I_n(beta) <= 2 (beta/2)^n/n!, n>=13. The majorant tail ratio is <1/2.
    margin-=8*13**3*(beta/2)**13/factorial(13)
    assert margin>Fr(".0103")
    assert (bess(2,5*beta)[1]/bess(1,5*beta)[0])**4<Fr(".58")
    assert (c+Fr(".58"))*8==Fr("10.48")


def inverse_control():
    # Exact positive reversible nine-state transfer, with a genuine cyclic shear.
    import sympy as sp
    ar=sp.Matrix([[11,5,8],[1,9,1],[11,3,6]])
    weights=ar*ar.T
    assert weights.is_positive_definite
    sums=list(weights*sp.ones(3,1))
    P=sp.diag(*[1/r for r in sums])*weights
    pi=[r/sum(sums) for r in sums]
    orient=sp.ones(3)/3+(sp.eye(3)-sp.ones(3)/3)/50
    transfer=sp.kronecker_product(P,orient)
    law=sp.Matrix([x/3 for x in pi for _ in range(3)])
    diag=sp.diag(*law)
    kernel=transfer*diag.inv()
    assert kernel==kernel.T and min(kernel)>0 and diag*transfer==(diag*transfer).T
    profile=sp.Matrix([1,0,-1])-sp.ones(3,1)*(pi[0]-pi[2])
    wave=sp.kronecker_product(profile,sp.Matrix([1,0,-1]))
    h=transfer/256-11*transfer**2/64+transfer**3
    assert h.det()!=0 and h*(h.inv()*wave)==wave and law.dot(wave)==0
    k=kernel*diag*kernel
    n=kernel*diag*sp.diag(*wave)*kernel
    B=e=err=total=Fr(0)
    for i,j in product(range(9),repeat=2):
        w=law[i]*law[j]
        avg=sum(kernel[i,3*(j//3)+h] for h in range(3))/3
        residual=k[i,j]-Fr(2,3)-kernel[i,j]/8-(Fr(1,3)-Fr(1,8))*avg
        mean=n[i,j]/k[i,j]
        assert sum(law[y]*kernel[i,y]*kernel[y,j]*(wave[y]-mean) for y in range(9))==0
        e+=w*k[i,j]*mean**2
        B+=w*n[i,j]**2
        err+=w*residual**2
        total+=w*k[i,j]
    assert total==1 and e>Fr("1.04")*B
    assert max(0,Fr(2,3)*e-B)**2 <= Fr(2,3)*max(map(abs,wave))**2*B*err
    print("exact inverse denominator control",float(e/B))


if __name__ == "__main__":
    four_edges()
    inverse_control()
    raw_inputs()
    chart_inputs()
    tests = [
        ("initial",13,("5.516e-6","12.323",".146765","8",".004117"),"2.93e-5"),
        ("paired",11,("1.714e-6","12.323",".14614","8",".002257"),"3.90e-5"),
        ("paired-975",9,("1.319e-7","12.323",".14614","8",".002257"),"3.40e-5"),
        ("three",21,("233689","1440108","1.02854","40.284","1.02854"),".114"),
    ]
    rows = [("3.7199e-5","144"),("4.6824e-5","144"),("4.6824e-5","144"),(".11735","1.02854")]
    assert Fr("10.48")*301/256<Fr("12.323")
    for (name,s,spec,upper),(response,reader) in zip(tests,rows,strict=True):
        print(name,s,cover(s,tuple(map(fixed,spec)),fixed(upper)))
        share=Fr(2,3)*Fr("8.28e-64")*(Fr(response)-Fr(upper))**2/(Fr(reader)*Fr(spec[0]))
        print("same-strip fraction",float(share))
        if reader=="144":
            print("same-strip fraction with single-cut raw cost",float(share*144/Fr(".692")))
