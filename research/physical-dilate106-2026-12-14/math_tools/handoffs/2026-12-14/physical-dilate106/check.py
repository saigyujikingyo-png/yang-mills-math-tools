"""Deterministic finite checks for the dilations, roots and parities in round 106."""
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent


def convolution(a,b):
    c = [F(0)] * (len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] += x*y
    return c


def evaluate(a,x):
    value = F(0)
    for term in reversed(a):
        value = value*x+term
    return value


def chebyshev(k,c):
    p,q = [F(1)],c
    for _ in range(1,k):
        y = [2*v for v in convolution(c,q)]
        for i,x in enumerate(p):
            y[i] -= x
        p,q = q,y
    return q


def projection_filter():
    """(58), with exact rational input y and a double zero at the stationary root."""
    tests = 0
    for q, k, j in product([20,1000,100000], [3,7,10], [1,2,3]):
        alpha, top, bottom = (F(q+w,q) for w in (4,3,-4*j))
        # q=20, j=3 still has bottom > 0.  B <= alpha and B-a > 0.
        assert 0 < bottom < 1 < top < alpha
        mid = [bottom*F(1,2),bottom*F(1,3),bottom*F(2,5)]
        affine = [-(top+bottom)/(top-bottom), F(2)/(top-bottom)]
        poly = chebyshev(k,affine)
        denom = evaluate(poly,alpha)
        assert denom > 1
        for root in mid+[F(1)]:
            poly = convolution(poly,[-root/(alpha-root),1/(alpha-root)])
        poly = [x/denom for x in poly]
        tail = [x/alpha**(16*k) for x in convolution(poly,poly)]
        powers = [F(0)]*(16*k)+tail
        assert sum(powers)==0 and sum(i*v for i,v in enumerate(powers))==0
        assert evaluate(powers,alpha)==1
        assert all(evaluate(powers,x)==0 for x in mid)
        assert len(tail)-1==2*(k+len(mid)+1)
        assert all(16*k<=i<=21*k for i,x in enumerate(powers) if x)
        for i in range(17):
            y=bottom+(top-bottom)*F(i,16)
            val=evaluate(tail,y)*y**(16*k)
            assert 0<=val<=((y-1)/(alpha-1)/denom)**2*(y/alpha)**(16*k)
            tests += 1
        source = [alpha,bottom,F(1),mid[1]]
        target = [top,F(1),F(1),bottom]+mid
        signed = sum((sum(x**j for x in source)-sum(x**j for x in target))*v
                     for j,v in enumerate(powers) if v)
        direct = sum(evaluate(powers,x) for x in source)-sum(evaluate(powers,x) for x in target)
        assert direct==signed
        # Adding 10**10 stationary roots affects lower moments but not this comparison.
        assert direct==signed+10**10*sum(powers)
        assert sum(tail)==0
    assert F(10,9)*F(4,5)==F(8,9)<1
    assert (F(1)-F(1,50)-F(1,50))**2>F(9,10)
    print("SCALAR normalized square, time moments and absolute suppression", tests)


def near_count():
    total=0
    for e,vexp,j in product(range(2,12),range(12),range(1,6)):
        b=2.0**-e
        v=2.0**-vexp
        if v<b:
            continue
        roots=[-b*.75,-b*.125]+[0]*j+[b*j/(1<<i) for i in range(7)]+[.7,2.0]
        rhs=math.fsum(math.exp(-x)*(-math.expm1(-x/v)) for x in roots)
        rebate=math.fsum(math.exp(-x)*math.expm1(-x/v) for x in roots if x<0)
        assert rebate<=math.exp(1.5)*math.fsum(-x/v for x in roots if x<0)
        lhs=math.fsum(min(1,x/v) for x in roots if 0<x<=1)
        assert lhs/math.e*(1-math.exp(-1))<=rhs+rebate+2e-14
        total+=1
    print("SCALAR long-time one-sided counts",total)


def chords():
    """(17), (19). The zero at the square fixes the signed constant."""
    from scipy.integrate import quad
    tests=0
    for q,t,x,move in product((2,3,5),(.25,1,2,8),(1.,2.),(0.,.25,.5,1.)):
        pairs=[(a,a*(1-move*(1-1/q**2))) for a in [.125,.5,2.,5.]]
        square=q*x
        left=math.fsum((math.exp(-t*a)-math.exp(-t*b))/t for a,b in pairs)
        f=left-math.fsum((math.exp(-square*a)-math.exp(-square*b))/square for a,b in pairs)
        integral=math.fsum(quad(lambda z:math.exp(-square*z)-math.exp(-t*z),b,a)[0]
                           for a,b in pairs)
        assert abs(f-integral)<2e-14
        assert f*(t-square)>=-1e-14
        if move and t!=square:
            assert f*(t-square)>0
        deriv=math.fsum(quad(lambda z:z*z*math.exp(-t*z),b,a)[0] for a,b in pairs)
        tail=lambda z:(t*t*z*z+2*t*z+2)*math.exp(-t*z)/t**3
        assert abs(deriv-math.fsum(tail(b)-tail(a) for a,b in pairs))<2e-12
        tests+=1
    # Away from 0 no pair can hide inside another. A concentrated mass near 0
    # can contribute a surviving linear term after division by t.
    for n in (16,32,128,512):
        for t in (1.,2.,3.):
            val=n*n*(math.expm1(-t/n)/t-math.expm1(-2/n)/2)
            assert abs(val-(t-2)/2)<=3/n
    print("AREA positive chord measures and zero-frequency defect",tests)


def no_odd():
    checks=0
    for r in range(3,501,2):
        inv=pow(2,-1,r)
        assert inv==(r+1)//2
        for m in (0,1,2,3,7,19,48,96,145):
            a=math.cos(2*math.pi*m*inv/r)
            b=(-1)**m
            assert abs(a-b)<=(math.pi*m/r)**2/2+2e-14
            checks+=1
    print("odd denominators and inverse angular limits",checks)


def old_budget():
    import statistics
    from scipy.stats import t
    raw=(HERE.parents[1]/'2026-12-10'/'audit51'/'data.json').read_bytes()
    assert sha256(raw).hexdigest()=="ebc9047780c5cc48d4283e76ff6777567641b8966e3e842d8d5b630d2570d87a"
    rows=json.loads(raw)['roots']
    values=[]
    for i,(j,tag,a,b,c,d) in enumerate(rows):
        assert j==i
        values.append((a/2+b/2+c+d)/2)
    assert len(values)==24
    q=statistics.mean(values)+float(t.ppf(.95,23))*statistics.stdev(values)/math.sqrt(24)
    need=(1-math.sqrt(.94636))/(2*12**3+1)
    assert .00016447287008<q<.00016447287009 and 20.91<q/need<20.92
    print("stage 265 old diagnostic only: %.11g vs %.11g, ratio %.5g"%(q,need,q/need))


def run():
    if not __debug__:
        raise RuntimeError("This checker requires Python assertions")
    old_budget()
    no_odd()
    chords()
    near_count()
    projection_filter()


if __name__ == "__main__":
    run()
