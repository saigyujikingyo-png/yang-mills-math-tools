"""Offline checks for the relative partition identities and four-colour box response."""
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
import math
from pathlib import Path
import random
import re
import sys

HERE = Path(__file__).resolve().parent
if not __debug__:
    raise SystemExit("use ordinary Python with assertions enabled")


def mirror():
    rng = random.Random(20261214)
    count = zeros = tests = 0
    # A and B are squares of integer arrays, possibly rectangular.
    # This gives exact square roots, with no tolerance near a missing edge.
    for u, v, k, repeats in ((2, 2, 2, 96), (2, 3, 2, 85),
                             (3, 3, 3, 55), (2, 2, 5, 33)):
        for _ in range(repeats):
            a = [[rng.randrange(5) for y in range(v)] for x in range(u)]
            b = [[rng.randrange(4) for x in range(u)] for y in range(v)]
            c = [[a[x][y]*b[y][x] for y in range(v)] for x in range(u)]
            d = [[sum(c[x][y]*c[t][y] for y in range(v))
                  for t in range(u)] for x in range(u)]
            S = sum(d[x][x] for x in range(u))
            R = sum(math.prod(d[x[i-1]][x[i]] for i in range(k))
                    for x in product(range(u), repeat=k))
            assert 0 <= R <= S**k
            def root(x,y):
                return math.prod(a[x[i]][y[i]]*b[y[i]][x[(i+1)%k]]
                                 for i in range(k))
            L = M = 0
            weights = []
            px,py = [0]*u,[0]*v
            for x in product(range(u), repeat=k):
                for y in product(range(v), repeat=k):
                    xr = tuple(x[-i] for i in range(k))
                    yr = tuple(y[-i-1] for i in range(k))
                    t,r = root(x,y),root(xr,yr)
                    L += t*t
                    M += t*r
                    px[x[0]] += t*t
                    py[y[0]] += t*t
                    weights.append((x,y,t*t,r*r))
                    count += 1
                    if not t or not r:
                        zeros += 1
            assert M == R
            if not L:
                continue
            assert sum(r for x,y,t,r in weights) == L
            tv = sum(abs(t*L**(2*k-1) - math.prod(px[i] for i in x)
                         * math.prod(py[j] for j in y)) for x,y,t,r in weights)
            assert M*L**(2*k-1) >= L**(2*k)-tv
            js = math.fsum(t*math.log(2*t/(t+r))/L
                           for x,y,t,r in weights if t)
            kl = math.fsum(t*math.log(t*L**(2*k-1) /
                           (math.prod(px[i] for i in x)*math.prod(py[j] for j in y)))/L
                           for x,y,t,r in weights if t)
            assert js >= -1e-14 and js <= kl+2e-14
            assert M/L + js/math.log(2) >= 1-2e-14
            tests += 1
    print('MIRROR',tests,'positive rings,',count,'configurations,',zeros,'zero corners')
    assert zeros and count > 70000


def holes():
    for k in (2,3,4):
        A=((1,2),(5,3))
        B=((2,3),(7,4))
        def weight(v, stride=1):
            return math.prod(A[v[2*i]][v[2*i+1]] *
                       B[v[2*i+1]][v[2*((i+stride)%k)]] for i in range(k))
        W=0
        for v in product(range(2),repeat=2*k):
            def f(x,y):
                return weight((v[0],y,x,*v[3:]))
            for x,y,t,w in product(range(2),repeat=4):
                assert f(x,y)*f(t,w)*B[y][t]*B[w][x]==f(t,y)*f(x,w)*B[y][x]*B[w][t]
            W+=weight(v,0)
        assert W==43**k
    A=B=((3,0),(0,1))
    k=2
    h=list(product(range(2),repeat=4))
    assert sum(map(weight,h))==sum(weight(v,0) for v in h if weight(v))==82
    assert sum(weight(v,0) for v in h)==100
    A=((1,0),(0,1))
    B=((0,1),(1,0))
    assert sum(map(weight,h))==2 and sum(weight(v,0) for v in h)==0
    print('FOLD support and four-point checks passed')


def layouts():
    # The half turn has order 2 only on the quotient by the shorter spatial axis.
    for space in (12,16,24):
        for k in (2,4,6,8):
            R=48
            T=R//k
            s=space//2
            def project(x,y):
                return (x%T,(y-(x//T)*s)%space)
            for t,y in product(range(R), repeat=2):
                assert project(t,y)==project((t+T)%R,(y+s)%R)
                assert project(*project(t,y))==project(t,y)
                assert len({((t+j*T)%R,(y+j*s+l*space)%R)
                            for j in range(k) for l in range(R//space)})==k*R//space
    # Physical length unit R/1056. The representation of the half turn has
    # order 66 on the long spatial circle, not 2.
    q=[F(1),F(32),F(33,2),F(1)]
    assert all((1056/a).denominator==1 for a in q+list(map(F,[4,8,32])))
    assert 1056%66==0 and 1056//32==33
    for w in ((F(1),0,0,-1),(F(1,2),F(1,2),-1,0)):
        assert sum(w)==sum(a*b for a,b in zip(q,w))==0
    assert F(1,10)-8*F(3,256)==F(1,160)
    assert F(1,10)-3*F(1,32)>0>F(1,10)-4*F(1,32)
    print("layouts, common volume subtraction and derivative margins passed")


def legacy():
    from scipy.stats import t
    from statistics import mean,stdev
    p=HERE.parents[1]/'2026-12-10'/'audit51'/'data.json'
    raw=p.read_bytes()
    assert sha256(raw).hexdigest()=='ebc9047780c5cc48d4283e76ff6777567641b8966e3e842d8d5b630d2570d87a'
    v=[]
    for i,row in enumerate(json.loads(raw)['roots']):
        j,_,a,b,c,d=row
        assert j==i
        v.append(((a/2+c)+(b/2+d))/2)
    assert len(v)==24
    m=2*12**3+1
    need=(1-math.sqrt(.94636))/m
    upper=mean(v)+t.ppf(.95,len(v)-1)*stdev(v)/math.sqrt(len(v))
    assert .00016447287008<upper<.00016447287009 and 20.91<upper/need<20.92
    print("stage 265, old rows only",len(v),'per chord',upper,'need',need,'ratio',upper/need)


def labels():
    docs="FIELD FILTER FRAME COMPARE SYMBOL FLUX SLICE HESSIAN LOOPS SPIN FREQUENCY FOLD RETURN MIRROR".split()
    numbers=[]
    for doc in docs:
        body=(HERE/(doc+'.md')).read_text()
        assert body.count(r'\[')==body.count(r'\]') and body.count(r'\(')==body.count(r'\)')
        numbers+=re.findall(r'\\tag\{([0-9a-z]+)\}',body)
    assert sorted(numbers)==sorted([str(i) for i in range(1,65)]+['42a'])
    print("equation numbers",len(numbers))


if __name__=='__main__':
    labels()
    layouts()
    holes()
    mirror()
    legacy()
    import frequency
    frequency.check('--full' in sys.argv)
    print('PASS')
