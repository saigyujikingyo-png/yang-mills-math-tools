#!/usr/bin/env python3
"""Exact finite checks for ES1--3; no spin truncation, physical MC or external proof checker.

Run: OPENBLAS_NUM_THREADS=1 python checks.py
All assertions below use fractions.Fraction. Printed floats are labels only.
The rational finite sign tests validate identities at fixed projective data;
the separate SU2 Wilson counterexample uses analytic all-mode tails.
"""
from fractions import Fraction as Q
from itertools import product
from math import factorial, prod
import hashlib
from pathlib import Path
import random

ROOT = Path(__file__).resolve().parent
RNG = random.Random(2026120701)

def mul(a, b):
    a0,a1,a2,a3=a; b0,b1,b2,b3=b
    return (a0*b0-a1*b1-a2*b2-a3*b3,
            a0*b1+a1*b0+a2*b3-a3*b2,
            a0*b2-a1*b3+a2*b0+a3*b1,
            a0*b3+a1*b2-a2*b1+a3*b0)

def conj(a): return (a[0],-a[1],-a[2],-a[3])
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def add(a,b): return tuple(x+y for x,y in zip(a,b))
def scale(t,a): return tuple(t*x for x in a)
ONE=(Q(1),Q(0),Q(0),Q(0))
BASIS=[tuple(Q(int(i==j)) for i in range(4)) for j in range(4)]

def unit():
    v=[Q(RNG.randint(-5,5),3) for _ in range(3)]
    n=dot(v,v)
    q=((1-n)/(1+n),*(2*x/(1+n) for x in v))
    assert dot(q,q)==1
    return q

def ad(q):
    cols=[mul(mul(q,e),conj(q))[1:] for e in BASIS[1:]]
    return tuple(tuple(cols[j][i] for j in range(3)) for i in range(3))

def mv(M,v): return tuple(dot(row,v) for row in M)

def bessel(n,x,terms=80):
    x=Q(x); t=(x/2)**n/Q(factorial(n)); s=t
    for k in range(1,terms):
        t*=x*x/Q(4*k*(k+n)); s+=t
    nxt=t*x*x/Q(4*terms*(terms+n))
    rat=x*x/Q(4*(terms+1)*(terms+n+1))
    assert 0<=rat<1
    return s,s+nxt/(1-rat)

def ratio(a,b): return a[0]/b[1],a[1]/b[0]
def show(name,iv):
    print(name, '['+format(float(iv[0]),'.14g')+', '+format(float(iv[1]),'.14g')+']',
          '(exact rational endpoints in assertions; printed decimals diagnostic)')

print('ES CHECKS — baseline cd345b45b030d20de2c8f64762bc9dc0a29a729c')
print('seed=2026120701; all assertions exact Fraction; no -O allowed')
assert __debug__, 'Assertions must be enabled'

# ES1: original internal Wilson term = scalar minus adjoint rank-one tensor.
for _ in range(256):
    g,hx,hy,B,C,a,b=[unit() for __ in range(7)]
    E=mul(mul(hy,C),conj(hx))
    lhs=mul(mul(mul(conj(mul(g,hx)),B),mul(g,hy)),C)[0]
    rhs=B[0]*E[0]-dot(B[1:],mv(ad(g),E[1:]))
    assert lhs==rhs
    # Two true crossing Wilson terms with fixed external a,b; linear in g.
    def crossing(t):
        return (mul(mul(mul(conj(a),B),mul(t,hy)),C)[0]
                +mul(mul(mul(conj(mul(t,hx)),B),b),C)[0])
    H=tuple(crossing(e) for e in BASIS)
    assert crossing(g)==dot(H,g)
print('ES1: 256 exact original-edge scalar/tensor identities and 256 boundary-carrier identities PASS')

for h in [Q(1),Q(2),Q(4),Q(8)]:
    i1=bessel(1,h); i2=bessel(2,h); i3=bessel(3,h)
    # All independent positive series satisfy I1-I3=4I2/h, with overlapping enclosures.
    left=(i1[0]-i3[1],i1[1]-i3[0]); right=(4*i2[0]/h,4*i2[1]/h)
    assert max(left[0],right[0])<=min(left[1],right[1])
    k=ratio(i3,i1)
    assert 0<k[0]<k[1]<1
    show('ES1 I3/I1 at H='+str(h),k)

# Sphere moments verify the adjoint mean scalar coefficient term by term.
def sphere_even_moment(k):
    # E w^(2k) on S3 = (1/2)_k/(2)_k.
    t=Q(1)
    for j in range(k): t*=Q(2*j+1,2*(j+2))
    return t
for k in range(30):
    coeff=(4*sphere_even_moment(k+1)-sphere_even_moment(k))/3/Q(factorial(2*k))
    # Integral e^(H w) Ad_g = 2 I3(H)/H, coefficient H^(2k).
    expected=Q(0) if k==0 else Q(1,2**(2*k)*factorial(k-1)*factorial(k+2))
    assert coeff==expected
print('ES1: 30 exact quaternion moment coefficients reproduce 2 I3(H)/H PASS')

def tails(q):
    E=(1+6*q*q+q**4)/(1-q*q)**3-1
    O=4*q*(1+q*q)/(1-q*q)**3
    U=(1+q)/(1-q)**3-1
    assert E+O==U
    return E,O,U

for q in [Q(1,5),Q(1,8),Q(1,10),Q(1,20)]:
    E,O,U=tails(q); eta=2*E+E*E+O*O
    # Check infinite rational sums by differentiating geometric-series identities,
    # also compare a finite prefix with the explicitly algebraic remainder sign.
    pe=sum(Q(d*d)*q**(d-1) for d in range(3,101,2))
    po=sum(Q(d*d)*q**(d-1) for d in range(2,102,2))
    assert pe<E and po<O
    print('ES2 q='+str(q),'E='+str(E),'O='+str(O),'eta='+str(eta),
          'eta_decimal='+format(float(eta),'.12g'))
E,O,U=tails(Q(1,10)); eta=2*E+E*E+O*O
assert eta==Q(345547860599,941480149401)
assert eta<Q(368,1000) and (1+U)**2-1>Q(1276,1000)
print('ES2: all-mode parity-sum algebra and strict unfiltered-bound improvement PASS')

# Two-sided core filtering: finite projective fibers, arbitrary positive large even F.
for _ in range(128):
    total=rhs=Q(0)
    mass=Q(0)
    for fiber in range(7):
        f=Q(RNG.randint(1,1000000))
        el=Q(1)+Q(RNG.randint(-80,80),1000)
        er=Q(1)+Q(RNG.randint(-80,80),1000)
        ol=Q(RNG.randint(-400,400),1000)
        orr=Q(RNG.randint(-400,400),1000)
        assert abs(el-1)<=E and abs(er-1)<=E and abs(ol)<=O and abs(orr)<=O
        total+=f*((el+ol)*(er+orr)+(el-ol)*(er-orr))/2
        rhs+=f*(el*er+ol*orr)
        mass+=f
    assert total==rhs
    assert (1-eta)*mass<=total<=(1+eta)*mass
print('ES2: 128 exact paired-center two-collar controls with large even core weights PASS')

# ES3: exact center-current expansion at fixed SO3 data. Includes arbitrary positive source,
# not merely a globally neutral source or an independent surrogate for Wilson integration.
for K in range(3,9):
    edges=[(i,(i+1)%K) for i in range(K)]
    for _ in range(12):
        e=[Q(RNG.randint(1,20),7) for i in edges]
        r=[Q(RNG.randint(-9,9),10) for i in edges]
        sigmas=list(product([-1,1],repeat=K))
        W={sig:Q(RNG.randint(1,100),13) for sig in sigmas}
        wcache={}
        def Walsh(A):
            key=tuple(sorted(A))
            if key not in wcache:
                wcache[key]=sum(W[sig]*prod(sig[v] for v in A) for sig in sigmas)/Q(2**K)
            return wcache[key]
        direct=[]; expanded=[]
        for m in [0,1]:
            direct.append(sum(W[sig]*prod(e[i]*(1+(-1)**(m*(i==K-1))*r[i]*sig[u]*sig[v])
                                      for i,(u,v) in enumerate(edges)) for sig in sigmas)/Q(2**K))
            z=Q(0)
            for choose in product([0,1],repeat=K):
                A={v for v in range(K) if (choose[v-1]+choose[v])%2}
                z+=(-1)**(m*choose[-1])*Walsh(A)*prod(e)*prod(r[i] for i,c in enumerate(choose) if c)
            expanded.append(z)
        assert direct==expanded
        # Constant source => only empty/full currents; positivity ensures real masses.
        masses=[]
        for m in [0,1]:
            z=sum(prod(e[i]*(1+(-1)**(m*(i==K-1))*r[i]*sig[u]*sig[v])
                       for i,(u,v) in enumerate(edges)) for sig in sigmas)/Q(2**K)
            assert z==prod(e)*(1+(-1)**m*prod(r))
            masses.append(z)
        assert (masses[0]-masses[1])/(masses[0]+masses[1])==prod(r)
print('ES3: 72 exact arbitrary-source Walsh-current and closed-ring controls PASS')

# Explicit nontrivial exact common law: three different projective/exterior fibers,
# core weights differ by six orders of magnitude. Averaging uses F prod E, not uniform.
fibers=[(Q(1),[Q(1),Q(2),Q(3)],[Q(1,2),Q(1,3),Q(1,4)]),
        (Q(10**6),[Q(4),Q(1),Q(2)],[Q(-1,3),Q(1,5),Q(2,3)]),
        (Q(7),[Q(2),Q(3),Q(1)],[Q(3,4),Q(-1,2),Q(1,7)])]
z0=sum(f*prod(es)*(1+prod(rs)) for f,es,rs in fibers)
z1=sum(f*prod(es)*(1-prod(rs)) for f,es,rs in fibers)
expect=sum(f*prod(es)*prod(rs) for f,es,rs in fibers)/sum(f*prod(es) for f,es,rs in fibers)
assert (z0-z1)/(z0+z1)==expect
assert expect!=sum(prod(rs) for f,es,rs in fibers)/3
print('ES3: exact nonuniform common-law weighting, rejecting uniform-fiber replacement PASS')

# Actual collar ratio with C<=1/20: exp(1/10)<553/500 suffices.
def exp_interval(x,terms=80):
    x=Q(x); t=Q(1); s=t
    for k in range(1,terms): t*=x/k; s+=t
    nxt=t*x/terms; rat=x/(terms+1)
    assert 0<=rat<1
    return s,s+nxt/(1-rat)

R=O/(1-E)
assert R==Q(202000,440249)
ex=exp_interval(Q(1,10))
assert ex[1]<Q(553,500)
assert Q(553,500)*(1+R)/(1-R)<3
assert Q(1,2**16)<Q(1,40000)
print('ES3: S>=log10 and C<=1/20 imply rho<1/2; sixteen-collar target <1/40000 PASS')

# Full SU2 Wilson positive-source counterexample. K=32 is even, r=1, epsilon=1/2.
# S=31*3/5>18. Taylor positivity proves e^18>40000, hence q=e^-S<1/40000.
assert sum(Q(18)**j/Q(factorial(j)) for j in range(10))>40000
Esmall,Osmall,Usmall=tails(Q(1,40000))
A=ratio(bessel(2,Q(1)),bessel(1,Q(1)))
assert Q(24019,100000)<A[0]<A[1]<Q(24020,100000)
eps=Q(1,2); d=(1+eps)*Usmall
err=d*(1+eps*A[1])/(1-d)
b_lo=eps*A[0]-err; b_hi=eps*A[1]+err
assert b_lo>Q(1198,10000)
assert b_hi<Q(1203,10000)
show('ES3 all-spin Wilson source imbalance b', (b_lo,b_hi))
show('ES3 I2(1)/I1(1)',A)
print('ES3: full SU2 positive-source counterexample certified b>0.1198 PASS')
print('ALL EXACT CHECKS PASS. Physical probabilities, 4D mass gap and all-source contraction remain OPEN.')

