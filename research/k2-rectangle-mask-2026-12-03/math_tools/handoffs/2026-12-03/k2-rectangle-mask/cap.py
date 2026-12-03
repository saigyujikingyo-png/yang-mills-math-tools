"""Retrospective all-time bound for the two signed spatial scores, with exact PSD checks."""
from fractions import Fraction as F
from itertools import product
import json
from math import ceil, floor, isqrt
from scipy.stats import t

from run import digest, HERE, load


def root_up(x,digits=15):
    s=10**digits
    return F(isqrt(x.numerator*s*s//x.denominator)+1,s)


def pd(a):
    """Strict positive definiteness by rational symmetric elimination."""
    pivots=[]
    while a:
        u=a[0][0]
        assert u>0
        pivots.append(u)
        a=[[a[i][k]-a[i][0]*a[0][k]/u for k in range(1,len(a))] for i in range(1,len(a))]
    return pivots


def mat(v):
    a,b,c=v
    return [[a,b],[b,c]]


def report():
    assert digest(HERE/"keep.npz")=="d54380957dc8e2a05f095ff92e9181054506f19d21d441bb49da785650133bd5"
    # Interpret the stored double observations as exact dyadics for this calculation.
    frames=load("keep")
    r=[[sum(map(F.from_float,map(float,x)))/len(x) for x in chain[:,2:10].T]
       for chain in frames]
    n=len(r)
    assert n==80
    avg=lambda x:sum(x)/n
    mean=[avg(z) for z in zip(*r)]
    def covariance(i,j):
        return sum((row[i]-mean[i])*(row[j]-mean[j]) for row in r)/(n*(n-1))
    t0=F("3.13")
    q=F("8.34")
    assert t.isf(.015/12,79)<float(t0)
    assert (1+q/79)**39>50
    thermal=F(".43")**27+F(".43")**28
    base=[4*i*(3+6*F("2.299188")) for i in (4,8)]
    nine=F(1,10**9)
    pairs=[(0,0),(0,1),(1,1)]
    boxes=[]
    for sign in (-1,1):
        b=[]
        for i,(u,v) in enumerate(pairs):
            z=[row[2+i]+sign*2*row[5+i] for row in r]
            mid=avg(z)
            d=t0*root_up(sum((x-mid)**2 for x in z)/(n*(n-1)))+3*thermal*base[u]*base[v]+nine
            b.append((F(floor((mid-d)*10**5),10**5),F(ceil((mid+d)*10**5),10**5)))
        boxes.append(b)
    A=mat([F("9.58"),F("10.70"),F("37.62")])
    pd(A)
    pivots=[]
    for e,f in product(product(*boxes[0]),product(*boxes[1])):
        lo,hi=mat(e),mat(f)
        pivots.append(min(pd([lo[i]+A[i] for i in range(2)]+[A[i]+hi[i] for i in range(2)])))
    assert len(pivots)==64
    # Bound the largest covariance eigenvalue in the A metric, rounded upward.
    S=mat([covariance(i,j) for i,j in pairs])
    pd(S)
    lam=F("4.459e-8")
    pd([[lam*A[i][j]-S[i][j] for j in range(2)] for i in range(2)])
    def norm2(x,y):
        a,b=A[0]
        d=A[1][1]
        return (d*x*x-2*b*x*y+a*y*y)/(a*d-b*b)
    pad=[thermal*x*8*(6+F(4,64))+nine for x in base]
    # The four corners jointly include the center and thermal/pad box.
    center=max(root_up(norm2(mean[0]+i*pad[0],mean[1]+j*pad[1])) for i,j in product((-1,1),repeat=2))
    upper=(center+root_up(q*lam))**2
    up=lambda x:ceil(x*10**14)/10**14
    return dict(status="retrospective working region for this score space only",
                risk={"six_Gram_scalars":.015,"two_response_Hotelling":.020,"purity":.015},
                student=float(t0),hotelling=float(q),vertices=len(pivots),
                gram_minus_plus=[[[float(x) for x in pair] for pair in box] for box in boxes],
                A=[[float(x) for x in row] for row in A],
                min_pivot_lower=floor(min(pivots)*10**8)/10**8,
                signed_response=list(map(float,mean[:2])),thermal_pad=list(map(float,pad)),
                mean_covariance=[[float(x) for x in row] for row in S],
                generalized_eigenvalue_upper=float(lam),center_including_pad=up(center),
                Cauchy_upper=up(upper),half_Cauchy_upper=up(upper/2))


if __name__=="__main__":
    print(json.dumps(report(),indent=2))
