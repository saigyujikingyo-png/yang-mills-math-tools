"""Exact node extraction and scalar response tests, two Gaussian spectra."""
import math,json
from fractions import Fraction as Q
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]

def nodes():
    c=0
    for J in range(2,23):
        u=[1+Q(2*i,J) for i in range(J)]
        U=sum(u)
        a=[x**(J-1)/math.prod(x-y for y in u if x!=y) for x in u]
        b=[(x-U)*v for x,v in zip(u,a)]
        assert sum(a)==1 and sum(b)==0
        assert max(sum(map(abs,l))for l in (a,b))<= Q(3*J*(12*J)**(J-1), math.factorial(J-1))
        for x in [Q(0),Q(1,10**16),Q(10**17)]+[Q(i,13) for i in range(1,77)]:
            A,B=[sum(v/(x+y) for v,y in zip(l,u)) for l in (a,b)]
            den=math.prod(x+y for y in u)
            assert A==x**(J-1)/den and B==1-(x+U)*A
            assert 0<=A<=Q(1,J) and 0<=1-B<=min(1,8*x/J)
            c+=1
    return c

def score():
    count=0
    for b in (Q(2),Q(2299188,10**6),Q(2510363,10**6),Q(4),Q(1000)):
        for i in range(151):
            m=Q(i,150)
            a=max(m*m,1-3*m/b)
            assert 8*a-2+9*m/b>=1
            count+=1
    assert 145*(9*10**32+10**11+165**2)+81+165*9<=10**37
    assert 2*8000**2*75+3840**2<=10**11
    assert 4*400**2*2+2*960<=2*10**6
    return count

def wick():
    # Anti-heat in the first variable, free second variable, same Gaussian.
    def m(n):return 0 if n%2 else math.prod(range(1,n,2))
    def r(i,y):
        return {l:sum(Q(math.factorial(i)*(-1)**k,math.factorial(k)*2**k*math.factorial(l)*math.factorial(i-2*k-l))*y**(i-2*k-l) for k in range((i-l)//2+1)) for l in range(i+1)}
    count=0
    for x,y in ((Q(1,3),Q(-2,7)),(Q(4,7),Q(5,3))):
        for a in range(11):
            for b in range(11):
                left=sum(z1*z2*m(i+j) for i,z1 in r(a,y).items() for j,z2 in r(b,x).items())
                right=sum(math.comb(a,k)*math.comb(b,k)*math.factorial(k)*y**(a-k)*x**(b-k) for k in range(min(a,b)+1))
                assert left==right
                count+=1
    return count
def ratios(mixed,size):
    theta=np.arange(1,size,dtype=float)*np.pi/size
    u=2-2*np.cos(theta)
    j=np.arange(1,257 if mixed else 2,dtype=float)[:,None]
    x=u+1/j**2
    a=2.**(-j)*np.sin(theta)**2/np.sqrt(x*(x+4))
    e=2*np.arcsinh(np.sqrt(x)/2)
    results=[]
    for n in (0,8,32,128,512,2048,8192):
        w=np.log(a)-2*n*e
        b=np.exp(w-w.max())
        results.append(float((b*np.exp(-e)).sum()/b.sum()))
    assert results==sorted(results)
    return results
def data():
    series={}
    for key in ['gapped','gapless']:
        a,b=[ratios(key=='gapless',s) for s in [8192,16384]]
        assert np.max(abs(np.subtract(a,b)))<2e-12
        series[key]=[round(x,10) for x in b]
    return dict(nodes=nodes(),score=score(),wick=wick(),powers=[0,8,32,128,512,2048,8192],ratios=series)
if __name__=='__main__':print(json.dumps(data(),indent=2))
