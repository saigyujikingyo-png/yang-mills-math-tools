"""Independent checks of the two-axis example and the random end filter."""
from fractions import Fraction as Q
import numpy as np
import json,math,cmath
from pathlib import Path
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
def tails():
    count=0
    for k in [1,2,3,5,9,17]:
        for j in range(1,9):
            theta=math.pi*j/8
            delta=math.sin(theta/2)
            b=math.ceil(4/delta)
            h=k*(b-1)
            a=np.array([1.])
            for _ in range(k):a=np.convolve(a,np.full(b,1/b))
            for r in [0,.01,.5,.9,.999,1]:
                w=r*cmath.exp(1j*theta)
                for m in [2*h,2*h+1,3*h+13]:
                    val=sum(a[i]*(w**i-w**(m+1-i))/(1-w) for i in range(h+1))
                    assert abs(val)<=2**(1-k)/delta+1e-12
                    count+=1
    return count
def negative():
    n=0
    for m in [Q(1),Q(1,4),Q(1,100),Q(1,10000)]:
        for j in range(21):
            v=Q(j,5)
            for i in range(21):
                u=Q(i,5)
                assert 6-m-v>=1 and (6+u)/(m+u+v)==1+(6-m-v)/(m+u+v)
                assert u*(1-u/4)*(6+u)/(m+u+v)<=10
                n+=1
    return n
def ratios(mixed,size):
    theta=np.arange(1,size,dtype=float)*np.pi/size
    u=2-2*np.cos(theta)
    j=np.arange(1,257 if mixed else 2,dtype=float)[:,None]
    x=u+1/j**2
    a=2.**(-j)*np.sin(theta)**2*(6+u)/np.sqrt(x*(x+4))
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
    return dict(end_filters=tails(),rational_controls=negative(),powers=[0,8,32,128,512,2048,8192],ratios=series)
if __name__=='__main__':print(json.dumps(data(),indent=2))
