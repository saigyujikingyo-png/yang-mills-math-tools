"""One retrospective chain event. Exact arithmetic after reading each archived double."""
from fractions import Fraction as Q
from pathlib import Path
from math import isqrt
import hashlib
import json
import sys
import numpy as np
from scipy.stats import t
from band import coeff
HERE=Path(__file__).resolve().parent
ORIG=HERE.parent/'forward-rank'
sys.path.insert(0,str(ORIG))
from control import seams

HASH={4:'ac07617506332bc04e499a65825d9d21cd83bf7585c9d814cd0998e273732a43',
      6:'2714c98af4717d55df687825a61b9dc9546769207c73e07d13dc3ad3fda5465d'}
# Exact real characters, including the antipode once.
W={4:([1,2,1,0],[1,0,-1,0],[1,-2,1,0]),
   6:([1,2,2,1],[1,1,-1,-1],[1,-1,-1,1],[1,-2,2,-1])}
GS={4:((Q(3,20),30),(Q(17,100),27),(Q(7,25),24)),
    6:((Q(17,100),31),(Q(1,8),27),(Q(1,10),24),(Q(31,100),24))}
UNIT=10**14
CRIT=Q(18,5)
num=lambda z:float('%.11g'%float(z))


def up_sqrt(v):
    assert v>=0
    x=isqrt(v.numerator//v.denominator)
    return x if x*x==v else x+1


def lower(v):
    return v.numerator//v.denominator


def event(L):
    x=np.load(HERE/f'extended{L}.npz',allow_pickle=False)['x']
    assert x.shape==(48,48,2,7,4) and np.isfinite(x).all()
    assert hashlib.sha256(x.tobytes()).hexdigest()==HASH[L]
    raw=np.load(ORIG/f'box{L}.npz',allow_pickle=False)['x']
    assert x[:,:,:,:5,:3].tobytes()==raw.tobytes()
    if L==4:assert np.array_equal(x[...,3],x[...,1])
    z=x[:,:,1]
    y=np.empty((48,7,4),dtype=object)
    for i,j,r in np.ndindex(*y.shape):
        y[i,j,r]=sum(map(Q.from_float,z[i,:,j,r]))/48
    N,s,step=(224,Q(43,100),8) if L==4 else (132,Q(27,100),6)
    assert (1+s*s)/(1+s)**2<(Q(58,100) if L==4 else Q(67,100))
    err=[2*L*s**((N-i)//step) for i in range(7)]
    alpha=[Q(1)]+[-b for b in coeff(5,Q(3,5))[1:]]
    out=[]
    for k,(wt,(q,b)) in enumerate(zip(W[L],GS[L])):
        b=Q(b,1000)
        m=y@np.array(wt,dtype=object)
        # Each k and L is checked separately; no independence across momenta.
        def line(co):
            co=co+[Q(0)]*(7-len(co))
            f=m@np.array(co,dtype=object)
            a=sum(f)/48
            se2=sum((r-a)**2 for r in f)/(48*47)
            fee=sum(abs(x0)*v for x0,v in zip(co,err))
            spread=up_sqrt(se2*(CRIT*UNIT)**2)
            return dict(lo=lower((a-fee)*UNIT)-spread,hi=-lower(-(a+fee)*UNIT)+spread,
                        delta_unit=spread,thermal=num(fee),mean=num(a),SE=num(float(se2)**.5),
                        cold=num(sum(f[::2])/24),hot=num(sum(f[1::2])/24))
        H00=line([q,-1])
        H01=line([-b*q,b+q,-1])
        H11=line([b*b*q,-b*b-2*b*q,2*b+q,-1])
        H05=line([Q(1,25000),0,0,0,0,-1])
        H06=line([Q(1,16000),0,0,0,0,0,-1])
        test=line(alpha)
        l,r,h=H00['lo'],H11['lo'],max(-H01['lo'],H01['hi'])
        det=l*r-h*h
        assert min(l,r,det,H05['lo'],H06['lo'],test['lo'])>0,(L,k,l,r,det,H05,H06,test)
        out.append(dict(k=k,q=str(q),shear=str(b),guard=[l,r,h],det=det,
                        H00=H00,H01=H01,H11=H11,moment5=H05,moment6=H06,gamma5=test,
                        raw_means=list(map(num,m.mean(axis=0)))))
    return out


def run():
    p0,p1=seams()
    assert p0>.58 and p1>.67
    assert 2*Q(15,1000)+49*Q(2,4900)==Q(1,20)
    edge=t.isf(.02/49,47)
    assert edge<float(CRIT)
    assert Q(10)**2/25000<Q(1,3)**5
    return dict(tails=49,critical=num(edge),used=str(CRIT),unit=UNIT,
                purity=[num(p0),num(p1)],boxes={str(L):event(L) for L in (4,6)})


if __name__=='__main__':print(json.dumps(run(),indent=2))
