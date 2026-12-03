"""Independent cyclic DFT and exact comparison using the same 28 one-sided endpoints."""
from fractions import Fraction as F
from pathlib import Path
from itertools import product
from math import exp,factorial,ceil
from scipy.special import stdtrit
import numpy as np,json,math
here=Path(__file__).resolve().parent
src=here.parent/'line-transfer'
root=here.parents[3]

def orbit(k,L):
    counts={}
    h=0
    for i in k:
        j=min(i,L-i)
        counts[j]=counts.get(j,0)+1
        h+=int(2*i%L!=0)
    return 2**h*6//math.prod(factorial(n) for n in counts.values())
def ceilq(x):return -((-x)//1)
def cap(j,p,g):
    f=lambda x:(1+g*x**(2*j))/(1+g*x**j)**2
    a=0
    b=10**10
    while b-a>1:
        m=(a+b)//2
        if f(F(m,10**10))<p:b=m
        else:a=m
    assert f(F(b,10**10))<p<=f(F(a,10**10))
    return b
def verify(L):
    a=np.load(src/f'box{L}.npz',allow_pickle=False)['x']
    assert a.shape==(64,56,2,5,4)
    q=a[:,:,1]
    k=np.minimum(np.arange(L),L-np.arange(L))
    x=q[:,:,:3,k]-3*q[:,:,1:4,k]
    y=np.fft.fft(x,axis=-1)
    assert abs(y.imag).max()<1e-13
    data=y.real.mean(1)[:,:,:L//2+1]
    m=data.mean(0)
    err=-stdtrit(63,.02/28)*np.sqrt(((data-m)**2).sum(0)/(63*64))
    j,n,s,p,sub,key=(8,224,F('.43'),F('.58'),'math_tools/frontier_2026/midpoint-purity-seam.json','log_estimate') if L==4 else (
                       6,132,F('.27'),F('.67'),'scalar/mixed_paired_expansion_data/sewn.json','log_ratio')
    a0=json.loads((root/sub).read_text())
    paid=exp(a0[key]+stdtrit(15,.015)*a0['se_working'])
    assert paid>float(p) and (1+s*s)<p*(1+s)**2
    scale=10**14
    fee=ceilq(8*L*s**((n-3)//j)*scale)
    saved=json.loads((src/'sample.json').read_text())[str(L)]['arms']['endpoints']
    rows=[]
    for i,v in enumerate(saved):
        left=(np.floor((m-err)[:,i]*scale).astype('int64')-fee).tolist()
        high=math.ceil((m+err)[1,i]*scale)+fee
        assert left==v['lower'] and high==v['upper_cross']
        t=3*v['floor_Aover3_minus_H']
        assert min(left[0],left[2])>t
        assert (left[0]-t)*(left[2]-t)>=max(high*high,left[1]**2)
        rows.append(left[0]-24*high+144*left[2])
    d=min(rows)
    assert d=={4:1847163509251,6:1897616081801}[L]
    tail=(1-F(2*d,L*scale))/81
    levels=[[min(orbit((i,j,k),L) for j in range(L) if 2*j%L)
             for k in range(L//2+1)] for i in range(L//2+1)]
    groups=sorted({a for row in levels for a in row})
    assert min(groups)>=6
    return dict(side=L,working_purity=round(paid,10),floor_paid=str(p),rows_e14=rows,
                tail_e10=ceilq(tail*10**10),minimum_xz=levels,
                top_by_orbit_e10={str(g):cap(j,p,g) for g in groups},
                top6_refined_e10=cap(j,F('0.583473007' if L==4 else '0.675653956'),6),
                threshold_purity=str((1+6*F(3,4)**(2*j))/(1+6*F(3,4)**j)**2))
def run():
    cnt=0
    for L in range(4,26,2):
        for k in product(range(L),repeat=3):
            if any(2*x%L for x in k):
                assert orbit(k,L) in (6,8,12,24,48)
                cnt+=1
    for i in range(193):
        x=F(i,192)
        assert 1-(1-3*x)*(12*x-1)**2==3*x*(12*x-3)**2
        assert x<F(3,4) or 3*x*(12*x-3)**2>=81
    return dict(boxes=[verify(L) for L in (4,6)],orbits=cnt,cubic=193)
if __name__=='__main__':print(json.dumps(run(),indent=2))
