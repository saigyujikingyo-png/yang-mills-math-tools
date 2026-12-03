"""All orders after the projection. Surface cuts and a single vacuum-arm comparison."""
from fractions import Fraction as Q
from itertools import product
from math import factorial,prod
from hashlib import sha256
from pathlib import Path
import numpy as np
from scipy.stats import t
import json

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
def old():
    z=ROOT/'scalar/shear_microstep_confirm_frames.npz'
    assert sha256(z.read_bytes()).hexdigest()=='5245255a719761009459ba3eca36f90192212b2b392e9d46a7410089d9bf6e55'
    with np.load(z,allow_pickle=False) as a:
        assert a['design_sha256'].item()==sha256((z.parent/'shear_microstep_confirm_design.json').read_bytes()).hexdigest()
        f=a['frames']
    assert f.shape==(2,32,128,5)
    for side,a in zip([4,6],f):
        w,v,c0,c1,uu=a.mean(1).T
        u=Q(33,8)
        y=[c1,c1-c0/10,w/10-v,w,v-w/64,uu,w]
        lim=[6*u,6*u*Q('1.1'),Q('39.6'),36,Q(65,64)*36,u*u,36]
        ends=[]
        for i,(x,cap) in enumerate(zip(y,lim)):
            width=t.isf(.02/14,31)*x.std(ddof=1)/32**.5+float(cap)*side**3*(.43**33+.43**36)+1e-12
            ends.append(float(x.mean()+(-1 if i<5 else 1)*width))
        assert min(ends[:4])>0
        yield side,ends,min(ends[:2])**2/(ends[5]*ends[6])
def cuts(n):
    sites=list(product(range(n),repeat=3))
    def shift(x,i):return tuple((v+(i==j))%n for j,v in enumerate(x))
    edges=[(x,i) for x in sites for i in (2,1,0)]
    ranks={e:i for i,e in enumerate(edges,1)}
    counts=[0]*(len(edges)+1)
    for x in sites:
        for i in range(3):
            for j in range(i):
                indices=[ranks[e] for e in [(x,i),(x,j),(shift(x,i),j),(shift(x,j),i)]]
                for cut in range(min(indices),max(indices)):counts[cut]+=1
    assert counts[0]==counts[-1]==0
    return max(counts)
def exp_upper(x):
    # For 0<=x<1, strict upper bound of exp(x).
    assert 0<=x<1
    return sum(x**j/factorial(j) for j in range(21))+2*x**21/factorial(21)
def z_upper(x):
    s=x*x/4
    assert s<13
    return sum(s**i/(factorial(i)*factorial(i+1)) for i in range(24))+2*s**24/(factorial(24)*factorial(25))
def up10(x,digits):
    return Q(-((-x*10**digits)//1),10**digits)
def scalar():
    checks=0
    for i,j,n in product(range(13),range(13),range(1,8)):
        x,y=Q(max(i,j),12),Q(min(i,j),12)
        a,b=x**4,y**4
        left=((1-b)*a**n-(1-a)*b**n)**2
        second=(a-b)**2*a**(2*n-2)
        right=(x-y)**2*(x**(8*n-2)+y**(8*n-2))
        assert left>=second>=right
        checks+=1
    return checks
def main():
    gini=json.loads((HERE.parent/'wall-refresh/gini.json').read_text())
    c=Q(gini['certificates']['2.299188']['two_lower_1e9'],10**9)
    assert c==Q('.246142134')
    assert Q('.81')**4>Q('.43')
    beta=Q('2.299188')
    one=up10(exp_upper(beta/4)**4,16)
    # sech²(beta), lower bound via the maximum of cosh on [1,one] in exp units.
    arm=4/(one+1/one)**2
    data=[]
    for (l,old7,learned),s,k,decade in zip(old(),[Q('7.8148e-6'),Q('4.4644e-6')],[78,164],[429,1019]):
        assert Q.from_float(learned)>s and k==cuts(l)
        V=l**3
        zg=up10(z_upper(beta*3*V/(V-1)),16)
        # local reference, one future boundary factor, m>=1
        num=c*arm*Q('.19')*s
        den=36*V**2*zg**(V-1)*one**(4*k)
        floor=num/den
        assert 1<floor*10**decade<10
        data.append(dict(side=l,seven_bounds=old7,variance_lower=learned,
            retain=str(s),max_crossing=k,gauge_factor_base_upper=str(zg),
            two_step_over_N_power=-decade,mantissa_lower=float(floor*10**decade)))
    return dict(cases=scalar(),reference_rows=8192,one_arm_lower=float(arm),results=data)
if __name__=='__main__':print(json.dumps(main(),indent=2))
