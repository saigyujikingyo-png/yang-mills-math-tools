"""Two-step Gini deficit by upper bounds on Wilson cap probabilities."""
from fractions import Fraction as F
from math import factorial
import json
from .shear_wall_refresh import expupper, up


def z(s):  # Z(sqrt(s)), outward at 24 decimal places
    u=s/4
    assert 0<=u<=60
    t=F(1)
    v=t
    for n in range(1,51):
        t*=u/(n*(n+1))
        v+=t
    e=t*u/(51*52)/(1-u/(52*53))
    scale=10**24
    return F(v*scale//1,scale),F(up(v+e,scale),scale)


def gini(beta, end):
    lo,hi=z(4*beta**2)
    density=expupper(6*beta,72)/z(36*beta**2)[0]
    density=F(up(density,10**14),10**14)
    L=F(0)
    old=1/lo
    for i in range(1,end+1):
        s=F(i,100)
        a,b=z(beta**2*(4-s*s))
        # 2/pi < 2/3.14159. Taylor order 22 in the exponential is upper.
        radial=sum((-3*beta)**k*s**(2*k+3)/(factorial(k)*(2*k+3)) for k in range(23))
        p=1-2*density*radial/F('3.14159')
        p=F(p*10**16//1,10**16)
        width=F((1/b-old)*10**20//1,10**20)
        assert width>0 and 0<p<1
        L+=width*p*p
        old=1/a
    eps=old-1/hi
    gain=(2*lo*L-4*eps-2*hi*eps**2)/(hi-1/hi)
    assert gain>0
    c=2/(hi+1)+gain
    rate=F(c*10**9//1,10**9)
    q=1-rate
    e4=1-q*q
    return {'shells':end,'last_survival_lower_1e9':int(p*10**9),
            'gain_lower_1e9':int(gain*10**9),'two_lower_1e9':int(rate*10**9),
            'two_extra_lower_1e9':int(q*rate*10**9),
            'physical_B_lower_1e9':int(4*(1-q)/(1+q)*10**9),
            'physical_T_extra_lower_1e9':int(4*((1-q*q)/(1+q*q)-(1-q)/(1+q))*10**9),
            'four_lower_1e9':int(e4*10**9),'four_extra_lower_1e9':int(q*q*e4*10**9)}


def chord():
    # Exact mirror strip comparison for 5-point row distributions.
    from itertools import product
    count=0
    for M in map(F,[2,4,8]):
        a=1/M
        grid=[a, a+F(1,8), F(1), M-F(1,4),M]
        e=F(1,5)
        for seq in product((1,2,3),repeat=5):
            p=[F(w,sum(seq)) for w in seq]
            u=sum(t*x for t,x in zip(p,grid))
            g=gap=left=right=over=F(0)
            for i,j in product(range(5),repeat=2):
                l,h=sorted((grid[i],grid[j]))
                w=p[i]*p[j]
                g+=w*(h-l)/2
                gap+=w*(l-a)*(M-h)
                left+=w*min(l-a,e)*(M-h)
                right+=w*l*h*min(1/h-a,e)*(M-1/l)
                over+=w*min(l-a,e)*min(M-h,M*h*e)
            assert (M+a-2)*u-(M-a)*g==(u-1)**2+gap
            assert gap>=left+right-over and over<=2*M*e*e*u
            count+=1
    return count


def main():
    results={b:gini(F(b),end) for b,end in [('2.299188',39),('2.510363',40)]}
    for b,threshold in zip(results,[246142130,189297970]):
        assert results[b]['two_lower_1e9']>=threshold
    print(json.dumps({'row_tests':chord(),'certificates':results},indent=2))

if __name__=='__main__':
    main()
