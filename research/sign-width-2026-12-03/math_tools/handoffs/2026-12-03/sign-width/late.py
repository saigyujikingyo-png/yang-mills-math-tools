"""Exact small spectra and dyadic-window tests for two coherent transfer times."""
from bounds import Q, down, report
from functools import lru_cache
from math import comb
from itertools import product

def det(c,j):
    return c(j)*c(j+2)-c(j+1)**2


def matrix(c,a,b):
    x=a+b
    return [[c(x),c(x+1)],[c(x+1),c(x+2)]]


def mul(x,y):
    return [[sum(a*b for a,b in zip(r,c)) for c in zip(*y)] for r in x]


def inv(x):
    (a,b),(c,d)=x
    return [[v/(a*d-b*c) for v in r] for r in ((d,-b),(-c,a))]


def psd(x):
    (a,b),(c,d)=x
    return b==c and a>=0 and d>=0 and a*d>=b*c


def gamma(c,a,b):
    return det(c,a+b)**2/(det(c,2*a)*det(c,2*b))


def audit():
    cases=windows=0
    @lru_cache(None)
    def uniform(j):
        return Q(1,j+1)
    def ceilhalf(n):return (n+1)//2
    for b in (Q(1),Q(4,5)):
        for typ in ('uniform','atom','finite','tiny'):
            @lru_cache(None)
            def c(j):
                z=Q(1,3)**j/2+Q(7,8)**j/2
                v=dict(uniform=uniform(j),atom=Q(1,2)+uniform(j)/2,finite=z,
                       tiny=(1-Q(1,2**60))*z+Q(1,2**60)*uniform(j))[typ]
                return b**j*v
            for n in range(1,65):
                t=det(c,2*n)
                g=c(n)*c(2*n+1)-c(n+1)*c(2*n)
                d=det(c,2*n-1)
                assert g>=n*d and d>=t>0
                f=g*g/(c(2*n)*t)
                assert 1>=f>=n*n*d/c(2*n)
                assert t>=det(c,1)**(2*n)/det(c,0)**(2*n-1)
                assert gamma(c,0,n)>=det(c,n)/det(c,0)>0
                if typ=='uniform':
                    assert gamma(c,0,n)==gamma(uniform,0,n)
                    assert det(c,n)==b**(2*n+2)/((n+1)*(n+2)**2*(n+3))
                for a in {0,n//2,n-1}:
                    z=matrix(c,a,n)
                    cap=mul(mul(z,inv(matrix(c,a,a))),z)
                    u=matrix(c,n,n)
                    q=gamma(c,a,n)
                    assert psd([[cap[i][j]-q*u[i][j] for j in range(2)] for i in range(2)])
                    assert psd([[u[i][j]-cap[i][j] for j in range(2)] for i in range(2)])
                    cases+=1
            for seq in (c,lru_cache(None)(lambda i:det(c,i))):
                for t in range(1,10):
                    a=4
                    for step in (1,t):
                        starts=range(a,25,step)
                        v=Q(1)
                        for x in starts:
                            v*=seq(2*x)*seq(2*x+2*t)/seq(2*x+t)**2
                        end=2*starts[-1]+2*t
                        y=seq(end)*seq(2*a)/(seq(end-1)*seq(2*a+1))
                        assert 1<=v<=y**(t*(ceilhalf(t) if step==1 else 1))
                        windows+=1
    # Number of times a log-slope increment can occur in a family of windows.
    for t in range(1,100):
        for step in (1,t):
            count=[0]*(2*(101*step+t)+1)
            for j in range(101):
                for v in range(1,2*t):
                    count[2*j*step+v]+=min(v,2*t-v)
            assert max(count)<=t*(ceilhalf(t) if step==1 else 1)
    # Narrow switches at m_j=2^(4j). Exact comparison of the log line gaps.
    sharp=[]
    for j in range(2,15):
        s=2**(2*j)
        m=s*s
        E=lambda k:Q(1,2**k)
        a=lambda k:-sum((E(l)-E(l+1))*2**(4*l) for l in range(1,k))
        f=lambda k:a(k)-m*E(k)
        assert f(j)==f(j+1) and E(j)-E(j+1)==Q(1,2**(j+1))
        assert all(f(k)<f(j) for k in range(1,24) if k not in (j,j+1))
        sharp.append(int((E(j)-E(j+1))*s))
    report(dict(matrix_checks=cases,window_products=windows,overlap_counts=198,
                exceptional_log_separations=sharp,
                uniform_Gamma={n:down(gamma(uniform,0,n),14) for n in (1,2,4,8,16,32,64)},
                common_scale_independent=True))
if __name__=='__main__':
    audit()
