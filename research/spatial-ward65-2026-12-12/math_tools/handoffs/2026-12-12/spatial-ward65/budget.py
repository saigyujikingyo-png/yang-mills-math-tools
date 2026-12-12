"""Stage 65. Strict rational budgets, finite-operator identities and counterexamples."""
from fractions import Fraction as F
from pathlib import Path
from math import factorial, log, exp, sqrt
from itertools import product
import sys
import numpy as np

OLD=Path(__file__).resolve().parents[1]/'spatial-record64'
sys.path.insert(0,str(OLD))


def bessel(j,t):
    assert t>=0
    s=F(0)
    for n in range(52):
        s+=(t/2)**(j+2*n)/(factorial(j+n)*factorial(n))
    next_term=(t/2)**(j+104)/(factorial(j+52)*factorial(52))
    ratio=t*t/(4*53*(j+53))
    assert ratio<1
    return s,s+next_term/(1-ratio)


def betas():
    # (11)-(15) for SU(2). Inequality uniform up to arbitrarily high beta.
    r=F('.47916')
    assert max(F(27,2),8+3/r,6*(8+F(17,4)/r)/8)<F('14.3')
    assert F('3.79')**2>F('14.3')
    assert (3*F('.21')**2*r/128)**2/96>F('2.5e-9')
    for beta in map(F,('2.299188','2.510363')):
        q=lambda s: bessel(2,s)[0]/bessel(1,s)[1]
        a,b=q(beta),q(6*beta)
        assert a>r and b>F('.865')
        assert 32*a*a/(9*F(22,7)**2)>F('.08264')
        assert (a*b)**3/2>F('.033')
        print('beta',beta,'fixed bit, m=1, m=2 (three)',float(32*a*a/(9*F(22,7)**2)),
              float((a*b)**3/2),float(3*(a*b)**5/2))
    x=F('0.148324')
    assert x*x>F('.022') and 4*(1-x)/(3*(1+x))>F('.988')
    # exp(3*.636) * sqrt(.022) < 1.
    t=3*F('.636')
    hi=sum(t**n/factorial(n) for n in range(21))+t**21/factorial(21)/(1-t/22)
    assert x*hi<1
    print('coupling and count constants passed')


def rule():
    # Relative discrepancy of the n=1 antipodal two-point rule at radius one.
    from quadrature import loss,hopf
    nodes,weights=hopf(1)
    assert len(nodes)==2 and np.max(abs(nodes[0]+nodes[1]))<1.e-14
    # The field points along a node. Rule average cosh(1), integral 2 I_1(1).
    c=sum(F(1,factorial(2*n)) for n in range(8))
    num=c/(2*bessel(1,F(1))[1])-1
    false=bessel(2,F(1))[1]/bessel(1,F(1))[0]*F(48,47)
    assert num>F(5,16)>F(12,47)>false
    try:
        loss(1,F(1,6),1)
    except ValueError:
        pass
    else:
        raise AssertionError('the invalid order was not rejected')
    print('n=1 rule counterexample',float(num),'>',float(false))


def geometry():
    # Read y rungs in an x-column tree at spacings s. Every occurrence checked.
    tests=0
    for L in range(4,31):
        for s in range(2,L):
            vertices=list(product(range(0,L-1,2),range(L)))
            old=set()
            for x in range(s,L,s):
                for y,z in vertices:
                    private={(0,j,y,z) for j in range(x-s,x-1)}
                    private.add((1,x,y,z))
                    assert len(private)==s and private.isdisjoint(old)
                    # distinct x coordinates for the parallel edges; the last
                    # step x-1 -> x is fixed and cannot be a private edge.
                    assert all(j<=x-2 for a,j,_,_ in private if a==0)
                    old.update((0,j,y1,z) for y1 in (y,y+1) for j in range(x))
                    old.add((1,x,y,z))
                    tests+=1
            assert sum(1 for e in old if e[0]==1)==((L-1)//s)*(L//2)*L
    print('private paths',tests)


def kernel_case():
    # Real conditional projections on an 8-state probability space.
    for mask in range(1,64):
        y=np.array(list(product((-1,1),repeat=3)),dtype=float)
        wt=np.array([1+(mask+7*i*i+3*i)%13 for i in range(8)],dtype=float)
        wt/=wt.sum()
        root=np.sqrt(wt)
        def project(v):
            eq=v[:,None]==v[None,:]
            return eq*root[:,None]*root[None,:]/(eq@wt)[:,None]
        g=root*y[:,0]; f=root*y[:,1]
        p=project(2*y[:,1]+y[:,2]); q0=project(y[:,0])
        q1=project(2*y[:,0]+y[:,2]); q=(q0+q1)/2
        sqrtq=q0+(q1-q0)/np.sqrt(2)
        r=sqrtq@p@sqrtq
        assert np.linalg.norm(sqrtq@sqrtq-q)<2.e-14
        for m in range(10):
            vec=np.linalg.matrix_power(p@q,m)@p@g
            assert abs(vec@vec-g@np.linalg.matrix_power(r,2*m+1)@g)<3.e-13
            assert vec@vec+2.e-13>=(g@p@g)**(2*m+1)
            x=g.copy()
            for i in range(m):
                x=(q if (mask>>i)&1 else p)@x
            c=f@x
            assert (1-c)*(1+f@g)<=(m+1)*(1+c)*(1-f@g)+1.e-13
        a=np.linalg.norm(p@g-root*(root@g))**2
        value=np.linalg.eigvalsh(p@q0@p-np.outer(root,root))[-1]
        assert value+1.e-13>=a
    print('fixed powers and arbitrary schedules',630)


def rotating():
    # Gaussian first chaos. g=(4/5,3/5,0), P projects to e1,e3.
    # Each Q is conditional on g and v_t, a second orthogonal unit vector.
    alpha=F(16,25); eps=1-alpha; j=5
    def block(t):
        w=1+eps*t*t
        return [[alpha+eps*eps*t*t/w,eps*t/w],[eps*t/w,1/w]]
    def apply(t,u):
        return [sum(a*b for a,b in zip(v,u)) for v in block(t)]
    def entry(t):
        u=[F(1),F(0)]
        for sign in (1,-1):
            for _ in range(j):
                u=apply(sign*t,u)
        z=(alpha/(1+eps*t*t))**j
        assert u[0]==((t*t+z)**2-t*t*(1-z)**2)/(1+t*t)**2
        return u[0]
    assert entry(F(0))>0>entry(F(1,2))
    # The final rank-one update PQ_*P kills the remaining e3 coordinate at a root.
    for t in (F(-3,7),F(0),F(1,2),F(3,2)):
        assert apply(t,[t,1])==[t,1]
    print('variable-Q signs',float(entry(F(0))),float(entry(F(1,2))))


def check():
    assert __debug__
    betas()
    rule()
    geometry()
    kernel_case()
    rotating()


if __name__=='__main__':
    check()
