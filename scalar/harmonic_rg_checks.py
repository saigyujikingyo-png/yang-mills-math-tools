"""Checks for double winding logdet, local center Fourier ledger and conserved contrast.
No Yang-Mills RG trajectory or physical gap certificate.
"""
import itertools as it, math, random
from fractions import Fraction as F
import numpy as np
from scipy.special import logsumexp

# nearest-neighbour massive Gaussian in four Euclidean dimensions, 3 adjoint colors
# single spatial twist: adjoint boundary signs (0,0,1/2,1/2), (0,0,0,1/2), (0,0,1/2,0)
shifts=np.array([[0,0,.5,.5],[0,0,0,.5],[0,0,.5,0]])
def eigs(N,mu,tw,anti):
    k=np.array(list(it.product(*(range(n) for n in N))),float)
    ss=shifts.copy() if tw else np.zeros((3,4));ss[:,0]=.5*anti
    return np.concatenate([mu*mu+4*np.sum(np.sin(np.pi*(k+s)/N)**2,axis=1) for s in ss])
def ld(N,mu,m,a):return float(np.log(eigs(N,mu,m,a)).sum())
def det_checks():
    for N in [(2,2,2,2),(3,2,3,4),(4,3,4,4),(6,3,5,6),(8,4,6,6)]:
        for mu in [.5,1.,2.,4.]:
            N2=(N[0]*2,*N[1:])
            for m in (0,1):
                assert abs(ld(N2,mu,m,0)-ld(N,mu,m,0)-ld(N,mu,m,1))<2e-10
            F1=.5*(ld(N,mu,1,0)-ld(N,mu,0,0));F2=.5*(ld(N2,mu,1,0)-ld(N2,mu,0,0))
            v=2*F1-F2;direct=.5*(ld(N,mu,1,0)-ld(N,mu,1,1)-ld(N,mu,0,0)+ld(N,mu,0,1))
            assert abs(v-direct)<2e-10
            q=8/(8+mu*mu); L=N[0]+min(N[2:]);V=math.prod(N);bound=6*V*q**L/(L*(1-q))
            assert abs(v)<=bound+2e-10
            qcheb=(math.sqrt(mu*mu+16)-mu)/(math.sqrt(mu*mu+16)+mu)
            boundcheb=12*V*qcheb**L/(L*(1-qcheb))
            assert abs(v)<=boundcheb+2e-10
            # exact integer traces of signed nearest-neighbor adjacency using translation Fourier coefficients
            # for n<L the mixed trace should cancel exactly. On the universal lattice, enumerate endpoint displacements
            # via integer walk counts, and compute mixed winding phases at torus origin.
            counts={(0,0,0,0):1}
            for n in range(1,L+2):
                nxt={}
                for x,val in counts.items():
                    for ax in range(4):
                        for sg in (-1,1):
                            y=list(x);y[ax]+=sg;y=tuple(y);nxt[y]=nxt.get(y,0)+val
                counts=nxt
                tr=0
                for x,val in counts.items():
                    if any(x[i]%N[i] for i in range(4)):continue
                    w=tuple(x[i]//N[i] for i in range(4))
                    space=sum((-1)**(int(2*s[2])*w[2]+int(2*s[3])*w[3]) for s in shifts.astype(float))
                    # Tr(B_m,+^n)-Tr(B_m,-^n)-Tr(B_0,+^n)+Tr(B_0,-^n)
                    tr+=val*(1-(-1)**w[0])*(space-3)
                if n<L:assert tr==0
                if n==L:assert tr!=0
            print('Gaussian',N,'mu',mu,'mixed logdet curvature',format(v,'.10g'),'Neumann bound',format(bound,'.6g'),'Chebyshev bound',format(boundcheb,'.6g'),'first path length',L)

# finite image of a local GF2 filling map and Fourier oscillation ledger.
def span(rows):
    vals={0}
    for r in rows:vals |= {v^r for v in vals}
    return sorted(vals)
def fwht(v):
    a=list(v);k=1
    while k<len(a):
        for s in range(0,len(a),2*k):
            for j in range(s,s+k):
                x,y=a[j],a[j+k];a[j]=x+y;a[j+k]=x-y
        k*=2
    return [x/F(len(a)) for x in a]
def walsh_checks():
    rng=random.Random(20261206)
    count=0
    for dim in range(1,9):
        for trial in range(32):
            f=[F(rng.randrange(-50,51),rng.randrange(1,9)) for _ in range(1<<dim)];a=fwht(f);osc=max(f)-min(f);mean=a[0]
            assert sum(x*x for x in a[1:])==sum((x-mean)**2 for x in f)/len(f)
            assert sum(x*x for x in a[1:])<=osc*osc/4
            assert sum(abs(x) for x in a[1:])**2<=(len(f)-1)*osc*osc/4
            count+=1
    print('exact Fourier oscillation checks',count)

# A common product binary noise kernel is the finite analogue of center-parity damping.
def noise_controls():
    rng=random.Random(592);n=4;d=1<<n;r=F(2,5)
    H=[[prod((1+r)/2 if not ((x^y)>>i&1) else (1-r)/2 for i in range(n)) for y in range(d)] for x in range(d)]
    for _ in range(32):
        f=[[F(rng.randrange(1,100),rng.randrange(1,9)) for y in range(d)] for m in range(2)]
        g=[[sum(H[x][y]*v[y] for y in range(d)) for x in range(d)] for v in f]
        assert list(map(sum,f))==list(map(sum,g))
        for a in g:
            c=fwht(a);assert all(abs(c[j])<=c[0]*r**j.bit_count() for j in range(d))
        b=(sum(f[0])-sum(f[1]))/(sum(map(sum,f)))
        def energy(f):return sum((x-y)**2/(x+y) for x,y in zip(*f))/(sum(map(sum,f)))
        assert b*b<=energy(g)<=energy(f)
    print('common-noise parity contraction and bias conservation checks',32)

def prod(a):return math.prod(a)

# Explicit SU2 heat kernel absolute-character bound; not an optimal estimate.
def heat_ratio(t,N=200):
    odd=sum(d*d*math.exp(-t*(d*d-1)/8) for d in range(2,N+1,2))
    even=sum(d*d*math.exp(-t*(d*d-1)/8) for d in range(3,N+1,2))
    # successive integer bound for all omitted d; for t>=4 tiny at N=200
    d=N+1;first=d*d*math.exp(-t*(d*d-1)/8)
    rat=((d+1)/d)**2*math.exp(-t*(2*d+1)/8);tail=first/(1-rat)
    return min(1,(odd+tail)/(1-even-tail))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('run without -O')
    det_checks();walsh_checks();noise_controls()
    for t in (4,8,12,16,24):print('SU2 heat t',t,'odd/even pointwise kernel ratio bound',heat_ratio(t))
