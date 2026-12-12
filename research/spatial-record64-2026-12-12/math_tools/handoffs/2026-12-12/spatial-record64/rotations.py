"""Two-table second-order estimates and deterministic first-weight comparisons."""
from fractions import Fraction as Q
from itertools import product
from math import comb, ceil
from functools import lru_cache
import numpy as np
from quadrature import bessel, hopf, loss


@lru_cache(None)
def gauss_power(m,k):
    # p^k modulo the monic shifted Legendre polynomial. The result is
    # integrated on [0,1] with Haar density one. Use an independent polynomial
    # division rather than numerical eigenvalues for the cubature moments.
    a = [(-1)**(m-j)*comb(m,j)*comb(m+j,j) for j in range(m+1)]
    rem = [Q(0)]*k+[Q(1)]
    for h in range(k,m-1,-1):
        q = rem[h]/a[m]
        for i in range(m+1):
            rem[h-m+i] -= q*a[i]
    return sum(x/(i+1) for i,x in enumerate(rem))


@lru_cache(None)
def radius(m,i,j):
    return sum((-1)**r*comb(j,r)*gauss_power(m,r+i) for r in range(j+1))


@lru_cache(None)
def phase(n,i):
    assert n%2==0
    return tuple(sum(comb(2*i,j) for j in range(2*i+1) if
              (2*j-2*i)%(2*n)==l*n) for l in (0,1))


@lru_cache(None)
def moment(n,t):
    # (2<x,y>)^(2t). For different independent nodes their angle difference
    # has the law of an individual angle pair.
    return sum(comb(2*t,2*i)*radius(n//2,i,t-i)**2*
               sum(a*b for a,b in zip(phase(n,i),phase(n,t-i)))
               for i in range(t+1))


@lru_cache(None)
def zonal(n,k):
    # U_(k-1) / k
    if k%2==0:
        return Q()
    t=(k-1)//2
    ans=sum((-1)**i*comb(2*t-i,i)*moment(n,t-i) for i in range(t+1))/k
    assert 0<=ans<=1
    if 1<k<=2*n:
        assert ans==0
    return ans


def rounded_up(v, digits=36):
    return Q(ceil(v*10**digits),10**digits)


def variance(n,b,cutoff=51):
    assert n%2==0 and cutoff%2==1 and 2*n+1<=cutoff
    r=6*b
    bot=bessel(1,r,55)[0]
    s=Q()
    for k in range(2*n+1,cutoff+1,2):
        x=rounded_up(k*bessel(k,r,55)[1]/bot)
        s+=rounded_up(x*x*zonal(n,k))
    # Geometric majorant for all indices beyond the next odd one.
    k=cutoff+2
    t=rounded_up(k*bessel(k,r,55)[1]/bot)
    assert r<2*k
    s+=t*t/(1-r*r/(4*k*k))
    return rounded_up(s)


def pad(n,b,cp,m=3457):
    v=variance(n,b)
    power=2*m*v
    assert power<1
    cost=power/(1-power)
    purity=(1-cp)**2/(1+cost)
    assert purity>Q(1,2)
    # Since the purity p<=1 and gap >=2p-1, using p/(2p-1) suffices.
    penalty=purity*cost/(2*(2*purity-1))
    return {'n':n,'beta':str(b),'nodes':n**3,'C':str(cp),
            'variance_up':str(v),'purity_bias_up':str(rounded_up(cost,22)),
            'prefix_with_fee_up':str(rounded_up(cp+penalty,20))}


def polar_check():
    """A finite positive cylinder with a completely different support on each draw."""
    rng=np.random.default_rng(164265)
    mats=[]
    for it in range(12):
        A=rng.uniform(.04,1,(6,4))
        C=A@A.T
        C=C/np.linalg.norm(C)
        true=C.T@C
        p=np.sum(true*true)
        top=np.linalg.eigvalsh(true)[-1]
        # Each layer has a uniformly translated table without replacement.
        K=3+it%3
        stride=np.arange(K)
        mean=np.zeros_like(C)
        second=var1=var2=lam=cp=0.
        for a in range(6):
            U=(a+stride)%6
            D=C[U,:]*np.sqrt(6/K)
            left=D.T@D
            va=np.sum((left-true)**2)
            # D D* on the node space is embedded on the original six coordinates.
            u,s,vt=np.linalg.svd(D,full_matrices=False)
            W=vt.T@u.T
            np.testing.assert_allclose(W.T@W,np.eye(K),atol=1e-13)
            np.testing.assert_allclose(W@(D@D.T)@W.T,left,atol=1e-13)
            for b in range(6):
                V=(b+stride)%6
                E=D[:,V]*np.sqrt(6/K)
                M=W@(E@E.T)@W.T
                mean+=M/36
                second+=np.sum(M*M)/36
                var1+=va/36
                var2+=np.sum((M-left)**2)/36
                lam+=np.linalg.eigvalsh(M)[-1]/36
                x=np.linalg.norm(E,axis=1)
                cp+=(np.sum(x*x)-np.sum((E.T@x)**2)/np.sum(x*x))/36
        np.testing.assert_allclose(mean,true,atol=3e-14)
        assert abs(second-p-var1-var2)<4e-14
        assert top<=lam+3e-14 and 1-cp<=lam+3e-14
        assert lam<=top+(second-p)/(2*(2*top-1))+3e-14
        assert second>p+1e-4
        mats.append([round(float(t),10) for t in (p,second,top,lam,cp)])
    return mats


def verify():
    rows=[]
    for n in (8,10,12):
        assert zonal(n,1)==1
        for k in range(2,2*n+1):
            assert zonal(n,k)==0
        for b in (Q('2.299188'),Q('2.510363')):
            cp={8:Q('.03218'),10:Q('.03242995'),12:Q('.032429999997')}[n]
            row=pad(n,b,cp)
            assert Q(row['prefix_with_fee_up'])<Q('.03243')
            assert Q(row['purity_bias_up'])<{8:Q('.000459'),10:Q('.0000000831'),12:Q('4.36e-12')}[n]
            row['first_zonal']=str(zonal(n,2*n+1))
            assert Q(row['variance_up'])<loss(n,b,3457)['one_link']**2
            rows.append(row)
    return {'rates':rows,'polar_tests':polar_check()}


if __name__=='__main__':
    print(verify())
