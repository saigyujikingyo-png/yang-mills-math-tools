"""Independent finite arithmetic for spatial momentum and thermal shifts."""
from fractions import Fraction as F
from itertools import product
from math import cos, gcd, lcm, factorial, pi
import numpy as np
import stagger
import pair


def diamonds():
    # Periods are columns. Integer linear combinations generated below
    # are invertible over Z and retain all spectator translations.
    def plus(x, y, k=1):
        return tuple(u+k*v for u,v in zip(x,y))

    def diag(x):
        t,s,*b=x
        return (t+s,s-t,*b)
    amount = 0
    for n,h,b1,b2 in product(range(4,86,2),range(1,21),[-5,0,4],[-7,0,11]):
        n2=n+2*h
        l=n+h
        pure=(0,2*l,b1,b2)
        # Check (20) with n_+ = n+2h, n_- = n, common diagonal width 2l.
        t1=diag((l,h,0,0))
        x1=diag((0,n2,b1,b2))
        t2=diag((l,-h,-b1,-b2))
        x2=diag((0,n,0,0))
        assert plus(x1,t1,-1)==plus(x2,t2,-1)==pure
        assert plus(x1[1:],x2[1:])==pure[1:]
        amount+=1
    for q,p,r,n in product(range(1,20),range(20),range(1,7),range(40,130,2)):
        if p>q or gcd(p,q)!=1:continue
        k=2*round(F(p*n,2*q))
        T=r*n+k
        small=round(F(n,2*q))*2*q
        assert small>0 and T%2==0 and abs(small-n)<=q
        for m in (n,small):
            ti=diag((T,r*m-T,7,-9))
            sp=diag((0,m,0,0))
            assert plus(ti,sp,-r)==(0,-2*T,7,-9)
            assert sp==(m,m,0,0)
        assert abs(r*small-T+F(small*p,q))<=(r+1)*q+1
        amount+=1
    for p,q in product(range(1,25),range(1,60)):
        u=F(p,100)
        T=F(1,q)
        row=diag((T*(1+u),-T*u))
        v=plus(diag((0,1)),row,-q)
        assert row[0]==T and v==(0,2*(1+u))
        assert row[1]/v[1]==T/(2*(1+u))-T
        amount+=1
    print("period changes and chirps",amount)


def aliasing():
    checks=0
    for L,h,j in product(range(4,130),[1,3,17,1119,10**12],[2,7]):
        Q=2*L**2*j
        N=Q*h
        bottom=N-2*L*h
        k=N//(2*L)+L*h
        top=N+N//L
        assert 4*k<=bottom
        assert top==bottom+2*k
        assert k==F(bottom,2*L)+(L+1)*h==F(top,2*(L+1))+L*h
        assert bottom+2*(L+1)*h==N+2*h
        assert top-2*j*L*h==N
        checks+=1
    for Q,n,s in product(range(4,108,2),range(132,602,2),[1,3,8,15]):
        if s>Q:continue
        h=round(F(n,Q))
        N=h*Q
        assert abs(n-N)*2<=Q
        b,r=divmod(abs(n-N)//2,s)
        m=min(n,N)
        m=m+2*b*(h+s)-2*b*h
        m=m+2*r*(h+1)-2*r*h
        assert m==max(n,N)
        checks+=1
    for k,L in product(range(2,40),range(2,52)):
        if L<k:continue
        q=lcm(*range(1,L+1))*3
        for j in range(k,L+1):
            assert 2<=F(j,k*q).denominator<=q
            checks+=1
    print("finite alias and divisibility identities",checks)


def moments():
    # Alternating and absolute Taylor remainders at a rational argument.
    for x,direction in [(F(473004,100000),-1),(F(473005,100000),1)]:
        n=32
        a=sum((-1)**i*x**(2*i)/factorial(2*i) for i in range(n+1))
        b=sum(x**(2*i)/factorial(2*i) for i in range(n+1))
        err=2*x**(2*n+2)/factorial(2*n+2)
        assert x**2/((2*n+3)*(2*n+4))<F(1,2)
        assert direction*(a*b-1)>err*(abs(a)+b+err)
    # Discrete clamped difference energy with both exterior tails kept.
    dims=[10,20,50,100,180]
    levels=[]
    for k in dims:
        u=np.zeros((k+2,k))
        for i in range(k):
            u[i:i+3,i]=[1,-2,1]
        e=np.linalg.svd(u, compute_uv=False)[-1]**.5*(k+2)
        levels.append(e)
    assert all(a>b for a,b in zip(levels,levels[1:]))
    assert abs(levels[-1]-4.73004)<.0002
    for k in range(2,80):
        a=np.arange(1,k+1)
        u=np.sin(pi*a/(k+1))
        u/=np.linalg.norm(u)
        assert abs(u[:-1]@u[1:]-cos(pi/(k+1)))<1.e-14
        # The translated square on the circle is autocorrelation of a zero extension.
        g=np.fft.fft(u, n=2*k)
        cf=np.fft.ifft(abs(g)**2)
        assert abs(cf[k])<1.e-13 and abs(cf[1]-cos(pi/(k+1)))<1.e-13
    print("bound on cosh(x)cos(x) certified by rational series, fourth roots",
          [round(x,7) for x in levels])


def cyclic():
    # Check (37) on random nonnegative kernels commuting with a cyclic action.
    rng=np.random.default_rng(915728)
    checks=0
    for n,d in product([4,5,6,7,12],[2,3,7,9]):
        for run in range(9):
            b=rng.exponential(size=(n,d,d))
            if run%3==0:
                b[1:]*=1.e-4
                b[0]+=100*np.eye(d)
            s=np.fft.fft(b,axis=0)
            vals=np.array([np.linalg.eigvalsh(x.conj().T@x)[::-1] for x in s])
            vals/=vals[0,0]
            for p,m in product(range(n),[1,2,-3,4,9]):
                assert min(m*m*(1-vals[p])-(1-vals[m*p%n]))>=-1.e-11
                checks+=d
    print("ordered root arithmetic observations",checks)


def main():
    diamonds()
    aliasing()
    moments()
    cyclic()
    stagger.check()
    pair.check()
    import forest
    forest.check()
    import mirror
    mirror.check()
    import seed
    seed.check()


if __name__=="__main__":
    main()
