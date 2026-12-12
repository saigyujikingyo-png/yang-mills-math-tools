"""Character and spectral-response identities, exact with rational arithmetic."""
from fractions import Fraction as F
from itertools import product
from math import comb, factorial, gcd, prod


def mul(l,r,n):
    out=[F(0)]*(n+1)
    for i,x in enumerate(l):
        for j,y in enumerate(r[:n+1-i]):
            out[i+j]+=x*y
    return out


def power(x,n):
    p=[1]
    for _ in range(n):
        p=mul(p,x,n)
    return p


def decompose(n,even):
    # Spin labels use twice the spin. Tensor a doublet or two singlets.
    m={0:1}
    for _ in range(n):
        y={}
        for j,count in m.items():
            for v,r in ((j-1,count),(j,2*count),(j+1,count)):
                if v>=0:
                    y[v]=y.get(v,0)+r
        m=y
    m={j:z for j,z in m.items() if j%2==0 or not even}
    size=sum((j+1)*count for j,count in m.items())
    assert size==4**n//(2 if even else 1)
    assert m[2]>0 and ((1 not in m)==even)
    def cas(k):
        return F(sum((j+1)*count*(j*(j+2))**k for j,count in m.items()),size)
    assert cas(1)==F(3*n,2)
    # Evaluate the entire Taylor jet from individual character weights.
    jet=[]
    for k in range(n+1):
        moment=sum(count*sum(v**(2*k) for v in range(-j,j+1,2)) for j,count in m.items())
        jet.append(F((-1)**k*moment,size*factorial(2*k)))
    return jet,cas(2)/cas(1)


def test_pair(n):
    f,r=decompose(n,False)
    g,s=decompose(n,True)
    x=[F((-1)**k,2*factorial(2*k)) for k in range(n+1)]
    x[0]+=F(1,2)
    assert power(x,n)==f
    y=[int(i==0)-t for i,t in enumerate(x)]
    assert [b-a for a,b in zip(f,g)]==power(y,n)
    assert f[:-1]==g[:-1] and g[-1]-f[-1]==F(1,4**n)
    a=-F(2,n)*(g[-1]-f[-1])
    rho=2*n*a*prod(3+2*j for j in range(1,n))
    if n==2:
        assert s-r==F(5,2) and rho==-(s-r)/2
    else:
        assert s==r
    q=-rho/F(3*2**(n-1))
    assert q==F(prod(range(1,2*n+2,2)),9*8**(n-1))
    return q


def test_fourier_pairing():
    # Possible centres Z/mZ and Z/2 x Z/2. Test the even Fourier
    # coordinates independently by their orbit multiplicities.
    count=0
    for m in range(2,121):
        subgroups=[]
        for k in range(1,m+1):
            if m%k:
                continue
            subgroups.append(set(range(0,m,k)))
        terms=[tuple(int(i in K)*(1 if 2*i==m else 2) for i in range(1,m//2+1))
               for K in subgroups]
        assert len(set(terms))==len(terms)
        count+=len(terms)
    W=list(product(range(2),repeat=2))
    # Rational Casimir means for the Walsh transform. Only the independence
    # of the orbit polynomials is being tested by this small example.
    A=[29,5,9,11]
    vals=[sum(F(v*(-1)**(a*i+b*j),4) for (a,b),v in zip(W,A)) for i,j in W]
    assert min(vals)>0
    for n in range(2,20):
        sums=[0]+[a**n for a in vals[1:]]+[sum(a**n for a in vals[1:])]
        assert len(set(sums))==5
    return count


def test_transfer():
    # Wick factors. One marked coordinate has covariance c with the increment.
    # The centred second Hermite factor must give E Hessian, with no extra d or 2.
    def moment(k):
        return prod(range(1,2*k,2))
    for n in range(2,16):
        a=b=0
        for i in range(n+1):
            for j in range(n+1-i):
                k=n-i-j
                w=comb(n,i)*comb(n-i,j)*moment(j)*moment(k)
                a+=w*(moment(i+1)-moment(i))
                if i:
                    b+=w*2*i*(2*i-1)*moment(i-1)
        assert a==b==2*n*prod(range(5,2*n+2,2))
    for x in range(1,20):
        for y in range(1,20):
            for z in range(1,20):
                V=F(1+x+y+z)
                m0=1/V
                m1,m2,m3=x/V,y/V,z/V
                # n=2 tensor identity for any ratios, even before positivity.
                assert (m0+m1)+(m0+m2)-(m1+m2)==2*m0
                m0,m1,m2,m3=sorted((m0,m1,m2,m3),reverse=True)
                for n in (1,2,4,7,10):
                    assert (m0+m1)**n+(m0+m2)**n-(m1+m2)**n>=F(1,2**n)


def rank_one(n):
    """Rebuild the minimal odd representation from highest weights."""
    w={k:comb(2*n,n-k) for k in range(1,n+1,2)}
    g=gcd(*w.values())
    assert g==(1 if n%2 else (2*n)&(-2*n))
    counts={k:(v-w.get(k+2,0))//g for k,v in w.items()}
    assert min(counts.values())>0
    assert all(sum(a for i,a in counts.items() if i>=k)==v//g for k,v in w.items())
    dim=sum((k+1)*a for k,a in counts.items())
    assert dim*g==1<<(2*n-1)
    if n<=32:
        for k in range(1,n+1):
            lhs=sum((1-2*(j%2))*comb(2*n,n-j)*j**(2*k) for j in range(-n,n+1))
            assert lhs==((-1)**n*factorial(2*n) if k==n else 0)
    return dim


if __name__=='__main__':
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    result=[test_pair(n) for n in range(2,25)]
    assert result[:5]==[F(5,24),F(35,192),F(105,512),F(1155,4096),F(15015,32768)]
    print("exact SU(2) character jets through n=24",*[str(x) for x in result[:5]])
    print("cyclic subgroups through order 120",test_fourier_pairing())
    dimensions=[rank_one(n) for n in range(2,201)]
    assert dimensions[:7]==[2,32,16,512,512,8192,2048]
    print("minimum odd dimensions through N=200", dimensions[:7])
    test_transfer()
    print("Wick identities, axis factors and conjugate-centre separation passed")
