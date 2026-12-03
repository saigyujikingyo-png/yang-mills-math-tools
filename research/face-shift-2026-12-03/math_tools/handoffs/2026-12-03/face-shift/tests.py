"""Deterministic controls for signed projection, pinned links and seam orientation."""
from fractions import Fraction as F
from itertools import product
from math import factorial,comb,pi,log,exp,cos,sin,sqrt
import numpy as np
import json
from cut import cost,tail,table,validate
from seam import certify,pi_lo,pi_hi

def inverse():
    def low(n):return sum(F(n**j,factorial(j)) for j in range(21))
    assert low(4)**2>2881 and low(6)>400
    assert 8*16**2*16 <625*low(2)**2
    assert 64<9*low(2)
    assert F(25,256)+F(24,400)<F(1,6)
    assert F(4,1)/(36*5*F(57,2))==F(2,2565)
    samples=0
    for l in (1,2,3,5,8,17,32,128):
        for j in (0,1,2,12):
            d=6*j+8
            c=[F(1)]
            for a in range(1,d):
                r=2*(a*a-F(1,l*l))/((a+1)*(2*a+1))
                c.append(c[-1]*r)
                assert (a+1)*(2*a+1)*c[-1]==2*(a*a-F(1,l*l))*c[-2]
            assert all(t>=0 for t in c) and sum(c)<F(5,2)
            assert (6*j+8)**2<=4*(32*j+48)*(j+1)
            q=np.linspace(0,pi,1291)
            x=np.sin(q*l/2)**2
            y=l*l*np.sin(q/2)**2
            val=np.polynomial.polynomial.polyval(x,[0.]+list(map(float,c)))
            assert np.max(val-y)<1.e-12
            small=y<=.5
            assert np.max((y-val-2.5*y*2.**(-d))[small])<1.e-12
            samples+=len(q)
    return dict(mesh=samples,j1_gain=str(F(24*2881,80)))

def character():
    # On the SU(2) class character of spin a/2, at the identity,
    # C_j is 1 iff 0≤j≤a and a-j is even.
    count=0
    for a,d in product(range(71),range(51)):
        c=lambda j:int(j<=a and (a-j)%2==0)
        rhs=(d+2)*c(d+1)+(d+3)*c(d+2)+2*sum(c(j) for j in range(d+3,a+1))
        assert rhs==(a+1 if a>d else 0)
        count+=1
    for q in (F(6,5),F(3,2),F(7),F(23)):
        for d in range(12):
            assert tail(q,d)==(d+2)/q**(d+1)+(d+3)/q**(d+2)+2/q**(d+3)/(1-1/q)
    return count

def components():
    # Every face pattern here has the right pair budget. No independence assumption on incidences.
    count=0
    for r in (F(11,10),F(3,2),F(2),F(5)):
        f=lambda k:(r**k+r**(-k))/2-1
        gain=[(f(k)-k*f(1))/comb(k,2) for k in range(2,5)]
        assert 0<=gain[0]<=gain[1]<=gain[2]
        for m in range(1,16):
            assert cost(r,m)<=cost(r,13)
            for n4 in range(m+1):
                for n3 in range((4*m-4*n4)//3+1):
                    for n2 in range((4*m-4*n4-3*n3)//2+1):
                        if 6*n4+3*n3+n2>m*min(m-1,12)//2:continue
                        if (m<4 and n4) or (m<3 and n3):continue
                        n1=4*m-4*n4-3*n3-2*n2
                        e=m*f(1)+(n1*f(1)+n2*f(2)+n3*f(3)+n4*f(4))/2
                        assert e<=m*cost(r,m)
                        count+=1
    return count

def signed():
    # Each row represents a product of characters. Its high sets have alternating inclusion-exclusion.
    rng=np.random.default_rng(5213)
    count=0
    for m in range(1,8):
        for d in range(5):
            deg=rng.integers(0,9,(80,m))
            X=rng.integers(-30,31,(80,2))
            Y=rng.integers(-30,31,(80,2))
            H=X[:,:,None]*X[:,None,:]-Y[:,:,None]*Y[:,None,:]
            total=np.zeros((2,2),dtype=np.int64)
            a=np.prod(deg+1,axis=1)[:,None,None]*H
            for mask in range(1,1<<m):
                keep=np.all(deg[:,[t for t in range(m) if mask>>t&1]]>d,axis=1)
                total+=(-1)**(mask.bit_count()+1)*a[keep].sum(axis=0)
            assert np.array_equal(total,a[np.any(deg>d,axis=1)].sum(axis=0))
            count+=len(a)
    return count

def seams():
    rng=np.random.default_rng(971651)
    samples=0
    for n in (5,8,9,15):
        U=np.roll(np.eye(n),1,axis=0)
        e=np.exp(-2j*pi*np.arange(n)/n)
        P=np.ones((n,n))/n
        S=.6*np.eye(n)+.4*P
        for _ in range(6):
            raw=rng.normal(size=(n,n))
            A=raw+raw.T
            B=S@A@np.linalg.matrix_power(S,4)
            D=(B*B).sum()
            mu=abs(np.fft.ifft(np.fft.fft(B,axis=0),axis=1))**2/D
            assert abs(mu.sum()-1)<1.e-13
            d=e[:,None]*e[None,:].conj()
            f=lambda r:np.trace(B.T@np.linalg.matrix_power(U,r+1)@B@np.linalg.matrix_power(U,-r))/D
            for r in range(-3,4):
                assert abs(f(r)-(mu*e[:,None]*d**r).sum())<1.e-12
                for l in range(1,6):
                    v=sum((-1)**j*comb(l,j)*f(r-j) for j in range(l+1))
                    cap=(mu*abs(1-d)**l).sum()
                    assert abs(v)<=cap+1.e-11
                    if l%2==0:
                        a=l//2
                        got=comb(l,a)+2*sum((-1)**j*comb(l,a-j)*(mu*d**j).sum() for j in range(1,a+1))
                        assert abs(got-cap)<1.e-10
                    samples+=1
            cap=(mu*abs(1-d)).sum()
            assert abs(f(0)-f(-1))<=cap+1.e-12
            assert cap**2<=2*(1-(mu*d).sum().real)+1.e-12
            prefix=4/pi-8/pi*sum((mu*d**j).sum().real/(4*j*j-1) for j in range(1,33))
            assert abs(prefix-cap)<=4/(65*pi)+1.e-12
        z=rng.normal(size=n);z-=z.mean();z/=np.linalg.norm(z)
        B=np.outer(z,z)
        for r in range(n):
            V=np.linalg.matrix_power(U,r)
            assert abs(np.trace(B.T@V@B)-np.trace(B.T@B@V))<1.e-13
        assert (z@U@z)**2<.999
        ratio=np.trace(U@np.linalg.matrix_power(S,6))/np.trace(np.linalg.matrix_power(S,6))
        assert abs(ratio-(1-.6**6)/(1+(n-1)*.6**6))<1.e-12
    return dict(orientation_tests=samples,certificates=[certify(F(1,2)),certify(F(1),F(2))])

def main():
    return dict(characters=character(),face_patterns=components(),signed_product_terms=signed(),
                seam=seams(),chebyshev=inverse())
if __name__=='__main__':print(json.dumps(main(),indent=2,sort_keys=True))
