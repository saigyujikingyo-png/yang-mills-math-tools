"""Check normalized two-link Fourier blocks by Haar quadrature, then use rational spin tests."""
from fractions import Fraction as Q
import json
from math import comb, sqrt
import numpy as np
from scipy.special import ive


def generators(n):
    a=np.arange(1,n+1)
    up=np.diag(np.sqrt(a*(n+1-a)),1)
    return [up+up.T,-1j*(up-up.T),np.diag(n-2*np.arange(n+1))]


def haar():
    k=np.arange(1,49)
    w=k*np.pi/49
    u,p=np.polynomial.legendre.leggauss(8)
    w,u,v=np.meshgrid(w,u,np.arange(16)*np.pi/8,indexing='ij')
    weights=(2*np.sin(w)**2/49*p[None,:,None]/32).ravel()
    a,b,c=w.ravel(),u.ravel(),v.ravel()
    x,y,z=np.sin(a)*np.sqrt(1-b*b)*np.cos(c),np.sin(a)*np.sqrt(1-b*b)*np.sin(c),np.sin(a)*b
    assert abs(weights.sum()-1)<2e-14
    return weights,np.cos(a),x,y,z


def irrep(n,t,x,y,z):
    # Columns of the action on normalized symmetric monomials.
    a=t+1j*z;b=y+1j*x;c=-y+1j*x;d=t-1j*z
    M=np.zeros((len(a),n+1,n+1),complex)
    for i in range(n+1):
        for j in range(n+1):
            for s in range(max(0,i-j),min(n-j,i)+1):
                M[:,i,j]+=sqrt(comb(n,j)/comb(n,i))*comb(n-j,s)*comb(j,i-s)*a**(n-j-s)*c**s*b**(j-i+s)*d**(i-s)
    return M


def test():
    weights,t,x,y,z=haar()
    blocks=rank=0
    flip_failure=None
    for b in [2.,2.299188,2.510363,5.]:
        f=weights*np.exp(b*(t-1))
        ratio=ive(2,b)/ive(1,b)
        obs=[]
        for n in range(6):
            M=irrep(n,t,x,y,z)
            scale=2*ive(n+1,b)/b
            a=n/b+ive(n+2,b)/ive(n+1,b)
            mass=np.einsum('i,ijk->jk',f,M)/scale
            assert np.max(abs(mass-np.eye(n+1)))<1e-10
            vals=[np.einsum('i,ijk->jk',f*h,M)/scale for h in [t,x,y,z]]
            for empirical,theory in zip(vals,[a*np.eye(n+1)]+[1j*A/b for A in generators(n)]):
                assert np.max(abs(empirical-theory))<1e-10
            obs.append(vals)
        for n,m1 in enumerate(obs):
            for m,m2 in enumerate(obs):
                A=np.kron(m1[0],m2[0])
                B=sum(np.kron(c,d) for c,d in zip(m1[1:],m2[1:]))
                F=A+B
                assert np.max(abs(F-F.T.conjugate()))<1e-9
                lo=np.linalg.eigvalsh(F).min()
                a=n/b+ive(n+2,b)/ive(n+1,b)
                c=m/b+ive(m+2,b)/ive(m+1,b)
                assert abs(lo-(a*c-n*m/b**2))<1e-8 and lo>=ratio*ratio-1e-8
                if n==m==1 and b==2:
                    flip_failure=np.linalg.eigvalsh(A-B).min()
                    assert flip_failure<0
                blocks+=1; rank+=len(A)
    return dict(quadrature_points=len(t),blocks=blocks,total_rank=rank,
                max_block_error_below='1e-8',wrong_sign_beta2_n1_m1=round(float(flip_failure),9))


def rat(b,n,depth):
    f=Q(0)
    for j in range(n+depth,n,-1):f=b/(2*(j+1)+b*f)
    return f


def exact():
    count=0
    for b in (Q(1,4),Q(2),Q(2299188,10**6),Q(2510363,10**6),Q(5),Q(12),Q(32),Q(60)):
        upper=rat(b,0,77)
        a=[n/b+rat(b,n,76) for n in range(33)]
        for n in range(33):
            if n:assert a[n]**2-(n/b)**2>upper**2
            for m in range(33):
                if n==m==0:continue
                assert a[n]*a[m]-n*m/b**2>upper**2
                count+=1
    # Wrong charge sign gives eigenvalue a_1^2 - 3/b^2 in the spin singlet.
    assert (Q(1,2)+rat(Q(2),1,5))**2<Q(3,4)
    return count


if __name__=='__main__':print(json.dumps(dict(haar=test(),strict_rational_blocks=exact()),indent=2))
