"""One physical layer. A three-halves interpolation for its high electric orders."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import factorial
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"variance66"))
from mag import end,upper,bessel,sqrtceil,ceilq
from visits import series,penalty
from walks import kernel,V


def root_hi(x,n,d=10**12):
    a=0
    b=d
    target=x.numerator*d**n
    while b**n*x.denominator<target:
        b*=2
    while a+1<b:
        k=(a+b)//2
        if k**n*x.denominator>=target:b=k
        else:a=k
    assert (b-1)**n*x.denominator<target<=b**n*x.denominator
    return F(b,d)


@lru_cache(None)
def const(B):
    assert 0<B<3
    a,b=bessel(1,B)
    return (2*a/B,2*b/B)


def theta(j,B):
    return ceilq(bessel(j+1,B)[1]/bessel(1,B)[0],10**14)


def ratio(B,k):
    # c(k B)/c(B)^k, raised to the denominator of k.
    k=F(k)
    return ceilq(const(k*B)[1]**k.denominator/const(B)[0]**k.numerator,10**14)


def magnet2(B):
    # Wilson 4x4 normalized partition and first moment of any elementary face.
    a=B/2
    assert 0<a<F(3,2) and a/14<F(1,2)
    tail=2*a**13/factorial(14)
    vals=[theta(j,B) for j in range(1,13)]
    z=ceilq(1+sum(w**16 for w in vals)+tail**16,10**14)
    u=ceilq(vals[0]+2*(sum(w**15 for w in vals)+tail**15),10**14)
    return z,u


def two_axis(z):
    assert 0<3*z<1
    p=(1-z*z)**16
    for i,j in product([2,0,-2,0],repeat=2):
        p*=1-z*(i+j)+3*z*z
    return 1/p**2


def density(b,verbose=False):
    B=3*b/2
    t=theta(1,B)
    z,u=magnet2(B)
    v,_=magnet2(2*B)
    # V bounds the squared 2D magnetic density in Haar.
    V=ceilq(ratio(B,2)**16*v)
    # The 16 faces and 8 windings in one spatial 4x4 slice.
    l4=ceilq(24*t**4*(1+3*theta(2,2*B)))
    a=ceilq(64*t**4*u*u+t**6*V)
    # The squared convolution multiplier b_j^2 is at most t^j b_j.
    # Estimate its high diagonal using (A1) at B, without vertex savings.
    lo=bessel(2,B)[0]/bessel(1,B)[1]
    assert F(3,4)*(B/(4*lo))**2<=1
    eta=(1+B*B/24)/(1+B*B/(6*(8+B*B/10)))
    assert 0<F(2,3)*eta<1
    r=sqrtceil(V*(two_axis(t*t)-1-96*t**8))
    z3=ceilq(z**4*(1+2*a+(l4+r)**2)**2)
    # Z3(b)>=1 after removal of c(b)^192.
    moment=ceilq(ratio(b,F(3,2))**96*z3)
    result=root_hi(moment**4,3)
    if verbose:
        print('2D norm squared, head, tail, mean, 3D Z, 3D L1.5 squared',
              *[f'{float(x):.9g}' for x in (V,l4,r,a,z3,result)])
    return result


@lru_cache(None)
def all_lengths(limit=126):
    base=series(0,(),limit)[0]
    one=series(0,(0,),limit)[0]
    pair=[0]*len(base)
    for v in product(range(3),repeat=3):
        if sum(v):
            p=series(0,(0,V.index(v)),limit)[0]
            pair=[a+q*2**v.count(1) for a,q in zip(pair,p)]
    out=[]
    for j,(a,b,c) in enumerate(zip(base,one,pair)):
        n=2*j-64
        out.append((a,n*a+64*b,n*n*a+64*((2*n+1)*b+c)))
    return out


def masses(b,cut,limit=126):
    assert cut%2==0 and 10<=cut<=limit
    t,g,e=end(b)
    rho=g*e*e
    assert 0<5*t*rho<1
    det=kernel(t*rho,0)[0]
    head=tail=F(0)
    for j,row in enumerate(all_lengths(limit)):
        n=2*j
        det-=row[0]*(t*rho)**n
        if n<4:continue
        cost=penalty(row,n,rho)*t**n
        if n>=cut:tail+=cost
        else:head+=cost
    assert det>=0
    tail+=det*rho**(-64)
    return ceilq(head),ceilq(tail)


def high_order(b,cut,verbose=False):
    t=end(b)[0]
    H,T=masses(b,cut)
    Q=F(1,4)+F(3,4)*theta(2,6*b)
    o=upper(b)[4]
    angle=ceilq((sqrtceil(Q)+sqrtceil(o))**2)
    assert 0<angle<2
    entry=density(b,verbose)*angle
    op=root_hi(T*t**(2*cut),3,10**40)
    if verbose:
        print('low, high, centered factor, compressed norm',
                *[f'{float(x):.10g}' for x in [H,T,angle,op]])
    return ceilq(2*entry*op*(H+T))


if __name__=='__main__':
    for b in map(F,['.84','.85','.86']):
        print('endpoint',b)
        for n in [28,30,32]:
            print('high',n,float(high_order(b,n,n==30)))
