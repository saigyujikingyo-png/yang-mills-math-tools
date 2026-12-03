"""Exact controls for the translated spatial scores in shear_temporal_noise.md."""
from fractions import Fraction as Q
from itertools import product
from math import isqrt, factorial
import json


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def mul(x,y):
    a,b,c,d=x
    w,u,v,t=y
    return (a*w-b*u-c*v-d*t, a*u+b*w+c*t-d*v, a*v+c*w+d*u-b*t, a*t+d*w+b*v-c*u)


def conj(x):
    a,b,c,d=x
    return a,-b,-c,-d


def mixed(x,y,i,j):
    return dot(x,mul(mul(i,y),conj(j)))


def geometry():
    basis=[tuple(Q(i==j) for j in range(4)) for i in range(4)]
    case=0
    for x,y in product(basis+[(Q(1,2),)*4,(Q(3,5),Q(-4,5),0,0)],repeat=2):
        for v,w in [((0,0,0,0),basis[1]),(basis[1],basis[1]),
                    ((0,1,2,3),(0,3,-1,2)), ((0,1,0,-1),(0,-2,1,0))]:
            a,b=mul(v,x),mul(w,y)
            assert dot(a,x)==dot(b,y)==0
            mat=[[mixed(a,y,i,j)+mixed(x,b,i,j) for j in basis] for i in basis]
            size=dot(a,a)+dot(b,b)
            assert sum(dot(r,r) for r in mat)==4*size
            for g in basis+[x,y]:
                u=[dot(r,g) for r in mat]
                assert dot(u,u)<=2*size
                for h in (x,y):
                    assert dot(h,u)==mixed(a,y,h,g)+mixed(x,b,h,g)
            case+=1
    return case


def decimal_upper(q,digits=12):
    n=-(-q*10**digits//1)
    return f"{n//10**digits}.{n%10**digits:0{digits}}"


def sqrt_upper(q):
    scale=10**15
    return Q(isqrt(q*scale**2//1)+1, scale)


def parameters(beta):
    s=1/(4+6*beta)
    c=3*s/(3+12*beta)
    rho=1/(1+2*beta*c*(s+c))
    gain=sqrt_upper(1/(1-rho*rho))
    e0=sum(Q(1,factorial(i)) for i in range(22))
    assert (gain*gain)*(1-rho*rho)>1
    return dict(transverse=str(s),directional=str(c),rho=str(rho),
                gain_upper=decimal_upper(gain),
                smoothed_over_z_upper={str(d):decimal_upper(gain/(2*d*e0))
                                       for d in [16,32,64,128,256]},
                excludes_quarter_from_d=int(2*gain/e0)+1)


def recurrence():
    # Direct inversion by eliminating both arms on each side of the central slice.
    count=0
    for r in (Q(0),Q(1,8),Q(1,2),Q(9,10),Q(99,100),Q(499,500)):
        for sign in (1,-1):
            x=sign*r
            pivot=Q(1)
            for m in range(1,34):
                val=Q(1) if m==1 else 1/(1-x*x/(2*pivot))
                assert val>=1 and val**2*(1-r*r)<=1
                if m>1:
                    pivot=1-x*x/(4*pivot)
                count+=1
    return count


def contrast():
    # Symmetric binary Markov bridge, P's nonconstant eigenvalue p.
    out={}
    for d in (1,2,8,32,64,256):
        p=Q(4*d-1,4*d)
        x=2*p/(1+p*p)
        one=(1-p*p)/(1+p*p)
        assert (1-x*x)==one*one
        full=(1-p**(8*d))/(1+p**(8*d))
        assert full>Q(3,4)
        out[str(d)]=dict(normalized_neighbor=decimal_upper(x),
                         one_slice=decimal_upper(one),
                         complete_bridge=decimal_upper(full))
    return out


if __name__=="__main__":
    print(json.dumps(dict(quaternion_pairs=geometry(),inverse_tests=recurrence(),
                          constants={b:parameters(Q(b)) for b in ("2.299188","2.510363","5","10","100")},
                          outside_Wilson=contrast()),sort_keys=True,indent=2))
