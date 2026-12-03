"""Unconditional Wilson trial spaces, pressure floor and component counts."""
from fractions import Fraction as Q
from itertools import product,combinations
from math import comb,gcd,lcm,ceil,log
import json
import sympy as sp

def verify_polynomial():
    t,l,x,y=sp.symbols("t l x y")
    r=1-2*t*y
    gen=r**-16*sp.exp(4*y/r)*(x+((1+4*t*r)**4-1)/4)
    a=1+l*(2+12*t)
    moment=[gen.diff(y,i).subs(y,0) for i in range(3)]
    noise=sp.expand(a*a*moment[0]-a*l*moment[1]+l*l*moment[2]/4-x)
    f=4*t+24*t**2+64*t**3+64*t**4-l*(8*t+24*t**2+96*t**3+128*t**4)+l*l*(4*t+48*t**2+192*t**3+688*t**4+1152*t**5+768*t**6)
    g=8*l*t-(4*t+32*t**2)*l*l
    assert sp.expand(noise-f-g*(1-x))==0
    cap=sp.cancel((3+12/t)*((4+6/t)*f/3+g)).subs(l,1/(1+15*t))
    assert sp.cancel(cap-poly(t)/(1+15*t)**2)==0
    b=sp.Symbol("b")
    chk=sp.Poly(sp.cancel((2638-cap.subs(t,1/(b+2)))*(b+2)**4*(b+17)**2),b)
    assert all(x>0 for x in chk.all_coeffs())
    return list(map(int,chk.all_coeffs()))
def poly(t):
    return sum(v*t**i for i,v in enumerate([1200,36204,187792,522016,732192,395904,60672]))
def cost(beta):
    t=1/Q(beta)
    return 1+poly(t)/(1+15*t)**2

def faces(L):
    a=2*(L//2)
    out={}
    def edge(o,d):return (tuple(x%L for x in o),d)
    for p in product(range(a),repeat=3):
        if sum(p)%2:continue
        x,y,z=p
        out[p]=[edge(p,0),edge(p,1),edge((x,y+1,z),0),edge((x+1,y,z),1)]
    assert len(out)==a**3//2
    assert len(set(e for f in out.values() for e in f))==4*len(out)
    for x,y,z in out:
        assert (x,(y+1)%L,z) not in out and (x,y,(z+1)%L) not in out
    return out

def momentum(L,stride,k,strict=True):
    # Dimension of the translation-invariant component of degree exactly k.
    assert L%stride==0 and stride%2==0 and L%2==0
    N=L**3//2
    n=L//stride
    terms=[]
    for p in product(range(n),repeat=3):
        d=n//gcd(n,*p)
        terms.append(comb(N//d,k//d) if k%d==0 else 0)
    assert sum(terms)%len(terms)==0
    z=sum(terms)//len(terms)
    if strict:
        assert 0<=z<=comb(N,k)
    return z

def check_orbits():
    out=[]
    for L in range(4,15):faces(L)
    L=4; origins=list(faces(4));G=list(product([0,2],repeat=3))
    for k in range(5):
        orbits=set()
        for s in combinations(origins,k):
            rep=min(tuple(sorted(tuple((x+y)%L for x,y in zip(p,g)) for p in s)) for g in G)
            orbits.add(rep)
        assert len(orbits)==momentum(4,2,k)
        out.append(len(orbits))
    return out

def budget(L,m,beta):
    N=(L//2*2)**3//2
    B=cost(beta)
    x=1/B**m
    # N log(1+x) >= N x/(1+x) and 1-p >= Nx/(1+Nx).
    floor=N*x/(1+x)
    lm=ceil(B)
    assert B<=lm
    z1=momentum(L,2,1)
    # positivity of all occupations via 1/(1+Nx), keeping all directions at order one
    return dict(L=L,m=m,beta=str(beta),N=N,B=float(B),rounded=lm,entropy_floor=float(floor),
                one_minus_p_lower=float(N*x/(1+N*x)),nontrivial_per_ground=float((N-z1)*x),
                invariant_dimensions=[momentum(L,2,j) for j in range(4)])

def main():
    out=dict(positive_coefficients=verify_polynomial(),L4_orbits=check_orbits(),
              examples=[budget(L,n,Q(b)) for L,n,b in [(12,6,'2.299188'),(24,12,'2.510363'),(6,6,'2.510363'),(4,8,'2.299188')]])
    for L in [4,6,8,12,24]:
        N=L**3//2
        assert momentum(L,2,1)==4
        assert sum(momentum(L,2,j) for j in range(min(5,N+1)))<=sum(comb(N,j) for j in range(5))
    return out
if __name__=='__main__':print(json.dumps(main(),indent=2))
