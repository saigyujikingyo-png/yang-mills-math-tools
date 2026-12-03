"""Exact upper budgets for a central two-column dictionary at fixed lattice times."""
from fractions import Fraction as Q
from itertools import product
from math import factorial
import json

def checks():
    zero=(0,0,0)
    basis=[(1,0,0),(0,1,0),(0,0,1)]
    add=lambda x,y:tuple(a+b for a,b in zip(x,y))
    def face(x,i,j):
        return {(x,i),(add(x,basis[j]),i),(x,j),(add(x,basis[i]),j)}
    S=face(zero,0,2)|face(zero,1,2)
    count=[0]*5
    for x in product(range(-1,2),repeat=3):
        for i,j in ((0,1),(0,2),(1,2)):
            F=face(x,i,j)
            hit=len(F&S)
            count[hit]+=1
            if hit:
                assert all(-1<=v<=2 for e in F for pt in [e[0],add(e[0],basis[e[1]])] for v in pt)
    # Each of two horizontal plaquettes touches two of the seven edges.
    assert len(S)==7 and count[1:]==[16,2,0,2]
    cube={(x,i) for x in product(range(2),repeat=3) for i in range(3) if x[i]==0}
    assert S<=cube and len(cube)==12
    full=[0]*5
    for x in product(range(-1,2),repeat=3):
        for i,j in ((0,1),(0,2),(1,2)):
            full[len(face(x,i,j)&cube)]+=1
    assert full[1:]==[24,0,0,6]
    beta=Q('2.510363')
    assert 54*beta<136 and 48*beta<121 and 12*beta<31
    eu=Q(271829,100000)
    assert sum(Q(1,factorial(k)) for k in range(13))+Q(2,factorial(13))<eu
    d,t=1900,1300
    B=(d+1)**24
    e1=Q(121**(d+1),factorial(d+1))*eu**242
    e2=Q(31**(t+1),factorial(t+1))*B*eu**408
    J=eu**408*B*(d+t+1)**24*factorial(d+t+1)*(2/Q("2.299188"))**(d+t)
    assert e1<Q(1,2**4400)
    assert e2<Q(1,2**4290) and J<2**33200
    # Four origin coordinates per direction. 3 time cells for each 4^3 spatial colours.
    assert 4**3*3*6*31*8<2**20
    assert 2+33200+10-37500<-4280
    assert 4*Q(1,2**4290)+Q(1,2**4280)<Q(1,2**4260)
    assert -2130+28<-2007-3
    assert -2*(2007+3)==-4020
    return dict(private=count[1:],induced=full[1:],degrees=[d,t],inverse_upper_bits=33200,
                box_radius_bits=75000,error_norm_bits=-2130,relative_square_lower_bits=-4020)

if __name__=="__main__":
    print(json.dumps(checks(),indent=2))
