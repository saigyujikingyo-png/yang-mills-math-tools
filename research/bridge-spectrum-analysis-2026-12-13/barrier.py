"""Explicit S^3 drift and a finite-range search on the centre-flux counterexample."""
from fractions import Fraction as F
from itertools import product,combinations
from math import factorial


def verify_drift():
    tested=0
    for t in [F(i,4) for i in range(65)]+[F(1000)]:
        for k in range(-16,17):
            x=t*k/16
            for a in (F(1,8),F(1,2)):
                y,z=t-x,t+x
                B=t*t-x*x
                div=(3*x-B)/(z+a)+B/(z+a)**2
                slack=F(3,2)-div-y
                expected=3*a/(2*(z+a))+y*((F(1,2)-a)/(z+a)+a/(z+a)**2)
                assert slack==expected and slack>=0
                tested+=1
    return tested


def patch(n):
    if n<2:
        raise ValueError("box side must be >=2")
    D=4*(n-1)*n**3-n**4+1
    boundary=24*(n-1)*n**2
    removed=2*3*(n+1)*n*n
    # N^4 periodic lattice. A cube can touch two rows in the tilted measure.
    assert 2*boundary+8*removed<=120*n**3
    assert D<=3*n**4
    return D,boundary,removed


def stencil():
    """Search 2x2x2 patches of parallel links. Direction signs index x,z,t."""
    sites = tuple(product(range(2),repeat=3))
    best=F(-1000)
    arg=None
    count=0
    for vals in product((-1,0,1),repeat=8):
        if not any(vals):
            continue
        # cos(0)=1, cos(pi/3)=1/2, cos(2pi/3)=-1/2. Integers in half units.
        table=(0,1,3)
        W=dict(zip(sites,vals))
        g=0
        for p,u in W.items():
            for i,sgn in enumerate((1,-1,-1)):
                # Site p is in a 2^3 brick with an external neighbour in each direction.
                g+=sgn*table[abs(u)]
                if p[i]==0:
                    q=p[:i]+(1,)+p[i+1:]
                    g+=sgn*table[abs(u-W[q])]
        if F(g,2)>best:
            best,arg=F(g,2),vals
        count+=1
    assert best==2 and arg[:4]==(-1,)*4 and arg[4:]==(1,)*4
    return count,list(arg),int(best)


def check_negative_centre(L=4):
    """All xy plaquettes are -1, all other faces are +1.
    Independent reconstruction by closed paths in the quaternion circle.
    """
    sites=tuple(product(range(L),repeat=4))
    def plus(x,i):
        return x[:i]+((x[i]+1)%L,)+x[i+1:]
    def phase(x,i,flip):
        if i!=1:
            return 0
        chosen=flip and x[1]==0 and max(x[0],x[2],x[3])<2
        return 3*x[0]+(2*x[0]-1)*chosen
    def total(flip):
        staples={(x,i):0 for x in sites for i in range(4)}
        H=0
        for x in sites:
            for i,j in combinations(range(4),2):
                edges=((x,i),(plus(x,i),j),(plus(x,j),i),(x,j))
                a,b,c,d=[phase(y,z,flip) for y,z in edges]
                v=(2,1,-1,-2,-1,1)[(a+b-c-d)%6]
                H+=2-v
                for e in edges:
                    staples[e]+=v
        return F(H,2),min(staples.values())
    first,min2=total(False)
    second,_=total(True)
    assert first==2*L**4 and min2==4 and first-second==2
    return int(first),int(second)


def verify():
    # e > 0, log 30 < 3.41. 28 * 4/5 - 6 - 9/2 * 3.41 > 1.
    assert sum(F(341,100)**k/factorial(k) for k in range(14))>30
    assert 28*F(4,5)-6-F(9,2)*F(341,100)>1
    # e < 68/25 also used by harmonic.py
    assert sum(F(1,factorial(k)) for k in range(8))+F(9,8*factorial(8))<F(68,25)
    for n in range(2,1003):
        patch(n)
    return dict(drift=verify_drift(),boxes=1001,centre=check_negative_centre(),
                cube_search=stencil())
