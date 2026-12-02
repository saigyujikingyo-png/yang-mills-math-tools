"""Volume-uniform lower bound for the temporal Wilson plaquette and its path diagonals."""

from fractions import Fraction as F
from itertools import product
from math import factorial

from .ward_overlap_attack.indirect import reduced


def temporal_mean_lower(beta, spatial_sites):
    assert beta > 0 and spatial_sites > 1
    z = sum((beta**2/4)**k/(factorial(k)*factorial(k+1)) for k in range(7))
    y = (z-1)/(z+1)
    log_lower = 2*sum(y**(2*k+1)/(2*k+1) for k in range(5))
    return F(spatial_sites-1,3*spatial_sites)*log_lower/beta


def qmul(a,b):
    s,x,y,z = a
    t,u,v,w = b
    return (s*t-x*u-y*v-z*w,s*u+x*t+y*w-z*v,
            s*v-x*w+y*t+z*u,s*w+x*v-y*u+z*t)


def inverse(q):
    return (q[0],-q[1],-q[2],-q[3])


def tree_chord_check():
    # Q8 with central weights 4 on +1, 1 on -1, 2 on other elements.
    # The finite check includes a strictly negative chord at fixed spatial data.
    group = [tuple(s*int(j==i) for j in range(4)) for s in (-1,1) for i in range(4)]
    weights = [4 if g[0]==1 else 1 if g[0]==-1 else 2 for g in group]
    total = sum(weights)
    mean = F(3,total)
    law = {g:int(g[0]==1) for g in group}
    for distance in range(1,5):
        updated = {g:0 for g in group}
        for g in group:
            for h,w in zip(group,weights):
                updated[qmul(g,h)] += law[g]*w
        law=updated
        for a,b in product(group,repeat=2):
            numerator = sum(prob*qmul(qmul(qmul(a,qmul(v,g)),inverse(b)),inverse(v))[0]
                            for g,prob in law.items() for v in group)
            chord = F(numerator,len(group)*total**distance)
            assert chord == mean**distance*a[0]*b[0]
            if a[0]*b[0]==-1:
                assert chord<0


if __name__ == "__main__":
    beta = F("2.299188")
    mean = temporal_mean_lower(beta,64)
    assert mean > F(17,200)
    guaranteed = mean.numerator*10**8//mean.denominator
    print("temporal plaquette lower",guaranteed,"/ 100000000")
    for leg in ((-4,-4,3,4,-3,4),(-4,-4,-4,3,4,-3,4,4)):
        assert reduced(leg)==reduced((3,4,-3,-4))
    tree_chord_check()
    print("two native reflected diagonals >=",F(17,200)**2,
          "and 256 exact chord checks")
