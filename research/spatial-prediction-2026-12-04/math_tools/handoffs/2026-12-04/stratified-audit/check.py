"""Independent integer, rational, archived-chain, and joint-band checks for round 40."""
from collections import Counter
from fractions import Fraction as F
from itertools import product

import extended
import joint
import measure


def radial_difference(time, z, width, power):
    return sum(c/((time+j*width)**2 + z*z)**(power//2)
               for j,c in enumerate((1,-2,1)))


def envelope():
    for ti,zi,r in ((3,4,5),(4,3,5),(12,5,13),(5,12,13),(7,24,25),(24,7,25)):
        t,z=F(ti),F(zi)
        assert t*t+z*z == r*r
        q = z*z/(r*r)
        for b,power in product(map(F,("1/7","1/2","1","4")), (2,4,8,12)):
            far = radial_difference(r,z*0,b,power)
            actual = radial_difference(t,z,b,power)
            near = radial_difference(t,z*0,b,power)
            assert actual < far <= near
            if q < F(3,4):
                allowance = 1-F(4,3)*q
                assert allowance*far <= actual
                assert near-far <= near-actual <= allowance*(near-far)+(1-allowance)*near
        assert 1-F(4,3)*q == (6*t*t-2*z*z)/(6*r*r)
    print("Exact radial upper bound and the same-denominator loss sandwich passed.")


def cross(a,b):
    return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])


def bil(a,b):
    return a[0]*b[0]-a[1]*b[1]


def periodic_maxwell():
    basis = ((1,0,0),(0,1,0),(0,0,1))
    axes = [tuple(s*x for x in e) for e in basis for s in (-1,1)]
    modes = [(n,e,cross(n,e)) for n in axes for e in basis if sum(x*y for x,y in zip(n,e)) == 0]
    assert len(modes) == 12
    w = Counter()
    for (n,e,b),(m,f,c) in product(modes,repeat=2):
        w[n[2]+m[2]] += (bil(e,f)+bil(b,c))**2
    assert [w[i] for i in range(-2,3)] == [0,16,32,16,0]
    # pi > 3, sqrt(2)>7/5 and exp(1)>2 suffice for this certificate.
    time,z = F(57599,2),240
    assert 2*time+1 == z*z and F(6)*time/1200 > 120
    assert F(7,5)**2 < 2
    first = F(5**6*3**4,64*2**48)
    tail = F(2*9**6*4**4,64*2**120)
    assert F(5,4)**4*F(11,9)**6 < 9
    assert first+tail < F(1,10**10)
    # (3+sqrt(5))/8 < 0.655, with room for the normalized tail.
    assert F(2237,1000)**2 > 5
    assert (3+F(2237,1000))/8 + 2*(first+tail) < F(655,1000)
    assert (1-F(16,600))/(1+first+tail) > F(97,100)
    baseline = radial_difference(time,0,1,8)
    displaced = radial_difference(time,z,1,8)
    delayed = radial_difference(time+1,0,1,8)
    assert displaced/baseline > F(9995,10000)
    assert delayed/baseline > F(9996,10000)
    assert 1-F(4*z*z,3)/(time*time+z*z) > F(9999,10000)
    at_two = radial_difference(F(2),2,1,8) / radial_difference(F(2),0,1,8)
    assert F(49870,10**6) < at_two < F(49871,10**6) < F(1,4)
    print("Maxwell weights", dict(sorted(w.items())), "finite tail <",float(first+tail),
          "infinite-volume ratio",float(displaced/baseline))


def determinant(rows):
    a,b,c = rows
    return sum(c[j]*(a[(j+1)%3]*b[(j+2)%3]-a[(j+2)%3]*b[(j+1)%3]) for j in range(3))


def inner(x,y,p):
    return sum(a*b*w for a,b,w in zip(x,y,p))


def gram(left,right,p):
    return [[inner(x,y,p) for y in right] for x in left]


def strata():
    states = list(product((-1,1),repeat=4))
    S,X,Y,Z = zip(*states)
    p = [F(1,len(states))]*len(states)
    sx = [s*x for s,x in zip(S,X)]
    readers = (X,Y,sx)
    identity = [[int(i==j) for j in range(3)] for i in range(3)]
    assert gram(readers,readers,p) == identity
    for last,other in ((Y,Z),(Z,Y)):
        sources = (X,last,other)
        R = gram(readers,sources,p)
        assert gram(sources,sources,p) == identity
        assert determinant(R) == 0 and R[2] == [0,0,0]
        split = [[x*int(s==code) for s,x in zip(S,X)] for code in (1,-1)]
        rp,rm = gram(split,sources,p)
        assert rp == rm == [F(1,2),0,0]
    # A strictly informative binary stratum with the same bare scalar word.
    source = (X,Y,sx)
    rp,rm = gram(split,source,p)
    R = gram(readers,source,p)
    assert R == identity and determinant(R) == -2*determinant((rp,R[1],rm))
    print("Within-box third row and pooled rank counterexample passed on 16 configurations.")


def variance():
    states = list(product((-1,1),repeat=2))
    x,y = zip(*states)
    p = [F(7 if a==b else 1,16) for a,b in states]
    v = [a+b for a,b in states]
    assert inner(x,y,p) == F(3,4)
    pv = [sum(w*(k+l) for w,(k,l) in zip(p,states) if k==a)*2 for a in x]
    residual = [a-b for a,b in zip(v,pv)]
    assert inner(residual,residual,p) == inner(v,v,p)/8
    assert all(pv_i == F(7,4)*a for pv_i,a in zip(pv,x))
    # Three raw time moments in the spectral basis and one two-site translation.
    nodes = [F(1,9),F(1,7)]
    weights = [F(7,8),F(1,8)]
    w0,w1,w2 = [sum(w*n**j for w,n in zip(weights,nodes)) for j in range(3)]
    d = w0-2*w1+w2
    nu = (w0*w2-w1*w1)/(w0*d)
    assert 0 < nu < w2/d < F(1,16)
    assert (w0-w1)**2/(w0*d) == 1-nu
    displacement = sum(w*s for w,s in zip(weights,(1,-1)))
    actual = sum(w*s*(1-n)**2 for w,n,s in zip(weights,nodes,(1,-1)))
    assert displacement == F(3,4)*w0 and d-actual > F(1,10)*d
    assert (11-F(235,10000)*32)**2 > 105
    print("Single-translation variance threshold and four-moment certificate passed.")


def raw_checks():
    result = measure.evaluate()
    measure.check_record(result)
    env = result["envelope"]["boxes"]
    positive = [(s,k) for s,rs in env.items() for k,v in rs.items()
                if k.startswith("corrected_") and v["lo"]>0]
    assert positive == [("6","corrected_2_2")]
    for side,rs in result["one_shift"]["boxes"].items():
        for t in (2,3,4):
            for z in (1,2):
                passed = all(rs[k]["lo"]>0 for k in (f"D_{t}",f"residual_{t}",f"one_shift_{t}_{z}"))
                assert passed == (side=="6" and t==2)
    print("38 envelope and 24 separate four-moment chain intervals reproduced.")


if __name__ == "__main__":
    envelope()
    periodic_maxwell()
    strata()
    variance()
    raw_checks()
    joint.run()
    extended.run()
