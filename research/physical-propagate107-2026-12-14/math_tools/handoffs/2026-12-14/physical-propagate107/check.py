"""Independent finite controls for (8), (17)–(28) and the stage 265 readback.

This does not generate samples or test an asymptotic Wilson premise.
Only Python's standard library is needed.
"""
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations_with_replacement, product
from math import comb
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent


def positive_spectra():
    """Use exp(-w/2) rational. Read the entire beta function of these finite spectra."""
    count = 0
    choices = (F(0), F(1, 10), F(1, 4), F(3, 5), F(9, 10), F(999, 1000), F(1))
    for length in range(0, 6):
        for extra in combinations_with_replacement(choices, length):
            y = (F(1),) + extra
            def k(s):
                return sum(z**s for z in y)
            k2, k3, k4, k8, k33, k64 = [k(s) for s in (2, 3, 4, 8, 33, 64)]
            x = k2**2 / k4
            x2 = k4**2 / k8
            u = x * (1 - k3**2/(k2*k4))
            v = x - x2
            # e^{G(6)}, e^{2J} from PREFIX
            e6 = (k2/k4)**3 * k8/k2
            ratio = k64*k2/k33**2
            assert e6 == x/x2
            assert 1 <= e6 <= ratio**2
            assert 0 <= u <= v <= 2*x*(1-1/ratio)
            # Var(Y^31) <= 31^2 b^60 Var(Y), b^2 = k2/k4.
            assert x*(1-1/ratio) <= 31**2*(k2/k4)**30*u
            assert ratio <= k2/k64 <= (k2/k4)**31
            trace4, trace8 = k4/k2**2, k8/k2**4
            assert v == 1/trace4-trace4**2/trace8
            assert (v == 0) == (u == 0) == (ratio == 1)
            count += 1
    print("exact compact spectra (with repeated or absent roots)", count)


def packet():
    """A fixed finite moving window. Height, location, discount in base 16."""
    tested = 0
    for h in [F(1, 30), F(1, 31), F(1, 10), F(1, 100)]:
        for heights in product([F(0), F(1, 8), F(4, 3), F(2)], repeat=4):
            def b(n):
                return max(u-h*abs(n-i-u) for i,u in enumerate(heights))
            def a(n):
                return max(u-F(1,4)*abs(n-i) for i,u in enumerate(heights))
            for n in range(4):
                assert b(n) >= (1-h)*heights[n]
                assert abs(b(n+1)-b(n)) <= h
                for m in range(n+1):
                    assert a(m) <= max((b(n)+h*(n-m))/(1+h),
                                       (b(n)-h*(n-m))/(1-h))
                    tested += 1
    print("exact moving-window log bounds", tested)
    # A large peak at i=n needs the second branch.
    assert F(999, 1000)/F(1001, 1000) < 1
    assert F(729, 500)**2 > 2
    assert F(6859, 4000) == 2*F(19,20)**3
    assert F(6859,4000) > F(5,3) and F(5,3)**2 > F(30,11)


def intervals():
    """Combine disjoint charges and test the finite cover, with no asymptotic inference."""
    tested = 0
    for n in (5, 6):
        for fees in product([F(0), F(1, 16), F(1, 3), F(1)], repeat=n):
            for cost in [1, 3, 5]:
                touched = set()
                for j,z in enumerate(fees):
                    if z*cost <= F(2,3):
                        continue
                    touched.update(i for i in range(n) if abs(i-j)<2*cost*z)
                assert len(touched) <= F(11, 2)*cost*sum(fees)
                tested += 1
    # Group by two monotone integer parts, then remove consecutive endpoints.
    nr = 0
    for growth in product((0, 1, 3), repeat=5):
        for loss in product((0, 1, 3), repeat=5):
            g=t=0
            previous = None
            assigned = {}
            for inc,fee in zip(growth,loss):
                old = (g//3,t//3)
                if previous is None or previous != old:
                    previous = old
                g += inc
                t += fee
                if previous == (g//3,t//3):
                    ell = t//3
                    assigned[ell] = assigned.get(ell,0) + fee
            assert all(0<=v<3 for v in assigned.values())
            nr += 1
    print("finite covers and disjoint interval charges", tested, nr)


def circle_constants():
    """Verify fixed choices with 22/7 as an upper bound for pi."""
    assert F(320*22, 47*7)<22
    assert 4*F(22, 192) < F(1,2)
    assert 22*192//3 == 1408
    # The bound from eliminating the left strip side with the same-scale trace.
    for j in range(145):
        y=F(j,864)
        assert 5568+57152*y-289551*y*y-164160*y**3 >= 5568+F(8667,2)*y
    # The section integral loses O(r^2) on the left and gains order r on the right.
    assert F(4,3)/(1-F(1,4)**2)<2
    assert F(1647,4784)*F(4784,1647)==1
    assert F(1868,2093)*2*F(2093,3736)==1
    assert F(3313747,3536715)*2*F(3536715,6627494)==1
    print("rational circle and series constants passed")


def stage_265():
    source=HERE.parents[1]/'2026-12-10'/'audit51'/'data.json'
    data=source.read_bytes()
    assert sha256(data).hexdigest()=='ebc9047780c5cc48d4283e76ff6777567641b8966e3e842d8d5b630d2570d87a'
    obj=json.loads(data,parse_float=D)
    r=obj["roots"]
    assert len(r)==24 and [int(v[0]) for v in r]==list(range(24))
    assert len(obj["sha"])==4 and len(obj["banks"])==3
    assert all(0<=v[1]<3457 for v in r)
    with localcontext() as ctx:
        ctx.prec=48
        val=[((a+b)/2+c+d)/2 for _,rank,a,b,c,d in r]
        avg=sum(val)/24
        se=(sum((v-avg)**2 for v in val)/(23*24)).sqrt()
        budget=(1-D('0.94636').sqrt())/3457
        upper = avg + D('1.7138715277470473')*se
        assert abs(avg-D('4.24075043316e-5'))<D('1e-15')
        assert abs(se-D('7.12220045535e-5'))<D('1e-15')
        assert abs(upper-D('0.000164472870085'))<D('1e-14')
        assert D('20.91174') < upper/budget < D('20.91175')
        print("265 diagnostic only, 24 signed roots, 95% upper / required",
              format(upper/budget,'.9f'))


if __name__ == '__main__':
    positive_spectra()
    packet()
    intervals()
    circle_constants()
    stage_265()
