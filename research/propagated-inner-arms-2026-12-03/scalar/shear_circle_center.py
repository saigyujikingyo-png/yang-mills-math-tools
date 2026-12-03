"""Exact tests of signed thermal subtractions on the 208 frozen binary circles."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from math import isqrt
import json
import sys

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE / "math_tools/handoffs/2026-12-03/finite-circle-wall"))
from circle import binary_circle


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))/4


def upper(x):
    assert x >= 0
    m = 10**18
    r = isqrt((x*m*m).__floor__())
    return Q(r + (r*r < x*m*m), m)


def test(n, s, lo, hi, p, name):
    row = {k: Q(v) for k, v in binary_circle(n, s, lo, hi, p, name).items()}
    q = lo+(hi-lo)*p
    pairs = list(product([-1,1], repeat=2))
    def kernel(j):
        return [1+x*y*q**j for x,y in pairs]
    k,j,l = map(kernel, [n,n+2*s,n-2*s])
    z = dot(k,k)
    f = []
    for a,(x,y) in zip(k,pairs):
        f.append({"flat_vector": 1/a, "product": Q(x*y),
                  "mixed": Q(4*x-y+2*x*y,7),
                  "insert": (q**(n//2)*x+q**(n-n//2)*y)/a}[name])
    # Walsh multipliers for the two independent arms.
    psi = [x*y for x,y in zip(k,f)]
    phi = [Q(0)]*4
    for mask in ((0,0),(0,1),(1,0),(1,1)):
        mode = [x**mask[0]*y**mask[1] for x,y in pairs]
        coeff = q**(s*sum(mask))*dot(mode,psi)
        phi = [a+coeff*b for a,b in zip(phi,mode)]
    h,t = dot(psi,psi)/z, dot(phi,phi)/z
    assert h == row["norm2"] and h-t == row["kinetic"]
    fourth = dot([x*y*y for x,y in zip(k,f)], [x*y*y for x,y in zip(k,f)])/z
    diff = [a-b for a,b in zip(j,l)]
    delta2 = dot(diff,diff)/z
    assert 0 < dot(j,j)/z <= 1 and h*h <= fourth
    values = {}
    for key,base in [("actual",j), ("clipped",list(map(max,j,l)))]:
        weight = [x*x/y for x,y in zip(phi,base)]
        signed = dot(diff,weight)/z
        assert h-t+signed == row["same_circle_loss" if key=="actual" else "clipped_loss"]
        a,b = dot(base,base)/z, dot(diff,base)/z
        assert b <= dot(j,j)/z-1 <= 0
        assert dot(base,weight)/z == t and dot(weight,weight)/z <= fourth
        r2 = (delta2-b*b/a)*(fourth-t*t/a)
        assert r2 >= 0 and (signed-b*t/a)**2 <= r2
        simple2 = delta2*(fourth-t*t) if key=="actual" else delta2*(fourth-t*t/(1+upper(delta2))**2)
        assert max(0,signed)**2 <= r2 <= simple2 < delta2*fourth
        if key=="clipped" or p==0:
            assert row["pair_factor"]*row["pair_variance"] <= h-t+signed+4*row["op_bad"]*h
        values[key] = dict(signed=str(signed), projected_upper=str(b*t/a+upper(r2)),
                           simple_upper=str(upper(simple2)))
    if name=="product":
        assert fourth == h*h
    if name=="flat_vector":
        assert h==t and row["same_circle_loss"]>0
    return dict(old_upper=str(upper(delta2*fourth)), **values)


def main():
    cases = 0
    examples = {}
    for n in [3,4,6,9,12]:
        for s in range(1,(n+1)//2):
            for a,b,p in [(Q(1,4),Q(19,20),Q(1,101)),(Q(1,3),Q(2,3),Q(1,5)),
                          (Q(3,4),Q(3,4),Q(0)),(Q(1,2),Q(1,2),Q(0))]:
                for name in ("flat_vector","product","mixed","insert"):
                    answer = test(n,s,a,b,p,name)
                    cases += 1
                    if n==4 and s==1 and a==Q(3,4):
                        examples[name] = answer
    assert cases==208
    print(json.dumps(dict(circles=cases, signed_tests=2*cases, examples=examples),
                     indent=2, sort_keys=True))


if __name__=="__main__":
    main()
