"""Rational checks of real-frequency response for the original bond shear."""
import json
from fractions import Fraction as F
from math import comb, factorial, prod
from pathlib import Path


ARCHIVE = Path(__file__).resolve().parents[1]/"math_tools/handoffs/2026-12-02"


def multiply(*factors):
    coeff = [1]
    for factor in factors:
        result = [0]*(len(coeff)+len(factor)-1)
        for i, a in enumerate(coeff):
            for j, b in enumerate(factor):
                result[i+j] += a*b
        coeff = result
    return coeff


def poly_interval(coeff, left, right):
    lo = hi = F(0)
    for a in reversed(coeff):
        lo,hi = a+min(lo*left,lo*right), a+max(hi*left,hi*right)
    return lo,hi


def three_moments(num, factors, edge, moments):
    """Bound a rational integral by a quadratic and an x^3 times interval remainder."""
    den = multiply(*factors)
    assert den[0] == 1
    numerator = list(map(F,num)) + [F(0)]*(len(den)+3)
    quadratic = []
    for i in range(3):
        a = numerator[i]
        quadratic.append(a)
        for j, b in enumerate(den):
            numerator[i+j] -= a*b
    assert numerator[:3] == [0,0,0]
    ranges = []
    for i in range(256):
        left,right = edge*i/256,edge*(i+1)/256
        ds = [poly_interval(factor,left,right) for factor in factors]
        assert all(lo > 0 for lo,_ in ds)
        d0,d1 = prod(v[0] for v in ds),prod(v[1] for v in ds)
        n0,n1 = poly_interval(numerator[3:],left,right)
        values = [n/d for n in (n0,n1) for d in (d0,d1)]
        ranges.append((min(values),max(values)))
    lo = hi = quadratic[0]
    coeffs = [(a,a) for a in quadratic[1:]]
    coeffs.append((min(v[0] for v in ranges),max(v[1] for v in ranges)))
    for coeff,moment in zip(coeffs,moments,strict=True):
        values = [a*b for a in coeff for b in moment]
        lo,hi = lo+min(values),hi+max(values)
    return lo,hi


def digits(interval):
    scale = 10**7
    return [str(F((interval[0]*scale).__floor__(),scale)),
            str(F(-((-interval[1]*scale).__floor__()),scale))]


def box(edge, moments):
    # mu_v is normalized. H1 = Phi(1)-Phi(2), H2 uses the inserted node 3/2.
    minus = [1,-1]
    base = [minus,[1,-1,1],[1,0,1]]
    first = three_moments([1,1],base,edge,moments)
    second = three_moments([0,F(3,2),F(3,2)],
                           base+[[1,F(-1,2),1]],edge,moments)
    fisher = three_moments([1],[minus]*4,edge,moments)
    one_plus_square = [1,0,1]
    bridge0 = three_moments([2,2],[minus]+[one_plus_square]*2,edge,moments)
    bridge1 = three_moments([0,0,8,8],[minus]+[one_plus_square]*4,edge,moments)
    # All objectives are integrals of one positive measure. A nonzero first
    # moment also supplies a lower bound for the quadratic numerator.
    bridge1 = (max(bridge1[0],8*moments[0][0]**2/(1+edge**2)**4), bridge1[1])
    assert min(first[0],second[0],fisher[0]) > 0
    assert 0 < bridge1[0] <= bridge1[1]
    return {"Fisher_over_4V_source_norm":digits(fisher),
            "H1_over_source_norm":digits(first), "H2_over_H1":digits(
                (second[0]/first[1],second[1]/first[0])),
            "predictor_loss_1_over_0":digits((bridge1[0]/bridge0[1],bridge1[1]/bridge0[0]))}


def controls():
    checks = 0
    for n in range(1,13):
        nodes = [F(1)+F(j,n) for j in range(n+1)]
        for x in (F(0),F(1,128),F(2,5),F(4,5),F(255,256)):
            den = [(1-x)**2+x*s for s in nodes]
            values = [123+2*(1-x-s/2)/d for s,d in zip(nodes,den,strict=True)]
            scale = n**n*prod(nodes[1:-1])
            linear = scale*sum((-1)**j*comb(n,j)*y for j,y in enumerate(values))/factorial(n)
            spectral = (1-x*x)/(den[0]*den[-1])
            spectral *= prod(s*x/d for s,d in zip(nodes[1:-1],den[1:-1],strict=True))
            assert linear == spectral
            assert F(scale*2**n,factorial(n)) == 2**(n-1)*comb(2*n,n)
            checks += 1
    return checks


def main():
    small = json.loads((ARCHIVE/"wilson-return-review/return-box.json").read_text())
    large = json.loads((ARCHIVE/"joint515-volume/volume.json").read_text())
    def moments(rows):
        return [[F(t) for t in row] for row in rows]
    print(json.dumps({"exact_frequency_checks":controls(),
        "4":box(F(small["rho"]),moments([v["exact"] for v in small["moments"]])),
        "6":box(F(large["purity"][1]["endpoints"]["0.015"]["source_upper"]),
                moments(large["large_vacuum"]["moments"]))},indent=2))


if __name__ == "__main__":
    main()
