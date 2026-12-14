"""Rational Bernstein certificate of the four-space estimate."""
from fractions import Fraction as R
from itertools import product
from math import comb
from pathlib import Path


def endpoints(q, s):
    return ((R(q-s, q-1), R(s-1, q-1), 0),
            (0, (q-R(s, q))/(q-1), (R(s, q)-1)/(q-1)), 1-R(s,q))


def bernstein(q):
    # Product of four affine functions. The coefficient of B_{4,j} is
    # the average over all binary corner evaluations with exactly j ones.
    coeff = {}
    for h in product((0,1), repeat=4):
        row = [endpoints(q, x) for x in h]
        j = sum(h)
        for left in range(4):
            for indices in product(range(3), repeat=3):
                key = tuple(indices.count(i) for i in range(3))
                v = row[3][2] / comb(4, j)
                for i, l in enumerate(indices):
                    v *= row[i][int(i >= left)][l]
                coeff.setdefault(key, [R(0)]*5)[j] += v
    return coeff


def check():
    q = 32
    coeff = bernstein(q)
    pos = {(2,0,1):q*q,(1,1,1):2*q*(q-1),(0,2,1):3*q*q-2*q+1,(0,0,3):1}
    neg = {(3,0,0):q**3, (2,1,0):q*q*(q-3), (1,2,0):q*(q*q-2*q+3),
           (0,3,0):(q-1)*(q*q+1), (1,0,2):q, (0,1,2):3*q-1}
    assert set(coeff) == set(pos) | set(neg)
    for k, v in coeff.items():
        if k in pos:
            assert v[0] == -R(pos[k],(q-1)**3) and max(v) <= 0
        else:
            assert v[0] == R(neg[k],(q-1)**3)
            for j in range(5):
                assert v[j] <= v[0]*(1+R(j,4*64)), (k,j,v)
    coeff_a = R(sum(pos.values()), (q-1)**3)
    cells = {tuple(x+int(i==j) for i,x in enumerate(key))
             for key in pos for j in range(3)}
    assert len(cells) == 10
    lines = Path(__file__).with_name('FOUR.md').read_text(encoding='utf-8').splitlines()
    labels = next(s for s in lines if s.startswith('| ') and 'ijk' in s)
    values = next(s for s in lines if s.startswith('| 权 |'))
    labels = [tuple(map(int, s.strip())) for s in labels.split('|')[2:-1]]
    values = [int(s) for s in values.split('|')[2:-1]]
    assert len(labels) == len(values) == 10
    weights = {key:0 for key in cells}
    for key, coef in pos.items():
        for j, fac in enumerate((q,-q-1,1)):
            weights[tuple(x+int(i==j) for i,x in enumerate(key))] += coef*fac
    assert dict(zip(labels, values)) == weights
    assert sum(values) == 0
    assert sum(v*q**(j+2*k) for (i,j,k),v in weights.items()) == 0
    assert coeff_a == R(6018,29791)
    assert R(12,64)/(1-R(12,q)) == R(3,10)
    assert 10**32 < 12**31
    alpha = R(q+1, q*q-q-1)
    s = sum(R(1,q**i) for i in range(1,4))
    den = 1-alpha*(6-s)
    assert den > 0 and alpha*s/den < R(3,2*q*q)
    assert 1 + 6*q*q*alpha*s/den < 10
    for j in range(3):
        c = R(q-1,q**(j+1)*(q*q-q-1))/den
        assert c <= R(pos[2-j,j,1],(q-1)**3)
    assert 4*((R(q+1,q-1))**3/q+3*R(2,q-1)*R(q+1,q-1)**2) < 16
    rho = R(1797,1000)
    assert rho/(6+rho)/coeff_a > R(57,50)
    print("exact q=32: 10 boxes, 50 Bernstein coefficients, A mass", coeff_a,
          "contraction 3/10, threshold at rho=1.797", rho/(6+rho)/coeff_a)


if __name__ == "__main__":
    check()
