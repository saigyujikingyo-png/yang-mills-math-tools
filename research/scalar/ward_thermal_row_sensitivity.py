"""Exact negative amplitudes of three fixed shear rows on every circle N >= 24."""
from fractions import Fraction as F
from math import comb


# R(x) = x^power (1-x)^2 Q(x) in the original W(t) convention.
ROWS = (
    ((0, 4), 5, (F(-2,64), F(65,64)), F(2184,10**12), F(24553,10**6)),
    ((0, 6), 6, (F(-5,64), F(134,64), F(-66,64)), F(384,10**12), F(31601,10**6)),
    ((1, 6), 7, (F(-2,48), F(49,48)), F(1017,10**14), F(34925,10**6)),
)


def value(poly, x):
    total = F(0)
    for c in reversed(poly):
        total = total*x+c
    return total


def coefficients(power, q, period):
    # Normalized kernel = (1-x)^2 * numerator / denominator.
    degree = power+len(q)-1
    size = degree if period is None else max(degree, period-3-power)+1
    num = [F(0)]*size
    for i,c in enumerate(q):
        num[power+i-1] += c
        if period is not None:
            num[period-3-power-i] += c
    den = [F(1)] if period is None else [F(1)]+[F(0)]*(period-3)+[F(1)]
    return num,den


def on_interval(poly, left, right):
    n = len(poly)-1
    shifted = [sum(poly[i]*comb(i,k)*left**(i-k) for i in range(k,n+1))*(right-left)**k
               for k in range(n+1)]
    return [sum(shifted[k]*F(comb(i,k),comb(n,k)) for k in range(i+1)) for i in range(n+1)]


def certify_nonnegative(coeff, depth=0):
    if min(coeff) >= 0:
        return 1
    assert depth < 45 and max(coeff) >= 0, "inconclusive positivity certificate"
    triangle = [coeff]
    while len(triangle[-1]) > 1:
        row = triangle[-1]
        triangle.append([(a+b)/2 for a,b in zip(row,row[1:])])
    return (certify_nonnegative([row[0] for row in triangle],depth+1)
            +certify_nonnegative([row[-1] for row in reversed(triangle)],depth+1))


def audit():
    for label,power,q,budget,witness in ROWS:
        leaves = 0
        for period in (24,None):
            num,den = coefficients(power,q,period)
            leaves += certify_nonnegative(on_interval(num,F(1,24),F(1)))
            # Certify budget*den + (1-x)^2*num on the entire negative candidate interval.
            length = max(len(num)+2,len(den))
            corrected = [F(0)]*length
            for i,c in enumerate(num):
                for k,w in enumerate((1,-2,1)):
                    corrected[i+k] += w*c
            for i,c in enumerate(den):
                corrected[i] += budget*c
            leaves += certify_nonnegative(on_interval(corrected,F(0),F(1,24)))
            negative = -(1-witness)**2*value(num,witness)/value(den,witness)
            assert budget*F(999,1000) < negative <= budget
        print(label, "uniform negative part <=", budget, "exact Bernstein leaves", leaves)


if __name__ == "__main__":
    audit()
