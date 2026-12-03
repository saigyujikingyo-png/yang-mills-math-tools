"""Exact checks for the two-field half-wall example. Standard library, no writes."""
from fractions import Fraction as Q
from math import comb, factorial, pi


def coeff(k):
    # coefficient of x^(k-j) y^j in Re(x+iy)^k
    return {j: (-1)**(j//2)*comb(k, j) for j in range(0, k+1, 2)}


def hermite(n):
    # exp(x^2) (d/dx)^n exp(-x^2)
    a = {0: 1}
    for _ in range(n):
        b = {}
        for j, c in a.items():
            b[j+1] = -2*c + b.get(j+1, 0)
            if j:
                b[j-1] = j*c + b.get(j-1, 0)
        a = b
    return a


def harmonic(k):
    result = {}
    for j, c in coeff(k).items():
        # D maps to -i A and Y to i B. Check all Euclidean signs.
        assert (-1)**(k//2) * (-1)**((k-j)//2) * (-1)**(j//2) == 1
        assert (k-j) % 2 == j % 2 == 0
        for a, x in hermite(k-j).items():
            for b, y in hermite(j).items():
                result[a, b] = result.get((a, b), 0) + c*x*y
    assert {p: v for p, v in result.items() if v} == {
        (k-j, j): (-2)**k*c for j, c in coeff(k).items()}


def moment(j):
    return factorial(2*j)//(2**j*factorial(j))


def centered(k):
    # Independent standard normals X,Y,Z. Weight Re(X+iY)^k squared.
    # E[X^(2j) 1_{Z<=-|X|}] = E[X^(2j)]/4 + b_j/pi.
    b = [Q(0)]
    for j in range(1, k+1):
        b.append((2*j-1)*b[-1] - Q(factorial(j-1), 2))
    norm, correction = 0, Q(0)
    for h, a in coeff(k).items():
        for l, c in coeff(k).items():
            j = k-(h+l)//2
            v = a*c*moment(k-j)
            norm += v*moment(j)
            correction += v*b[j]
    assert norm == (2**(k-1)*factorial(k) if k else 1)
    return correction/norm


def wedge():
    # Orthogonal projection on (r,1) with r=e^(-pi*omega).
    count = 0
    for r in [Q(0), Q(1,17), Q(1,2), Q(1)]:
        for a in range(-3,4):
            for b in range(-3,4):
                x = (r*a+b)/(1+r*r)
                assert r*(a-r*x)+b-x == 0
                assert (1+r*r)*x*x+(a-r*x)**2+(b-x)**2 == a*a+b*b
                count += 1
    return count


def main():
    for k in range(0, 22, 2):
        harmonic(k)
    assert centered(0) == 0
    assert centered(2) == -Q(1, 4)
    values = []
    for k in [0, 2, 4, 8, 16, 32, 64, 128, 256]:
        c = centered(k)
        # Rational brackets 3.14159 < pi < 3.14160, accounting for sign.
        lo = Q(1,4)+c/Q(314159,100000)
        hi = Q(1,4)+c/Q(314160,100000)
        assert 0 < lo <= hi <= Q(1,4)
        values.append((k, round(0.25+float(c)/pi, 9)))
    print("real wedge checks", wedge(), "harmonic transforms", 11)
    print("centered old half-wall fractions", values)


if __name__ == "__main__":
    main()
