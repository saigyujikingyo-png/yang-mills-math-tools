"""T1--T5. Exact finite spectral fixtures, no Wilson trace data."""
from fractions import Fraction as F
from itertools import product


def check(cond, message):
    if not cond:
        raise ArithmeticError(message)


def test():
    n = 16
    cases = 0
    for z, p, g in product((F(1),F(31,32),F(15,16),F(3,4)), (2,4,8), (0,F(1,2),1)):
        eig = (F(1), z, F(3,4), F(0))
        A = [[F((i+2*j)%5-2) for j in range(4)] for i in range(4)]
        Z = sum(t**p for t in eig)
        C = Z**2/sum(t**(2*p) for t in eig)
        w = 1/Z
        check(1/C <= w and w*w <= 1/C, "column weights")
        k = C // 1
        check(w > F(1,k) or k*w*w+(1-k*w)**2 >= 1/C, "sharp cap")
        true = sum(A[i][0]**2 for i,t in enumerate(eig) if i and n*(1-t) <= g)
        for alpha in (-2,0,3):
            closed = left = strict = F(0)
            for i,t in enumerate(eig):
                for j,r in enumerate(eig):
                    weight = (A[i][j]-alpha*(i == j))**2 * r**p/Z
                    # Y <= b iff t**p >= (1-g/N)**p * Z/C.
                    if t**p >= (1-F(g,n))**p * Z/C:
                        left += weight
                    if 0 <= n*(r-t) <= g*r:
                        closed += weight
                        if r > t:
                            strict += weight
            check(true <= C*closed and true <= C*left, "thermal upper bounds")
            if z < 1:
                check(0 <= strict-w*true <= (1-w)*sum(x*x for row in A for x in row),
                      "excited columns")
            if z == 1 and g == 0:
                check(strict == 0 and true > 0, "degenerate vacuum")
            cases += 1
    # Product spectators: power prices normalized to the leading eigenvalue.
    for V in (1,4,16):
        u = F(1,2)
        C = ((1+u)**2/(1+u*u))**V
        check(C == F(9,5)**V, "spectator penalty")
        diag = [u**sum(b) for b in product((0,1), repeat=min(V,4))]
        for k in (1,2,4):
            check(sum(t**(2*k) for t in diag) == (1+u**(2*k))**min(V,4),
                  "Schatten trace")
    print(f"T1-T5 PASS | {cases} thermal cases | closed and strict wedges, trace prices")


if __name__ == "__main__":
    test()
