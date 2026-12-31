"""Exact finite checks for Review.md. Standard library, read only."""
from collections import Counter
from fractions import Fraction as Fr
from itertools import product
from math import comb, factorial
from pathlib import Path
import re


counts = Counter()


def verify(label, condition):
    if not condition:
        raise ArithmeticError(label)
    counts[label] += 1


# Gaussian integer arithmetic. Matrix entries and spectra below share the
# implicit denominator D. Complex powers here have only integer exponents.
zero, one = (0, 0), (1, 0)


def add(*zs):
    return sum(a for a, _ in zs), sum(b for _, b in zs)


def sub(z, w):
    return z[0] - w[0], z[1] - w[1]


def scale(n, z):
    return n*z[0], n*z[1]


def mul(z, w):
    return z[0]*w[0]-z[1]*w[1], z[0]*w[1]+z[1]*w[0]


def powers(z, n):
    powers_z = [one]
    for _ in range(n):
        powers_z.append(mul(powers_z[-1], z))
    return powers_z


def square(z):
    return z[0]**2+z[1]**2


def matmul(A, B):
    a, b, c, d = A
    e, f, g, h = B
    return (add(mul(a, e), mul(b, g)), add(mul(a, f), mul(b, h)),
            add(mul(c, e), mul(d, g)), add(mul(c, f), mul(d, h)))


def thermal():
    # The true multiplicity can exceed exp(CY) for every fixed C in
    # this algebraic test. q models exp(mu/8), without logarithms.
    for Y in (2, 4, 8, 16, 32):
        h, N = 1 << (24*Y*Y), 8*Y
        t = Fr(1, 1 << Y)
        c, w = (1-t*t)/(1+t*t), 2*t/(1+t*t)
        verify('rotation', c*c+w*w == 1)
        # B=diag(1,0), Pi=(c,w)(c,w)^t. The other unit vector is (-w,c).
        D11, D12, D22 = w**4, -c*w**3, c*c*w*w
        verify('compression', D11+D22 == w*w and D11*D22 == D12**2)
        frob2 = (1-c*c-D11)**2+2*(c*w+D12)**2+(w*w+D22)**2
        verify('small operator error', frob2 <= 12*t*t)
        verify('untruncated trace failure', h*(w*w)**N >= 1 << (8*Y*Y))
        for a, b in product(range(1, 7), range(1, 5)):
            data = [(Fr(1), h), (Fr(a, 8), 1 << b), (Fr(7+b, 8), 7)]
            z1, z2, z3 = (sum(m*q**k for q, m in data) for k in (1, 2, 3))
            verify('R3 platform cancellation',
                   (z3-h)-2*(z2-h)+(z1-h) == sum(m*q*(q-1)**2 for q, m in data))


D, R, B = 256, 4, 8   # delta=B/D=1/32, C=D^(-1) diag(0,c)
L = D*R


def coefficients(n, m):
    # Remove the constant phase R^(iuN); u=m/n. Multiplying by
    # n! (RD)^n D^n leaves a Gaussian-integer polynomial in D*t.
    # Return coefficients in (L-D*t)^j and ordinary powers (D*t)^j,
    # with the common factor (D*t)^n omitted in both lists.
    fact = factorial(n)
    falling = one
    shifted = []
    for j in range(n+1):
        shifted.append(scale((-1)**j*(fact//factorial(j))*L**(n-j), falling))
        falling = mul(falling, (-j, m))
    standard = [add(*(scale((-1)**i*comb(j, i)*L**(j-i), shifted[j])
                      for j in range(i, n+1))) for i in range(n+1)]
    weighted = sum((abs(x)+abs(y))*B**(n+i) for i, (x, y) in enumerate(standard))
    verify('R8 weighted coefficients', weighted <= fact*L**n*B**n*32**n)
    return shifted, standard, weighted


def direct(z, n, shifted):
    inner = zero
    for coeff in reversed(shifted):
        inner = add(mul(inner, sub((L, 0), z)), coeff)
    return mul(inner, powers(z, n)[n])


def finite_rank():
    # A = [[lambda+s-c, lambda-c], [c-s,c]], with eigenvalues lambda,s.
    # This family contains nonnormal matrices, Jordan collisions, zero
    # roots, values on the cutoff and values just below the cutoff.
    for n in (8, 16):
        polys = [coefficients(n, m) for m in (1, 2)]
        for big, s, c in product(
                ((8, 0), (0, 8), (12, 12), (80, 40), (256, 0), (-192, 48)),
                (zero, (4, 0), (6, 1), (0, -7), (7, 3), (8, 0), (0, 8)),
                (zero, one, (-1, 0), (0, 1))):
            A = sub(add(big, s), c), sub(big, c), sub(c, s), c
            verify('R6 input bounds', sum(map(square, A)) <= (R*D//2)**2 and
                   square(c)*64 <= B**2 and square(big) >= B**2)
            verify('R6 characteristic polynomial',
                   add(A[0], A[3]) == add(big, s) and
                   sub(mul(A[0], A[3]), mul(A[1], A[2])) == mul(big, s))
            large_s = square(s) >= B**2
            cp, bp, sp = (powers(z, 2*n) for z in (c, big, s))
            # g[k] are coefficients after cancellation of large factors
            # in det(I-zA)/det(I-zC). g'/g is checked independently.
            g = [one]
            remaining = zero if large_s else s
            for k in range(1, 2*n+1):
                g.append(sub(cp[k], mul(remaining, cp[k-1])))
            T, err = [zero], [zero]
            power = (one, zero, zero, one)
            for k in range(1, 2*n+1):
                power = matmul(power, A)
                T.append(sub(add(power[0], power[3]), cp[k]))
                kept = add(bp[k], sp[k] if large_s else zero)
                err.append(sub(T[-1], kept))
                series = add(*(mul(err[j], g[k-j]) for j in range(1, k+1)))
                verify('R6 logarithmic derivative', series == scale(-k, g[k]))
                verify('R6 trace remainder', square(err[k]) <= 4*B**(2*k))
            for shifted, standard, weighted in polys:
                diff = add(*(mul(a, T[n+j]) for j, a in enumerate(standard)))
                large = direct(big, n, shifted)
                if large_s:
                    large = add(large, direct(s, n, shifted))
                rest = sub(diff, large)
                verify('R10 ordinary vs shifted evaluation', rest ==
                       add(*(mul(a, err[n+j]) for j, a in enumerate(standard))))
                verify('R10 polynomial trace remainder', square(rest) <= 4*weighted**2)
    # Check the rate arithmetic separately, delta=2^-32, exp(C0)=8,
    # exp(C1)=32. A bound log(1+4R/delta)<37 is used for R=4.
    for Y in range(1, 101):
        n = 8*Y
        delta = Fr(1, 2**32)
        q = 2*(32/delta)**(n//4)*8**Y
        verify('R10 exponents',
               2*q*37*(2*n)*32**n*delta**n <= Fr(1, 4**Y))
        verify('R5 exponents', (2*delta)**(3*n//4)*8**Y <= Fr(1, 4**Y))


def shifted_jensen():
    # Units delta/16. The upper cutoff is 4, the test diagonal is >=8.
    # A finite convex combination models a unit vector in an eigenbasis.
    for n in (8, 16, 24):
        for small, med, high in product(range(4), (4, 8, 12), (16, 32, 64)):
            eig = (small, med, high)
            for i in range(9):
                for j in range(9-i):
                    weights = (i, j, 8-i-j)
                    d = sum(t*w for t, w in zip(eig, weights))
                    if d < 8*8:
                        continue
                    cut = sum(t**n*w for t, w in zip(eig, weights) if t >= 4)
                    verify('R12 truncated Jensen',
                           (2**n-1)*d**n <= 2**n*8**(n-1)*cut)
    for a, b, c, u in product(range(-3, 4), range(-4, 5), range(-2, 3), range(1, 8)):
        # Model L(w)=a+b*w+c*w^2. Frequencies u/16, v=1/32.
        v = Fr(1, 32)
        f = Fr(u, 16)
        r = mul((1, f), (a-c*v*v, b*v))[0]
        at_shift = a-b*f*v+c*f*f*v*v
        verify('R11 real shift', r-at_shift == -c*(1+f*f)*v*v)


def inversion_and_reflection():
    for Y, j, u in product((4, 16, 64, 256, 1024), range(-7, 8), range(1, 13)):
        # Roots at +/-2^-Y with a multiplicity difference j.
        denom = 64
        x1, x2 = (denom, u), (denom, 2*u)
        m1, m2 = j*(1 << Y), (1 << (2*Y+6))+abs(j)  # moments scaled by 2^(2Y)
        f, g = (add(scale(2*denom*m1, x), scale(m2, mul(x, x))) for x in (x1, x2))
        det = mul(mul(x1, x2), sub(x2, x1))
        verify('R13 inverse second', det != zero and
               sub(mul(g, x1), mul(f, x2)) == scale(m2, det))
        verify('R13 inverse first',
               sub(mul(f, mul(x2, x2)), mul(g, mul(x1, x1))) == scale(2*denom*m1, det))
    for j, k in product(range(41), range(1, 24)):
        p, q = Fr(k*k-j*j, k*k+j*j), Fr(2*j*k, k*k+j*j)
        verify('reflection arc', p*p+q*q == 1 and p*p-q*q+2*q >= 1)
        verify('reflection diameter', p*p >= 0)
    for A, gamma, i, j in product(range(1, 8), (Fr(1, 8), Fr(1, 16), Fr(1, 64)),
                                  range(-8, 9), range(-8, 9)):
        if i*i+j*j > 64:
            continue
        r = gamma/(8*(A+gamma))
        p, q = r*i/8, r*j/8
        barrier = p*p-q*q+2*abs(q)
        verify('reflection cost', -gamma+(A+gamma)*barrier <= -gamma/2)


def document():
    path = Path(__file__).resolve().with_name("Review.md")
    doc = path.read_text(encoding="utf-8")
    for link in re.findall(r"\]\(([^()]+\.md)\)", doc):
        verify('links', (path.parent/link).is_file())
    for k in range(1, 14):
        verify('labels', doc.count(r"\tag{R"+str(k)+"}") == 1)


if __name__ == "__main__":
    thermal()
    finite_rank()
    shifted_jensen()
    inversion_and_reflection()
    document()
    for key, value in counts.items():
        print(f"{key}  {value}")
    print("TOTAL", sum(counts.values()))
