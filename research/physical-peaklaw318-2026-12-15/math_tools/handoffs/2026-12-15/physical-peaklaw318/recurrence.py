"""Checks of Real.md and Moments.md by exact finite polynomial arithmetic."""
from fractions import Fraction as F
from math import comb, factorial


def convolve(a, b):
    return [sum(a[j]*b[i-j] for j in range(i+1)) for i in range(len(a))]


def exponential(a):
    assert a[0] == 0
    b = [F(1)]
    for i in range(1, len(a)):
        b.append(sum(j*a[j]*b[i-j] for j in range(1, i+1))/i)
    return b


def triangular():
    count = 0
    degree = 12
    for n in (5, 7, 9, 11, 14, 21):
        for lam in (F(1, 7), F(2, 9), F(-1, 6)):
            for g in (F(0), F(-3, 2), F(-2, 3), F(-1, 10)):
                for h in (F(1, 3), F(0), F(1, 11)):
                    # alpha(b)/(1-b^2) = lam + g*b^2 + h*b^4 + ...
                    shifted = [F(0)]*(degree+1)
                    shifted[2], shifted[4] = g, h
                    shifted[6] = F(-2, 15)
                    alpha = convolve([F(1), F(0), F(-1)] + [F(0)]*(degree-2),
                                     [lam] + shifted[1:])
                    arg = [F(0)] + [n*sum(alpha[:j+1]) for j in range(1, degree+1)]
                    direct = exponential(arg)
                    # shifted^k * Y^k / k!, followed by Y=N(1+b)
                    powers = [[F(1)] + [F(0)]*degree]
                    for _ in range(degree//2):
                        powers.append(convolve(powers[-1], shifted))
                    for p in range(degree//2+1):
                        rhs = F(0)
                        for ell in range(p+1):
                            order = 2*(p-ell)
                            for k in range(ell+1):
                                poly = powers[k][2*ell]*F(n**k, factorial(k))
                                for j in range(min(k, order)+1):
                                    rhs += (poly*comb(k,j)*(lam*n)**(order-j)
                                            /factorial(order-j))
                        assert direct[2*p] == rhs
                        count += 1
                    f = exponential([n*a for a in shifted])
                    diffusion, k4 = -2*g, 24*h
                    assert -2*f[2] == n*diffusion
                    assert 24*f[4] == 3*n*n*diffusion**2 + n*k4
                    count += 2
    return count


def annihilation():
    count = 0
    for degree in range(6):
        for root in (F(1, 2), F(3, 5), F(8, 9), F(1, 101)):
            for h in range(1, 5):
                seq = [(3*j**degree - 2*(j+1)**degree)*root**j for j in range(80)]
                for _ in range(degree+1):
                    seq = [b-root**h*a for a,b in zip(seq,seq[h:])]
                assert not any(seq)
                count += len(seq)
    return count


def rectangle():
    count = 0
    for a in (2, 3, 7):
        for c in (1, 3, 10, 40):
            delta = F(1, 4*(a+c))
            for i in range(-50, 51):
                for real, imag in ((delta, delta*i/50), (delta*i/50, delta)):
                    # Normalize Re w and Im w by N. Use pi >= 3.
                    lhs = -a*real**2 + (a+c)*imag**2 - 3*abs(imag)
                    assert lhs <= -delta**2
                    count += 1
    return count


def partition():
    count = 0
    for degree in (2, 3, 4, 5, 6):
        for copies in range(degree, degree+6):
            for variance in (F(1, 11), F(4, 3)):
                for eta in (F(0), F(7, 13)):
                    # Variable is z^2; one small length, then sum copies.
                    arg = [F(0)] * (degree+1)
                    arg[1], arg[2] = variance/2, eta/24
                    short = exponential(arg)
                    total = [F(1)] + [F(0)]*degree
                    for _ in range(copies):
                        total = convolve(total, short)
                    assert total == exponential([copies*v for v in arg])
                    for j in range(1, degree+1):
                        share = F(1)
                        for h in range(j):
                            share *= 1-F(h, copies)
                        rhs = F(factorial(2*j), 2**j*factorial(j)) * (copies*variance)**j * share
                        assert rhs == factorial(2*j)*comb(copies,j)*(variance/2)**j
                        assert factorial(2*j)*total[j] >= rhs
                        count += 1
    return count


if __name__ == '__main__':
    for routine in (triangular, annihilation, rectangle, partition):
        print(routine.__name__, routine())
