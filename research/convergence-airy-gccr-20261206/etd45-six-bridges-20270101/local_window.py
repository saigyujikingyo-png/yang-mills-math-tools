"""ETD45 W1-W5. Fraction arithmetic. Synthetic cases, not Wilson data."""
from fractions import Fraction as F
from math import isqrt


def check(condition, name):
    if not condition:
        raise ArithmeticError(name)


def upper_sqrt(z, bits=128):
    """Round upward to multiples of 2**(-bits), including perfect squares."""
    check(isinstance(z, (int, F)) and z >= 0 and bits >= 0, "invalid upper bound")
    y = F(z) * 2**(2*bits)
    i = isqrt(y.numerator // y.denominator)
    return F(i + int(i*i < y), 2**bits)


def w5(n, g, c, h, delta, b, rho, d2, up2, qf2, p2):
    """Upper bound on projected norm. Last four arguments are certified
    upper bounds on squared norms. Caller certifies the common-law inputs,
    operator bounds, and polynomial uniform error. No optimizer needed.
    """
    check(all(isinstance(x, (int, F)) for x in (g,c,h,delta,b,rho)), "exact data")
    check(isinstance(n, int) and n >= 1 and 0 < delta < 1 and b >= 0 and rho >= 0,
          "invalid operator bounds")
    check(h > 0 and 0 <= c-h and c+h <= g, "invalid window")
    s = 1-delta
    L = F(b)/s
    ell = L*rho
    d, up, qf, p = map(upper_sqrt, (d2,up2,qf2,p2))
    return (d + h*up + ell*qf +
            (n*b*b*rho*rho/s + abs(c)*ell*(2*L+ell) + h*ell)*p +
            F(g)*(qf + abs(c)*L*p)/(n*s))


def cheb(m, t):
    x, y = F(1), F(t)
    for _ in range(m):
        x, y = y, 2*t*y-x
    return x


def test():
    check(upper_sqrt(0) == 0 and upper_sqrt(F(9,16)) == F(3,4), "sqrt endpoints")
    check(upper_sqrt(2)**2 >= 2, "outward rounding")
    check(cheb(4,3) == 577 and cheb(4,-5) == 4801, "degree and word amplification")
    count = 0
    # Orthogonal direct sum with a separate vacuum, in whose complement
    # T = (1-e/N) u u*, u=(4/5,3/5). E=0 tests degeneracy.
    for n in (16, 128, 1024):
        for e in (F(0), F(1,2), F(1), F(2)):
            t = 1-e/n
            A, B, D = (t*F(i,25) for i in (16,12,9))
            C = B/(1-D)
            S = n*(1-A-B*C)
            M = 1+C*C
            check(D <= F(1,2), "Q bound")
            for m in (1, 4, 8):
                for q, rho in ((D**m, F(1,2)**m),
                               (cheb(m,4*D-1)/cheb(m,3), 1/cheb(m,3))):
                    Cm = (1-q)*C
                    Mm = 1+Cm*Cm
                    Sm = n*(1-A-2*B*Cm+(1-D)*Cm**2)
                    check(Sm-S == n*(1-D)*(Cm-C)**2 <= 2*n*B**2*rho**2, "energy tail")
                    for x,y in ((0,1),(1,-1),(-3,4)):
                        atom = F((4*x+3*y)**2,25)
                        check((x+C*y)**2 <= M*(x*x+y*y), "lift")
                        for k in (1,2,4):
                            h = F(1,2*k)
                            total = 0
                            for j in range(k):
                                c = (2*j+1)*h
                                p = (x+Cm*y)/(Sm-c*Mm) if Sm != c*Mm else F(0)
                                d = x+Cm*y-(Sm-c*Mm)*p
                                est = w5(n,1,c,h,F(1,2),B,rho,d*d,Mm*p*p,y*y,p*p)
                                lower = atom if c-h <= e <= c+h else 0
                                check(lower <= est**2, "one closed window")
                                total += est**2
                                count += 1
                            check(total >= (atom if e <= 1 else 0), "cover")
    # Sharp W3 fixture and a W1 rare atom. The squared norm of a local
    # rare contribution can vanish while the unrestricted norm tends to 1.
    check(F(1,2)-upper_sqrt(F(1,16)) == F(1,4), "reverse bound")
    for n in (16,32,128):
        slow = 1-F(1,n*n)
        check(slow**n >= 1-F(1,n) and slow**n/n <= F(1,n), "rare atom")
    print(f"W1-W5 PASS | {count} synthetic closed windows | outward rational bounds")


if __name__ == "__main__":
    test()
