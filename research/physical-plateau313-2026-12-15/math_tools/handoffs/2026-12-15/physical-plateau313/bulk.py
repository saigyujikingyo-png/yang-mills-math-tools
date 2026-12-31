"""Exact real rational checks for B3 through B7 in finite dimension."""
from fractions import Fraction as F
from random import Random

def sq(x):
    return x*x

def rot(t):
    return (1-t*t)/(1+t*t), 2*t/(1+t*t)

def verify_graph():
    count = 0
    for i in range(-48, 49):
        for j in range(1, 32):
            u = F(i, 97)
            v = u + F(j, 161)
            c, s = rot(u)
            d, t = rot(v)
            assert c*c+s*s == d*d+t*t == 1
            gap = sq(c*t-d*s)
            # Exact rank-one graph angle in a rotating positive two-state block.
            assert gap <= 4*sq(u-v)
            for eta in (F(0), F(1, 13), -F(1, 17)):
                y, x = rot(eta)
                r, w = x*d-y*t, x*t+y*d
                assert sq(c*r+s*w) <= 2*(sq(x)+gap)
                # Flatten the near-1 mode, subtract its projector. Compare s_i.
                for val in (F(2, 5), F(3, 2)):
                    q = sq(c*r+s*w)
                    z = sq(c*w-s*r)
                    assert q+z == 1
                    for N in (2, 6, 19):
                        assert (z*val)**N <= z*val**N
                        assert (z*val + q)**N <= z*val**N + q
            count += 1
    return count

def verify_secants():
    rng = Random(313)
    count = 0
    for H in range(1, 6):
        for R in range(H+2, 16):
            for _ in range(12):
                mass = [F(rng.randrange(1, 10), 10) for j in range(7)]
                slopes = [F(rng.randrange(-7, 8), 71) for j in mass]
                n = R + H
                # Integer powers of a rational base represent log-weight costs.
                base = F(2)
                price = [(rng.randrange(-5, 6), rng.randrange(1, 5))
                          for j in mass]
                def value(t, i):
                    p,q = price[i]
                    return mass[i]*base**(p*t-q*t*t)
                E = [value(0, i) for i in range(len(mass))]
                B = [value(-H, i) for i in range(len(mass))]
                D = [value(R, i) for i in range(len(mass))]
                # B6 denominator factor only, followed by Holder.
                loss = base**(4*n*H*R)
                for i, v in enumerate(E):
                    assert v**n <= B[i]**R * D[i]**H * loss
                assert sum(E)**n <= sum(B)**R * sum(D)**H * loss
                # Exact Jensen for compressions, allowing zero padding.
                z = sum(mass)+F(1, 7)
                L = [1+s for s in slopes]
                assert (sum(b*l for b,l in zip(mass,L))/z)**n <= sum(
                    b*l**n for b,l in zip(mass,L))/z
                count += 1
    return count

def verify_price():
    checks = 0
    for order in range(1, 75):
        T, H, R = (2**(2*order), 2*order, 2**order)
        ratio = F(R, R+H)
        assert ratio > 0 and ratio < 1
        assert ratio*T+(1-ratio)*(T+H+R)==T+H
        assert ratio*H**2+(1-ratio)*R**2 == H*R
        assert T**4*F(1, T**12)<=F(1,T**8)
        assert (1/ratio-1) * (5*order) == F(10*order**2, R)
        for m in range(1, 45):
            # Verify the scale of the Taylor remainder and the squared projection loss.
            assert (H*R+H*H)*R<=T*(H+5)
            k = F(m,73)
            assert sq(k*H/T + F(1,T**2))<=2*k*k*H**2/T**2+F(2,T**4)
            checks += 1
    return checks

if __name__ == '__main__':
    print('B3 rotating blocks', verify_graph(), 'B6 finite secants',
          verify_secants(), 'B7 prices', verify_price())
