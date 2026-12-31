"""Exact exponent checks for Local.md and finite multiplicity counts."""
from collections import Counter
from fractions import Fraction as F
from typing import NamedTuple


class Power(NamedTuple):
    beta: F
    logs: F
    slack: F

    def __add__(self, x):
        return Power(*(a+b for a, b in zip(self, x)))

    def __sub__(self, x):
        return Power(*(a-b for a, b in zip(self, x)))

    def __rmul__(self, x):
        return Power(*(x*a for a in self))

    def __truediv__(self, x):
        return F(1, x) * self


beta = Power(F(1), F(0), F(0))
H = Power(F(0), F(1), F(0))
U = Power(F(0), F(0), F(1))
zero = 0 * H
eps = -1 * beta / 2
r = beta/4 - 3*H/4 - U
s = beta/4 - 7*H/4 - 2*U
D = r
n = beta/16 + 7*H/16 + U
a = 5*beta/32 - 21*H/32 - U
e = eps + H/2 + U/4
e1 = eps + 3*H/2 + U
d = eps + r + 3*H/2 + U/2
d0 = e + r
B = 2*r + H
vB2 = 4*r + 2*H
vJ = 4*r + H
alpha = (B-beta)/2 + H/2 + U/4
q = a - n
t = -2*a + 3*q/2
mu = max(-2*n, eps+2*a, eps+3*n/2, eps+q+n)


def logarithms():
    z = [H+d0-d, H+r+d0, d+r, 2*d-e1, e-e1, e1+2*r]
    assert z == [-1*U/4, -7*U/4, -3*U/2, -2*U, -1*H-3*U/4, -1*U]
    h = [B+2*r-beta, r+alpha, vJ+2*e1-H, vB2+H+U-beta,
         2*d+B+vJ-beta-H, vB2+4*d+4*r-beta-H]
    assert h == [-2*H-4*U, -1*H/2-7*U/4, -2*U, -3*U,
                 -2*H-7*U, -2*H-10*U]
    extra = [e1+2*s+H, s+d, D+s+e, H+s-r, H+s-D, e1+d+3*r]
    assert extra == [-1*H-3*U, -1*H-5*U/2, -2*H-11*U/4, -1*U,
                     -1*U, -5*U/2]
    assert 4*r-2*s-2*beta < zero and 2*e+beta == H+U/2
    v6 = [2*t-a-eps, -1*s-4*n-eps, q+a-s]
    assert v6 == [-1*U, -2*U, -1*U]
    print('V2 and V5 margins', len(z)+len(h)+len(extra))
    print('V6 exponents', *(str(x.slack) for x in v6))


def projected():
    terms = {
        'E7': [eps+a-t, eps+2*a-t, eps-t],
        'E9,E14': [a-3*n, -2*n],
        'E19': [mu, n-beta/7],
        'E20': [t, eps+2*a, 2*eps+4*a, eps+2*a-3*n, a-s],
        'E21': [a+t, eps+3*a, 2*eps+5*a, eps+a, eps+3*a-3*n,
                q+mu, eps+q+a, eps+q+2*a],
        'E22': [-3*n],
        'E23': [eps+3*a, a-3*n, a-s, eps+a],
        'E24': [t+a, t+eps+3*a, t-a, t+a-3*n, q-a, 3*q-s-4*a-eps],
        'E25': [a-5*n, a+eps],
    }
    for tag, seq in terms.items():
        assert all(x.beta < 0 for x in seq), (tag, seq)
    print('strict beta margins', sum(map(len, terms.values())),
          'slowest beta exponent', max(x.beta for seq in terms.values() for x in seq))


def intervals():
    tested=0
    for period in range(1,34):
        for x in range(-period, period):
            for t in range(1,4*period+2):
                c = Counter(y%period for y in range(x,x+t))
                assert max(c.values()) == (t+period-1)//period
                tested+=1
    print('interval multiplicities',tested)


if __name__ == '__main__':
    logarithms()
    projected()
    intervals()
