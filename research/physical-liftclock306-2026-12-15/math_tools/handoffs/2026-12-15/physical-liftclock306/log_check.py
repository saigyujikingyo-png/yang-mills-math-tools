"""Exact powers of beta and log(beta) for Log.md. No Wilson-law sampling."""
from fractions import Fraction as F
from typing import NamedTuple


class Power(NamedTuple):
    beta: F
    logs: F

    def __add__(self, x):
        return Power(self.beta + x.beta, self.logs + x.logs)

    def __sub__(self, x):
        return Power(self.beta - x.beta, self.logs - x.logs)

    def __rmul__(self, x):
        return Power(x * self.beta, x * self.logs)

    def __truediv__(self, x):
        return F(1, x) * self


beta = Power(F(1), F(0))
H = Power(F(0), F(1))
zero = 0 * H
eps = -1 * beta / 2
r = beta/4 - 3*H/2
s = beta/4 - 11*H/4
D = r
n = beta/16 + H
a = 5*beta/32 - 23*H/16
e = eps + 3*H/5
e1 = eps + 4*H/5
d = eps + r + 7*H/4
d0 = e + r
B = 2*r + H         # T2, independent of v
vB2 = 4*r + 2*H     # joint bound from T2
vJ = 4*r + H
alpha = (B-beta)/2 + 3*H/4
q = a - n
t = -2*a + 3*q/2
mu = max(-2*n, eps+2*a, eps+3*n/2, eps+q+n)


def logarithms():
    chart = [e1+2*r+H, H+d0-d, 2*H+r+d0, H+r+d, 2*d-e1,
             e-e1, B+2*r-beta, r+alpha, vJ+2*e1, vB2+3*H-beta,
             2*d+B+vJ-beta, vB2+4*d+4*r-beta]
    expected = [-F(6, 5), -F(3, 20), -F(2, 5), -F(1, 4), -F(3, 10),
                -F(1, 5), -5, -F(7, 4), -F(17, 5), -1, -F(13, 2), -9]
    extra = [e1+2*s+H, s+d, D+s+e, H+s-r, H+s-D, 4*r-beta, e1+d+3*r]
    extra_exponents = [-F(37, 10), -F(5, 2), -F(73, 20), -F(1, 4),
                       -F(1, 4), -6, -F(69, 20)]
    assert chart == [x*H for x in expected], chart
    assert extra == [x*H for x in extra_exponents], extra
    assert 4*r-2*s-2*beta < zero and 2*e+beta > H
    z8 = [2*t-a-eps, -1*s-4*n-eps, q+a-s+H]
    assert z8 == [-1*H/8, -5*H/4, -1*H/8]
    assert -1*s-4*(beta/16)-eps == 11*H/4
    print('chart and trace logarithmic margins', len(chart)+len(extra))
    print('Z8 exponents', *(str(x.logs) for x in z8))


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


if __name__ == '__main__':
    logarithms()
    projected()
