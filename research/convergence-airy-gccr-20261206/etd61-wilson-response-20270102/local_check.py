"""Finite algebra regressions for LC.  Run python3 -I -B local_check.py."""
from collections import Counter
from itertools import product
from math import ceil, exp, factorial, log
import json
import numpy as np
from numpy.polynomial import Polynomial as Poly


def geometry():
    # Cyclic 1D centered blocks.  Tensor fourth power gives the full count.
    cases = 0
    for L, P, r in product((3, 5, 9, 27, 81), (200, 400, 800), (1, 3, 7)):
        M = 2 * r
        assert (10 * (2*M+3))**3 * L < (L * P)**3
        assert 2*((P-1)//10)+3 <= P//4
        for side in (P, 2*P):
            hits = Counter(((x+L//2)//L) % side for x in range(L*side))
            assert len(hits) == side and set(hits.values()) == {L}
            assert sum(count**4 for count in hits.values()) == side*L**4
        # Integer points newly exempt from the native reset on the double cube.
        start, end = (L*P+9)//10, (2*L*P-1)//10
        assert 10*(start-1) < L*P <= 10*start
        assert 10*end < 2*L*P <= 10*(end+1)
        assert start <= end and start**3 >= L*(2*M+1)**3
        cases += 1
    return cases


def weights():
    tests = 0
    for L, a, B in product((9, 27, 81), (1., 2., 5.), (1, 3, 8)):
        c, u, CJ, eta = 2., 2., 8., .01
        assert u*c/L <= a/2
        D = max(L, ceil(4/a*(4*log(L)+u*c+log(CJ+1)+log(2/eta))))
        K = (1+4*B/a)**B
        r = 35
        CLt = 1/(K*(1+r)**B)
        for d in range(D, D+120):
            assert (1+d)**B * exp(-a*d/4) <= K
            term = L**4 * exp(u*c + (u*c/L-a)*d)*(CJ+CLt*(1+r+d)**B)
            cap = L**4 * exp(u*c-a*D/4)*(CJ+1)
            assert term <= cap <= eta/2
            tests += 1
    return tests


def density_score():
    # E(u)=1-cos(u/t), u=t*v*(2+t*z), z~N(0,1+t*v).  E''(0) != 0.
    # Fixed-z covariance scores through degree 6 versus the exact CF.
    z, w = np.polynomial.hermite_e.hermegauss(32)
    w /= w.sum()
    err = 0.
    for t in (.01, .125, .5):
        v = Poly([0., 1.])
        # log likelihood ratio = -.5*log(1+t*v) + z^2*t*v/(2*(1+t*v))
        ld = [np.zeros_like(z)] + [
            .5*(-1)**(k+1)*t**k*(z*z-1/k) for k in range(1, 7)]
        h = [np.ones_like(z)]
        for k in range(1, 7):
            h.append(sum(j*ld[j]*h[k-j] for j in range(1, k+1))/k)
        exponent = -.5*(t*v)**2*(1+t*v)
        char = sum(exponent**j/factorial(j) for j in range(4))
        cosv = sum((-1)**j*(2*v)**(2*j)/factorial(2*j) for j in range(4))
        exact = 1-char*cosv
        assert exact(0) == 0 and exact.coef[2] > 0 and exact.coef[3] > 0
        for k in range(2, 7):
            integrand = sum((-1)**(j+1)*(2+t*z)**(2*j)*h[k-2*j]/factorial(2*j)
                            for j in range(1, k//2+1))
            err = max(err, abs(w@integrand-exact.coef[k])*factorial(k))
    assert err < 1e-10
    return float(err)


if __name__ == "__main__":
    print(json.dumps(dict(geometry_cases=geometry(), weight_checks=weights(),
                          max_derivative_error=density_score()), sort_keys=True))
