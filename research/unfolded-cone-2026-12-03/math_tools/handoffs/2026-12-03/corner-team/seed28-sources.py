"""Rational checks for seed28-sources.md. Uses the standard library, writes nothing."""
from fractions import Fraction as Q
from math import factorial as fact
import json


def minors(a, q, stop):
    """Signs for the compression of x^2-q in weight x^a exp(-x)."""
    b, c = q.denominator, q.numerator
    m, n, u, v = 0, 0, 1, 0
    for j in range(stop + 1):
        d, e = b*(2*j+a+1), b*b*j*(j+a)
        s = b*c*v - d*u - e*m
        t = u - d*v - e*n
        if j:
            yield j, u*t - v*s
        m, n, u, v = u, v, s, t


def first_bad(a, q):
    for k, d in minors(a, q, 2000):
        if d <= 0:
            assert d < 0
            return k
    raise AssertionError("insufficient search length")


def first_tensor(a, x):
    # Leading principal minors of the Laguerre Jacobi matrix minus x.
    c, b = x.numerator, x.denominator
    prev, cur = 0, 1
    for n in range(2000):
        prev, cur = cur, ((2*n+a+1)*b-c)*cur - b*b*n*(n+a)*prev
        if cur <= 0:
            assert cur < 0
            return n+1
    raise AssertionError("insufficient search length")


def pd(rows):
    """Sylvester's test by symmetric elimination."""
    while rows:
        p = rows[0][0]
        if p <= 0:
            return False
        rows = [[x - y*row[0]/p for x, y in zip(row[1:], rows[0][1:])]
                for row in rows[1:]]
    return True


def verify_minors():
    tests = 0
    for a in (0, 1, 3, 7):
        for q in (Q(0), Q(1,100), Q(3,2), Q(7), Q(11,8), Q(50)):
            signs = True
            for k, d in minors(a, q, 9):
                signs = signs and d > 0
                matrix = [[fact(a+i+j+2)-q*fact(a+i+j)
                           for i in range(k)] for j in range(k)]
                assert signs == pd(matrix)
                tests += 1
    return tests


def finite_bound(l):
    a = 2*l+1
    delta, tau, root = Q(1,8), Q(1,4096), Q(17,200)
    s, d = 1-delta, a+3
    assert 4*d*tau <= 1 and d*d*tau < 1 and 4*tau <= 1
    den = 1 - delta*root/s - tau*root**2/s
    upper = root**2 / (s*s*(1-d*d*tau)*den)
    assert 0 < upper < Q(1,100)
    k = first_bad(a, root**2)
    assert (k-1)*s*tau <= Q(1,8)
    rho = Q(a+1, a+2)
    # g_delta(.1) <= .01/(1-(delta*.1)^2/12)
    cut = Q(1,100) / (1-(delta/10)**2/12)
    lower_count = first_bad(a, cut*Q(25,16)/rho)-1
    jet_count = first_bad(a, cut/rho)-1
    return dict(ell=l, fixed_layout_fails_at_most=k, fixed_layout_upper=str(upper),
                band_pass_through=lower_count, jet_pass_through=jet_count, band_width=str((k-1)*s*tau),
                mass_only_first_failure=first_bad(a, Q(1,100)/rho),
                tensor_mass_first_failure=first_tensor(l, Q(1,20)))


def four_offset_checks():
    count = 0
    for l in (0, 1, 3):
        n = 2*l+2
        ratio = Q(n,n+1)
        for steps in ((0,1,2,3), (0,5,19,211,380)):
            for delta in (Q(1,8), Q(1,4)):
                ts = [j*Q(7,32768) for j in steps]
                def row(i, j):
                    t = 1 + ts[i]+ts[j]
                    A, B = t**(-n), (t*t+3)**(-n//2)
                    C = ((t+delta)**(-n)+(t-delta)**(-n)-2*A)/delta**2
                    C -= Q(2,3)*(A-B)
                    E2 = n*(n+1)*t**(-n-2)
                    upper = n*(n+1)*(t-delta)**(-n-2)
                    return C-ratio*E2, upper-C, A-B
                for which in range(3):
                    assert pd([[row(i,j)[which] for i in range(len(ts))]
                               for j in range(len(ts))])
                    count += 1
    return count


if __name__ == "__main__":
    results = [finite_bound(l) for l in (0,1,3)]
    keys = ("band_pass_through", "jet_pass_through", "fixed_layout_fails_at_most",
            "mass_only_first_failure", "tensor_mass_first_failure")
    assert [tuple(r[k] for k in keys) for r in results] == [
        (33,41,62,42,29), (88,111,148,112,73), (259,325,408,326,202)]
    print(json.dumps({"minor_checks":verify_minors(), "probes":results,
                      "four_offset_checks":four_offset_checks()},sort_keys=True))
