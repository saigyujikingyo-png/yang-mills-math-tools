"""Deterministic moment and center-flux checks. Uses no measured Wilson chains."""
from itertools import combinations_with_replacement
from math import floor, log, sqrt, tanh

import numpy as np
from scipy.optimize import brentq


def top_floor(total, squares):
    """Sharp least possible maximum, for sum <= total and square sum >= squares."""
    if squares == 0:
        return 0.0
    if total <= 0 or squares > total*total*(1+2e-14):
        raise ValueError("incompatible moment data")
    k = max(1, floor(total*total/squares))
    return (k*total + sqrt(max(0.0, k*((k+1)*squares-total*total))))/(k*(k+1))


def order_ceiling(total, squares, j):
    if j < 1 or total < 0 or not 0 <= squares <= total*total*(1+2e-14):
        raise ValueError("incompatible moments or order")
    if j == 1 or squares <= total*total/j:
        return sqrt(squares/j)
    # Rationalizing avoids subtracting nearly equal terms for a nearly pure sector.
    return (total*total-squares)/((j-1)*total + sqrt((j-1)*(j*squares-total*total)))


def interval_ceiling(total_hi, squares_lo, squares_hi, j):
    if squares_lo > squares_hi or squares_lo > total_hi**2:
        raise ValueError("incompatible bounds")
    if j == 1:
        return sqrt(min(squares_hi, total_hi**2))
    critical = min(max(total_hi**2/j, squares_lo), squares_hi)
    return order_ceiling(total_hi, critical, j)


def propagation(neutral_defect, target_defect, number):
    if min(neutral_defect, target_defect) <= 0:
        return 0.0
    return neutral_defect/(1+(sqrt(number-1)+sqrt(number*neutral_defect/target_defect))**2)


def small_positive_transfer():
    # At every internal coordinate the center Z2^3 acts freely on the second index.
    a = np.diag([60.0, 20., 10., 10.]) + 0.01*np.ones((4, 4))
    b = np.diag([58.0, .1, .1, .1])
    transfer = (np.kron(a, np.ones((8, 8))) +
                np.kron(b, 8*np.eye(8)-np.ones((8, 8)))) / 8
    assert np.min(transfer) > 0 and np.linalg.eigvalsh(transfer).min() > 0
    eig_a, eig_b = np.linalg.eigvalsh(a), np.linalg.eigvalsh(b)
    expected = np.sort(np.r_[eig_a, np.tile(eig_b, 7)])
    assert np.allclose(np.linalg.eigvalsh(transfer), expected)
    tr_a, sq_a = np.trace(a), np.sum(a*a)
    p = sq_a/tr_a**2
    c, d = np.trace(b)/tr_a, np.sum(b*b)/sq_a
    alpha = max(top_floor(1/sqrt(p), 1), top_floor(c/sqrt(p), d))
    neutral = min(1, sqrt(1/alpha**2-1))
    charged_second = order_ceiling(c/sqrt(p), d, 2)/alpha
    charged_first = min(1., sqrt(d)/alpha)
    actual = eig_a[-2]/eig_a[-1]
    assert p < 0.5 and actual < neutral < 0.5
    assert eig_b[-2]/eig_a[-1] < charged_second < 0.01
    print("32 states: p_Q, C_e(n), C_e(2n), p_e, alpha_lower")
    print(*(f"{x:.10f}" for x in (p, c, d, p*d/c**2, alpha)))
    print("true neutral, certified neutral, certified charged first and second")
    print(*(f"{x:.10f}" for x in (actual, neutral, charged_first, charged_second)))


def unseen_neutral_ratio(p, ratio, additional):
    """A positive stochastic kernel with one distinguished visible neutral bit."""
    def purity(z):
        return (1+ratio**2+additional*z*z)/(1+ratio+additional*z)**2
    z = brentq(lambda x: purity(x)-p, 0, ratio, xtol=1e-16)
    size = 2+additional
    assert size % 2 == 0
    visible = np.r_[np.ones(size//2), -np.ones(size//2)]
    constant = np.ones((size, size))/size
    two_parts = constant + np.outer(visible, visible)/size
    a = (1-ratio)*constant + (ratio-z)*two_parts + z*np.eye(size)
    assert np.min(a) > 0 and np.max(abs(a@visible-ratio*visible)) < 1e-12
    assert abs(np.sum(a*a)/np.trace(a)**2-p) < 2e-13
    return z


def extrema_tests():
    checked = 0
    for spectrum in combinations_with_replacement(range(1, 8), 6):
        w = np.array(spectrum, dtype=float)[::-1]
        s, q = w.sum(), np.dot(w, w)
        assert top_floor(s, q) <= w[0] + 1e-12
        for j, v in enumerate(w, 1):
            upper = order_ceiling(s, q, j)
            assert v <= upper + 1e-12
            assert upper <= interval_ceiling(s+1, q-1, q+1, j) + 1e-12
        checked += 1
    for j in (2, 3, 5, 7):
        for p in (1/j, (1+1/j)/2, .95):
            y = order_ceiling(1, p, j)
            assert abs((1-(j-1)*y)**2+(j-1)*y*y-p) < 3e-15
    print("exactly enumerated sorted test spectra", checked)


def coset_count_check():
    axes = (1-1e-10, .82, .62)
    neutral_other = .25
    delta = 1-axes[0]
    flip_upper = (sqrt(delta)+sqrt(2*delta/(1-neutral_other)))**2/2
    rows = []
    for e in range(8):
        top = float(np.prod([axes[i] for i in range(3) if e & (1 << i)]))
        rows.append(np.array([top, top*neutral_other]))
    threshold = .82
    errors = [2*threshold**(-2*l)*(sqrt(flip_upper)+neutral_other**l)**2
              for l in range(1, 35)]
    error = min(errors)
    for e, spectrum in enumerate(rows):
        n = np.count_nonzero(spectrum >= threshold)
        assert np.count_nonzero(rows[e ^ 1] >= threshold-error) >= n
    assert error < 1e-6
    print("coset threshold, count-comparison error", threshold, f"{error:.10g}")


if __name__ == "__main__":
    extrema_tests()
    small_positive_transfer()
    coset_count_check()
    for r in (0.2, 0.8, 0.999, 0.999999):
        v = unseen_neutral_ratio(0.375, r, 8)
        print("same p_Q=3/8, neutral gap, repeated tail", f"{-log(r):.9g}", f"{v:.9g}")
    for beta in (1.1, 2.299188, 3.5):
        r = tanh(beta)
        d = 1-r
        for m in (2, 3):
            target = 1-r**m
            lower = propagation(1, target, m)
            assert 0 < lower <= d
            print("one-site Z2 Wilson beta, number of axes, defect, bound",
                  beta, m, f"{d:.8f}", f"{lower:.8f}")
