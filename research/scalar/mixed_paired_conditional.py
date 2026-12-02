"""Exact noncentral signed-arm certificates on a periodic 2 by 1 Z2 Wilson slice."""
from fractions import Fraction as Q
from itertools import product
from math import isqrt

import numpy as np


def upper_sqrt(value):
    """An upper dyadic bound for a nonnegative rational square root."""
    assert value >= 0
    if not value:
        return Q(0)
    scale = 1 << 90
    root = isqrt(value.numerator * scale**2 // value.denominator)
    return Q(root + (root**2 * value.denominator < value.numerator * scale**2), scale)


def lower_sqrt(value):
    bound = upper_sqrt(value)
    return bound if bound**2 == value else bound - Q(1, 1 << 90)


def rounded(value, cells):
    return Q(round(value * cells), cells)


def hilbert(left, middle, right):
    return sum((left * (middle @ right)).flat)


def transfer(electric, magnetic):
    """Use the gauge invariants (horizontal winding, two vertical self loops)."""
    states = list(product((-1, 1), repeat=3))
    shifted = [states.index((a, d, c)) for a, c, d in states]
    feature = np.array([Q(c - d, 2) for _, c, d in states], dtype=object)
    # electric and magnetic denote exp(beta_t) and exp(beta_s).
    t = np.empty((8, 8), dtype=object)
    for i, (a, c, d) in enumerate(states):
        for j, (aa, cc, dd) in enumerate(states):
            horizontal = 1 + a * aa
            kin = (electric**horizontal + electric**(-horizontal)) / 2
            t[i, j] = magnetic**(c*d + cc*dd) * electric**(c*cc + d*dd) * kin
    assert np.array_equal(t, t.T) and np.array_equal(t, t[np.ix_(shifted, shifted)])
    return t, shifted, feature[:, None] * feature[None, :]


def check_links(electric, magnetic):
    t, _, _ = transfer(electric, magnetic)
    states = list(product((-1, 1), repeat=3))
    all_links = list(product((-1, 1), repeat=4))
    for a, b, u, v in all_links:
        i = states.index((a*b, u, v))
        for aa, bb, uu, vv in all_links:
            j = states.index((aa*bb, uu, vv))
            acc = Q(0)
            for g0, g1 in product((-1, 1), repeat=2):
                time_faces = (a*g1*aa*g0, b*g0*bb*g1, u*g0*uu*g0, v*g1*vv*g1)
                # Two oriented spatial faces on each slice give the magnetic half weights.
                acc += electric**sum(time_faces) * magnetic**(u*v+uu*vv)
            assert acc/4 == t[i, j]


def run(electric, magnetic, policy, half=5, lags=(1, 4, 12, 40, 100)):
    t, shift, feature = transfer(electric, magnetic)
    identity = np.array([[Q(int(i == j)) for j in range(8)] for i in range(8)], dtype=object)
    powers = [identity]
    for _ in range(2*half):
        powers.append(t @ powers[-1])
    pos = [(p + p[:, shift])/2 for p in powers]
    signs = [(p - p[:, shift])/2 for p in powers]
    sign_parts = [(p/2, p[:, shift]/2) for p in powers]
    w = hilbert(pos[half], identity, pos[half])
    assert w > 0
    f = pos[1].copy()
    gplus, gminus = sign_parts[1]
    faults = {key: Q(0) for key in (0, *lags)}
    calibrated_faults = faults.copy()
    rows = []
    for b in range(2, half+1):
        s, d = pos[b], signs[b]
        plus, minus = sign_parts[b]
        before = t @ f
        gp, gm = t @ gplus, t @ gminus
        trained = gp + gm
        mid = powers[2*(half-b)]
        complement = mid @ s
        mass = s * complement / w
        assert sum(mass.flat) == 1
        if policy == "zero":
            coeff = Q(0)
        else:
            # Moment registration uses ordinary arms and the visible gauge-invariant feature.
            numerator = sum((complement * feature * d).flat)
            denominator = sum((complement * feature**2 * trained).flat)
            coeff = max(Q(-1), min(Q(1), numerator/denominator))
            if policy == "grid32":
                coeff = rounded(coeff, 32)
            elif policy == "wrong":
                coeff = -coeff
            else:
                assert policy == "moment"
        h = coeff * feature
        a = (1 - h**2)/2
        gplus = a * gp + h * plus
        gminus = a * gm - h * minus
        g = gplus + gminus
        f = (before + d**2/before)/2
        assert np.all(np.abs(g) <= f)
        assert np.array_equal(f-g, a*(before-trained) + (d-h*before)**2/(2*before))
        r = (d - h*trained)/s
        actual_h = hilbert(before, mid, before)/w
        proxy_h = hilbert(trained, mid, trained)/w
        actual_cross = hilbert(f, mid, before)/w
        proxy_cross = hilbert(g, mid, trained)/w
        next_proxy_h = hilbert(g, mid, g)/w
        pi = 1 - actual_cross/actual_h
        assert 0 <= proxy_h <= actual_h and 0 <= pi <= Q(1, 2)
        mirror = 2*(hilbert(d**2/before, mid, before) - hilbert(d, mid, d))/(w*actual_h)
        assert pi == (1-hilbert(d, mid, d)/(w*actual_h))/2 - mirror/4
        assert mirror >= 0 and (b < half or mirror == 0)

        # On the ordinary bridge update all interiors conditional on its binary seam,
        # update the seam conditional on the physical fields, then update the interiors.
        # The resulting conditional kernel is P_sign P_fields P_sign and is positive.
        sign_mean = d/s
        sign_var = 1 - sign_mean**2
        first_sign = signs[1]/pos[1]
        field_var = (powers[b-1] @ (pos[1]*first_sign**2))/s - sign_mean**2
        lam = field_var/sign_var
        assert np.all(lam >= 0) and np.all(lam < 1)
        conditional_plus = 1 - h*gp/plus
        conditional_minus = -1 - h*gm/minus
        between = (plus*conditional_plus**2 + minus*conditional_minus**2)/s - r**2
        assert np.all(between >= 0)
        # The positive amplitude used for the second certificate is fixed a priori.
        trial_amplitude = Q(1, 2**(b-2))
        mean_z = trained/s
        between_z = (gp**2/plus + gm**2/minus)/s - mean_z**2
        assert np.all(between_z >= 0)
        true_defect = (f-g)/s
        point_bound = (((before-trained)/s + np.abs(mean_z-trial_amplitude))/2
                       + (sign_mean-h*trial_amplitude)**2/(2*trial_amplitude))
        assert np.all(true_defect <= point_bound)
        bounds = {}
        calibrated = {}
        hilbert_bounds = {}
        for key in faults:
            error_before = faults[key]
            err2 = sum((mass * (r**2 if key == 0 else r**2 + lam**key * between)).flat)
            error_after = error_before + upper_sqrt(err2)
            faults[key] = error_after
            error_cross = error_after + error_before
            lo = max(Q(0), 1 - (proxy_cross + error_cross)/proxy_h) if proxy_h else Q(0)
            hi = min(Q(1, 2), 1 - max(Q(0), proxy_cross-error_cross)/(proxy_h+2*error_before))
            assert 0 <= lo <= pi <= hi <= Q(1, 2)
            assert actual_h - proxy_h <= 2*error_before
            assert abs(actual_cross-proxy_cross) <= error_cross
            bounds[key] = (lo, hi, err2)
            past = lower_sqrt(proxy_h)
            future = upper_sqrt(next_proxy_h)
            norm_bound = max(Q(0), 1-(future+error_after)/past) if past else Q(0)
            angle_bound = (max(Q(0), 1-error_after/past
                              -(max(Q(0), proxy_cross)+future*error_before)/proxy_h)
                           if past else Q(0))
            hilbert_bounds[key] = max(norm_bound, angle_bound)
            assert hilbert_bounds[key] <= pi
            old = calibrated_faults[key]
            decay = Q(0) if key == 0 else lam**key
            amp = sum((mass*((mean_z-trial_amplitude)**2 + decay*between_z)).flat)
            sig = sum((mass*((sign_mean-h*trial_amplitude)**2 + decay*sign_var)).flat)
            new = min(old+upper_sqrt(err2), (old+upper_sqrt(amp)+sig/trial_amplitude)/2)
            calibrated_faults[key] = new
            lo = max(Q(0), 1 - (proxy_cross+old+new)/proxy_h) if proxy_h else Q(0)
            hi = min(Q(1, 2), 1-max(Q(0), proxy_cross-old-new)/(proxy_h+2*old))
            assert 0 <= lo <= pi <= hi <= Q(1, 2)
            calibrated[key] = (lo, hi)
        if policy == "moment":
            assert np.array_equal(g, f)
            assert bounds[0][0] == pi == bounds[0][1]
        rows.append(dict(b=b, h=coeff, pi=pi, mirror=mirror, proxy=proxy_h, true_h=actual_h,
                         lag_max=max(lam.flat), bounds=bounds, calibrated=calibrated,
                         hilbert_bounds=hilbert_bounds))
    return rows


def explicit_bridge(electric=Q(3), magnetic=Q(5, 4)):
    """Independently enumerate one ordinary bridge, without spectral reduction."""
    t, shift, feature = transfer(electric, magnetic)
    x, z = 1, 2
    ends = [(z, 1), (shift[z], -1)]
    states = [(y, eps) for y in range(8) for _, eps in ends]
    weights = [t[x, y] * t[y, next(v for v, s in ends if s == eps)]
               for y, eps in states]
    weights = np.array(weights, dtype=object)
    weights /= sum(weights)
    raw = np.array([Q(eps)-Q(3, 5)*feature[x, z] for _, eps in states], dtype=object)
    def conditional_matrix(which):
        keys = [a[which] for a in states]
        return np.array([[weights[j]/sum(w for k, w in zip(keys, weights) if k == key)
                          if key == key2 else Q(0) for j, key2 in enumerate(keys)]
                         for key in keys], dtype=object)
    pfield, plabel = conditional_matrix(0), conditional_matrix(1)
    kern = plabel @ pfield @ plabel
    direct = [sum(weights * raw * (np.linalg.matrix_power(kern, m) @ raw)) for m in (1, 2, 4)]
    sign = np.array([Q(eps) for _, eps in states], dtype=object)
    sign_mean = sum(weights * sign)
    eigen = (sum(weights * (pfield @ sign)**2)-sign_mean**2)/(1-sign_mean**2)
    rmean = sum(weights * raw)
    between = sum(weights * (plabel @ raw)**2)-rmean**2
    assert direct == [rmean**2+eigen**m*between for m in (1, 2, 4)]
    # At the fixed z with identical loops, the physical arm does not depend on its seam.
    invariant = next(i for i in range(8) if i == shift[i])
    assert all(t[y, invariant] == t[y, shift[invariant]] for y in range(8))
    fair_sign = np.array([Q(1), Q(-1)], dtype=object)
    swap = np.array([[Q(0), Q(1)], [Q(1), Q(0)]], dtype=object)
    assert sum(fair_sign*(swap@fair_sign))/2 == -1
    assert np.array_equal(swap@swap, np.eye(2))
    return eigen, direct


if __name__ == "__main__":
    eig, direct = explicit_bridge()
    print("explicit 16-history bridge", float(eig), [float(a) for a in direct])
    for et, ms in ((Q(2), Q(2)), (Q(3), Q(5, 4))):
        check_links(et, ms)
        print(f"exp(beta_t)={et}, exp(beta_s)={ms}, half circumference=5")
        for method in ("moment", "grid32", "zero", "wrong"):
            print(method, "b  policy   true-pi       mirror    H/W       independent [lo,hi]   lo at Gibbs 1,4,12,40,100   calibrated 1,4,12,40,inf   Hilbert 1,4,12,40,inf")
            for row in run(et, ms, method):
                values = row["bounds"]
                calibrated = row["calibrated"]
                print(row["b"], *(f"{float(row[k]):.8f}" for k in ("h", "pi", "mirror", "true_h")),
                      f"[{float(values[0][0]):.8f},{float(values[0][1]):.8f}]",
                      *(f"{float(values[k][0]):.8f}" for k in (1, 4, 12, 40, 100)),
                      *(f"{float(calibrated[k][0]):.8f}" for k in (1, 4, 12, 40, 0)),
                      *(f"{float(row['hilbert_bounds'][k]):.8f}" for k in (1, 4, 12, 40, 0)))
