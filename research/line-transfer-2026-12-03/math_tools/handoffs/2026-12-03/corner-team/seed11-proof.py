"""Direct reflection scores and spatial spectra.  Run with -B, stdout only."""

import argparse
import hashlib
import importlib.util
import math
from pathlib import Path

import numpy as np


def finite_rotations():
    rng = np.random.default_rng(535803)
    error = 0.0
    for q in (5, 12, 23, 47):
        angles = 2 * np.pi * np.arange(q) / q
        y = rng.normal(size=(q, 7)) + 1j * rng.normal(size=(q, 7))
        en = np.linspace(0.7, 1.1, 7)
        px = np.linspace(-0.37, 0.53, 7)
        derivative = (-en - px)[None, :] * np.exp(-1j * angles[:, None])
        coeff = np.array([(derivative**n * y).mean(axis=0) / (-en - px)**n
                          for n in range(q)])
        decoded = np.exp(1j * np.outer(angles, np.arange(q))) @ coeff
        error = max(error, np.max(abs(y - decoded)))
    assert error < 2e-13
    print(f"discrete angular reconstruction  {error:.3g}")


def spatial_moments():
    # Periodic two-spin transfer. The odd word is S_0-S_1.
    r, h, n = 0.79, 4, 144
    def corr(i):
        return (r**i + r**(n-i)) / (1 + r**n)
    j = np.arange(1, n // h)
    k = j * h
    a = (corr(k-1) + corr(k+1) - 2*corr(k)) / (2 * (1-corr(1)))
    check = (1-r) * (r**(k-1) + r**(n-k-1)) / (2*(1-r**(n-1)))
    assert np.max(abs(a - check)) < 2e-14 and a.min() > 0
    assert np.max(abs(a - a[::-1])) < 1e-14
    print(f"finite odd moments  first={a[0]:.9f}  error={np.max(abs(a-check)):.3g}")

    phi = (np.arange(32768)+0.5)*np.pi/32768
    t = r**h
    b = 1 - (1-r)*r**(h-1)*(np.cos(phi)-t)/(1-2*t*np.cos(phi)+t*t)
    assert b.min() >= 0 and b.max() <= 2 and np.min(np.diff(b)) >= 0
    assert abs(b.mean() - 1) < 1e-13
    prev = 0
    for z in (0.0005, 0.025, 0.15, 0.7, 2.0, 4.0):
        w = np.sqrt(np.pi/z)*sum(np.exp(-(phi+2*np.pi*i)**2/(4*z)) for i in range(-7, 8))
        assert abs(w.mean() - 1) < 8e-14
        flat = np.sqrt(w).mean()**2
        odd = np.sqrt(w*b).mean()**2
        upper = min(1, 2*np.sqrt(z/np.pi))
        assert 0 < odd <= flat + 2e-14 <= upper + 4e-14 and flat > prev
        print(f"z={z:7.4f}   affinity^2 odd={odd:.9f}  flat={flat:.9f}  upper={upper:.9f}")
        prev = flat

    for length in (2, 3, 8, 15, 32, 64):
        c = np.convolve(np.ones(length, dtype=int), np.ones(length, dtype=int))
        sq = int(c @ c)
        assert 3*sq == 2*length**3 + length
        assert sq - int(c[1:] @ c[:-1]) == length
        # The even correlations are nonnegative, hence the maximum is at zero.
        idx = np.arange(len(c))
        dif = np.abs(idx[:, None] - idx[None, :]) * h
        even = 2 * r**dif + r**(dif+1) + r**np.abs(dif-1)
        beta = c @ even @ c / sq
        costs = np.array([np.vdot(c * np.exp(1j*idx*t0), even @ (c * np.exp(1j*idx*t0))).real / sq
                          for t0 in np.linspace(0, np.pi, 35)])
        assert costs.min() > 0 and np.max(costs) <= beta + 1e-11
    print("triangular weights  first moment and even maximum verified")


def gaussian():
    # Disjoint unit boxes in a white-noise representation. No interaction data.
    m, trial_mass, h = 1.7, 0.85, 1.3
    ref_box = np.sqrt(2*m/np.pi)
    ref_shift = m*(2*np.sqrt(m*trial_mass)/(m+trial_mass))**3
    for t in (64, 1024, 16384, 262144):
        sig = (2*m/(np.pi*t))**0.25
        overlap = sig * np.sqrt(np.pi*t/(m*h)) * math.erf(0.5*h*np.sqrt(m/t))
        box = np.sqrt(t)/h * overlap**2
        a = 2*np.sqrt(m*trial_mass)/(m+trial_mass)
        ab = -np.expm1(-m*trial_mass*h*h/(t*(m+trial_mass)))
        cd = -np.expm1(-trial_mass*h*h/(2*t))
        shift = 4*t/(h*h) * a * ab**2/(2*cd)
        assert 0 < shift <= m and 0 < box <= ref_box
        print(f"T={t:6d}  scaled box={box:.9f}  scaled odd difference={shift:.9f}")
    assert abs(box/ref_box-1) < 4e-6
    assert abs(shift/ref_shift-1) < 5e-6
    print(f"predicted   scaled box={ref_box:.9f}  scaled odd difference={ref_shift:.9f}")


def original_short_circle():
    # Read original Wilson configurations with the archived plaquette conventions.
    root = Path(__file__).resolve().parent.parent
    spec = importlib.util.spec_from_file_location("cut_fields", root/"parabolic-slab"/"fields.py")
    fields = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(fields)
    digest = hashlib.sha256()
    chains, errors = [], []
    for i in range(8):
        rows = []
        for draw in (16, 48):
            buf = (fields.root/"mixed_paired_cover_probe_data"/f"chain{i}_draw{draw}.f32").read_bytes()
            digest.update(buf)
            x = np.frombuffer(buf, dtype="<f4").reshape(fields.SHAPE).astype(float)
            x /= np.linalg.norm(x, axis=-1, keepdims=True)
            g, o = fields.mag(x), fields.obs(x)
            a, b = (np.roll(o, i0, axis=fields.AXIS[0]) for i0 in (-1, 1))
            f = (a + b) / 2
            def shift(z, s=1):
                return np.roll(z, 4*s, axis=fields.AXIS[3])
            gs = (g-shift(g))/2
            pair = np.mean(gs*(f-shift(f)))/2
            check = np.mean((2*g-shift(g)-shift(g,-1))*f)/4
            norm = np.mean(gs*gs)
            h = np.mean(a*b)
            c = np.mean(a*(shift(b)+shift(b,-1)))/2
            target = np.mean((a-shift(a))*(b-shift(b)))/4
            errors.extend((abs(pair-check), abs((h-c)/2-target),
                           abs(norm-np.mean(g*(g-shift(g)))/2)))
            score = pair/16 - norm/1024  # fixed coefficient 1/32
            rows.append([h, c, pair, norm, score, target-score])
        chains.append(np.mean(rows, axis=0))
    assert digest.hexdigest() == "9186d8b9a221b50823d28de5e673fb8b5655d1f3951141043da0ca6897edaad4"
    assert max(errors) < 2e-14
    arr = np.array(chains)
    print(f"raw Wilson  {digest.hexdigest()}  identities={max(errors):.3g}")
    print("columns  H  C4  cross  trial norm^2  linear score  residual")
    print("mean   ", " ".join(f"{x:.10g}" for x in arr.mean(axis=0)))
    print("chain SE", " ".join(f"{x:.10g}" for x in arr.std(axis=0, ddof=1)/np.sqrt(8)))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--model-only", action="store_true", help="omit the original archive check")
    args = ap.parse_args()
    finite_rotations()
    spatial_moments()
    gaussian()
    if not args.model_only:
        original_short_circle()
