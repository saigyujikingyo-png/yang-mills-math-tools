"""Finite transfer and tight-momentum mixture tests. No archives, network or file outputs."""

from math import cos, exp, log, pi, sqrt
import numpy as np
from scipy.special import kve, logsumexp


def nuclear(a):
    return np.linalg.svd(a, compute_uv=False).sum()


def finite_reflection():
    rng = np.random.default_rng(360788)
    worst_ratio = 0.0
    worst_identity = 0.0
    for j in range(100):
        size = 4 + j % 7
        period, u = 32, 3
        v = rng.uniform(0.1, 1.0, size=(size, size))
        ev, basis = np.linalg.eigh((v+v.T)/(2*size))
        ev = (ev-ev[-1])*0.2
        def s(t):
            return (basis*np.exp(t*ev)) @ basis.T
        z = np.exp(period*ev).sum()
        w = rng.normal(size=(size, size))+1j*rng.normal(size=(size, size))
        if j % 2:
            w = w.conj().T @ w
        left = s(period/2-u)
        mid = s(period/4-u)
        remote = left @ w @ left/z
        antipode = np.linalg.norm(mid @ w @ mid)**2/z
        def pair(t):
            return np.trace(w.conj().T @ s(t-2*u) @ w @ s(period-t-2*u)).real/z
        assert abs(antipode-pair(period/2)) < 1e-11
        for t in range(2*u+1, period//2):
            assert antipode <= 0.5*(pair(t)+pair(period-t))+1e-11
        worst_ratio = max(worst_ratio, nuclear(remote)**2/antipode)
        # The right probe need not commute with the transfer.
        q, _ = np.linalg.qr(rng.normal(size=(size, size)))
        assert abs(np.trace(remote @ q)) <= nuclear(remote)+1e-12
        if j % 2:
            worst_identity = max(worst_identity, abs(nuclear(remote)-np.trace(remote)))
    assert worst_ratio <= 1+1e-12 and worst_identity < 1e-11
    print(f"100 transfers  largest trace-norm-squared ratio={worst_ratio:.10f}  "
          f"positive trace residual={worst_identity:.3g}")


def finite_obstruction():
    # U translates a 32-cycle. Take a real arm coupling conjugate momentum pairs.
    n = 32
    unit = np.roll(np.eye(n), 1, axis=0)
    def mode(k):
        return np.exp(2j*pi*k*np.arange(n)/n)/sqrt(n)
    arm = sqrt(2)*np.outer(mode(8), mode(7).conj()).real
    assert abs(np.linalg.norm(arm)-1) < 1e-13
    a = np.vdot(arm, unit @ arm)
    b = np.vdot(arm, arm @ unit)
    c = np.vdot(arm, unit @ arm @ unit.T)
    ratio = abs(a-b)/(1-c)
    assert abs(ratio-1/np.tan(pi/n)) < 3e-12 and ratio > 10
    assert (a-b)**2 <= 2*(1-c)+1e-14
    print(f"finite fixed arm  a={a:.10f}  b={b:.10f}  c={c:.10f}  "
          f"|a-b|/(1-c)={ratio:.9f}")


def log_response(mass, time):
    # 4D massive scalar at separation t with a unit perpendicular difference.
    # Remove the common 1/(2*pi^2). Use the scaled Bessel function at large t.
    delta = 1/(np.hypot(time, 1.0)+time)
    x = mass*time
    k = np.log(kve(1, x))
    ratio = np.log(kve(1, x+mass*delta))-k-mass*delta-np.log1p(delta/time)
    assert np.max(ratio) < 0
    return np.log(mass)-np.log(time)-x+k+np.log(-np.expm1(ratio))


def mixture(time, count, bottom=1.0):
    n = np.arange(1, count+1, dtype=float)
    mass = bottom+1/n
    logd = log_response(mass, time)
    logp = -log(2)*n+logd
    logp -= logsumexp(logp)
    p = np.exp(logp)
    # h^2=T, so a and b may be far below the range of floating-point numbers.
    step = time/(np.hypot(time, sqrt(time))+time)
    c = np.exp(log_response(mass, time+step)-logd)
    logb = logsumexp(logp-n*time/4)
    twisted = np.exp(logp-n*time/4-logb)
    ordinary, quotient = p @ c, twisted @ c
    cap = np.exp(-bottom*step)
    assert np.min(c) > 0 and np.max(c) <= cap+1e-10
    assert abs(p @ np.abs(c-cap)-(cap-ordinary)) < 4e-11
    # The moving source is not uniformly integrable in the phase prior.
    # Test the trimmed-law bound on a bounded momentum cut.
    q = (1-np.exp(-n/4))/2
    prior = np.exp(-log(2)*n)
    for top in (0.5, 1.0, 4.0, 150.0):
        assert p @ q <= top*(prior @ q)+np.maximum(p-top*prior, 0).sum()+1e-12
    fixed = np.exp(logsumexp(logp-n/4))
    small = p @ np.exp(-n/(4*time))
    return np.array([ordinary, quotient, logb/log(10), fixed, small])


def thermal_tower():
    print("mixed scalar  T   ordinary c    seam a/b     log10(b)      b(1)      b(1/sqrt(T))")
    for time in (32, 128, 512, 2048, 8192, 32768):
        row = mixture(time, 1000)
        row2 = mixture(time, 1600)
        assert np.max(abs(row-row2)) < 2e-10
        print(f"{time:6d}   {row[0]:.9f}   {row[1]:.9f}   {row[2]:11.3f}   "
              f"{row[3]:.4e}  {row[4]:.9f}")
    assert abs(row[0]-exp(-0.5)) < 0.004
    assert abs(row[1]-exp(-0.75)) < 0.0002
    assert row[3] < 1e-14 and row[4] > 0.997
    print(f"targets     {exp(-0.5):.9f}   {exp(-0.75):.9f}   bare seam(1)={1/(2*exp(.25)-1):.9f}")
    zero = mixture(32768, 1000, 0.0)
    assert np.max(abs(zero-mixture(32768, 1600, 0.0))) < 2e-10
    assert 0.996 < zero[0] <= 1 and abs(zero[1]-exp(-.25)) < .0002
    print(f"zero bottom  ordinary c={zero[0]:.9f}  a/b={zero[1]:.9f}  "
          f"wrong inferred gap={-2*log(zero[1]):.9f}")
    # Nearest-neighbor spectator, finite circle first.
    values = []
    for size in (512, 1024, 2048, 4096):
        length, n, h = 32.0, 4, 1.0
        a = length/size
        p = 2*pi*np.fft.fftfreq(size, d=a)
        w = np.exp(-(2*np.sin(a*p/2)/a)**2/n)
        values.append(w @ np.cos(h*p)/w.sum())
    assert abs(values[-1]-exp(-1)) < 0.00002
    print("spectator lattice   ", " ".join(f"{x:.9f}" for x in values), f"  target={exp(-1):.9f}")


if __name__ == "__main__":
    finite_reflection()
    finite_obstruction()
    thermal_tower()
