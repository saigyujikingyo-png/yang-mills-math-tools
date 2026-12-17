"""Finite checks for the two low-frequency cutoffs, imported with run_path in check.py."""
from math import pi
import numpy as np


def check_low(near):
    # Period two, continuous odd extension sampled at midpoints.  Compute
    # convolution both by a direct integral sum and the Fourier multipliers.
    length = 1024
    points = (-1+2*np.arange(length)/length)
    u = points+1/length
    half = slice(length//2, length)
    du = 2/length
    modes = np.arange(1, 160)
    waves = np.sin(np.outer(modes*pi, u))
    primitives = -np.cos(np.outer(modes*pi, u))/(modes*pi)[:, None]
    rng = np.random.default_rng(173085)
    for K in (4, 9, 32, 65):
        x = np.sin(K*pi*points/2)
        y = np.sin(pi*points/2)
        kernel = np.divide(x, y, out=np.full_like(x, K), where=(y != 0))**4
        kernel /= kernel.sum()
        assert np.sum(kernel*abs(points)) <= 2/K
        coeff = np.cos(np.outer(modes*pi, points)) @ kernel
        near("ZR92 support", coeff[modes > 2*K-2], 0.)
        near("ZR92 even", np.sin(np.outer(modes*pi, points)) @ kernel, 0.)
        c = rng.normal(size=(5, modes.size))
        A, G = c@waves, c@primitives
        weights = np.fft.fft(np.fft.ifftshift(kernel))
        conv = np.fft.ifft(np.fft.fft(G, axis=1)*weights, axis=1).real
        near("ZR93 primitive", conv, (c*coeff)@primitives)
        near("ZR93 zero mean", (G-conv)[:, half].mean(axis=1), np.zeros(5))
        amp = np.max(np.linalg.norm(A, axis=0))
        assert np.max(np.linalg.norm(G-conv, axis=0)) < 2*amp/K
        eps, m = .25, (8*K)**2
        omega = np.array([0., .0004, .002, .03, .05])
        d = pi*modes/m**.5
        phat = -d*(c*coeff)/(omega[:, None]+d**2)
        jhat = np.sqrt(omega[:, None])*(c*coeff)/(omega[:, None]+d**2)
        pslow = phat@np.cos(np.outer(modes*pi, u))
        jslow = jhat@waves
        fast = m**.5*(G-conv)
        dp = c*(1-coeff)@waves - (phat*d)@waves
        near("ZR94 exact constraint", dp+np.sqrt(omega[:, None])*jslow, A)
        assert np.max(np.linalg.norm(pslow, axis=0)) <= np.linalg.norm(np.sum(abs(phat), axis=1))
        assert np.max(np.linalg.norm(jslow, axis=0)) <= np.linalg.norm(np.sum(abs(jhat), axis=1))
        assert np.max(np.linalg.norm(fast, axis=0)) < 4*amp/eps
        near("ZR94 normalization", np.sum(pslow[:, half]**2)*du, .5*np.sum(phat**2))
    # Nonuniform source clock.  At fixed u the pulled-back edge current
    # is u'(t) F(u(t)).  A narrow high-current spike tests the square.
    t = np.linspace(0., 1., 32769)
    raw = np.stack([np.sin(4*pi*t), 22*np.exp(-((t-.6)/.003)**2), .1*np.ones_like(t)])
    rate = 1+np.linalg.norm(raw, axis=0)
    accum = np.r_[0., np.cumsum((rate[:-1]+rate[1:])/2/(t.size-1))]
    total = accum[-1]
    clock = accum/total
    prescribed = total*raw/rate
    near("ZR85 pullback", (rate/total)*prescribed, raw)
    assert np.max(np.linalg.norm(prescribed, axis=0)) < total
    edge = np.stack([np.cos(12*pi*clock), np.sin(12*pi*clock)])
    old = edge*(rate/total)
    integrate = lambda x: np.sum((x[:-1]+x[1:])/2)/(x.size-1)
    near("ZR91 square", integrate(np.sum(old**2, axis=0)), integrate(rate**2)/total**2)
    assert integrate(rate**2)/total**2 > 1.3
    print("ZR85–95  4 periodic kernels, 159 temporal modes, 32,769-point nonuniform clock")
