"""Checks of the Gaussian shift information and parity in the log-log window."""

import argparse
import json
from math import ceil, exp, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.special import kve


def gaussian_pair():
    r, phase = .67, .83
    rotation = np.array([[np.cos(phase), -np.sin(phase)], [np.sin(phase), np.cos(phase)]])
    identity = np.eye(2)
    base = np.block([[identity, r*identity], [r*identity, identity]])
    other = np.block([[identity, r*rotation], [r*rotation.T, identity]])
    direct = (np.trace(np.linalg.solve(other,base))-4
              +np.linalg.slogdet(other)[1]-np.linalg.slogdet(base)[1])/2
    pair = 2*r*r/(1-r*r)*(1-np.cos(phase))
    np.testing.assert_allclose(direct, pair, rtol=2e-14)
    return dict(cosine_sine_pair_kl=direct, algebra_error=abs(direct-pair))


def dirichlet_check(d):
    k = max(1, d//7)
    line = 2*k+1
    pos = np.arange(d)
    dist = np.minimum(pos,d-pos)
    one = np.cos((2*pi/d)*np.arange(-k,k+1)[:,None]*pos).mean(axis=0)
    delta = 1-one[:,None]*one[None,:]
    radius = np.maximum(dist[:,None],dist[None,:])
    claimed = np.minimum((line*radius/d)**2,1)/3
    assert np.min(delta-claimed)>-1e-14
    return dict(order=d, band_width=line,
                smallest_nonzero_ratio=float(np.min(delta[radius>0]/claimed[radius>0])))


def spectral_check():
    # A genuine positive signed sector: its entrywise modulus is indefinite.
    angles = np.arange(4)*pi/4
    plus = np.ones((4,4))/4
    signed = .95*np.cos(angles[:,None]-angles[None,:])/4
    full = np.block([[plus+signed, plus-signed],[plus-signed,plus+signed]])/2
    assert full.min()>0 and np.linalg.eigvalsh(full)[0]>-1e-14
    np.testing.assert_allclose(full.sum(axis=0), 1)
    modulus = abs(signed)
    eig = np.linalg.eigvalsh(modulus)
    avg = np.sum(modulus)/4
    assert -.5<eig[0]<0 and avg>.5
    for j in (3,5,7,9):
        tr = np.trace(np.linalg.matrix_power(modulus,j))
        np.testing.assert_allclose(tr,np.sum(eig**j), atol=2e-14)
        assert tr >= avg**j-.5**(j-2)*np.sum(modulus**2)-2e-14
    # The generic -1/2 bound is sharp for a symmetric subkernel of a PSD kernel.
    cross = np.array([[0.,.5],[.5,0.]])
    assert np.linalg.eigvalsh(cross)[0]==-.5 and np.trace(cross@cross@cross)==0
    return dict(absolute_signed_spectrum=eig.tolist(), mean=avg,
                general_sharp_negative=-.5, general_odd_cube_trace=0.)


def thermodynamic_integrals(mass, step, width):
    # Infinite-volume integrals after removing exp(-2 m t). The Fourier
    # transform of exp(-v * omega) at x is m^2 v K2(m R)/(2 pi^2 R^2).
    heat, kl = 0., 0.
    for n in range(1,33):
        v = 2*n*width
        r = sqrt(v*v+step*step)
        common = exp(-2*(n-1)*width*mass)*mass**2/(2*pi**2)
        local = common*kve(2,mass*v)/v
        shifted = common*v/r**2*kve(2,mass*r)*exp(-mass*step**2/(r+v))
        heat += local/n
        kl += local-shifted
    c = (mass/(4*pi))**1.5
    return dict(t=width, scaled_heat=heat*width**1.5,
                scaled_kl=kl*width**2.5,
                heat_over_limit=heat*width**1.5/c,
                kl_over_limit=kl*width**2.5/(c*mass*step**2/4))


def finite_fourier(period, width, mass=1., step=1.):
    # Compare two independent methods. The tail uses a tangent to the energy
    # on the first missing max-norm shell, then an elementary geometric sum.
    k = ceil(16*period/(2*pi*sqrt(width)))
    axis = (2*pi/period)*np.arange(-k,k+1)
    sq = axis**2
    omega = np.sqrt(mass*mass+sq[:,None,None]+sq[None,:,None]+sq[None,None,:])
    q = np.exp(-2*width*omega)
    heat = np.sum(-np.log1p(-q))
    kl = np.sum(q/(1-q)*2*np.sin(step*axis[:,None,None]/2)**2)
    scale = width**1.5*exp(2*mass*width)/period**3
    first, mode_spacing = k+1, 2*pi/period
    e = sqrt(mass**2+(mode_spacing*first)**2)
    tangent = mode_spacing**2*first/e
    ratio = exp(-2*width*tangent)
    inv = 1/(1-ratio)
    shell = ((24*first**2+2)*inv+48*first*ratio*inv**2
             +24*ratio*(1+ratio)*inv**3)
    heat_tail = shell*exp(-2*width*e)/(1-exp(-2*width*mass))*scale
    continuum = thermodynamic_integrals(mass,step,width)
    assert abs(heat*scale-continuum["scaled_heat"])<5e-8
    assert abs(kl*width*scale-continuum["scaled_kl"])<5e-8
    return dict(period=period,t=width, radius=k, scaled_heat=heat*scale,
                scaled_kl=kl*scale*width, heat_tail_upper=heat_tail,
                kl_tail_upper=2*width*heat_tail)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = dict(real_kl=gaussian_pair(), dirichlet=[dirichlet_check(d) for d in (16,25,96,101)],
                  parity=spectral_check(), finite=[finite_fourier(32,3), finite_fourier(64,8)],
                  integrals=[thermodynamic_integrals(1,1,t) for t in (4,16,64,256)])
    raw = json.dumps(result, indent=2, allow_nan=False)+"\n"
    if args.output:
        args.output.write_text(raw)
    else:
        print(raw,end="")


if __name__=="__main__":
    main()
