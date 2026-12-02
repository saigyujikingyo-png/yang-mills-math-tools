"""Positive physical-time block sums for the trace of a conserved stress tensor."""

import math

import numpy as np


def block_mass(invariant_mass_sq, momentum, step):
    """2[cosh(step*omega)-cosh(step*k)]/step^2 without threshold cancellation."""
    if step <= 0 or momentum < 0 or np.any(np.asarray(invariant_mass_sq) < 0):
        raise ValueError("Positive step and nonnegative mass squared and momentum required.")
    s = np.asarray(invariant_mass_sq,dtype=float)
    omega = np.sqrt(momentum**2+s)
    omega_minus_k = np.divide(s,omega+momentum,out=np.zeros_like(s),where=omega+momentum>0)
    return (4/step**2)*np.sinh(step*(omega+momentum)/2)*np.sinh(step*omega_minus_k/2)


def weighted_term(time_index, omega, kappa, step):
    """Block weight times exponential propagation, stable even at omega=kappa."""
    if time_index < 1 or kappa < 0 or step <= 0:
        raise ValueError("A positive step, nonnegative threshold and positive index are required.")
    n=time_index
    if kappa == 0:
        return step**2*n*np.exp(-n*step*np.asarray(omega))
    k=step*kappa
    return (step**2*np.exp(-n*step*(np.asarray(omega)-kappa)-k)*
            np.expm1(-2*n*k)/np.expm1(-2*k))


def wilson_free_energy(momentum, spacing, mass_sq=0.):
    """Energy of an axial pole of the free isotropic Wilson propagator."""
    if spacing<=0 or momentum<0 or spacing*momentum>math.pi or mass_sq<0:
        raise ValueError("Use positive spacing, axial Brillouin-zone momentum and nonnegative mass squared.")
    k_hat=2*math.sin(spacing*momentum/2)/spacing
    return 2*math.asinh(spacing*math.sqrt(k_hat*k_hat+mass_sq)/2)/spacing


def trace_example(t,k):
    """Exact positive-time kernels for rho_Theta(s)=s^2 ds, up to a common factor."""
    if t <= 0 or k < 0:
        raise ValueError("Use positive time and nonnegative momentum.")
    common=math.exp(-k*t)
    c=common*(8*k*k/t**3+24*k/t**4+24/t**5)
    g=common*(2*k/t**2+2/t**3)
    h=common/t
    return c,g,h


def trace_example_partial(t,k,step,delta,count):
    """Finite positive sum for the gapless example, allowing a positive mass-squared trial."""
    if count<1 or k*k+delta<0:
        raise ValueError("Invalid horizon or test threshold.")
    kappa=math.sqrt(k*k+delta)
    total=0.
    for j in range(1,count+1):
        u=t+j*step
        polynomial=8*k*k/u**3+24*k/u**4+24/u**5
        total+=weighted_term(j,k,kappa,step)*polynomial
    return math.exp(-k*t)*total


if __name__=="__main__":
    for t in (1,4,16,64):
        c,g,_=trace_example(t,1.)
        print(f"t={t}  Ward ratio={g/c:.8g}")
    for j in (4,16,64,256):
        values=[trace_example_partial(1.,1.,.5,d,j) for d in (0.,.25)]
        print(f"J={j}  light-cone sum={values[0]:.8g}  trial delta=1/4 sum={values[1]:.8g}")
