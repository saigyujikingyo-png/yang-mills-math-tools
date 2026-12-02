"""Deterministic checks of the one-octave Wilson pressure test."""

from fractions import Fraction as Q
from math import asinh, ceil, exp, factorial, log, log1p, sqrt

import numpy as np
from scipy.special import ive

try:
    from .mixed_paired_spatial_gluing import expanded_odds, purity
except ImportError:
    from mixed_paired_spatial_gluing import expanded_odds, purity


def invariant_budget():
    r = Q(1, 160)
    h = expanded_odds(r)[1]
    ratio = purity(h**2)/purity(r)
    # log(x) >= 2(x-1)/(x+1) for x >= 1.
    allowed = Q(167,25000)
    assert 2*(ratio-1)/(ratio+1) > allowed
    physical_rate = -log(float(h*h/r))
    print(f"trapping S={-log(float(purity(r))):.10f}; "
          f"certified debit={float(allowed):.8f}; mass*ell >= {physical_rate:.9f}")
    return allowed


def log_interval(x,terms=28):
    y = (x-1)/(x+1)
    assert 0 <= y < 1
    partial = 2*sum(y**(2*k+1)/(2*k+1) for k in range(terms))
    tail = 2*y**(2*terms+1)/((2*terms+1)*(1-y*y))
    return partial,partial+tail


def exp_interval(x,terms=28):
    terms_list = [x**j/factorial(j) for j in range(terms+1)]
    partial = sum(terms_list)
    ratio = x/(terms+1)
    assert ratio < 1
    return partial,partial+terms_list[-1]*ratio/(1-ratio)


def integer_drift():
    r = Q(1,84)
    a,b = log_interval(Q(2))
    c,d = log_interval(Q(21,16))
    log84 = (6*a+c,6*b+d)
    _,log1pr = log_interval(1+r)
    kup = (1+r)*((1+r*r)*log1pr+r*r*log84[1])/(r*(1-r))
    rate = log84[0]-3*kup
    debit = (2*r*(1-r)/((1+r)*(1+r*r)))*rate
    assert debit > Q(2822,100000) and rate > Q(1214,1000)
    print(f"integer refinement: certified energy release per log scale "
          f"{float(debit):.10f}, mass*ell >= {float(rate):.9f}")


def mean_cos(x):
    values = np.asarray(x,dtype=float)
    numerator = ive(2,values)
    denominator = ive(1,values)
    return np.divide(numerator,denominator,out=np.zeros_like(values),where=denominator>0)


def staple_loss(v, defect):
    rad = np.sqrt(np.clip(1-np.asarray(defect),0,1))
    return mean_cos(6*v)-rad*mean_cos(6*v*rad)


def interpolated_cosine(v, degree):
    count = 2*degree + 1
    angles = 2*np.pi*np.arange(count)/count
    data = staple_loss(v,(1+np.cos(angles))/2)
    coeff = np.fft.rfft(data).real/count
    coeff[1:] *= 2
    return coeff


def verify_staples():
    assert Q(513,512*511-1) < Q(1,500)
    m0 = 24
    weak_start = 8*m0**4*Q(4,5)**(4*m0)
    assert weak_start < Q(132,100000) and Q(25,24)**4*Q(4,5)**4 < 1
    print(f"4D marked plaquette, beta<=1/1024, m>=24: debit <= "
          f"{float(weak_start):.10f}")
    directions = np.array([[1,2,-1,3],[2,0,1,-1],[0,-1,3,2],[0,2,1,0],
                           [1,-1,0,4],[-2,1,2,-1]],dtype=float)
    directions /= np.linalg.norm(directions,axis=1)[:,None]
    r = np.linalg.norm(directions.sum(axis=0))
    defect = 1-r*r/36
    via_loops = sum(1-directions[i]@directions[j] for i in range(6)
                    for j in range(i))/18
    assert abs(defect-via_loops) < 2e-15
    # Direct integration under a Haar S^3 class coordinate, shifted to avoid overflow.
    theta = np.pi*np.arange(1,8192)/8192
    for v,degree in [(2.299188,30),(8,75),(25,120)]:
        w = np.sin(theta)**2 * np.exp(v*r*(np.cos(theta)-1))
        direct = (r/6)*np.dot(w,np.cos(theta))/sum(w)
        via_bessel = mean_cos(6*v)-staple_loss(v,defect)
        assert abs(direct-via_bessel) < 5e-14
        coeff = interpolated_cosine(v,degree)
        assert min(coeff) > -1e-14 and abs(sum(coeff)-mean_cos(6*v)) < 1e-13
        grid = np.linspace(0,1,2001)
        approx = np.polynomial.chebyshev.chebval(2*grid-1,coeff)
        observed = max(abs(approx-staple_loss(v,grid)))
        bound = 2*exp(-2*degree/sqrt(1+4.5*v*v))
        assert observed < bound+2e-13
        print(f"SU(2) staple v={v:g}, degree={degree}, test sup error "
              f"{observed:.3g}, analytic upper {bound:.3g}")
    for m in (16,64,256,1024):
        v = 1+log(m)/2
        window, eta = 0.5, 0.001
        degree = ceil(sqrt(1+4.5*v*v)/2 * (5*log(m)+log(384*window/eta)))
        assert 384*m**4*window*exp(-2*degree/sqrt(1+4.5*v*v)) <= eta/m
        print(f"illustrative upper v={v:.3f}, m={m:4d}, certified degree={degree}")


def exact_2d_T_and_derivative(area,v,jmax=16):
    """Normalized torus character trace and its one-plaquette log derivative."""
    orders = np.arange(1,jmax+2)
    bessel = ive(orders,v)
    ratios = bessel/bessel[0]
    weights = np.exp(area*np.log(ratios))
    next_order = ive(orders+1,v)/bessel
    dlog = (orders-1)/v + next_order-next_order[0]
    z = sum(weights)
    return log(z),float(np.dot(weights,dlog)/z)


def entropy_2d(m,v):
    area = 2*m*m
    a,_ = exact_2d_T_and_derivative(area,v)
    b,_ = exact_2d_T_and_derivative(2*area,v)
    return 2*a-b


def validate_2d(allowance):
    # case g*ell=3 and m>=4: x=3g²ell²/(8m²)<=27/128.
    # exp(-A asinh x)<1/800: e^z > sum_{k=0}^{25} z^k/k!.
    x_max = Q(27,128)
    exponent = Q(27,4)*(1-x_max*x_max/6)
    assert sum(exponent**j/factorial(j) for j in range(26)) > 800
    assert Q(2,799) < allowance
    print(f"2D SU(2), g*ell=3: every refinement cost < 2/799 = "
          f"{2/799:.8f}; initial entropy obeys the same bound")
    nodes,weights = np.polynomial.legendre.leggauss(36)
    for m in (4,8,16,32):
        hi = 4*m*m/9
        lo = hi/4
        area = 2*m*m
        ds = entropy_2d(m,hi)-entropy_2d(m,lo)
        vs = (hi+lo)/2+(hi-lo)*nodes/2
        responses = []
        for v in vs:
            _,p_small = exact_2d_T_and_derivative(area,v)
            _,p_large = exact_2d_T_and_derivative(2*area,v)
            responses.append(2*area*(p_small-p_large))
        integrated = (hi-lo)/2 * np.dot(weights,responses)
        assert abs(ds-integrated) < 3e-11
        print(f"  m={m:2d}, beta={hi:.6f}, entropy={entropy_2d(m,hi):.9f}, "
              f"one-plaquette pressure integral={integrated:.9f}")
    x = 3
    j = np.arange(1,30)
    q = np.exp(-x*x*j*(j+2)/4)
    continuum = 2*log1p(sum(q))-log1p(np.dot(q,q))
    print(f"  continuum entropy at g*ell=3: {continuum:.10f}, "
          f"purity {exp(-continuum):.10f}")
    # This intermediate g*ell passes direct purity but needs a larger per-step allowance.
    for x in (2.4,2.45):
        q = np.exp(-x*x*j*(j+2)/4)
        p = (1+np.dot(q,q))/(1+sum(q))**2
        print(f"  continuum purity at g*ell={x:.2f}: {p:.10f}")
    assert exp_interval(3*Q(12,5)**2/4)[1] < 80
    assert purity(Q(1,80)) < Q(97703,100000)
    assert exp_interval(3*Q(49,20)**2/4)[0] > 89
    assert (1-Q(1,89))**2 > Q(97704,100000)
    # Physical length g*ell=4. For m>=4, A*asinh(3/(2 beta_m)) > log(100000).
    exponent = Q(12)*(1-Q(3,8)**2/6)
    assert sum(exponent**j/factorial(j) for j in range(40)) > 100000
    q0 = Q(1,100000)
    j_cubed_sum = q0*(1+4*q0+q0*q0)/(1-q0)**4
    integer_cost = 16*Q(28,9)*Q(15,2)*j_cubed_sum
    assert integer_cost < Q(374,100000)
    print(f"  g*ell=4, m>=4: m times consecutive-step debit < "
          f"{float(integer_cost):.10f} (analytic)")
    for m in (8,16,32,64):
        v1,v2 = (m-1)**2/4,m*m/4
        debit = entropy_2d(m,v2)-entropy_2d(m,v1)
        assert m*debit < float(integer_cost)
        print(f"    m={m:2d}, direct m*debit={m*debit:.9f}")


if __name__ == "__main__":
    allowed = invariant_budget()
    integer_drift()
    verify_staples()
    validate_2d(allowed)
