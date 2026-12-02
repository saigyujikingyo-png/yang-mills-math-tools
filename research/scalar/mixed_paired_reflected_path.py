"""Two opposite replica seams, their Hilbert-space angle, and the transverse Gaussian check."""

import json
from collections import Counter
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.special import roots_legendre

if __package__:
    from .mixed_paired_fractional_scale import Interval
    from .mixed_paired_internal_kernel import spectrum
else:
    from mixed_paired_fractional_scale import Interval
    from mixed_paired_internal_kernel import spectrum


def finite_transfer_check():
    single = np.array([[2.4, .71, .39], [.71, 1.85, .58], [.39, .58, 1.62]])
    m = 6
    double = np.kron(single, single)
    swapped = np.arange(9).reshape(3, 3).T.ravel()
    crossed = double[:, swapped]
    slope = np.log(crossed / double)
    arm = np.linalg.matrix_power(double, (m // 2 - 1) // 2)

    def vector(s):
        seam = double * np.exp(s * slope)
        return arm @ seam @ arm, arm @ (seam * slope) @ arm

    def response(s, t):
        v, dv = vector(s)
        w, dw = vector(t)
        z = np.vdot(v, w)
        return np.vdot(dv, dw)/z - np.vdot(dv, w)*np.vdot(v, dw)/z**2

    vm, _ = vector(0)
    v1, _ = vector(1)
    p = np.trace(np.linalg.matrix_power(single, 2*m)) / np.trace(np.linalg.matrix_power(single, m))**2
    assert abs(np.vdot(vm, v1)/np.vdot(vm, vm) - p) < 1e-14
    nodes, weights = roots_legendre(24)
    nodes, weights = (1+nodes)/2, weights/2
    square = sum(a*b*response(s,t) for s,a in zip(nodes,weights) for t,b in zip(nodes,weights))
    length = sum(a*np.sqrt(response(s,s)) for s,a in zip(nodes,weights))
    assert abs(square + 2*np.log(p)) < 2e-14 and length > np.arccos(p)
    half_cost = sum(a/2*np.sqrt(response(s/2,s/2)+max(0,response(s/2,1-s/2)))
                    for s,a in zip(nodes,weights))
    assert 1-half_cost**2 <= p+1e-13
    midpoint, slope_whole = (vm+v1)/2, v1-vm
    center_norm = np.vdot(midpoint,midpoint)
    whole_mid = np.vdot(slope_whole,slope_whole)/center_norm-(np.vdot(slope_whole,midpoint)/center_norm)**2
    assert abs(whole_mid-4*(1-p)/(1+p)) < 2e-14
    for s in (0., .2, .5, .71, 1.):
        w, dw = vector(s)
        prob = w**2 / np.vdot(w,w)
        score = dw / w
        variance = np.sum(prob*(score-np.sum(prob*score))**2)
        assert abs(variance-response(s,s)) < 2e-14
        mirror, dmirror = vector(1-s)
        unit = w / np.linalg.norm(w)
        tangent = (dw-unit*np.vdot(unit,dw))/np.linalg.norm(w)
        odd_tangent = (tangent-tangent[:,swapped])/2
        overlap = np.vdot(w,mirror)/np.vdot(w,w)
        mean_difference = np.vdot(dw,mirror)/np.vdot(w,mirror)-np.vdot(dw,w)/np.vdot(w,w)
        formula = (response(s,s)+overlap*(response(s,1-s)-mean_difference**2))/2
        assert abs(formula-np.vdot(odd_tangent,odd_tangent)) < 3e-14
    return dict(p=float(p), square=float(square), angle=float(np.arccos(p)), length=float(length),
                odd_p_lower=float(1-half_cost**2),whole_layer_midpoint=float(whole_mid))


def strong_coupling(m):
    beta = Fraction(3, 100)
    r = 18*beta
    k = m//2
    bound = 288*beta**2*(2*m)**3 * r**(k-1) * (k/(1-r)+r/(1-r)**2)
    lower = 1 - bound/2
    assert 0 < bound < 1 and lower > Fraction(95, 100)
    return dict(m=m, uniform_Gamma_upper=float(bound), rational_p_lower=float(lower))


def coefficients(energy, m):
    distance = m//2 - 1
    r = np.exp(-distance*energy)
    sinh = np.sinh(energy)
    ordinary = 2*sinh*r/(1-r*r)
    # Compute A-1 without subtracting two nearly equal numbers.
    diagonal_minus_one = 2*np.sinh(energy/2)**2 + sinh*(1+r*r)/(1-r*r)
    return ordinary, diagonal_minus_one


def gamma(s, coupling, diagonal_minus_one, multiplicities):
    def cross(offset):
        x = diagonal_minus_one + offset
        return coupling/((x-coupling)*(x+coupling))
    return float(2*np.dot(multiplicities, cross(2*s)**2 + cross(2*(1-s))**2))


def direct_gaussian_check():
    for m in (6, 8, 12):
        for energy in (.32, 1.11, 2.27):
            j, diag = coefficients(energy, m)
            for s in (0., .15, .5, .89, 1.):
                precision = 2*np.cosh(energy)*np.eye(m)
                for i in range(m):
                    weight = 1-2*s if i in (m//2-1, m-1) else 1
                    precision[i,(i+1)%m] -= weight
                    precision[(i+1)%m,i] -= weight
                g = np.linalg.inv(precision)
                a,b,c,d = m-1,0,m//2-1,m//2
                by_wick = 4*(g[a,c]*g[b,d]+g[a,d]*g[b,c])
                reduced = gamma(s, np.array([j]), np.array([diag]), np.ones(1))
                assert abs(reduced-by_wick) < 1e-11*max(1,by_wick)


def gaussian_lattice(m, x):
    # Equal momenta related by cubic symmetries are combined only for the quadrature.
    e, counts = np.unique(spectrum(m, x), return_counts=True)
    multiplicity = 6*counts
    j, diag = coefficients(e, m)
    response = lambda s: gamma(s, j, diag, multiplicity)
    def anti(s):
        gap = (diag+2*s)*(diag+2*(1-s))-j*j
        return float(4*np.dot(multiplicity, (j/gap)**2))
    r = np.exp(-m*e)
    p = np.exp(np.dot(multiplicity, np.log1p(-r)-np.log1p(r)))
    length = 2*quad(lambda s: np.sqrt(response(s)), 0, .5, epsabs=5e-12)[0]
    squared = 2*quad(response, 0, .5, epsabs=5e-12)[0]
    odd = quad(lambda s: np.sqrt(response(s)+anti(s)), 0, .5, epsabs=5e-12)[0]
    assert np.arccos(p) <= length + 2e-12 and 1-odd**2 <= p+3e-12
    return dict(p=float(p), length=length, length_p_lower=float(np.cos(length) if length < np.pi/2 else 0),
                odd_cost=odd, odd_p_lower=float(max(0,1-odd**2)),
                integrated_Gamma=squared, midpoint=response(.5), endpoint=response(0),
                scaled_profile=[response(z/m)/m**2 for z in (0,.25,.5,1,2,3)])


def gaussian_continuum(x, radius):
    n2 = np.arange(-radius, radius+1, dtype=np.int64)**2
    shells, counts = np.unique(n2[:,None,None] + n2[None,:,None] + n2[None,None,:], return_counts=True)
    w = np.sqrt(np.pi**2*shells[1:] + x*x)
    count = 6*counts[1:]
    r = np.exp(-w/2)
    j = 2*w*r/(1-r*r)
    d = w*(1+r*r)/(1-r*r)
    def scaled(z):
        amplitude = j/(4*z*z+4*z*d+w*w)
        return 2*np.dot(count, amplitude**2)
    length = 2*quad(lambda z: np.sqrt(scaled(z)), 0, np.inf, epsabs=2e-12)[0]
    squared_slope = 2*quad(scaled, 0, np.inf, epsabs=2e-12)[0]
    p = np.exp(np.dot(count, np.log1p(-r*r)-np.log1p(r*r)))
    return dict(p=float(p), length=length, integrated_Gamma_over_m=squared_slope,
                length_p_lower=float(np.cos(length) if length < np.pi/2 else 0),
                odd_p_lower=float(max(0,1-length**2/4)),endpoint_over_m2=float(scaled(0)),
                scaled_profile=[float(scaled(z)) for z in (0,.25,.5,1,2,3)])


def fraction_enclosure(v):
    return Interval(v.numerator)/v.denominator


def pi_interval():
    def arctan_reciprocal(n, terms):
        partial = sum(Fraction((-1)**i, (2*i+1)*n**(2*i+1)) for i in range(terms))
        next_sum = partial + Fraction((-1)**terms, (2*terms+1)*n**(2*terms+1))
        return Interval(fraction_enclosure(min(partial,next_sum)).low,
                        fraction_enclosure(max(partial,next_sum)).high)
    return 16*arctan_reciprocal(5,32)-4*arctan_reciprocal(239,10)


def gaussian_certificate():
    pi = pi_interval()
    radius, a = 12, 10
    points = range(-radius, radius+1)
    counts = Counter(i*i+j*j+k*k for i in points for j in points for k in points)
    total = Interval(0)
    for n2, count in counts.items():
        if n2 == 0:
            continue
        w = (pi*pi*n2 + 64).sqrt()
        r = (-w).exp()
        j2 = 4*w*w*r / ((1-r)*(1-r))
        total += count*j2/a * (1/w + a/(w*w) + a*a/(w*w*w))
    start = radius+1
    tail = Fraction(260*start**3, 20**start)
    lower = 1 - total - fraction_enclosure(tail)
    assert lower.low > Interval('.94603944').high
    return dict(mass=8, weight_scale=a, radius=radius, finite_upper=str(total.high),
                analytic_tail=str(tail), continuum_odd_p_lower=str(lower.low))


def make_figure():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1,2,figsize=(9.6,3.75),layout='constrained')
    x = 8
    for m,color in zip((6,12,24,48),('#80948b','#507e82','#335996','#20224b')):
        e, counts = np.unique(spectrum(m,x),return_counts=True)
        j,diag = coefficients(e,m)
        for axis, scaled in zip(axes,(False,True)):
            z = np.linspace(0, 3 if scaled else .5, 130)
            y = [gamma(t/m if scaled else t,j,diag,6*counts)/(m*m if scaled else 1) for t in z]
            axis.plot(z,y,label=f'm = {m}',color=color,linewidth=1.8)
    axes[0].set(xlabel='Seam parameter s',ylabel='Reflected covariance Γ(s)',yscale='log')
    axes[1].set(xlabel='Rescaled endpoint coordinate z = ms',ylabel='Γ(z/m) / m²',yscale='log')
    axes[0].legend(frameon=False)
    for axis in axes:axis.grid(alpha=.17)
    fig.savefig(Path(__file__).with_name('mixed_paired_reflected_path.png'),dpi=175)
    plt.close(fig)


if __name__ == '__main__':
    direct_gaussian_check()
    tables = {'finite_transfer': finite_transfer_check(), 'four_dimensional_strong': [strong_coupling(m) for m in (72,80,96)],
              'gaussian_lattice': {}, 'gaussian_continuum': {}, 'gaussian_certificate':gaussian_certificate()}
    for x in (0,8,10):
        for m in (6,12,24,48):
            tables['gaussian_lattice'][f'm{m}_x{x}'] = gaussian_lattice(m,x)
        c = gaussian_continuum(x,24)
        independent = gaussian_continuum(x,18)
        assert max(abs(c[k]-independent[k]) for k in c if k != 'scaled_profile') < 3e-11
        tables['gaussian_continuum'][x] = c
        print('continuum', x, c)
    print('finite transfer and Wilson strong coupling',tables['finite_transfer'],tables['four_dimensional_strong'])
    Path(__file__).with_suffix('.json').write_text(json.dumps(tables,indent=2)+'\n')
    make_figure()
