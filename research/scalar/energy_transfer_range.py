"""Beta-kernel resolution of the physical energy-density threshold at X=1/2."""
from fractions import Fraction as F
from math import exp, factorial, isqrt, log, log1p, pi, sqrt

from scipy.integrate import quad
from scipy.special import betaln


def exact_area(n):
    area = F(1)
    for j in range(n):
        area *= F(16*(2*j+1)**2*(2*j+2)**2,
                  (4*j+2)*(4*j+3)*(4*j+4)*(4*j+5))
    return area


def shell_density(x, mass):
    # h=1. A positive mass atom's common prefactor 1/s² is absorbed in normalization.
    if not 0 < x < 1:
        return 0.
    y = -log(x)
    return max(y*y-mass*mass, 0.)**2.5*(1-x)**2


def window(n, mass):
    """Integrate in the resolved variable, including the shell support endpoint."""
    if n < 1 or mass < 0:
        raise ValueError("n must be positive and mass nonnegative")
    width = 1/sqrt(8*n)
    lower = max(-15., -.5/width)
    upper = min(15., (exp(-mass)-.5)/width)
    if upper <= lower:
        return 0.
    def weighted(z):
        x = .5+width*z
        if not 0 < x < 1:
            return 0.
        return exp(2*n*log1p(-4*(width*z)**2))*shell_density(x,mass)
    return width*quad(weighted, lower, upper, epsabs=1e-24, epsrel=1e-9)[0]


def threshold_budget(grid=512):
    """Outward rational rectangles for the worst admissible solution norm squared."""
    scale = 2**80
    def up(x):
        return -((-x.numerator*scale)//x.denominator)
    def down(x):
        return (x.numerator*scale)//x.denominator
    def sqrt_bounds(x):
        k = isqrt((x.numerator*scale**2)//x.denominator)
        return F(k,scale), F(k+1,scale)
    log_lo = 2*sum(F(1, (2*i+1)*3**(2*i+1)) for i in range(12))
    log_hi = log_lo + F(9,4*25*3**25)
    step = F(1,grid)
    exp_hi = sum((-step)**i/factorial(i) for i in range(9))
    ratio_lo, ratio_hi = down(exp_hi-step**9/factorial(9)), up(exp_hi)
    def increasing_parts(t, el, eu):
        em, ep = F(el,scale), F(eu,scale)
        low_t, high_t = t+2*log_lo, t+2*log_hi
        low = low_t**2*sqrt_bounds(t*low_t)[0]*(1-ep/2)**2
        high = high_t**2*sqrt_bounds(t*high_t)[1]*(1-em/2)**2
        fl, fu = (t/(1-em),t/(1-ep)) if t else (F(1), F(1))
        return (low*t*t, high*t*t, low*fl**2, high*fu**2)
    el = eu = scale
    old = increasing_parts(F(0),el,eu)
    totals = [0,0,0,0]
    for i in range(1,40*grid+1):
        next_l = el*ratio_lo//scale
        next_u = (eu*ratio_hi+scale-1)//scale
        new = increasing_parts(F(i,grid),next_l,next_u)
        for offset in (0,2):
            totals[offset] += down(F(next_l,2*scale)*old[offset])
            totals[offset+1] += up(F(eu,2*scale)*new[offset+1])
        el, eu, old = next_l, next_u, new
    dl, du, nl, nu = [F(v,scale*grid) for v in totals]
    # For t>=40 both integrands are bounded by 2 exp(-t)t^5.
    tail = F(2*eu,scale)*sum(F(factorial(5)*40**j,factorial(j)) for j in range(6))
    return nl/(du+tail), (nu+tail)/dl


def main():
    from scalar.energy_gap_square import gamma_moment
    def polynomial_norm(coefficients):
        return sum(a*b*gamma_moment(i+j,True) for i,a in enumerate(coefficients)
                   for j,b in enumerate(coefficients))/gamma_moment(0,True)
    trial = [F(1),F(2),F(12,5),F(12,5)]
    residual = [F(0),*[2*a-b for a,b in zip(trial,trial[1:])],2*trial[-1]]
    assert min(residual) >= 0
    assert polynomial_norm(trial) < F(1066,1000)
    assert polynomial_norm(residual) < F(1546,100000)**2
    print("physical trial squared norm and relative residual upper bounds",
          float(polynomial_norm(trial)),sqrt(float(polynomial_norm(residual))))
    for n in (1, 2, 7, 30):
        area = exp(2*n*log(4)+betaln(2*n+1,2*n+1))
        assert abs(float(exact_area(n))-area) < 2e-14
    n = 4096
    # Unnormalized shell measures suffice to check all three endpoint regimes.
    for mass in (0., .4, log(2), .75):
        earlier, later = window(n,mass), window(4*n,mass)
        value_at_edge = shell_density(.5,mass)
        if value_at_edge:
            assert abs(later*sqrt(8*4*n/pi)/value_at_edge-1) < .004
        elif mass == log(2):
            assert 4**(-1.8) < later/earlier < 4**(-1.7)
        else:
            assert 0 <= later < earlier*1e-12
        print("mass, density at 1/2, square at n and 4n",mass,value_at_edge,earlier,later)
    low, high = threshold_budget()
    print("universal threshold-shell squared norm enclosure", float(low),float(high))
    assert F(105,100)<low<high<F(1066,1000)


if __name__ == "__main__":
    main()
