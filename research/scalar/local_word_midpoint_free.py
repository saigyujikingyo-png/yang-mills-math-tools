"""Free four-dimensional gradient field at the logarithmic distance used by the midpoint test."""
from fractions import Fraction as F
from math import exp, log, pi
from scipy.special import kve


def massless_window(d, h=1):
    values=[F(1,2*(d+i*h)**4) for i in range(3)]
    return float(values[0]-2*values[1]+values[2])/pi**2


def massive_window(d, mass, h=1.):
    def rescaled(t):
        return exp(-mass*(t-d))*mass**2*kve(2,mass*t)/(4*pi**2*t**2)
    return exp(-mass*d)*(rescaled(d)-2*rescaled(d+h)+rescaled(d+2*h))


def periodic_massless_error(period, h=1):
    # 4 pi^2 times the second time derivative of the gradient covariance
    # is at most 488 / |x|^6. The outer sup-norm shell has 64 n^3+16 n sites.
    return 488*64*80*1.5*h*h/(4*pi**2*period**6)


if __name__=="__main__":
    for d in (8,16,32,64,128):
        p=2**d
        assert d+2<=p/2
        zero,half=massless_window(d),massive_window(d,.5)
        print(f"d={d},  P=2^{d},  massless {zero:.9g}, finite-P error <= {periodic_massless_error(p):.5g}, "
              f"effective rates {log(zero/massless_window(2*d))/d:.7f}, "
              f"{log(half/massive_window(2*d,.5))/d:.7f}")
