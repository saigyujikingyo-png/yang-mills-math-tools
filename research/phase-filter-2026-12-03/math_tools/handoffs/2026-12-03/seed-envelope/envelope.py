"""A logarithmic diagnostic for ordinary Wilson cubes. Formal replica powers are not iid samples."""
import json,sys
from fractions import Fraction as Q
from math import comb,exp,log,ceil,log2
from pathlib import Path
from decimal import Decimal
base=Path(__file__).resolve().parent
root=base.parents[3]
sys.path.insert(0,str(root))
from scalar.mixed_paired_fractional_scale import Interval as I, purity,cost

def degree(j):
    assert j>=0
    return 2*(j+1).bit_length()

def cuts(n0=256):
    lo=Q(1601,1681)
    hi=Q(4096**2+1,4097**2)
    assert lo**64<Q(1,20) and 1-hi**64<Q(1,20)
    assert Q(23,20)**4/4 < Q(1,2)
    rho=I(1)/39
    c=I(7)/2
    assert (3*cost(rho)).high<c.low
    assert ((c/n0).exp()/40).high<rho.low
    gain=I(40).ln()-c*(1+I(1)/n0)
    assert gain.low>Decimal('.175')
    assert (c+32*gain).low>I(4096).ln().high
    assert sum(Q(1,2**degree(j)) for j in range(1023))==Q(1023,2048)
    return dict(min_p=str(lo),max_p=str(hi),q_bad=float(lo**64),q_good=float(hi**64),
                c_actual=str((3*cost(rho)).high),gap_times_seed=str(gain.low),
                cold32=str((c+32*gain).low),max_log_weight=int(128*Q(11,2)))

def hq(q,r):
    # Uniform average of all CDFs with cut indices r,...,3r-1.
    return sum(comb(4*r,i)*q**i*(1-q)**(4*r-i)*min(2*r,3*r-i) for i in range(3*r))/(2*r)

def weight(q,r):
    return 128*q*sum(comb(4*r-1,i)*q**i*(1-q)**(4*r-1-i) for i in range(r,3*r))

def exact_tests():
    n=0
    for r in range(1,11):
        for j in range(21):
            q=Q(j,20)
            h=hq(q,r);w=weight(q,r)
            assert 0<=h<=1 and 0<=w<=128
            assert h+hq(1-q,r)==1
            if j<=1:assert 1-h<=Q(1,2**r) and w<=Q(128,2**r)
            if j>=19:assert h<=Q(1,2**r) and w<=Q(128,2**r)
            dh=0
            for i in range(3*r):
                v=comb(4*r,i)*Q(min(2*r,3*r-i),2*r)
                dh+=v*(i*q**i*(1-q)**(4*r-i)-(4*r-i)*q**(i+1)*(1-q)**(4*r-i-1))
            assert -64*dh==w
            n+=1
    return n

def thin(l,h,n,A=2,B=1):
    # Entropy band from odds 1/h to 1/l. l<h.
    r=I(1)/l
    rho=r*(I(4)/n).exp()
    s=I(A)/B
    def entropy(x):
        return s*(1+x).ln()-(1+x.power(s)).ln()
    c=3*(1+rho)*((1+rho.power(s))*(1+rho).ln()-rho.power(s)*rho.ln())/(rho*(1-rho.power(s-1)))
    assert (I(7)/4).low<=s.low and s.high<=Decimal('2.01')
    sig=-r.ln()-c*(1+I(1)/n)
    assert c.high<4 and rho.high<Decimal('.125') and sig.low>0
    width=entropy(r)-entropy(I(1)/h)
    # x_k >= c + (x_start-c(1+1/start)) k/start gives a bound on logarithmic span.
    span=((I(h).ln()-c)/sig+I(1)/n).ln()
    ratio=width/span
    pi_low=I('3.14159265358979323846')
    amp=ratio*3*pi_low*pi_low/11
    return dict(l=l,h=h,n=n,A=A,B=B,raw_plaquette_floor=str((amp/(6*s.power(4))).low),entropy_max=str(entropy(r).high),entropy_min=str(entropy(I(1)/h).low),x_gain=str(sig.low),span_upper=str(span.high),
        width=str(width.low),speed=str(ratio.low),derivative_floor=str((ratio*3*pi_low*pi_low/11).low))

def calibration():
    # Optimise the limiting single-site release, by bisection with the identity for its derivative.
    # x = log(1/r), q=r^2, R=2[xr/(1+r)-4xq/(1+q)-3log(1+r)].
    def R(x):
        r=(-x).exp();q=r*r
        return 2*(x*r/(1+r)-4*x*q/(1+q)-3*(1+r).ln())
    def d(x):
        r=(-x).exp();q=r*r
        return 2*(4*r/(1+r)-x*r/(1+r).power(2)-4*q/(1+q)+8*x*q/(1+q).power(2))
    x=I('4.43082','4.43084')
    assert d(I(x.low)).low>0 and d(I(x.high)).high<0
    y=R(I('4.43083'))
    assert y.low>Decimal('.02822487')
    return dict(x='4.43083',release_lower=str(y.low),
                derivative_floor=str((y*3*I('3.14159265358979323846').power(2)/11).low))
def data():
    return dict(cuts=cuts(),polynomial_checks=exact_tests(),
        bands=[thin(*p) for p in [(72,96,256),(82,86,4096),(83,85,65536),(84,85,10**7),('84','84.001',10**14),('116.6','116.601',10**14,25,14)]],
        narrow=calibration())
if __name__=='__main__':print(json.dumps(data(),indent=2))
