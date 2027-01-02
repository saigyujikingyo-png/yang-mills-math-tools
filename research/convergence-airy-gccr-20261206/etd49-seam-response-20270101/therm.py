"""TH1-4. Deterministic diagnostics. Stdlib, no Wilson sampling."""
from fractions import Fraction as Q
from math import exp, log, sqrt, isfinite, fsum, tanh, pi


def check(ok):
    if not ok:
        raise ArithmeticError("TH assertion failed")


def lower_probability(u, prob, r, err, fit=0.0):
    """TH4+TH2. Floating outputs B, delta, upper D, upper log Z."""
    check(all(isfinite(x) and x >= 0 for x in (u, prob, r, err, fit)))
    check(0 < prob <= 1 and r > 0)
    B = (sqrt(u)+r)**2
    delta = prob-((sqrt(err)+sqrt(fit))/r)**2
    if delta <= 0:
        return B, 0., float("inf"), float("inf")
    s = log(2/delta)
    neglog = s + B/4 + sqrt(B*s/2)
    return B, delta, 4*neglog, 2*neglog


def budget(m, beta, eps, right, eta):
    """TH3/4. m=three times spatial site count. Floating bounds only."""
    check(all(isfinite(x) and x >= 0 for x in (m, beta, eps, right, eta)))
    check(0 < eps <= 1 and right >= max(24*beta, 1) and m > 0 and eta > 0)
    c0 = (26/3)**2 * 41**6 * 32*193
    small = m*min(c0*eps**4/4, 4*eps)
    big = m*((12+48*beta)**2/right + 32*exp(-right/8))
    return small, big, 4*eta*m*(2+4*log(right))


def mean_bounds(rows, tail):
    """TH5. t, lo_minus, hi_minus, lo_plus, hi_plus. Rational inputs.
    Supply simultaneous bounds at all nodes, with proven combined tail upper.
    """
    rows = list(rows)
    check(all(type(row) in (tuple,list) and len(row)==5 for row in rows))
    check(all(type(z) in (Q,int,str) for row in rows for z in row))
    check(type(tail) in (Q,int,str))
    rows = [tuple(map(Q,row)) for row in rows]
    lower, upper = Q(0), Q(tail)
    check(len(rows)>=2 and upper>=0)
    minus = plus = Q(0)
    for t,l,h,a,b in reversed(rows):
        plus = max(plus,a)
        minus = max(minus,l,plus)
        check(t>=0 and 0<=l<=h and 0<=a<=b and plus<=b and minus<=h)
    for u,v in zip(rows,rows[1:]):
        dt = v[0]-u[0]
        check(dt>0 and u[2]>=v[1] and u[4]>=v[3])
        lower += dt*max(0,v[1]-u[4])
        upper += dt*(u[2]-v[3])
    return lower,upper


def info(a,b,d):
    z = a*a+2*b*b+d*d
    p = (a*a/z,b*b/z,b*b/z,d*d/z)
    x,y = p[0]+p[1],p[2]+p[3]
    return fsum(t*log(t/v) for t,v in zip(p,[x*x,x*y,x*y,y*y])),(x,y)


def test():
    check(mean_bounds([(0,1,1,1,1),(2,"0.8","0.8","0.4","0.4")],0)==(0,Q(6,5)))
    for bad in (["01111","11111"],[(0,1,1,1,1),(1,0,4,0,4),(2,2,3,0,3)]):
        try:
            mean_bounds(bad,0)
        except ArithmeticError:
            continue
        raise ArithmeticError("invalid grid accepted")
    # Symmetric positive transfer with unequal row norms. H uses the true marginal.
    for b in range(1,12):
        a,d = b+2, 2*b+1
        z = Q(a*a+2*b*b+d*d)
        tr3 = Q(a**3+d**3+3*b*b*(a+d))
        tr4 = Q((a*a+b*b)**2+(b*b+d*d)**2+2*b*b*(a+d)**2)
        lam = (a+d+sqrt((a-d)**2+4*b*b))/2
        r,s = sqrt(a*a+b*b),sqrt(b*b+d*d)
        H = (a*r*r+2*b*r*s+d*s*s)/float(z)**1.5
        check(float(tr4/z**2) <= float(tr3)/float(z)**1.5 <= H <= lam/sqrt(z)+1e-13)
        check(float(tr4/z**2)+1e-13 >= H**4)
        i1,p1 = info(a,b,d)
        i2,p2 = info(a*a+b*b,b*(a+d),b*b+d*d)
        kl = fsum(t*log(t/u) for t,u in zip(p2,p1))
        fee = -log(float(tr4/z**2))
        check(i2+2*kl<=fee+1.e-13 and fee<=2*i1+1.e-13)
    # Uniform binary +/-1 pair: conditional sign correlation rho.
    # E[J]/2=I. Integrate conditional variance reduction in the exact observation law.
    rho = 0.8
    mutual = .5*((1+rho)*log(1+rho)+(1-rho)*log(1-rho))
    # Since O_t has even law, average with drift +1 only.
    def average(t):
        total = []
        for j in range(-240,241):
            g = j/30
            h = tanh(t+sqrt(t)*g)
            var = rho*rho*(1-h*h)**2/(1-rho*rho*h*h)
            total.append(exp(-g*g/2)*var)
        return fsum(total)/sqrt(2*pi)/30
    n = 2000
    vals = [average(i/40) for i in range(n+1)]
    half_j = (vals[0]+vals[-1]+4*fsum(vals[1::2])+2*fsum(vals[2:-1:2]))/240
    check(abs(half_j-mutual)<1.e-6)
    h = (sqrt(1+rho)+sqrt(1-rho))/2
    check(-2*log(h) <= mutual)
    e = budget(3*8**3, 2.299188, 1.e-6, 1.e12, 1.e-9)
    cert = lower_probability(.1,.5,.25,fsum(e))
    check(0 < cert[1] < .5 and cert[2] == 2*cert[3])
    check(lower_probability(.1,.5,.25,1.)[1] == 0)
    print("TH PASS | 11 transfer and doubled-circle bounds, binary I vs mean J/2",
          format(mutual,'.8f'),format(half_j,'.8f'))
    print("TH tail+grid synthetic budget",*(format(z,'.7g') for z in e))


if __name__ == "__main__":
    test()
