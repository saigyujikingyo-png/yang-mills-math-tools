"""Certified reduced-resolvent and force estimates using the order-72 vectors."""
from fractions import Fraction as Q
from pathlib import Path
import sys

SRC = Path(__file__).resolve().parent.parent/'spatial-shape72'
sys.path.insert(0, str(SRC))
from radial import LIMITS, Z, data, coeffs, comb, shift, sqrt_up, inner, apply_h

RADIAL={
    "ground": (Q("3.9014424743"),Q("3.9014424773")),
    "tensor": (Q("5.9893126081"),Q("5.9893151525")),
}


def W(w):
    # |grad q|^2 with q = e2/2, multiplied by (7/2)^3.
    d = {}
    for (i,j,k,m),a in w.items():
        for key,b in [((i+1,j+1,k,m),a), ((i,j,k+1,m),3*a)]:
            d[key]=d.get(key,0)+b
    return d


def certify(name,w,t):
    j,N,mu,var,r = coeffs(w)
    sep = LIMITS[name]-mu
    assert sep>0
    a = sqrt_up(var)/sep
    b = sqrt_up(var)+mu*a
    x = (b+sqrt_up(b*b+4*(a*b+a*a/8)))/2
    low, high = RADIAL[name]
    assert low < r < high
    shift_m = max(high-r,r-low)
    shift_e = var/sep
    # vector u-w in ordinary and two weighted norms
    d = a+a*a
    r1 = x+a*a*sqrt_up(high)
    n = mu.denominator
    m = mu.numerator
    residual = comb((n,j),(-m*Z,w))
    rres = sqrt_up(Q(2*inner(residual,shift(residual)),7*N*(n*Z)**2))
    rh = mu*r1 + rres + shift_e*sqrt_up(high)
    r2 = (rh+sqrt_up(rh**2+Q(9,2)*r1*d))/2
    assert r2*r2 >= rh*r2 + Q(9,8)*r1*d
    # Bounds on the force observable.
    ww = W(w)
    fw = Q(8*inner(w,ww),7**3*N)
    fw2 = Q(64*inner(ww,ww),7**6*N)
    error1 = 2*d*sqrt_up(fw2-fw**2)
    cost = r1*rh+Q(9,2)*d*d
    forced = Q(8,3)*cost
    flo = fw-error1-fw*d*d
    fhi = fw+error1+forced
    # Resolve (h-e)^+ on the spin space.
    ht = apply_h(t,7,4)
    tt = Q(inner(t,t),N)
    st = shift(t)
    tn = sqrt_up(tt)
    wt = Q(inner(w,t),N)
    v = 2*Q(inner(w,st),7*N) - r*wt
    val = 2*v-Q(inner(t,ht),Z*N)+mu*tt
    err1 = d*(sqrt_up(Q(4*inner(st,st),49*N)-2*r*Q(2*inner(st,t),7*N)+r*r*tt))
    err2 = shift_m*tn
    den = 7*r.denominator*Z*n
    res = comb((2*r.denominator*Z*n,shift(w)),(-7*r.numerator*Z*n,w),
               (-7*r.denominator*n,ht),(7*r.denominator*Z*m,t))
    eps = sqrt_up(Q(inner(res,res),N*den**2))
    eps_true = eps+r2+r*d+shift_m+shift_e*tn
    qlo = val-2*(err1+err2)-shift_e*tt
    qhi = val+2*(err1+err2)+eps_true**2/sep
    print(name,'radius errors',*[format(float(z),'.9g') for z in (d,r1,rres,rh,r2)])
    print(name,'force, polarization',
          *[format(float(z),'.13g') for z in (fw,flo,fhi,val,qlo,qhi)])
    return flo,fhi,qlo,qhi


def main():
    lines = iter((SRC/'duals.txt').read_text().splitlines())
    tab = {}
    for name,spin,cut,w in data():
        assert next(lines)==name
        t = {key:int(next(lines)) for key in w}
        tab[name] = certify(name,w,t)
    assert next(lines,None) is None
    a,b,c,d = tab['ground']
    e,f,g,h = tab['tensor']
    D0 = Q("0.1505233062938386")
    D1 = Q("0.1505233062938387")
    assert Q("15.09835")<a<b<Q("15.09866")
    assert Q("30.03834")<e<f<Q("30.06269")
    assert Q("1.3123020")<c<d<Q("1.3123435")
    assert Q("2.9981893")<g<h<Q("3.0029118")
    assert Q("14.93968")<e-b<f-a<Q("14.96434")
    assert Q("1.6858458")<g-d<h-c<Q("1.6906098")
    assert Q("0.1527866")<4*D0*D0*(g-d)<4*D1*D1*(h-c)<Q("0.1532184")
    print('difference', *[float(z) for z in (e-b,f-a,g-d,h-c)])
    print('cubic continuum coefficient',float(-4*D1*D1*(h-c)),float(-4*D0*D0*(g-d)))


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required')
    main()
