"""Finite reversible surrogate; not an SU(2) Wilson simulation."""
from fractions import Fraction as F
from math import ceil, log, log1p, sqrt
import json

# Rare state A has mass p, one-step exit e. Fast independent sign has eigenvalue r.
# All times are dimensionless surrogate steps; no lattice-continuum inference.
def checks(p, e, m=4, eta=F(1,2), r=F(1,4)):
    rho=1-e/(1-p)
    assert 0<rho<1
    # exact two-state transition powers; detailed balance
    a=lambda k: p+(1-p)*rho**k
    c=lambda k: p*(1-rho**k)
    assert p*(1-a(1)) == (1-p)*c(1)
    # exact conditional midpoint occupancy under two equal rare endpoint sources
    mid=p*a(m)**2/(p*a(2*m))
    assert p*a(2*m)==p*a(m)**2+(1-p)*c(m)**2
    # Bad only when BOTH endpoints rare; marked mean vs local diagonal trace.
    bad=p*a(1)
    local_trace=a(1)*a(2*m)*(1+r**(2*m))
    # tensor product includes fast eigenvalue. For full product kernel diagonal,
    # fast trace factor above; rare event invariant in fast coordinate.
    # For signed kernel K=(1-eta)P+eta B, B keeps only AA endpoints.
    # Rayleigh lower bound with normalized rare indicator on full product.
    assert a(1)==1-e
    assert (1-eta)+eta*bad<1
    return dict(p=float(p),e=float(e),rare_eigen=float(rho),fast_corr_8=float(r**8),
                stationary_bad=float(bad),double_endpoint_mid=float(mid),
                local_trace=float(local_trace),signed_K_rayleigh=float(a(1)),
                mean_loss=float(eta*(1-bad)),independent_blocks_95=ceil(log(.05)/log1p(-float(p))))

rows=[checks(F(1,10**k),F(1,10**k)) for k in (2,4,6,8)]
# Identity/inequality regression: smoothed source bad bound with exact 2-state
# arithmetic, on a rational grid of nonnegative unnormalized vectors.
count=0
for k in (1,2,3,4):
    p=F(1,10**k); e=p; rho=1-e/(1-p); m=4
    a=lambda j: p+(1-p)*rho**j
    c=lambda j: p*(1-rho**j)
    for u in range(21):
      for v in range(21):
        if u==v==0: continue
        norm=p*u*u+(1-p)*v*v
        pf0=a(m)*u+(1-a(m))*v
        pf1=c(m)*u+(1-c(m))*v
        energy=p*e*(u-v)**2/norm
        diff=(p*(u-pf0)**2+(1-p)*(v-pf1)**2)/norm
        occ=p*a(1)*pf0**2/norm
        assert diff<=m*energy
        assert occ<=a(1)*a(2*m)
        count+=1
print(json.dumps({'status':'EXACT-FINITE-SURROGATE-ARITHMETIC; NOT WILSON','rows':rows,'rational_grid_checks':count},indent=2))
