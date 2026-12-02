"""Check the electric-flux and vacuum normalization against positive finite transfers."""
from fractions import Fraction
import json
from math import exp, log, sqrt
from pathlib import Path

import numpy as np

from scalar.mixed_paired_character_cost import vacuum_floor


def character(q,z):
    return 1 if (q&z).bit_count()%2==0 else -1


def rational_check():
    # Positive configuration kernels on a three-bit center label, tensored
    # with an independent symmetric two-state positive transfer.
    charges=[Fraction(7,8)**q.bit_count() for q in range(8)]
    visible=Fraction(1,5)
    K=[[sum(charges[e]*character(e,x^y) for e in range(8))/8 for y in range(8)] for x in range(8)]
    assert all(v>0 for row in K for v in row)
    def trace(e,s):
        return charges[e]**s*(1+visible**s)
    def thermal(s):
        return sum(trace(e,s) for e in range(8))
    def by_twists(s):
        twisted=[sum(character(e,z)*trace(e,s) for e in range(8)) for z in range(8)]
        assert min(twisted)>0
        return [a/sum(twisted) for a in twisted]
    n=2
    p=thermal(2*n)/thermal(n)**2
    pq=trace(0,2*n)/trace(0,n)**2
    short,long=by_twists(n),by_twists(2*n)
    assert pq==8*p*short[0]**2/long[0]
    c={s:[sum(w*character(e,z) for z,w in enumerate(by_twists(s))) for e in range(8)] for s in (n,2*n)}
    for e in range(8):
        assert c[n][e]==trace(e,n)/trace(0,n)
        assert pq*c[2*n][e]/c[n][e]**2==pq
    v=vacuum_floor(float(pq))
    measured_neutral=(1-v)/v
    assert abs(measured_neutral-float(visible**n))<1e-14
    v2=v*v/float(pq)
    r=max(measured_neutral,max(min(float(c[n][e])/v,sqrt(float(c[2*n][e])/v2)) for e in range(1,8)))
    assert float(charges[1]**n)<=r<1
    return dict(n=n,ordinary_purity=float(p),neutral_purity=float(pq),all_gap_exact=-log(float(charges[1])),
                all_gap_lower=-log(r)/n,local_gap_exact=-log(float(visible)),
                local_gap_lower=-log(measured_neutral)/n)


def free_scaling(mass):
    # Continuum free scalar on the rectangular torus. The spatial zero mode
    # is fixed in the massless example and retained for positive mass.
    coordinates=np.arange(-32,33,dtype=float)
    k2=coordinates**2
    norm2=k2[:,None,None]+k2[None,:,None]+k2[None,None,:]
    rows=[]
    for size in (4.,8.,16.,32.,64.,128.):
        tau=size
        q=np.exp(-tau*np.sqrt(mass**2+(2*np.pi/size)**2*norm2))
        if mass==0:
            q[32,32,32]=0.
        log_pq=float(np.sum(np.log1p(-q)-np.log1p(q)))
        # p can round to one. Extract the small deficit using expm1 before taking a log.
        deficit=float(-np.expm1(log_pq))
        square_root=sqrt(max(0.,1-2*deficit))
        gap=max(0.,-log(2*deficit/(1+square_root)**2)/tau) if deficit<.5 else 0.
        epsilon=1/size**2
        twist_weight=exp(-tau*epsilon)
        p=exp(log_pq)*((1+twist_weight**2)/(1+twist_weight)**2)**3
        rows.append(dict(size=size,neutral_defect=deficit,ordinary_purity=p,
                         neutral_spectral_lower=gap,inter_sector_gap=epsilon))
    return rows


if __name__=="__main__":
    result=dict(two_state=rational_check(),massive=free_scaling(1.),massless=free_scaling(0.))
    assert result["massive"][-1]["neutral_spectral_lower"]>.93
    assert result["massive"][-1]["ordinary_purity"]<.13
    assert result["massless"][-1]["neutral_spectral_lower"]<.04
    Path(__file__).with_suffix(".json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(result["two_state"],result["massive"][-1],result["massless"][-1])
