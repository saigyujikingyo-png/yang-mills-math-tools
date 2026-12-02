"""Moment precision needed for the fixed 28th-degree return counterexample."""

from fractions import Fraction as F
import json

from .shear_edge_moment_screen import bare_pair, vacuum_weights, Q


def audit():
    pts,fast,slow=bare_pair()
    fast,slow=(vacuum_weights(pts,w) for w in (fast,slow))
    diff=[abs(sum((b-a)*x**k for a,b,x in zip(fast,slow,pts))) for k in range(58)]
    assert max(diff[:47])==0
    radius=max(diff)/2
    # Reconstruct the reproducing-kernel witness over the monomial x basis.
    p,old=[F(1)],[]
    norm=F(1)
    kernel=[F(0) for _ in range(29)]
    val=lambda c,x:sum(a*x**i for i,a in enumerate(c))
    recurrence=lambda i:F(i*i*(49*49-i*i),4*(4*i*i-1))
    for j in range(29):
        kappa=val(p,pts[-1])/norm
        for i,a in enumerate(p):
            kernel[i]+=kappa*a
        nex=[F(0) for _ in range(j+2)]
        for i,a in enumerate(p):
            nex[i]-=32*a
            nex[i+1]+=1024*a
        for i,a in enumerate(old):
            nex[i]-=recurrence(j)*a
        old,p=p,nex
        norm*=recurrence(j+1)
    kernel[0]-=sum(w*val(kernel,x) for x,w in zip(pts,slow))
    size=sum(map(abs,kernel))
    f=[val(kernel,x)/size for x in pts]
    assert sum(w*y for w,y in zip(slow,f))==0
    margin=sum(w*(x-Q)*y*y for w,x,y in zip(slow,pts,f))
    assert 0<margin<1
    # For max moment error e the loss after re-centering is at most
    # (1+Q+2Q)*e + Q*e^2 since ||f||_infty<=1 and Q>=1/2.
    eps=margin/5
    assert margin>(1+3*Q)*eps+Q*eps**2
    return dict(highest_moment=57,maximum_difference_order=diff.index(max(diff)),
                common_center_radius=float(radius),normalized_witness_margin=float(margin),
                sufficient_absolute_radius=float(eps))


if __name__=="__main__":
    print(json.dumps(audit(),indent=2))
