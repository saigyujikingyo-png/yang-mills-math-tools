"""Free-end magnetic energy, strict spatial-block constant, and 4D Maxwell buffers."""

import argparse
from decimal import Decimal, localcontext
from fractions import Fraction
from math import comb
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigvalsh, null_space
from scipy.special import ive


def integral_certificate(terms=120):
    """Enclose the Watson-type integral of lambda/(1+lambda) by rational sums."""
    origin = Fraction(0)
    for k in range(terms+1):
        walks = comb(2*k,k)*sum(comb(k,j)**2*comb(2*j,j) for j in range(k+1))
        origin += Fraction(walks, 7**(2*k+1))
    q = Fraction(36,49)
    remainder = q**(terms+1)/(7*(1-q))
    lower,upper = 1-origin-remainder,1-origin
    assert lower > Fraction(72,91) > Fraction(3,4)
    with localcontext() as ctx:
        ctx.prec=38
        lo=Decimal(lower.numerator)/Decimal(lower.denominator)
        hi=Decimal(upper.numerator)/Decimal(upper.denominator)
        r=1024
        slope=(Fraction(r,r+1)**3)*(Fraction(72,91)-Fraction(9,r))
        laplace_slope=Fraction(199,200)*slope
        assert laplace_slope>Fraction(31,40)>Fraction(77,100)
        return dict(terms=terms,lower=str(lo.next_minus()),upper=str(hi.next_plus()),
                    elementary_lower="72/91",finite_cube=dict(r=r,s="1/100",
                    packed_trace_lower=str(slope),packed_laplace_slope_lower=str(laplace_slope)))


def open_box(r):
    """Construct the cube curl, gradient and missing side-plaquette pin counts."""
    from itertools import product
    points=list(product(range(r),repeat=3))
    site={x:i for i,x in enumerate(points)}
    def nxt(x,a):
        p=list(x)
        p[a]+=1
        return tuple(p)
    edges=[(x,a) for x in points for a in range(3) if x[a]<r-1]
    edge={v:i for i,v in enumerate(edges)}
    grad=np.zeros((len(edges),len(points)))
    for i,(x,a) in enumerate(edges):
        grad[i,site[x]]=-1
        grad[i,site[nxt(x,a)]]=1
    faces=[]
    for x in points:
        for a in range(3):
            for b in range(a+1,3):
                if max(x[a],x[b])==r-1:
                    continue
                row=np.zeros(len(edges))
                row[[edge[x,a],edge[nxt(x,a),b]]]=1
                row[[edge[nxt(x,b),a],edge[x,b]]]=-1
                faces.append(row)
    curl=np.asarray(faces)
    assert np.max(abs(curl@grad))==0
    transverse=null_space(grad.T)
    assert transverse.shape[1]==len(edges)-len(points)+1
    h=curl.T@curl
    spatial_pins=4-np.sum(curl*curl,axis=0)
    assert np.all(spatial_pins>=0)
    hnormal=transverse.T@h@transverse
    knormal=hnormal+transverse.T@((1+spatial_pins[:,None])*transverse)
    ratios=eigvalsh(hnormal,knormal)
    assert ratios.min()>0 and ratios.max()<1
    return dict(r=r,vertices=len(points),edges=len(edges),faces=len(faces),
                normal_dim=transverse.shape[1],pins=int(spatial_pins.sum()),
                trace_per_colour_per_vertex=float(ratios.sum()/(2*r**3)),
                packed_per_colour=float(ratios.sum()/(2*(r+1)**3)))


def positive_ring(beta, displacement, s=.5):
    """Finite SU(2) four-edge magnetic ring with four genuine Wilson link pins."""
    upper=int(12*np.sqrt((1+s)*beta)+32)
    d=np.arange(1,upper+1)
    angle=displacement/np.sqrt(beta)
    chi=d if angle==0 else np.sin(d*angle)/np.sin(angle)
    retained=(ive(d,beta)/ive(1,beta))**4
    def partition(k):
        terms=d*retained*(ive(d,k)/ive(1,k))*chi
        return (2*ive(1,k)/k)*terms.sum()
    actual=partition((1+s)*beta)/partition(beta)
    centred=(1+4*s/5)**(-1.5)
    limit=centred*np.exp(-s*displacement**2/(50*(1+4*s/5)))
    return dict(beta=beta,displacement=displacement,actual=float(actual),
                displaced_limit=float(limit),uniform_limit=centred)


def green(lam, length, depth, periodic):
    omega=2*np.arcsinh(np.sqrt(lam)/2)
    r=np.exp(-omega)
    bulk=1/np.sqrt(lam*(lam+4))
    if periodic:
        return bulk*(1+r**length)/(-np.expm1(-length*omega))
    return (bulk*(1+r**(2*length)+r**(2*depth+1)+r**(2*length-2*depth-1))
            /(-np.expm1(-2*length*omega)))


def check_green():
    error=0.
    ratio_error=0.
    for n in (3,4,5,10):
        for lam in (.0125,.3,3.,11.8):
            d=np.eye(n)[1:]-np.eye(n)[:-1]
            gp=np.linalg.inv(d.T@d+lam*np.eye(n))
            wrap=np.eye(n)[0]-np.eye(n)[-1]
            gc=np.linalg.inv(d.T@d+np.outer(wrap,wrap)+lam*np.eye(n))
            for j in range(n):
                error=max(error,abs(gp[j,j]-green(lam,n,j,False)),
                          abs(gc[j,j]-green(lam,n,j,True)))
            if n%2:
                assert abs(gp[n//2,n//2]-gc[0,0])<1e-11
            dlong=np.diff(np.eye(2*n),axis=0)
            plong=dlong.T@dlong+lam*np.eye(2*n)
            log_ratio=.5*(-np.linalg.slogdet(gp)[1]-np.linalg.slogdet(gc)[1]
                          -np.linalg.slogdet(plong)[1])
            x=np.exp(-2*n*np.arcsinh(np.sqrt(lam)/2))
            ratio_error=max(ratio_error,abs(log_ratio-(np.log1p(-x)-.5*np.log1p(x*x))))
    assert error<3e-12
    assert ratio_error<2e-13
    return error,ratio_error


def brillouin(n):
    axis=4*np.sin(np.pi*(np.arange(n)+.5)/n)**2
    plane=axis[:,None]+axis[None,:]
    per=free=pin=0.
    for x in axis:
        lam=x+plane
        r=2/(2+lam+np.sqrt(lam*(lam+4)))
        pin += np.sum(lam/(1+lam))
        free += np.sum(1-r)
        per += np.sum(np.sqrt(lam/(4+lam)))
    return dict(midpoints=n,periodic_per_colour=per/n**3,
                free_end_per_colour=free/n**3,one_neighbour_per_colour=pin/n**3)


def buffer(length,depth, colours=3):
    """Original contrast: periodic length L/2 vs free arc with twice as many slices."""
    m=length//2
    axis=4*np.sin(np.pi*np.arange(length)/length)**2
    plane=axis[:,None]+axis[None,:]
    per=free=log_aff=log_q=0.
    for x in axis:
        lam=x+plane
        lam=lam[lam>1e-20]
        gp=green(lam,m,0,True)
        gf=green(lam,2*m,depth,False)
        ratio=gf/gp
        per+=np.sum(lam*gp)
        free+=np.sum(lam*gf)
        # log((1+x)/(2 sqrt(x))) = log1p((sqrt(x)-1)^2/(2 sqrt(x))).
        root=np.sqrt(ratio)
        log_aff+=np.log1p((root-1)**2/(2*root)).sum()
        xm=np.exp(-2*m*np.arcsinh(np.sqrt(lam)/2))
        log_q+=np.sum(np.log1p(-xm)-.5*np.log1p(xm*xm))
    return dict(L=length,m=m,free_slices=2*m,depth=depth,
                periodic_density=colours*per/length**3,
                free_density=colours*free/length**3,minus_log_affinity=colours*log_aff,
                free_arc_partition_ratio=float(np.exp(2*colours*log_q)))


def check():
    surface=brillouin(96)
    assert abs(surface["periodic_per_colour"]-.75)<1e-7
    assert .85331 < surface["free_end_per_colour"] < .85332
    rings=[positive_ring(b,t) for b in (32,128,512) for t in (0,1,3)]
    for j in range(3):
        assert abs(rings[-3+j]["actual"]-rings[-3+j]["displaced_limit"])<.002
    green_error,ratio_error=check_green()
    return dict(pin_integral=integral_certificate(),open_cubes=[open_box(r) for r in (2,3,4,5)],
                su2_ring=rings,direct_green_max_error=green_error,direct_logq_max_error=ratio_error,
                maxwell_integrals=[brillouin(48),surface,brillouin(192)],
                physical_buffers=[buffer(l,j) for l in (24,48,96) for j in (0,1,l//8,l//4)])


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path)
    args=parser.parse_args()
    report=json.dumps(check(),indent=2)+"\n"
    if args.output:
        args.output.write_text(report)
    else:
        print(report,end="")
