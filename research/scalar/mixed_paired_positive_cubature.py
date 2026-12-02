"""Exactness tests for positive Haar cubature in the finite-polynomial Wilson law."""
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
import json
from math import factorial
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import ive

from scalar.mixed_paired_operator_blocks import cutoff_coefficients, ring_spectrum


def nodes(degree):
    # Use an even number of angles so the center is an exact permutation.
    angles=2*((degree+2)//2)
    radial=(degree//2+2)//2
    t,weights=leggauss(radial)
    t=(1+t)/2
    phase=np.exp(2j*np.pi*np.arange(angles)/angles)
    shape=(radial,angles,angles)
    z1=np.broadcast_to(np.sqrt(t)[:,None,None]*phase[None,:,None],shape).ravel()
    z2=np.broadcast_to(np.sqrt(1-t)[:,None,None]*phase[None,None,:],shape).ravel()
    w=np.broadcast_to(weights[:,None,None]/(2*angles**2),shape).ravel()
    center=np.roll(np.roll(np.arange(w.size).reshape(shape),angles//2,axis=1),
                   angles//2,axis=2).ravel()
    pts=np.column_stack([z1.real,z1.imag,z2.real,z2.imag])
    assert np.allclose(pts[center],-pts) and np.all(w>0) and abs(w.sum()-1)<1e-14
    return pts,w,center


@lru_cache(maxsize=None)
def cartesian_moment(exponents):
    if any(k%2 for k in exponents):
        return Fraction(0)
    halves=[k//2 for k in exponents]
    total=sum(halves)
    value=Fraction(1,factorial(total+1)*4**total)
    for k in halves:
        value*=factorial(2*k)//factorial(k)
    return value


def multiply(a,b):
    result=defaultdict(Fraction)
    for p,x in a.items():
        for q,y in b.items():
            key=tuple(i+j for i,j in zip(p,q))
            result[key]+=x*y
    return {k:v for k,v in result.items() if v}


def star_exact(degree,beta,staples):
    zero=(0,0,0,0)
    unit={zero:Fraction(1)}
    result=unit
    for staple in staples:
        linear=dict(unit)
        for i,coeff in enumerate(staple):
            if coeff:
                linear[tuple(int(j==i) for j in range(4))]=coeff
        weight=dict(unit)
        power=unit
        for k in range(1,degree+1):
            power=multiply(power,linear)
            for key,v in power.items():
                weight[key]=weight.get(key,0)+beta**k*v/factorial(k)
        result=multiply(result,weight)
    return sum((v*cartesian_moment(k) for k,v in result.items()),Fraction(0))


def face_weight(u,beta,degree):
    v=beta*(1+u)
    result=np.ones_like(v)
    term=np.ones_like(v)
    for k in range(1,degree+1):
        term=term*v/k
        result+=term
    return result


def check_star():
    h=Fraction(1,2)
    staples=[(1,0,0,0),(0,-1,0,0),(0,0,1,0),(0,0,0,1),(h,h,-h,h),(-h,h,h,h)]
    beta=Fraction(3,2)
    answers=[]
    for degree in (1,2,3):
        exact=star_exact(degree,beta,staples)
        pts,w,_=nodes(6*degree)
        value=float(w@np.prod(face_weight(pts@np.array(staples,float).T,float(beta),degree),axis=1))
        error=abs(value/float(exact)-1)
        assert error<4e-14
        answers.append(dict(degree=degree,nodes=len(w),rational=str(exact),relative_error=error))
    return answers


def check_spectra():
    answers=[]
    for degree in (1,2,3,4):
        beta=2.299188
        pts,w,center=nodes(3*degree)
        u=pts[:,0]
        cols=[np.ones_like(u),2*u]
        for j in range(2,degree+1):
            cols.append(2*u*cols[-1]-cols[-2])
        characters=np.array(cols[:degree+1]).T
        coeff=cutoff_coefficients(beta,degree)/np.arange(1,degree+2)
        normalized=coeff/coeff[0]
        # A genuine single magnetic square with four electrical links, after Gauss averaging.
        magnet=face_weight(u,beta,degree)*np.exp(-2*beta)
        factor=np.sqrt(w*magnet)[:,None]*characters*normalized[None,:]**2
        kernel=factor@factor.T
        evals=np.linalg.eigvalsh(kernel)[::-1]
        target=ring_spectrum(beta,beta,degree,False)
        err=float(np.max(np.abs(evals[:degree+1]/evals[0]-target/target[0])))
        spurious=float(np.max(np.abs(evals[degree+1:]))/evals[0])
        assert min(kernel.ravel())>=-1e-12 and max(err,spurious)<3e-13
        # For a noncontractible ring with electric transfer the center sectors are even/odd.
        electric=(np.sqrt(w)[:,None]*characters)*normalized[None,:]**2
        electric_kernel=electric@electric.T
        err_center=0.
        for n in (2,3,4):
            power=np.linalg.matrix_power(electric_kernel,n)
            expected=sum((-1)**j*t**(4*n) for j,t in enumerate(normalized))
            err_center=max(err_center,abs(np.trace(power[center,:])-expected))
        assert err_center<1e-12
        answers.append(dict(degree=degree,nodes=len(w),ordered_spectrum_error=err,
                            largest_extra_abs_eigenvalue=spurious,center_trace_error=err_center))
    return answers


def conjugated_points(points):
    """Rows indexed by spatial value, then by its independent vertex frame."""
    scalar=points[:,0,None]
    vector=points[:,1:]
    cross=np.cross(vector[None,:,:],vector[:,None,:])
    rotated=vector[:,None,:]+2*(scalar[None,:,:]*cross+np.cross(vector[None,:,:],cross))
    time=np.broadcast_to(scalar[:,None,:],rotated.shape[:2]+(1,))
    return np.concatenate((time,rotated),axis=2)


def check_unmodified_frames():
    # One spatial holonomy, with the same gauge group at its two ends.
    # A degree-D electric face uses degree 2D in a vertex conjugation.
    beta=.25
    result=[]
    for degree in (1,2):
        pts,w,_=nodes(2*degree)
        gauge=conjugated_points(pts)
        count=len(w)
        others=gauge.reshape(-1,4)
        raw=np.empty((count,count))
        poly=np.empty_like(raw)
        for i in range(count):
            cosines=(gauge[i]@others.T).reshape(count,count,count)
            raw[i]=w@((np.exp(-beta*(1-cosines)))@w)
            poly[i]=w@((np.exp(-2*beta)*face_weight(cosines,beta,degree))@w)
        weighted=np.sqrt(w[:,None]*w[None,:])
        ep=np.linalg.eigvalsh(poly*weighted)[::-1]
        er=np.linalg.eigvalsh(raw*weighted)[::-1]
        target=np.zeros(count)
        target[:degree+1]=cutoff_coefficients(beta,degree)/np.arange(1,degree+2)
        exact=ive(np.arange(1,count+1),beta)/ive(1,beta)
        numerical=float(max(abs(ep-target)))
        error=float(max(abs(er/er[0]-exact)))
        tail=float(poisson_tail_upper(Fraction(1,2),degree))
        assert numerical<2e-14 and er[-1]>-2e-14 and np.max(abs(raw-raw.T))<1e-14
        assert 0<error<4*tail
        result.append(dict(degree=degree,nodes=count,polynomial_absolute_error=numerical,
                           unmodified_ratio_error=error,unmodified_ratio_bound=4*tail,
                           lowest_matrix_eigenvalue=float(er[-1])))
    return result


def poisson_tail_upper(mean,degree):
    """Rational upper bound with a geometric tail and a lower series for exp(mean)."""
    k=degree+1
    if mean>=k+1:
        raise ValueError("the Poisson tail must be decreasing")
    exponential_lower=sum((mean**j/factorial(j) for j in range(max(51,k+1))),Fraction(0))
    tail=sum((mean**j/factorial(j) for j in range(k,k+20)),Fraction(0))
    j=k+20
    tail+=mean**j/factorial(j)/(1-mean/(j+1))
    return tail/exponential_lower


if __name__=="__main__":
    delta=poisson_tail_upper(2*Fraction(2510363,1000000),31)
    assert delta<Fraction(786,10**18) and 4*6*6**3*delta<Fraction(408,10**14)
    out=dict(star=check_star(),spectra=check_spectra(),unmodified_frames=check_unmodified_frames(),
             fine_box=dict(degree=31,incidence_degree=186,nodes_per_link=47*188**2,
                           face_tail_upper=float(delta),normalized_level_error_upper=float(4*6*6**3*delta)))
    Path(__file__).with_suffix(".json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print(out)
