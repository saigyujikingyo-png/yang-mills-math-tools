"""Four matched slab kernels: compact Wilson characters and transverse Gaussian modes."""
import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.special import ive


def gaussian_terms(x):
    """Dimensionless variance and entropy of one real mode, h=m/6, x=h*omega."""
    e=np.exp(-x)
    csch=2*e/(1-e*e)
    csch2=2*e**2/(1-e**4)
    w=np.zeros((len(x),4,4))
    for i in range(4):
        w[:,i,i]=-csch2
    for i,j in ((0,1),(2,3)):
        w[:,i,j]=w[:,j,i]=csch
    for i,j in ((0,2),(1,3)):
        w[:,i,j]=w[:,j,i]=-csch2
    distance=np.abs(np.arange(4)[:,None]-np.arange(4))
    g=(e[:,None,None]**distance+e[:,None,None]**(6-distance))/(1-e**6)[:,None,None]
    wg=w@g
    variance=np.einsum("nij,nji->n",wg,wg)/8
    entropy=np.log1p(e**6)-np.log1p(-e**6)
    return variance,entropy


def gaussian_box(m=None, radius=48):
    # In each finite spatial direction L=2m.  One real sine and one real
    # cosine for +/-k, and single real modes for 0 and for the Nyquist mode.
    lim=radius if m is None else m
    v=np.arange(lim+1)
    mult=np.where(v==0,1,2)
    if m is not None:
        mult[-1]=1
    square=v**2 if m is None else np.sin(np.pi*v/(2*m))**2
    total=np.zeros(2)
    for i in v:
        norm=np.sqrt(square[i]+square[:,None]+square[None,:])
        mask=norm>0
        x=np.pi*norm[mask]/6 if m is None else m/3*np.arcsinh(norm[mask])
        counts=(mult[i]*mult[:,None]*mult[None,:])[mask]
        var,s=gaussian_terms(x)
        total+=[counts@var,counts@s]
    return dict(beta_sd=math.sqrt(6*total[0]),s=float(6*total[1]))


def compact_wilson(m,beta,nodes):
    """Radial SU(2) torus transfer, with one character per representation."""
    h=m//6; space=2*m
    theta=np.pi*np.arange(1,nodes+1)/(nodes+1)
    weights=2*np.sin(theta)**2/(nodes+1)
    dims=np.arange(1,45)
    chars=np.sin(theta[:,None]*dims)/np.sin(theta[:,None])
    dchars=(dims*np.cos(theta[:,None]*dims)-np.cos(theta[:,None])*chars)/np.sin(theta[:,None])
    ratios=ive(dims,beta)/ive(1,beta)
    def bessel_score(k):
        return (ive(k-1,beta)+ive(k+1,beta))/(2*ive(k,beta))
    logprime=bessel_score(dims)-bessel_score(1)
    def kernel(time):
        powers=ratios**(time*space)
        k=(chars*powers)@chars.T
        if k.min()<=0:raise ArithmeticError("insufficient precision on the compact slab")
        derivative=(chars*(powers*time*space*logprime))@chars.T
        grad=(dchars*powers)@chars.T
        return k,derivative/k,grad/k
    def exact(time):
        w=ratios**(time*space)
        return float(np.log(w.sum())),float(time*space*(w@logprime)/w.sum())
    k1,k2=kernel(h),kernel(2*h)
    # All pairs have time-ordered endpoints.  These views broadcast in four dimensions.
    def place(matrix,i,j):
        shape=[1]*4
        shape[i]=shape[j]=nodes
        return matrix.reshape(shape)
    w4=weights[:,None,None,None]*weights[None,:,None,None]*weights[None,None,:,None]*weights[None,None,None,:]
    y=np.zeros((nodes,)*4)
    ctrls=np.zeros((3,)+(nodes,)*4)
    for bundle,i,j,sign in ((k2,0,2,1),(k2,1,3,1),(k1,0,1,-1),(k1,2,3,-1)):
        y+=sign*place(bundle[1],i,j)
        for q in range(1,4):
            v=-np.sin(q*theta)/(2*beta)
            weighted=v[:,None]*bundle[2]
            ctrls[q-1]+=sign*place(weighted+weighted.T,i,j)
    measures=[];means=[];stds=[]
    for period in (m,2*m):
        kz=kernel(period-3*h)[0]
        law=w4*place(k1[0],0,1)*place(k1[0],1,2)*place(k1[0],2,3)*place(kz,0,3)
        z,score=exact(period)
        assert abs(law.sum()/np.exp(z)-1)<8e-12
        law/=law.sum()
        mean=(law*y).sum()
        assert abs(mean-2*h*score/period)<3e-12
        assert max(abs((law*c).sum()) for c in ctrls)<8e-10
        measures.append(law);means.append(mean)
        stds.append(float(np.sqrt((law*(y-mean)**2).sum())))
    law=measures[0];centered=y-means[0]
    gram=np.array([[(law*c*d).sum() for c in ctrls] for d in ctrls])
    cov=np.array([(law*c*centered).sum() for c in ctrls])
    coeff=np.linalg.solve(gram,-cov)
    opt=centered+np.einsum("i,ijklm->jklm",coeff,ctrls)
    optimized=float(np.sqrt((law*opt**2).sum()))
    fixed=float(np.sqrt((law*(centered+ctrls[0])**2).sum()))
    zp,sp=exact(m);zq,sq=exact(2*m);zt,_=exact(3*m)
    half_chi=np.expm1(zp+zt-2*zq)
    observed=float((law*(measures[1]/law-1)**2).sum())
    assert -1e-12<=observed<=half_chi+1e-10
    slope=2*sp-sq
    assert abs((m/h)*(means[0]-means[1])-slope)<2e-11
    assert abs(slope)<=(m/h)*np.sqrt(half_chi)*optimized+1e-12
    return dict(m=m,beta=beta,nodes=nodes,entropy=2*zp-zq,slope=slope,
                sd_raw=stds[0],sd_chord_flow=fixed,sd_optimized=optimized,
                coefficients=coeff.tolist(),chi_square_half=half_chi,chi_square_four=observed,
                slope_bound=(m/h)*math.sqrt(half_chi)*optimized)


def oscillator_check():
    m,h=12,2;w=.31;beta=2.2
    unit=np.eye(m)
    precision=beta*(2*np.cosh(w)*unit-np.roll(unit,1,axis=1)-np.roll(unit,-1,axis=1))
    key=h*np.arange(4)
    cov=np.linalg.inv(precision)[np.ix_(key,key)]
    invker=np.zeros((4,4))
    for i,j,k,sgn in ((0,2,2*h,1),(1,3,2*h,1),(0,1,h,-1),(2,3,h,-1)):
        invker[i,i]+=sgn/np.tanh(k*w);invker[j,j]+=sgn/np.tanh(k*w)
        invker[i,j]=invker[j,i]=-sgn/np.sinh(k*w)
    a=np.sinh(w)*invker
    var=np.trace((a@cov)@(a@cov))/2
    check=gaussian_terms(np.array([h*w]))[0][0]/beta**2
    assert abs(var-check)<2e-14
    sample=np.array([.7,-1.2,.3,2.])
    scale_generator=-sample/(2*beta)
    raw=-sample@a@sample/2
    transport=scale_generator@(-beta*a@sample)
    assert abs(raw+transport)<1e-14


def main():
    oscillator_check()
    q=Fraction(9,50)
    def strong_upper(h):
        return 288*(12*h)**3*h*q**(h//2)/(1-q)
    assert max(strong_upper(36),strong_upper(37))<Fraction(44755,1000000)
    assert (Fraction(38,36)**4)*q<1
    compact=[compact_wilson(6,32,n) for n in (16,22,28)]
    compact.append(compact_wilson(12,128,22))
    assert abs(compact[1]["sd_optimized"]-compact[2]["sd_optimized"])<2e-8
    gaussian={str(m):gaussian_box(m) for m in (6,12,24,48,96)}
    gaussian["continuum"]=gaussian_box()
    result=dict(compact=compact,gaussian=gaussian,strong_su2_sd_upper=float(strong_upper(37)))
    out=Path(__file__).with_suffix(".json")
    out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    for row in compact:print({k:row[k] for k in ("m","nodes","slope","sd_raw","sd_chord_flow","sd_optimized","slope_bound")})
    print(gaussian)


if __name__=="__main__":main()
