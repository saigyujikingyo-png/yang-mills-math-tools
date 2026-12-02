"""Signed endpoint partitions on the true two-dimensional compact SU(2) Wilson torus."""
import json
from pathlib import Path

import numpy as np
from scipy.special import ive
from scipy.stats import t as student


def experiment(nodes):
    m,h,space,beta=6,1,12,32
    theta=np.pi*np.arange(1,nodes+1)/(nodes+1)
    haar=2*np.sin(theta)**2/(nodes+1)
    dims=np.arange(1,45)
    chars=np.sin(theta[:,None]*dims)/np.sin(theta[:,None])
    ratio=ive(dims,beta)/ive(1,beta)
    a=ratio**(space*h)
    bessel_slope=(ive(dims-1,beta)+ive(dims+1,beta))/(2*ive(dims,beta))
    d=space*h*(bessel_slope-bessel_slope[0])
    def matrix(eigs):return (chars*eigs)@chars.T
    short=matrix(a**3)
    long=matrix(a**9)
    mu=haar[:,None]*haar[None,:]*short**2/sum(a**6)
    nu=haar[:,None]*haar[None,:]*short*long/sum(a**12)
    assert abs(mu.sum()-1)+abs(nu.sum()-1)<3e-12 and min(mu.min(),nu.min())>0
    H=2*matrix(a**3*d)/short
    L=nu/mu
    C=(mu*(H-(mu*H).sum())**2).sum()
    chi=(mu*(L-1)**2).sum()
    slope=6*((mu-nu)*H).sum()
    p=sum(a**12)/sum(a**6)**2
    rows={}
    for k in (1,2,4,8,16):
        axis=np.minimum((theta/np.pi*k).astype(int),k-1)
        key=(axis[:,None]*k+axis[None,:]).ravel()
        def group(x):return np.bincount(key,weights=x.ravel(),minlength=k*k)
        pk,qk=group(mu),group(nu)
        hp=group(mu*H)/pk
        lp=qk/pk
        signed=6*((pk-qk)*hp).sum()
        cg=np.sum(pk*(hp-np.sum(pk*hp))**2)
        tail_h=(mu*(H-hp[key].reshape(H.shape))**2).sum()
        chig=np.sum(pk*(lp-1)**2)
        tail_l=(mu*(L-lp[key].reshape(L.shape))**2).sum()
        assert abs(C-cg-tail_h)<2e-13 and abs(chi-chig-tail_l)<2e-13
        radius=6*np.sqrt(tail_l*tail_h)
        assert abs(slope-signed)<=radius+1e-15 and p<=1/(1+chig)**2+1e-14
        rows[k]=dict(center=signed,lower=signed-radius,upper=signed+radius,
                     purity_upper=1/(1+chig)**2,chi_fraction=chig/chi,
                     variance_fraction=cg/C)
    return dict(purity=p,slope=slope,nodes=nodes,partitions=rows)


def integrated_bins(cutoff):
    dims=np.arange(1,cutoff+1);beta=32
    a=(ive(dims,beta)/ive(1,beta))**12
    logprime=(ive(dims-1,beta)+ive(dims+1,beta))/(2*ive(dims,beta))
    d=12*(logprime-logprime[0])
    z=sum(a**6);z2=sum(a**12)
    w=a**6/z; purity=z2/z**2
    C=4*np.sum(w*(d-w@d)**2)
    chi=z*sum(a**18)/z2**2-1
    slope=12*(w@d-(a**12)@d/z2)
    plus=dims[:,None]+dims; minus=dims[:,None]-dims
    def primitive(freq,t):return t*np.sinc(freq*t/np.pi)
    def gram(t):return (primitive(minus,t)-primitive(plus,t))/np.pi
    rows={}
    for k in (1,2,4,8,16):
        g=np.diff(np.array([gram(t) for t in np.linspace(0,np.pi,k+1)]),axis=0)
        def mass(a1,a2,norm):return np.einsum("aij,bij,i,j->ab",g,g,a1,a2)/norm
        pk=mass(a**3,a**3,z);qk=mass(a**3,a**9,z2)
        assert abs(pk.sum()-1)+abs(qk.sum()-1)<2e-13 and min(pk.min(),qk.min())>0
        hp=mass(a**3,2*a**3*d,z)/pk
        signed=6*((pk-qk)*hp).sum()
        cg=(pk*(hp-(pk*hp).sum())**2).sum()
        chig=(((pk-qk)**2)/pk).sum()
        radius=6*np.sqrt((chi-chig)*(C-cg))
        assert abs(slope-signed)<=radius+1e-14
        rows[k]=dict(center=signed,lower=signed-radius,upper=signed+radius,
                     purity_upper=1/(1+chig)**2,chi_fraction=chig/chi,
                     variance_fraction=cg/C)
    return dict(purity=purity,slope=slope,cutoff=cutoff,partitions=rows)


def center_flux_check():
    source=Path(__file__).parent/"mixed_paired_half_box_data"/"analysis.json"
    circles=json.loads(source.read_text())["circles"]
    f3,f6=(circles[str(n)]["readings"]["f"] for n in (3,6))
    k=student.ppf(.975,15)
    def bounds(short,long):
        chi=(long-short)**2/(short*(1-short))
        return dict(short_neutral=short,long_neutral=long,chi_lower=chi,
                    purity_upper_binary=1/(1+chi)**2,purity_upper_projector=short**2/long)
    central=bounds(1/(8*f3["mean"]),1/(8*f6["mean"]))
    working=bounds(1/(8*(f3["mean"]-k*f3["se"])),1/(8*(f6["mean"]+k*f6["se"])))
    assert working["short_neutral"]<.5<working["long_neutral"]
    return dict(point=central,joint_working=working)


if __name__=="__main__":
    exact=[integrated_bins(c) for c in (20,32,44)]
    quadrature=[experiment(n) for n in (95,191,383)]
    result=dict(integrated=exact,quadrature=quadrature,four_dimensional_center=center_flux_check())
    for k in (1,2,4,8,16):
        assert abs(exact[0]["partitions"][k]["upper"]-exact[-1]["partitions"][k]["upper"])<1e-12
        assert abs(exact[-1]["partitions"][k]["center"]-quadrature[-1]["partitions"][k]["center"])<1e-5
    Path(__file__).with_suffix(".json").write_text(json.dumps(result,indent=2)+"\n")
    for k,row in exact[-1]["partitions"].items():print(k,row)
    print("true slope and purity",exact[-1]["slope"],exact[-1]["purity"])
