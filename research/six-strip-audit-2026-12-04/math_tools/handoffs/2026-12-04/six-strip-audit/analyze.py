"""Working intervals on whole chains and a signed lower bound for the actual filtration."""
from math import sqrt
from pathlib import Path

import numpy as np
from scipy.stats import t as student

HERE=Path(__file__).resolve().parent
BLEND=np.array([1.,-44.,256.])/256
SOURCE_MAX=2*sqrt(216)
READER_MAX=12.
COST_RISK=.02/12
HIST_FOUR_A=2.752611e-7
HIST_FOUR_H=91.4789e-6
HIST_FOUR_C=37.199e-6

def heat6(j):
    return .256**(j//6)*.797**(j%6)

def interval(values,risk,pad=0.,upper=False):
    values=np.asarray(values)
    n=len(values)
    m=float(values.mean())
    s=float(values.std(ddof=1)/sqrt(n))
    t=student.ppf(1-risk/(1 if upper else 2),n-1)
    return dict(mean=m,se=s,low=None if upper else float(np.nextafter(m-t*s-pad,-np.inf)),
                high=float(np.nextafter(m+t*s+pad,np.inf)),risk=risk,
                cold=float(values[::2].mean()),hot=float(values[1::2].mean()))

def distance(lo,hi):
    return max(0.,lo,-hi)

def mul(x,y):
    a=[u*v for u in x for v in y]
    return min(a),max(a)

def hist_proof(first,alpha,cap,H,C,G,K,B,U,endpoint):
    # H,C,G,K,B are intervals; cap and U are conservative upper endpoints.
    if min(cap,G[0],B[0])<=0 or U<0:
        return {"status":"unusable input","net_lower":0.,"threshold_cap":None}
    ratio=(min(K[0]/G[0],K[0]/G[1]),max(K[1]/G[0],K[1]/G[1]))
    # A positive second factor allows H,C with lower endpoints only (the four-grid row).
    slope=(.5-ratio[1],.5-ratio[0])
    if first and (slope[0]<=0 or H[0]<0):
        raise ArithmeticError("a new four-grid upper on the signed source would be required")
    if first:
        corr= C[0]+slope[0]*H[0]
        cabs=max(0.,corr)
    else:
        change=mul(slope,H)
        cabs=distance(C[0]+change[0],C[1]+change[1])
    hmin=H[0] if first else distance(*H)
    a0=hmin*hmin/G[1]
    aperp=cap-a0
    kvar=distance(*K)**2/G[1]
    kmax=max(abs(v) for v in K)**2/G[0]
    blo,bhi=B[0]-kmax,B[1]-kvar
    offset=(K[0]-alpha*G[1],K[1]-alpha*G[0])
    dup=U-distance(*offset)**2/G[1]+endpoint
    if aperp<0 or bhi<=0 or dup<0 or cabs*cabs>aperp*bhi+1.e-16:
        return {"status":"inconsistent input","net_lower":0.,"threshold_cap":None}
    threshold=a0+cabs*cabs/dup if dup>0 else None
    delta=max(0.,cabs*sqrt(max(0.,blo-dup))-sqrt(max(0.,dup*(aperp*bhi-cabs*cabs))))/bhi
    direct=max(0.,cabs-sqrt(aperp*dup))/sqrt(bhi)
    delta=max(delta,direct)
    # Only the numerator was deflated. Keep the original source normalization.
    return {"status":"ok","H2_over_G_lower":a0,"A_perp_upper":aperp,"B_perp_low":blo,"B_perp_high":bhi,
            "signed_absolute_lower":cabs,"projected_residual_squared_upper":dup,
            "threshold_cap":threshold,"absolute_gain_lower":delta**2,"net_lower":delta**2/cap}

def six_data(path):
    with np.load(path,allow_pickle=False) as z:
        ids,arms,planes=(z[k] for k in ("ids","arms","planes"))
    assert ids.shape==(24,12,2) and len(set(map(tuple,ids.reshape(-1,2))))==24*12
    assert arms.shape==(24,12,48,5,3) and planes.shape==(24,12,48,3,2,6)
    assert np.isfinite(arms).all() and np.isfinite(planes).all()
    left=np.roll(arms,1,axis=2)[:,:,:,[4,3,2],:]
    right=arms[:,:,:,:3,:]
    lm=np.einsum("cfbjn,j->cfbn",left,BLEND)
    rm=np.einsum("cfbjn,j->cfbn",right,BLEND)
    raw_norm=(lm*rm).mean(axis=(1,2,3))
    norm_from_six=np.zeros(24)
    for i in range(3):
        for j in range(i,3):
            pair=left[:,:,:,i,:]*right[:,:,:,j,:]
            if i!=j:
                pair=pair+left[:,:,:,j,:]*right[:,:,:,i,:]
            norm_from_six+=BLEND[i]*BLEND[j]*pair.mean(axis=(1,2,3))
    np.testing.assert_allclose(norm_from_six,raw_norm,atol=2e-17,rtol=0)
    wave=(lm+rm)[...,None]/2
    h,q=planes[:,:,:,:,0,:],planes[:,:,:,:,1,:]
    assert np.max(abs(h))<=12 and np.max(abs(q))<=12
    def avg(a):
        return a.reshape(len(a),-1).mean(axis=1)
    def stats(a, pad, upper=False):
        return interval(avg(a),COST_RISK,pad,upper)
    norm=interval(raw_norm,.02,2.e-9*np.abs(BLEND).sum()**2,True)
    cap=norm["high"]*(1+heat6(288))
    # For expectation of a signed source/reader pair, the complement path is retained.
    def cn(r):
        return (sum(abs(c)*SOURCE_MAX*r*(heat6(288-j)+heat6(288))
                    for j,c in enumerate(BLEND,1)) + 2.e-9*np.abs(BLEND).sum()*r/12)
    def single(r):
        return r*(2*heat6(288)+2.e-9)
    H=stats(wave*h,cn(12.))
    G=stats(h*h,single(12.**2))
    output={}
    A=cap
    for key,d,alpha in [("far",1,1/16),("near",0,1/4)]:
        qplus=np.roll(q,-d,axis=-1)
        qminus=np.roll(q,d+1,axis=-1)
        # Reflection averaging changes the estimator; each term is a genuine same-cut product.
        symq=(qplus+qminus)/2
        B=stats((qplus*qplus+qminus*qminus)/2,single(12.**2))
        K=stats(h*symq,single(12.**2))
        C=stats(wave*(symq-h/2),cn(18.))
        U=stats((qplus-alpha*h)*(qminus-alpha*h),single((12.*(1+alpha))**2),True)
        row={"H":H,"C":C,"G":G,"K":K,"B":B,"U":U}
        def iv(k):
            return (row[k]["low"],row[k]["high"])
        e=16*12.**2*heat6(192)
        corrected=hist_proof(False,alpha,A,iv("H"),iv("C"),iv("G"),iv("K"),iv("B"),U["high"],e)
        raw_C=(C["low"]+(.5-alpha)*H["low"],C["high"]+(.5-alpha)*H["high"])
        crude_error=sqrt(A*U["high"])+4*12*sqrt(A*heat6(192)) if min(A,U["high"])>0 else None
        direct=0. if crude_error is None else max(0.,distance(*raw_C)-crude_error)**2/(A*B["high"])
        output[key]={"rows":row,"alpha":alpha,"old_h_deflated":corrected,"separate_cauchy_lower":direct,
                     "instant_signed_before_old":list(raw_C),"double_endpoint_cost_cap":e}
    return {"source_circle":norm,"source_vacuum_cap":cap,"chains":24,"frames":288,"walls":13824,
            "maximum_design_union_risk":.055,"layouts":output}

def four_data(normal,cuts):
    normal=normal.mean(axis=1)[:,2:27].reshape(-1,5,5)
    assert normal.shape==(24,5,5)
    h2=normal[:,0,0];q2=normal[:,4,4]
    k=normal[:,0,4]
    np.testing.assert_allclose(h2,normal[:,1,1],rtol=0,atol=2e-13)
    heat=lambda j:.420**(j//8)*.898**(j%8)
    pad=128*heat(288)+1e-9
    # .005 two-sided equals two one-sided .0025; uppers of h2,q2 already paid upstream.
    G=interval(h2,.005,pad)
    B=interval(q2,.005,pad)
    K=interval(k,.005,pad)
    arms=cuts[...,4:].reshape(32,24,16,3,6)
    v=arms[...,1:3].mean(axis=-1)-cuts[...,0,None]/16
    cross=sum(v[...,i]*v[...,j] for i,j in ((0,1),(0,2),(1,2)))/3
    U=interval(cross.mean(axis=(1,2)),.008,1e-9+(8*17/16)**2*(heat(276)+heat(288)),True)
    def iv(v):return v["low"],v["high"]
    A=HIST_FOUR_A
    e=16*8**2*heat(192)
    cert=hist_proof(True,1/16,A,(HIST_FOUR_H,None),(HIST_FOUR_C,None),iv(G),iv(K),iv(B),U["high"],e)
    baseline=(HIST_FOUR_H-4*8*sqrt(A*heat(192)))**2/(A*G["high"])
    return {"joint_risk":.0685,"G":G,"B":B,"K":K,"U":U,
            "cert":cert,"old_lower":baseline,"sum_of_separate_lower_bounds":baseline+cert["net_lower"]}

def four_local():
    with np.load(HERE.parent/"translated-strip"/"frames.npz",allow_pickle=False) as s:
        normal=s["frames"]
    with np.load(HERE.parent/"sewn-source-norm"/"residual.npz",allow_pickle=False) as r:
        cuts=r["cuts"]
    return four_data(normal,cuts)
