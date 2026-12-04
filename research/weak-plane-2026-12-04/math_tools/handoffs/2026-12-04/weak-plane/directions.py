"""Cross-chain signed Gram and the full continuum of real two-word directions."""
import numpy as np
from numpy.polynomial import Polynomial

def analyze(c,d,tri,w):
    n=len(d)
    def gram(v,b,h):
        m=len(b)
        total=np.outer(v.sum(0),v.sum(0))-v.T@v
        cc=total[(0,0,1),(0,1,1)]
        return (cc-b.sum()*h.sum(0)+b@h)/(m*(m-1))
    f=gram(c,d,tri)
    dels=np.array([gram(np.delete(c,i,0),np.delete(d,i),np.delete(tri,i,0)) for i in range(n)])
    cov=np.cov(dels.T)*(n-1)**2/n
    ev=np.linalg.eigvalsh(cov)
    if ev[0]<=0: raise ArithmeticError("rank-deficient jackknife: treat its nullspace separately")
    bound=float(np.sqrt(f@np.linalg.solve(cov,f)))
    p=Polynomial([f[0],2*f[1],f[2]])
    q=Polynomial([cov[0,0],4*cov[0,1],2*cov[0,2]+4*cov[1,1],4*cov[1,2],cov[2,2]])
    stat=2*p.deriv()*q-p*q.deriv()
    new=stat.coef.copy()
    scale=max(abs(new))
    while len(new)>1 and abs(new[-1])<=scale*1e-13:new=new[:-1]
    roots=Polynomial(new/scale).roots() if scale else []
    candidates=[(float(f[2]/np.sqrt(cov[2,2])),[0.,1.]),(float(f[0]/np.sqrt(cov[0,0])),[1.,0.])]
    for r in roots:
        if abs(r.imag)<1e-7:
            t=float(r.real);v=np.array([1.,2*t,t*t])
            candidates.append((float(f@v/np.sqrt(v@cov@v)),[1.,t]))
    best=max(candidates,key=lambda x:x[0])
    angle=np.linspace(0,np.pi,2401)
    stencil=np.array([np.cos(angle)**2,np.sin(2*angle),np.sin(angle)**2])
    brute=np.max(f@stencil/np.sqrt(np.sum(stencil*(cov@stencil),axis=0)))
    assert brute<=best[0]+2e-7 and best[0]<=bound+1e-9
    # A single compatible tuple suffices to stop every uniform positive assertion based
    # only on these componentwise intervals. This tests the relaxation, not the true law.
    se=lambda a:a.std(0,ddof=1)/np.sqrt(n)
    lo=c.mean(0)-4*se(c)-1e-9;hi=c.mean(0)+4*se(c)+1e-9
    nearest=np.clip(0,lo,hi);du=d.mean()+4*se(d)+1e-9
    he=tri.mean(0);hr=4*se(tri)+1e-9
    off=np.clip(0,he[1]-hr[1],he[1]+hr[1])
    mat=np.array([[he[0]+hr[0],off],[off,he[2]+hr[2]]])
    wm=w.mean(0);ww=np.array([[wm[0],wm[1]],[wm[1],wm[2]]])
    return {"joint_signed_gram":f.tolist(),"jackknife_covariance":cov.tolist(),
            "upper_standardized_for_every_direction":bound,"max_signed_standard_errors":best[0],
            "candidate_basis_coefficients":best[1],"rectangle_feasible_no_gate":bool(du>0 and
                np.linalg.eigvalsh(du*mat-np.outer(nearest,nearest))[0]>=0 and
                np.linalg.eigvalsh(ww-mat)[0]>=0),"control_C":nearest.tolist(),
            "control_D":float(du),"control_H":mat.tolist()}

def schur(c,w):
    def val(cc,ww):
        mean=cc.mean(0);g=ww.mean(0)
        return float(mean[1]-mean[0]*g[1]/g[0])
    n=len(c)
    d=np.array([val(np.delete(c,i,0),np.delete(w,i,0)) for i in range(n)])
    return [val(c,w),float(d.std(ddof=1)*(n-1)/np.sqrt(n))]
