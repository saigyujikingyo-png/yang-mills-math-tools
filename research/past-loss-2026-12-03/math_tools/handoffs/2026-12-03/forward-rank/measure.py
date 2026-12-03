"""Same-source forward rank. Signed chain averages. No selection of moments or seeds."""
from fractions import Fraction as Q
from pathlib import Path
import json,sys
import numpy as np
from scipy.stats import t
from scipy.special import stdtrit
here=Path(__file__).resolve().parent
scale=10**14
def error(side):
    b,p,h,end={4:(8,Q(58,100),Q(43,100),224),6:(6,Q(67,100),Q(27,100),132)}[side]
    assert p>Q(1,2) and (1+h*h)<p*(1+h)**2
    return 2*h**((end-3)//b)
def interval(a,alpha):
    crit=t.isf(alpha,len(a)-1)
    assert abs(crit+stdtrit(len(a)-1,alpha))<1e-10
    z=a.mean(axis=0)
    s=a.std(axis=0,ddof=1)/np.sqrt(len(a))
    ans=dict(critical=crit,mean=z,se=s,cold=a[::2].mean(axis=0),hot=a[1::2].mean(axis=0))
    return ans,z-crit*s,z+crit*s
def one(a,L):
    v=a[...,0]-a[...,1]
    q=v.mean(axis=1)
    assert q.shape==(48,5)
    if L<8:
        d,lo,hi=interval(q[:,:4],.02/14)
        E=error(L)
        ll=[Q(int(np.floor(j*scale)),scale)-E for j in lo]
        uu=[Q(int(np.ceil(j*scale)),scale)+E for j in hi[:3]]
        l0,l1,l2,l3=[max(Q(0),j) for j in ll]
        u0,u1,u2=uu
        d0=l0*l2-u1**2
        d1=l1*l3-u2**2
        C=Q(319,8)/Q('2.299188')**2
        budget=(C+u1)*u1-l0**2
        assert min(uu)>0 and budget>0
        via=max(d0,Q(0))**2/budget
        best=max(via,d1)
        result=dict(thermal_error=E,lower=ll,upper=uu,initial=d0,direct=d1,
                    inverse_budget=budget,via=via,best=best,
                    two_word_ratio=best**2/((u1+u2)**2*(Q(25,8)/Q('2.299188')**2)*(u0+u1)*2))
        if d0>0:result['all_n_base']=d0/budget
    else:
        a,b,c,e=q[:,1:].T
        d,lo,hi=interval(np.stack([a+3*c,b+e,c],axis=1),.05/6)
        A,B,C=[int(j) for j in np.floor(scale*np.array([lo[0],-hi[1],lo[2]]))]
        J=Q(max(A,0)*max(C,0)-B**2,scale**2)
        result=dict(corner=[A,-B,C],J=J,forward_det=J/2)
    d['full_values']=result
    return d
def cast(o):
    if isinstance(o,Q):return dict(exact=str(o),display=float('%.12g'%float(o)))
    if isinstance(o,dict):return {k:cast(v) for k,v in o.items()}
    if isinstance(o,np.ndarray):return cast(o.tolist())
    if isinstance(o,list):return [cast(v) for v in o]
    if isinstance(o,float):return float('%.12g'%o)
    return o
def report(sides):
    out={}
    for L in sides:
        z=np.load(here/('box%d.npz'%L),allow_pickle=False)['x']
        assert z.shape==(48,48,2,5,3) and np.array_equal(z[:,:,0,0],z[:,:,1,0])
        out[str(L)]=dict(arms=one(z[:,:,1],L),raw_diagnostic=one(z[:,:,0],L))
    return cast(out)
if __name__=='__main__':
    print(json.dumps(report([int(i) for i in sys.argv[1:]] or [4,6,8,12]),indent=2))
