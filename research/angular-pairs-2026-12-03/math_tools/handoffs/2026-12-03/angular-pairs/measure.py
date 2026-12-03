"""Same thermal signal at both ends, common frozen weights, multiple boxes."""
import json, math
from pathlib import Path
from fractions import Fraction as Q
import numpy as np
from scipy.stats import t
from scipy.special import stdtrit
here=Path(__file__).resolve().parent
X=np.array([[28200,1090],[60,1090]])/10**6
S=np.array([[1,-19/500],[0,1]])
def row(z):
    c,b,e=z.T
    v=c-b
    D=np.array([[c[2],c[3]],[c[3],c[4]]])
    G=np.array([[v[0],v[4]],[v[4],v[0]]])
    L=np.array([[v[1],v[2]],[v[3],v[2]]])
    direct=np.array([[v[2],v[3]],[v[3],v[4]]])
    paid=L.T@X+X.T@L-X.T@G@X
    return np.array([S.T@(paid-D/64)@S, S.T@(direct-D/64)@S, D,G,L,direct,paid])
def scalar(z,x,y):
    c0,b0,e0,c1,b1,e1,c2,b2,e2,c3,b3,e3,c4,b4,e4=z
    u,v=x-Q(19,500)*y,y
    m,n=(28200*u+1090*v)/10**6,(60*u+1090*v)/10**6
    return (2*m*(u*(c1-b1)+v*(c2-b2))+2*n*(u*(c3-b3)+v*(c2-b2))
            -(m*m+n*n)*(c0-b0)-2*m*n*(c4-b4)-(u*u*c2+2*u*v*c3+v*v*c4)/64)
def independent(z):
    a=scalar(z,1,0)
    b=scalar(z,0,1)
    return [a,b,(scalar(z,1,1)-a-b)/2]
def corner(r,critical):
    mu=r.mean(axis=0)
    se=r.std(axis=0,ddof=1)/math.sqrt(len(r))
    l,b=np.diag(mu-critical*se)
    u=abs(mu[0,1])+critical*se[0,1]
    t0,t1,z=math.floor(l*1e14),math.floor(b*1e14),math.ceil(u*1e14)
    det=t0*t1-z*z
    least=np.linalg.eigvalsh([[l,-u],[-u,b]])[0]
    return dict(mean=mu,se=se,cold=r[::2].mean(axis=0),hot=r[1::2].mean(axis=0),
                guarded=[t0,t1,z],passed=bool(t0>0 and t1>0 and det>0),least=least)
def case(a):
    n=len(a)
    critical=t.isf(.05/8,n-1)
    assert abs(critical+stdtrit(n-1,.05/8))<1e-10
    test=np.array([row(q) for q in a.reshape(-1,5,3)])
    weights=np.array([independent(q) for q in np.eye(15,dtype=int).tolist()],dtype=float)
    r=a.reshape(-1,15)@weights
    assert np.max(abs(r-test[:,0,[0,1,0],[0,1,1]]))<1e-15
    y=test.reshape(n,48,7,2,2).mean(axis=1)
    result=corner(y[:,0],critical)
    m=r.reshape(n,48,3).mean(axis=1)
    assert np.max(abs(m.mean(axis=0)-result['mean'][[0,1,0],[0,1,1]]))<1e-16
    assert np.max(abs(np.linalg.norm(m-m.mean(axis=0),axis=0)/math.sqrt(n*(n-1))
                      -result['se'][[0,1,0],[0,1,1]]))<1e-16
    return dict(critical=critical,test=result,direct_diagnostic=corner(y[:,1],critical),
                means_D_G_L_target_test=y[:,2:].mean(axis=0),mean=a.mean(axis=(0,1)))
def report():
    out={}
    for side in (8,12):
        a=np.load(here/('box%d.npz'%side),allow_pickle=False)['x']
        assert a.shape==(48,48,2,5,3) and np.array_equal(a[:,:,0,0],a[:,:,1,0])
        out[str(side)]=dict(arms=case(a[:,:,1]),raw=case(a[:,:,0]))
    return out
def reduce(o):
    if isinstance(o,dict):return {k:reduce(v) for k,v in o.items()}
    if isinstance(o,np.ndarray):return reduce(o.tolist())
    if isinstance(o,list):return [reduce(v) for v in o]
    if isinstance(o,float):return float('%.10g'%o)
    return o
if __name__=='__main__':print(json.dumps(reduce(report()),indent=2))

