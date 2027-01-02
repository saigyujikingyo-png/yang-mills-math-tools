"""LT: two-source Gaussian observation with asymmetric latent boundary."""
import numpy as np
from math import exp

def check(t,n=52):
    u,w=np.polynomial.hermite_e.hermegauss(n)
    w/=w.sum()
    G=np.stack(np.meshgrid(u,u),axis=-1).reshape(-1,2)
    Y=np.array([[-.72,-.51],[-.35,.46],[.73,-.81],[.56,.94]])
    P=np.array([[1.,6.],[3.,1.],[5.,2.],[2.,4.]])/24
    mass=P.sum(1)[:,None]*np.outer(w,w).reshape(1,-1)
    z=t*Y[:,None,:]+np.sqrt(t)*G
    def inc(s):
        logw=s@Y.T-t*(Y*Y).sum(1)/2
        W=np.exp(logw-logw.max(-1,keepdims=True))
        pr=W@P
        mu=(W@(Y[:,0,None]*P))/pr
        a=pr/pr.sum(-1,keepdims=True)
        m=(a*mu).sum(-1,keepdims=True)
        val=(a*(mu-m)**2).sum(-1)
        # half the squared difference for two independent posterior replicas
        assert np.max(abs(val-a[:,:,0]*a[:,:,1]*(mu[:,:,0]-mu[:,:,1])**2))<1e-12
        return (mass*val).sum()
    for j in range(2):
        delta=np.eye(2)[j]
        r=.0005
        lap=t*(inc(z+r*delta)+inc(z-r*delta)-2*inc(z))/r**2
        perturb=lambda u:inc(z+np.sqrt(t)*(np.sqrt(u)-1)*G*delta)
        deriv=(perturb(1+r)-perturb(1-r))/r
        base=mass
        mass=base*(G[:,j]**2-1)
        score=inc(z)
        mass=base
        assert abs(score-lap)<1.e-7 and abs(score-deriv)<1.e-7

def propagation():
    # M'=-2 Lambda M - b. Pick terminal value, integrate backwards.
    for a in (.25,.71,1.2):
        for beta in (1.,2.,3.5):
            for c in (.4,.8,.95):
                b=.004
                end=beta+1
                M=lambda t:(.1+b/(2*a))*exp(2*a*(end-t))-b/(2*a)
                avg=(.1+b/(2*a))*np.expm1(2*a)/(2*a)-b/(2*a)
                assert M(c*beta)<=exp(2*a*(end-c*beta))*(avg+b*(end-c*beta))
if __name__=="__main__":
    for t in (.05,.35,.75,1.,1.4): check(t)
    propagation()
    print("LT: 10 second-order Gaussian identities and frozen variance derivatives, 27 high-band controls.")
