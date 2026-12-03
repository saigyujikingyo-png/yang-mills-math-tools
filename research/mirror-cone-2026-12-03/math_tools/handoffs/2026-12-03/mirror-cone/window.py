"""A fixed gapped spectrum and trace-angle diagnostics."""
import json,math,numpy as np
from scipy.special import logsumexp
def main():
    vals=[]
    for j in range(1,13):
        k=np.arange(1,61,dtype=float);T=2*4**j;h=2**j
        # A common e^-T cancels from the ratio, remove it first.
        f=[logsumexp(-2.**k-(T+r*h)*2.**(-k)) for r in range(3)]
        vals.append(math.exp(f[1]-(f[0]+f[2])/2))
    a=math.exp(-1.);rho=(a+math.sqrt(a))/math.sqrt(2*(a*a+a))
    assert abs(vals[-1]-rho)<1e-11 and rho<.98
    rng=np.random.default_rng(231201)
    for j in range(180):
        r=np.sort(rng.uniform(size=5));r[0]=0;r[-1]=1
        E=rng.normal(size=6)
        m=np.exp(-E[:,None]*r[None,:])
        m/=np.linalg.norm(m,axis=0)
        v=m[:,0];d=v@m[:,-1]
        assert min(v@m)>=d-1.e-14
        h=rng.uniform(size=(5,8));W=h@h.T
        S=m@W@m.T;S/=np.trace(S)
        assert v@S@v>=d*d-1.e-13
        Q=np.linalg.qr(rng.normal(size=(6,4)))[0]
        A=Q@Q.T;eta=v@A@v
        lower=max(0.,d*math.sqrt(eta)-math.sqrt((1-d*d)*(1-eta)))**2
        assert np.trace(A@S)>lower-1.e-12
        t=m[:,-1]-v*d
        assert abs(t@v)<1.e-12 and np.linalg.norm(t)>1.e-9
    print(json.dumps(dict(sparse=[round(x,9) for x in vals],
        limit=round(rho,9),gram_tests=180,physical_bound=False),indent=2))
if __name__=='__main__':main()
