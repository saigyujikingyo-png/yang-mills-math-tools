"""Check weighted derivative, ordered Gaussian upgrades and deletion."""
import numpy as np
from itertools import permutations, product


def mixtures():
    rng = np.random.default_rng(602)
    u,w = np.polynomial.hermite_e.hermegauss(128)
    w /= w.sum()
    for i in range(60):
        x = rng.uniform(-1.55,1.55,(7,))
        p,q = rng.dirichlet(np.ones(7),2)
        L = np.exp(np.outer(u,x)-x*x/2)
        P,Q = L@p,L@q
        R = np.max(abs(x))
        A = np.array([w@((L@((p-q)*x**j))**2/(P+Q)) for j in range(9)])
        assert (A[1:-1]**2<=A[:-2]*(A[2:]+(1+R**2)*A[1:-1])+1e-10).all()
        assert A[0]<=2*w@(P*np.log(P/Q))+1e-12
        assert w@(P*((L@(p*x))/P-(L@(q*x))/Q)**2)<=16*A[1]+32*R*R*A[0]+1e-10
        for k in range(2,9):
            assert A[1]<=(k-1)*(1+R**2)*A[0]+R**2*2**(1/k)*A[0]**(1-1/k)+1e-10


def path():
    u,w = np.polynomial.hermite_e.hermegauss(54)
    w /= w.sum()
    w = np.outer(w,w)
    ys = np.array(list(product([-.8,1.],repeat=2)))
    prior = np.array([[.5,4.],[3.,1.],[1.,.5],[2.,6.]])/18
    def law(t):
        f,g = (np.exp(np.sqrt(t[i])*np.outer(u,ys[:,i])-t[i]*ys[:,i]**2/2) for i in range(2))
        def joint(p):
            return np.stack([(f*r)@g.T for r in p.T],axis=-1)
        L = joint(prior)
        M = L.sum(-1)
        I = (w[:,:,None]*L*np.log(L/(M[:,:,None]*prior.sum(0)))).sum()
        def diff(i):
            A = joint(prior*ys[:,i,None])
            return (w[:,:,None]*L*(A/L-(A.sum(-1)/M)[:,:,None])**2).sum()
        return I,np.array([diff(0),diff(1)])
    z,d = np.polynomial.legendre.leggauss(16)
    for a,b in [(0,.8),(.2,.55),(.32,.98)]:
        cost = 2*(law([b,b])[0]-law([a,a])[0])
        t = a+(b-a)*(z+1)/2
        sync = [sum(law([x,x])[1]) for x in t]
        assert abs(cost-np.dot(sync,d)*(b-a)/2)<2e-9
        for order in permutations(range(2)):
            values = []
            for x in t:
                s = [a,a]
                v = 0
                for i in order:
                    s[i] = x
                    v += law(s)[1][i]
                    s[i] = b
                values.append(v)
                assert v<=8*cost/(-np.expm1(-8*(b-x)))+1e-10
            assert abs(cost-np.dot(values,d)*(b-a)/2)<2e-9


if __name__ == "__main__":
    mixtures()
    path()
    for m in range(2,9):
        for i in range(m):
            h = {}
            for x in product((0,1),repeat=m):
                h.setdefault(x[:i]+x[i+1:],set()).add(sum(x)%2)
            assert all(a=={0,1} for a in h.values())
    print("SW: 60 derivative recursions, 3 synchronous intervals, 6 ordered paths, 35 parity deletions.")

