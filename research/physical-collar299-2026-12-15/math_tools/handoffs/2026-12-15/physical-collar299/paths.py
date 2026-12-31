"""Recompute F1-13 and W1-10 with finite full conditionals."""
from fractions import Fraction as F
from itertools import product
from math import comb, log, exp
import numpy as np

rng = np.random.default_rng(309929)
power = np.linalg.matrix_power
log2 = log(2.)
trials = dict()


def eq(x, y, tol=5.e-9):
    dev = np.max(np.abs(np.asarray(x)-np.asarray(y)))
    assert dev < tol, dev


def kl(p, q):
    ok = p>0.
    assert np.all(q[ok]>0.)
    return np.sum(p[ok]*np.log(p[ok]/q[ok]))


def projection(pi, x):
    p = pi*(x[:,None] == x)
    return p/p.sum(1)[:,None]


def mi_joint(mass):
    return kl(mass, np.outer(mass.sum(1), mass.sum(0)))


def probs(x):
    z = np.bincount(x)
    f = np.eye(len(z))[x]
    return f


def string(t, identity):
    r = identity
    for p in t:
        r = r@p
    return r


def run_paths():
    groups = 0
    for shape in ((2,2,2),(3,3,2),(2,2,3),(4,3,3)):
        labels = np.array(list(product(*(range(x) for x in shape))))
        n = len(labels)
        for repeat in range(25):
            m = 1+repeat%5
            p = np.exp(rng.uniform(-4,4,(n,2+m)))
            p /= p.sum()
            mu,pi = p.sum(0),p.sum(1)
            info = mi_joint(p)
            theta = p/(pi[:,None]*mu)
            block = [labels[:,0], labels[:,1], labels[:,2], labels[:,0]]
            if repeat%2:
                block[0] = labels[:,0]*shape[2]+labels[:,2]
            budgets = []
            for g in block:
                budgets.append(info-mi_joint(probs(g).T@p))
            C = sum(budgets)
            for j in (2,4):
                kernels = [projection(pi,g) for g in block[:j]]
                U = string(kernels, np.eye(n))
                u = U/pi
                assert np.all(u>0)
                k = (u*u)@pi
                rev = string(kernels[::-1], np.eye(n))
                eq(U@rev/pi, (u*pi)@u.T)
                eq((U@rev/pi).diagonal(), k)
                if j == 2:
                    X,Y = [probs(z) for z in block[:2]]
                    mass = (X.T*pi)@Y
                    ratio = mass/np.outer(mass.sum(1),mass.sum(0))
                    eq(u, X@ratio@Y.T)
                c = di = dj = br = logu = cond = w9 = w8 = w1 = 0.
                for v in range(len(mu)):
                    py = p[:,v]/mu[v]
                    hh = [projection(py,g) for g in block[:j]]
                    costs = [kl(py[:,None]*f,py[:,None]*g) for f,g in zip(hh,kernels)]
                    V = string(hh, np.eye(n))
                    eq(py@V,py)
                    X = py[:,None]*V
                    condcost = kl(X,py[:,None]*U)
                    bridge = sum(costs)-condcost
                    assert bridge > -1.e-10
                    cv = sum(costs)
                    c += mu[v]*cv
                    br += mu[v]*bridge
                    logu += mu[v]*np.sum(X*np.log(u))
                    cond += mu[v]*mi_joint(X)
                    dj += mu[v]*kl(X, (py/k)[:,None]*u*u*pi)
                    di += mu[v]*np.sum(py*np.log(k))
                    for t in (.01,1.,12.):
                        q = np.sum(X*np.log1p(t*theta[:,v]/u))
                        assert q <= cv+log(1+t)+1e-9
                        z = np.sum(X*np.log1p(t*np.sqrt(theta[:,v]/k[:,None])))
                        assert z <= cv+log(1+t)+1e-9
                        YY = (V/py)@V.T*py[:,None]*py
                        ww = np.sqrt(np.outer(k,k))
                        assert np.sum(YY*np.log1p(t*theta[:,v]/ww)) <= 2*cv+log(1+t)+1e-9
                    b = .4+repeat/10
                    w9 += mu[v]*np.sum(X*np.clip(np.log(u),0,b))
                    w8 += mu[v]*np.sum(py*np.minimum(b,np.log(k)))
                    w1 += mu[v]*np.sum(YY*np.minimum(b,np.log(ww)))
                    groups += 1
                eq(c, sum(budgets[:j]))
                eq(info,c+logu-cond-br)
                eq(2*c+di-info,cond+2*br+dj)
                if j==2:
                    eq(w9,np.sum(mass*np.clip(np.log(ratio),0,b)))
                else:
                    eq(c,C)
                inc = np.sum(p*np.clip(np.log(theta),0,b))
                assert inc <= min(c+w9+log2,2*c+w8+2*log2,2*c+w1+log2)+1e-9
    print("W1-10 conditional path tables",groups)


def only_order():
    # On the line, one product of two parity heat baths has range two
    # per pair of half steps. Middle and far ends are in the same state space.
    n = 8
    Y = np.array(list(product((0,1),repeat=n)))
    X = 2*Y-1
    I, J = probs(Y[:,0]),probs(Y[:,-1])
    a, b = [Y[:,j::2]@(2**np.arange(n//2)) for j in range(2)]
    for trial in range(18):
        p = np.exp((X[:,:-1]*X[:,1:])@rng.uniform(.45,1.2,n-1)+X@rng.uniform(-.2,.2,n))
        p /= p.sum()
        pi,mu = p@I,p@J
        E = projection(p,a)
        O = projection(p,b)
        K = E@O@E
        P = K*np.sqrt(np.outer(p,1/p))
        # independent test of positivity and nonnegativity, including zero roots
        eq(P,P.T)
        assert P.min() >= 0.
        vals,Q = np.linalg.eigh(P)
        assert vals.min()>-1.e-9
        vals = np.clip(vals,0.,1.)
        phi = I/pi-1.
        YJ = J/mu-1.
        pp = Q.T@(np.sqrt(p)[:,None]*phi)
        D = (YJ.T*p)@phi
        row = (D*D).T@mu
        for j in range(4):
            eq((YJ.T*p)@power(K,j)@phi,D)
        miss = np.linalg.norm((YJ.T*p)@power(K,4)@phi-D)
        assert miss>1.e-7
        m=3
        for t in (2,5,20,36):
            k = (pp*pp).T@(vals**(2*t+2))
            q = sum(comb(2*t,h) for h in range(2*t+1) if abs(h-t)>m-1)/4**t
            err = (YJ.T*p)@power(K,t+1)@phi-D
            bound = 2*q*np.sqrt((pp*pp).T@(vals**2))
            assert np.all(np.sqrt((err*err).T@mu)<=bound+1e-9)
            assert np.all(np.sqrt(row)<=np.sqrt(k)+bound+1e-9)
        for ls in ((1,),(1,1),(2,)):
            v = vals**2
            for j in ls:
                v /= 1+2*j*(j+1)/3*(1-vals**2)
            full = pp.T@(v[:,None]*pp)-D.T@(mu[:,None]*D)
            assert np.linalg.eigvalsh(full).min()>-1.e-9
            assert np.all(row <= (pp*pp).T@v+1e-9)
        assert np.sum(pi*((np.log1p((pp*pp).T@v))))+1e-10 >= mi_joint((I.T*p)@J)
    print('F3 through F9',trial+1,'inhomogeneous lines with next-step failure')


def polynomials():
    count = 0
    for m in range(1, 60):
        theta = F(2*m*(m+1),3)
        for i in range(101):
            z = F(i,100)
            old, q = F(1), (4*z-1)/3
            for n in range(1,m):
                old, q = q, ((4*z-2)*(2*n+1)*q-(2*n-1)*old)/(2*n+3)
            assert q*q*(1+2*theta*(1-z))<=1
            assert q*q*(1+theta*(1-z*z))<=1
            count += 1
        for k in range(1,7):
            for h in (1,2,5,10,27,61):
                cdf = sum(F(comb(j+k-1,k-1))*theta**j/(1+theta)**(j+k) for j in range(h))
                assert cdf <= min(1,(h/(1+theta))**k)
    print('F8 rational polynomial checks',count,'and',59*6*6,'random-time tails')


def stoplaw():
    def stopped(x,b,h):
        out = []
        for i in range(len(x)):
            if x[i] > h:
                return i
            out.append(i)
        return len(out)

    for n in range(2,9):
        X = np.array(list(product(range(2),repeat=n)),dtype=int)
        for repeat in range(9):
            p = np.exp(rng.uniform(-2,2,(len(X),3)))
            p /= p.sum()
            p0 = p.sum(1)
            b = .05+.2*repeat
            inc = np.log(p/np.outer(p0,p.sum(0)))
            v = np.sum(p*np.clip(inc,0,b))
            cost = np.zeros((len(X), n))
            for j in range(n):
                gr = X[:,:j]@(2**np.arange(j))
                for g in np.unique(gr):
                    idx = gr==g
                    c = (probs(X[idx,j]).T@p[idx])/p0[idx].sum()
                    cost[idx, j] = mi_joint(c)
            total = cost.cumsum(1)
            R = total[:,-1]
            eq(p0@R, mi_joint(p))
            assert v <= 1+(p0@np.minimum(b,R))/(1-exp(-1))
            for h in np.arange(11)*b/10:
                groups = {}
                for i,x in enumerate(X):
                    end = stopped(total[i],b,h)
                    groups.setdefault(tuple(x[:end]),[]).append(i)
                paid = sum(p0[idx]@cost[idx,:len(g)].sum(1) for g,idx in groups.items())
                compressed = np.stack([p[idx].sum(0) for idx in groups.values()])
                eq(paid,mi_joint(compressed))
                assert paid<1.e-10+p0@np.minimum(R,h)
                assert v<=1+paid+b*p0[R>h].sum()+1e-10
            x = np.minimum(b,R)
            # analytic integral of the randomized stopping rule
            mass = np.expm1(x/b)/np.expm1(1.)
            rent = ((x-b)*np.exp(x/b)+b)/np.expm1(1.)+x*(1-mass)
            eq(rent+b*mass,x/(1-exp(-1)))
    seq = []
    for j in (4,16,64,256,1024):
        p = 1/j
        n = j*j
        num = (1-(1-p)**n)**2*(1-1/(j+1))
        # Use the truncated geometric survival sum for E min(pH,1)
        den = 1-(1-p)**j
        seq.append(num/den)
    assert all(t<u for t,u in zip(seq, seq[1:]))
    eq(seq[-1],1/(1-exp(-1)),.003)
    print('F12-13 stopped prefix tests',7*9*11,'erasure ratio',seq[-1])


def charged_diagonal():
    # A finite weighted graph Laplacian conjugated to counting measure.
    cnt = 0
    for n in (3,6,16):
        for trial in range(16):
            p = np.exp(rng.uniform(-4,4,(n,4)))
            p /= p.sum()
            pi, mu = p.sum(1),p.sum(0)
            Y = rng.uniform(.01,1,(n,n))
            X = (Y+Y.T)/2
            H = (np.diag(X.sum(1))-X)/np.sqrt(np.outer(pi,pi))
            e,Q = np.linalg.eigh(H)
            eq(e[0],0.)
            for s in (.0001,.02,.6):
                k = (Q**2@np.exp(-s*e))/pi
                for j in range(4):
                    f = np.sqrt(p[:,j]/mu[j])
                    i = 2*np.log(f/np.sqrt(pi))
                    bill = s*f@H@f
                    h = rng.uniform(.01,.99,n)
                    entropy = lambda a : -a*np.log(a)-(1-a)*np.log1p(-a)
                    v = f**2@h
                    assert f**2@(h*(i-np.log(k)))<=bill+entropy(v)-f**2@entropy(h)+1.e-9
                    z = np.log1p(np.exp(i)/k)
                    for d in (2,5,11):
                        P = (Q*np.exp(-s*e/d))@Q.T
                        R = np.sqrt(np.outer(np.exp(z/d),np.exp(z/d)))
                        T = P*R
                        assert (f@T@f)**d-1<=np.trace(power(T,d))-sum(np.exp(-s*e))+1e-8
                        assert np.trace(power(T,d))-sum(np.exp(-s*e))<=1+1e-8
                        cnt += 1
    print('D3-5 finite spectral checks',cnt)


if __name__ == '__main__':
    run_paths()
    only_order()
    polynomials()
    stoplaw()
    charged_diagonal()
