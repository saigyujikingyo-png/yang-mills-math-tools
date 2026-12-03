"""Independent checks of the two spatial-path witnesses and of the two Gram signs."""
from fractions import Fraction as F
from itertools import combinations, product
from collections import defaultdict


# Real Laurent coefficients. Derivatives below are divided by i.
def one(k=0):
    return {(0,)*k:F(1)}


def add(*args):
    d = defaultdict(F)
    for a in args:
        for p,c in a.items():
            d[p] += c
    return {p:c for p,c in d.items() if c}


def scale(a, c):
    return {k:c*v for k,v in a.items() if c*v}


def mul(a, b):
    d = defaultdict(F)
    for p,v in a.items():
        for q,w in b.items():
            assert len(p) == len(q)
            d[tuple(i+j for i,j in zip(p,q))] += v*w
    return {p:c for p,c in d.items() if c}


def diff(a, i):
    return {p:c*p[i] for p,c in a.items() if p[i]}


def obs(a, i):
    return {tuple(n*int(i==j) for j in range(3)):c for (n,),c in a.items()}


def marginal(a, i):
    return {(p[i],):v for p,v in a.items() if sum(map(abs,p))==abs(p[i])}


def fourier():
    # Uniform circle. Density 1+cos(x-y)/2+cos(2(x-y))/5 >= 3/10.
    spectrum = {0:F(1), 1:F(1,4), 2:F(1,10)}
    A = {(-1,):F(1,2),(1,):F(1,2)}
    B = {(-2,):F(1,2),(2,):F(1,2)}
    phi, psi = add(A,B), A
    for k in (1,2,4):
        def K(a):
            return {p:c*spectrum[abs(p[0])]**k for p,c in a.items() if abs(p[0])<=2}
        def edge(i):
            return {tuple(n*(int(j==i)-int(j==i+1)) for j in range(3)):
                    spectrum[abs(n)]**k for n in range(-2,3)}
        rho = mul(edge(0),edge(1))
        u,v = K(phi), K(psi)
        def residual(i, multiplier):
            return mul(add(obs(phi,1), scale(obs(u,i),-multiplier)),
                       add(obs(psi,1), scale(obs(v,i),-1)))
        def witness(multiplier):
            return add(residual(2,multiplier),scale(residual(0,multiplier),-1))
        Z = witness(1)
        g = add(mul(u,v), K(K(mul(u,v))),
                scale(K(add(mul(psi,K(u)),mul(phi,K(v)))),-1))
        assert g and marginal(mul(Z,rho),0) == g
        assert all(not marginal(mul(diff(Z,i),rho),i) for i in range(3))
        # Changing just one fitted conditional by 1% destroys orthogonality.
        assert marginal(mul(diff(witness(F(101,100)),0),rho),0)
        # Equal eigenvalue check with a nontrivial off-diagonal harmonic.
        lam = spectrum[1]**k
        Y = add(scale(mul(obs(A,0),obs(A,1)),2/lam),
                scale(mul(obs(A,0),obs(A,0)),-1),
                scale(mul(obs(A,1),obs(A,1)),-1))
        h = add(mul(A,A),scale(K(mul(A,A)),-1))
        assert h and marginal(mul(Y,rho),0)==h==marginal(mul(Y,rho),1)
        assert all(not marginal(mul(diff(Y,i),rho),i) for i in range(3))
    print("exact circle witnesses, k=1,2,4; 1% substitution caught")


def cubature():
    # D4 roots divided by sqrt(2). Ordinary trace 2<a,d> is integral here.
    roots = []
    for i,j in combinations(range(4),2):
        for s,t in product((-1,1),repeat=2):
            roots.append(tuple(s*int(i==k)+t*int(j==k) for k in range(4)))
    assert len(roots)==24
    tr = [[sum(a*b for a,b in zip(x,y)) for y in roots] for x in roots]
    assert all(sum(x*x for x in row)==24 and sum(x**4 for x in row)==48 for row in tr)
    assert all(sum(tr[i][k]*tr[j][k] for k in range(24))==12*tr[i][j]
               for i,j in product(range(24),repeat=2))
    # Two positive central polynomial kernels on S^3. The independent
    # A and B paths have fundamental multiplier a. D has c and adjoint q.
    # The degree at each argument in the second-moment contraction is <=4.
    a,c,q = F(1,8), F(1,10), F(1,16)
    def kernel(p,b):
        w = [[(1+2*p*x+3*b*(x*x-1))/24 for x in row] for row in tr]
        assert all(min(row)>0 and sum(row)==1 for row in w)
        return w
    U, D = kernel(a,F(1,18)), kernel(c,q)
    # E[tr(A_0 D_0^-1) tr(A_1 D_1^-1) | D_0,D_1] without preusing a.
    cond = [[sum(U[x][y]*tr[y][j] for y in range(24)) for j in range(24)]
            for x in range(24)]
    lam,mu,nu = a*c, a*a, a*a*q
    Q = L = F(0)
    for i,j in product(range(24),repeat=2):
        z = sum(tr[x][i]*cond[x][j] for x in range(24))/24
        # tr(M N M N), N=[[1,z],[z,1]], M=[[-1,1/lam],[1/lam,-1]].
        Q += D[i][j]/24*2*((-1+z/lam)**2+(1/lam-z)**2)
        L += D[i][j]/24*z*z
    assert L == (mu+3*nu)/4
    assert Q == (2+2*L)*(1+1/lam**2)-8
    print("exact 24-node Haar cubature / positive polynomial controls, Q =", Q)


def signs():
    import numpy as np
    N = 96
    x = np.arange(N)*(2*np.pi/N)
    t = x[:,None]-x[None,:]
    p = 1+.5*np.cos(t)+.2*np.cos(2*t)
    px = -.5*np.sin(t)-.4*np.sin(2*t)
    P = p/N
    for a in (.15,1.,4.):
        V = np.sin(x)+a*np.cos(2*x)+.3*np.sin(3*x)
        h = -np.cos(x)+2*a*np.sin(2*x)-.9*np.cos(3*x)
        b = -V[:,None]*px/p
        I = np.eye(N)
        central = np.ones((N,N))/N
        v = np.linalg.solve(I-P@P+central,h)
        r = b - (P@P@v)[:,None] + (P@v)[None,:]
        assert max(abs((p*r).mean(axis=0))) < 1.e-11
        assert max(abs((p*r).mean(axis=1))) < 1.e-11
        G = (h*h).mean()+2*(p*b*b).mean()
        a0 = h[:,None]+b
        H = (p*a0*a0.T).mean()
        for s in (1,-1):
            u = (I-s*P)@np.linalg.solve(I+s*P+central,h)
            rhs = h@u/N+(p*(r+s*r.T)**2).mean()
            assert abs(G+2*s*H-rhs) < 1.e-10
            assert (p*(r+s*r.T)**2).mean()>1.e-7
    print("both residual signs checked on three smooth fields")


def circle_cost():
    import numpy as np
    N = 96
    x = 2*np.pi*np.arange(N)/N
    delta = x[:,None]-x[None,:]
    r = 1/3
    p = 1+2*r*np.cos(delta)
    pm = p@p/N
    V = 1-np.sin(x)
    h = np.cos(x)
    # m=2, T=6. Integrate the unretained point of each arm explicitly.
    raw = 2*r*V[:,None]*np.sin(delta)/p
    b = ((raw*p)@p/N)/pm
    assert np.max(abs(b-2*r*r*V[:,None]*np.sin(delta)/pm)) < 1.e-12
    joint = pm[:,:,None]*pm[:,None,:]*pm[None,:,:]
    joint /= joint.sum()
    def avg(a):
        return np.sum(joint*a)
    u,v = b[:,:,None], b[:,None,:]
    assert np.max(abs((joint*u).sum(axis=(1,2)))) < 1.e-12
    C = avg(u*v)
    assert abs(C-3/731)<1.e-12
    S = h[:,None,None]+u+v
    assert abs(avg(S*S)-.5-avg((u-v)**2)-4*C)<1.e-12
    assert abs(avg(S*h[:,None,None])-.5)<1.e-12
    print("T=6, m=2, circular arm correction 4C = 12/731", 4*C)


def run():
    fourier()
    cubature()
    signs()
    circle_cost()


if __name__ == "__main__":
    run()
