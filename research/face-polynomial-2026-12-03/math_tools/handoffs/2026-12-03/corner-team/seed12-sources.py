"""Finite transfer tests for the one-plane restriction of a reflected source."""
import math
import numpy as np
from scipy.linalg import block_diag
from scipy.integrate import quad


def close(x, y, tol=3.e-10):
    np.testing.assert_allclose(x,y,rtol=tol,atol=tol)


def projector(m, rows):
    den = np.sum(rows*rows,axis=1)
    return ((m*rows).sum(axis=1)/den)[:,None]*rows


def heat_cost(S, N, t):
    """Largest eigenvalue is normalized to 1. All times in fine steps."""
    assert N%2==0 and 4*t<=N
    L = N//2
    T = lambda h: np.linalg.matrix_power(S,h)
    Dp,Ds = T(N).diagonal(),T(N-2*t).diagonal()
    Z = Dp.sum()
    ptr = T(t)
    w = ptr*np.sqrt(Ds[None,:]/Dp[:,None])
    a = T(N-t)/np.sqrt(Dp[:,None]*Ds[None,:])
    assert a.min() >= -1.e-12 and a.max() <= 1+1.e-10
    close((w*a).sum(axis=1),1.)
    low = Dp@(w.sum(axis=1)**2-1)/Z
    chi = Ds.sum()/Z-1
    p = 2*math.log(np.trace(T(L)))-math.log(Z)
    cap = math.expm1(2*t*p/N)
    assert -1.e-9 <= low <= chi+1.e-9 and chi <= cap+1.e-9
    return low,chi,cap


def random_bridges():
    rng = np.random.default_rng(10617)
    worst = 0.
    for n in (3,5,12):
        for j in range(18):
            W = rng.lognormal(0.,1.,size=(n,n))
            S = W@W.T+np.eye(n)*(4**(j%6))
            S /= np.linalg.eigvalsh(S)[-1]
            T = lambda h: np.linalg.matrix_power(S,h)
            N,L,t = 16,8,3
            low,chi,cap = heat_cost(S,N,t)
            g = rng.uniform(-1,1,(n,n))
            M = (g*T(t))@T(L-t)
            d = np.trace(T(N))
            val = np.sum((M-projector(M,T(L)))**2)/d
            assert val <= low+1.e-10
            if low > 1.e-10:
                worst = max(worst,val/low)
    return worst


def chain(e, t):
    b = math.exp(-e*t)
    return np.array([[1+b,1-b],[1-b,1+b]])/2


def momenta(n):
    return np.arange(-(n//2),n//2+1)*2*np.pi/n


def reduced(n=5,P=8.,t=1.,k=1):
    """Refinement limit at fixed odd prime n, including the return arc."""
    p = momenta(n)
    E = np.sqrt(1+p*p)
    w = np.exp(-2*t*E)+np.exp(-(P-2*t)*E)
    polar = np.mean(np.abs(np.sin(p)))
    A = np.where(p==0.,1.,.5)
    projected = (np.exp(-t*E)+np.exp(-(P-t)*E))**2/(1+np.exp(-P*E))
    return np.array([w.sum()/np.sum(1+np.exp(-P*E)),w@np.cos(p*k)/w.sum(),
                     polar*(w@abs(np.sin(p*k)))/w.sum(),0.,
                     1-(A@projected)/w.sum()])


def rare(level,n=5,P=8,t=1,k=1):
    a = 1./level
    eps,nu = a,a*a
    norm = 1+3*eps*eps
    Q = np.array([[1.,0],[0,1.],[eps,0],[0,eps],[eps,eps]])/math.sqrt(norm)
    A = np.kron(np.eye(n*n),np.kron(Q,np.eye(2)))
    p,x = momenta(n),np.arange(n)
    signs = np.array([1.,-1.])
    cur = [np.kron(np.eye(2),chain(math.hypot(1,u),a)) for u in p for _ in x]
    K = (1-nu)*block_diag(*cur)+nu/(4*n*n)
    S = A@K@A.T
    assert S.min()>0
    close(np.linalg.eigvalsh(S)[-1],1.)
    u = p[:,None]*x
    c,s,z = np.cos(u),np.sin(u),np.zeros_like(u)
    f = np.stack((z,z,c-s,-c-s,s),axis=-1)*norm/eps**2
    f = (f[...,None]*signs).ravel()
    B = A.T@(f[:,None]*A)
    close(B@B,np.eye(4*n*n))
    # U translates x and flips no sign. The second axis swaps the two signs.
    idx = np.arange(len(f)).reshape(n,n,5,2)
    shift = np.roll(idx,-k,axis=1).ravel()
    vert = idx[:,:,:,::-1].ravel()
    close(S[np.ix_(shift,shift)],S)
    close(S[np.ix_(vert,vert)],S)
    close(f[vert],-f)
    N = P*level
    L = N//2
    u = t*level
    end = 2*u
    T = lambda h: np.linalg.matrix_power(S,h)
    R = T(L)
    Z = np.sum(R*R)
    V = (T(u)*f)@T(L-u)
    d = np.sum(V*V)
    M = V[np.ix_(shift,shift)]
    diff = V**2-M**2
    result = np.array([d/Z,np.sum(V*M)/d,abs(diff).sum()/(2*d),
                       abs(diff.sum(axis=1)).sum()/(2*d),
                       np.sum((V-projector(V,R))**2)/d])
    # The original field is separated from BOTH walls by one physical unit.
    low,chi,cap = heat_cost(S,N,end)
    base = T(end)
    g = ((T(u)*f)@T(end-u))/base
    mu = base*T(N-end).T/Z
    close(mu.sum(),1.)
    M0 = 2.
    tail = np.sum(mu*np.maximum(0,abs(g)-M0)**2)
    assert math.sqrt(result[0]*result[4]) <= M0*math.sqrt(max(0,low))+math.sqrt(tail)+1.e-8
    clip = np.clip(g,-M0,M0)*base@T(L-end)
    assert np.sum((clip-projector(clip,R))**2)/Z <= M0*M0*low+1.e-8
    # A separated four-point function is bounded even though the same-row tail grows.
    W = f[:,None]*T(N//4)
    four = np.trace(np.linalg.matrix_power(W,4))/Z
    assert abs(four)<=4*n*n/Z+1.e-7
    return result,np.array([low,chi,cap,tail,four])


def limiting(T, s=1.):
    """After spatial expansion and removal of the return arc, gap parameter 1."""
    y = np.linspace(-36.,36.,262145)
    p = y/math.sqrt(T)
    w = np.where(abs(p)<=np.pi,np.exp(-y*y/(1+np.sqrt(1+p*p))),0.)
    w /= w.sum()
    k = math.floor(s*math.sqrt(T))
    # Sample C for K columns to check the positive-rank bound on the hidden Gram.
    K = 16
    row = np.array([w@np.cos(k*p*j) for j in range(K)])
    G = row[abs(np.arange(K)[:,None]-np.arange(K))]
    Q = G/2
    assert np.linalg.eigvalsh(Q).min()>0
    for noise in (.001,.1,.25):
        rank = np.count_nonzero(np.linalg.eigvalsh(Q)>noise)
        assert .5 <= noise+math.sqrt(rank*np.sum(G*G))/K
    rho = math.sqrt(.5)
    er = math.sqrt(1-row[1])
    assert rho<=math.sqrt(G.mean())+(K-1)*er/2
    return np.array([row[1],(2/np.pi)*(w@abs(np.sin(k*p))),
                     T*(1-w@np.cos(p)),np.sum(G*G)/K])


def weak_example(n):
    # Microstate parity is fully determined by the observed coordinate at finite n.
    j = np.arange(2*n)
    x = j/(2*n)
    f = np.sqrt(1+.8*(-1.)**j)
    h = np.stack([x**r for r in range(6)])
    projected = np.linalg.lstsq(h.T,f,rcond=None)[0]@h
    one = abs(f*f-np.roll(f*f,1)).mean()/2.
    defect = ((f-projected)**2).mean()
    close(one,.8)
    return one,defect,abs((h@(f*f-np.roll(f*f,1)))/(2*n)).max()


if __name__ == "__main__":
    np.set_printoptions(precision=9,suppress=False)
    print("54 bounded bridge checks, maximal fraction",random_bridges())
    goal = reduced()
    print("D, C/D, two-plane TV, one-plane TV, R/D")
    for lev in (8,32,128,512,2048,8192):
        val,diag = rare(lev)
        print(lev,val,"omega, chi, cap, tail, separated fourth",diag)
    print("exact refinement",goal)
    close(val,goal,.005)
    print("T: C/D, two-plane TV, T(1-c1), tr(G^2)/K")
    for T in (16,64,256,1024,4096):
        r = limiting(T)
        print(T,r)
    tv = 2/math.pi*math.sqrt(2/math.pi)*sum(
        quad(lambda x: abs(math.sin(x))*math.exp(-.5*x*x),m*math.pi,(m+1)*math.pi)[0]
        for m in range(6))
    print("infinite time",math.exp(-.5),tv,.5)
    close(r[:3],[math.exp(-.5),tv,.5],.0004)
    for n in (32,128,512,2048):
        print("parity TV, defect, cylinder discrepancy",n,*weak_example(n))
