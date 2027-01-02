"""Finite checks of SP. No production sampling. Run python3 -I -B space.py."""
import numpy as np


def spectral(A, f):
    w, v = np.linalg.eigh(A)
    return (v*f(w)[..., None, :]) @ v.swapaxes(-2, -1)


def outer(x):
    return x[..., :, None]*x[..., None, :]


def square_checks(beta, h):
    # An ordinary positive four-state circle, two active Gaussian coordinates.
    x = np.array([[1., 0.], [0., 1.], [-1., 0.], [0., -1.]])
    l = np.array([.85, .96, 1., .78])
    E = np.exp(beta*x@x.T)
    T = E*np.outer(l, l)
    l = l/np.sqrt(np.linalg.eigvalsh(T)[-1])
    P = E*np.outer(l, l)
    D = l[:, None]*spectral(E, np.sqrt)
    H = np.linalg.matrix_power(P, h//2-1)@D
    assert D.min() > 0 and np.max(abs(P-D@D.T)) < 1e-12
    Z = np.trace(np.linalg.matrix_power(P, h))
    delta = (H*H).sum()/Z-1
    prior = P[:, :, None]*H[:, None, :]*H[None, :, :]/Z
    assert abs(prior.sum()-1) < 1e-12
    Y = x[:, None, :]+x[None, :, :]
    noise, weights = np.polynomial.hermite_e.hermegauss(48)
    weights /= weights.sum()
    u = np.stack(np.meshgrid(noise, noise), axis=-1).reshape(-1, 2)
    weights = np.outer(weights, weights).ravel()

    def values(t, end=False):
        LR = np.exp(np.sqrt(t)*np.einsum('za,ija->zij', u, Y)-t*(Y*Y).sum(-1)/2)
        p = LR[..., None]*prior
        zv = p.sum((1,2))
        z = zv.sum(1)
        q = p/zv[:, None, None, :]
        qz = p.sum(3)/z[:, None, None]
        mv = np.einsum('zijv,ija->zva', q, Y)
        m = np.einsum('zij,ija->za', qz, Y)
        B = np.einsum('zijv,ijab->zvab', q, outer(Y))-outer(mv)
        C = np.einsum('zij,ijab->zab', qz, outer(Y))-outer(m)
        Rv = np.einsum('zijv,ia,jb->zvab', q, x, x)-outer(mv/2)
        R = np.einsum('zij,ia,jb->zab', qz, x, x)-outer(m/2)
        Dz = np.einsum('zvab,zv->zab', outer(mv-m[:,None,:]), zv/z[:,None])
        Vr = np.einsum('zvab,zv->zab', Rv, zv/z[:,None])
        assert np.max(abs(Dz-4*(R-Vr))) < 1e-12
        assert np.linalg.eigvalsh(Rv).min() > -1e-12
        M = (weights*z)@np.trace(Dz,axis1=1,axis2=2)
        derivative = np.sum(weights[:,None]*zv*(B**2).sum((2,3)))-(weights*z)@(C*C).sum((1,2))
        exact = np.sum(weights[:,None]*zv*((B-C[:,None])**2).sum((2,3)))-2*(weights*z)@(C*Dz).sum((1,2))
        assert abs(exact-derivative)<1e-12
        for k in (.01,.6,2.):
            tail = 4*(weights*z)@(spectral(C,lambda w: np.maximum(w-k,0))*R).sum((1,2))
            assert derivative >= -2*(k*M+tail)-1e-11
        if end:
            assert np.max(abs(Rv))<1e-12
            gap = (weights*z)@np.trace(C,axis1=1,axis2=2)-2*(prior.sum(2)*(1-x@x.T)).sum()
            assert abs(M-gap)<1e-9
            f = np.linalg.norm(H,axis=1)
            d0 = l[None,:]*np.exp(np.sqrt(t)*(u@x.T)-t/2)
            c = d0@f
            a = c*c/(Z*z)
            q0 = d0*f[None,:]/c[:,None]
            gamma = np.einsum('zi,iab->zab', q0, outer(x))-outer(q0@x)
            chisq = (q.sum(2)**2/q0[:,:,None]).sum(1)-1
            assert np.max(abs((chisq*zv).sum(1)/z-(a-1)))<1e-11
            assert (weights*z)@(a-1) <= delta+1e-10
            assert np.linalg.eigvalsh((a-1)[:,None,None]*gamma-R).min()>-1e-11
            assert np.max(np.trace(np.linalg.solve(gamma,R),axis1=1,axis2=2)-(a-1))<1e-7
            assert M <= 4*(weights*z)@((a-1)*np.linalg.eigvalsh(gamma)[:,-1])+1e-11
        return M,derivative

    for t in (.25*beta, .68*beta, .91*beta):
        eps = 1e-5
        diff = (values(t+eps)[0]-values(t-eps)[0])/(2*eps)
        assert abs(diff-values(t)[1])<2e-8
    values(beta,True)


def mul(a,b):
    return np.r_[a[0]*b[0]-a[1:]@b[1:],a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:],b[1:])]


def ward():
    rng = np.random.default_rng(61)
    edges = [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
    basis = np.eye(4)[1:]

    def T(v):
        K = np.zeros((len(edges),4,4,3))
        for k,(i,j) in enumerate(edges):
            for a,e in enumerate(basis):
                K[k,:,i,a]=mul(e,v[k])
                K[k,:,j,a]=-mul(v[k],e)
        return K.reshape(-1,12)

    for _ in range(24):
        z = rng.normal(size=(6,4))
        A = T(z)
        Ap = np.linalg.pinv(A)
        P = A@Ap
        d = (np.eye(24)-P)@rng.normal(size=24)
        Td = T(d.reshape(-1,4))
        Q = Td@Ap
        X = Q+Q.T-P@Q
        assert np.max(abs(A.T@d)) < 1e-11
        assert np.max(abs(X-X.T)) < 1e-10
        assert np.max(abs(X@A-Td)) < 1e-10
        w = max(sum(z[k]@z[k] for k,e in enumerate(edges) if i in e) for i in range(4))
        assert np.linalg.norm(A,2)**2<=2*w+1e-11
        assert abs((Td*Td).sum()-6*(d@d))<1e-10
        assert (X*X).sum()+1e-10>=(Q*Q).sum()>=3*(d@d)/w-1e-10


if __name__ == "__main__":
    for b in (.36,.7):
        for h in (4,6):
            square_checks(b,h)
    ward()
    print("SP: 4 circle endpoint and chi-square controls, 12 synchronous derivatives, 120 tail bounds, 24 quaternion Ward tests.")

