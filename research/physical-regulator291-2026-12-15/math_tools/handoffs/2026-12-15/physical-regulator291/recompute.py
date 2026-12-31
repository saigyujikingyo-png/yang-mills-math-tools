"""Independent finite checks for Regulator291. Run with python3 -IB.
Requires NumPy and SciPy. No imports from the proof bundle, no sampling of a
four-dimensional Wilson ensemble. All numerical tolerances concern finite tests.
"""
from itertools import product, combinations
import numpy as np
from scipy.linalg import eigvalsh, null_space
from scipy.special import roots_legendre, ive
from scipy.sparse import coo_matrix

rng = np.random.default_rng(291501)
axes = np.eye(4, dtype=int)


def sup(x):
    return np.max(np.abs(x))


def kernel(n, order):
    # G(x) = integral_0^infty product_j exp(-2t) I_|x_j|(2t) dt.
    x, w = roots_legendre(order)
    t = (1+x)/(1-x)
    a = ive(np.arange(n)[:, None], 2*t)
    return np.einsum("it,jt,kt,lt,t->ijkl", a, a, a, a, 2*w/(1-x)**2)


class Grid:
    def __init__(self, b):
        n = self.n = 2*b+1
        self.sites = np.indices((n,)*4).reshape(4, -1).T
        self.root = len(self.sites)//2
        i, k = np.nonzero(self.sites < n-1)
        j = i + n**(3-k)
        self.tail, self.head, self.axis = i, j, k
        self.x = self.sites[i]
        self.eindex = np.full((n**4, 4), -1)
        self.eindex[i, k] = np.arange(len(i))
        idx = np.arange(len(i))
        self.d = coo_matrix((np.tile([-1.,1.],len(i)),
                            (np.repeat(idx,2), np.column_stack((i,j)).ravel())),
                           shape=(len(i),n**4)).tocsr()
        self.faces = []
        for s, x in enumerate(self.sites):
            for m, l in combinations(np.flatnonzero(x < n-1), 2):
                self.faces.append([self.eindex[s,m], self.eindex[s+n**(3-m),l],
                                   self.eindex[s+n**(3-l),m], self.eindex[s,l]])
        self.faces = np.array(self.faces)
        self.curl = coo_matrix((np.tile([1.,1.,-1.,-1.],len(self.faces)),
                      (np.repeat(np.arange(len(self.faces)),4),self.faces.ravel())),
                      shape=(len(self.faces),len(i))).tocsr()
        assert (self.curl @ self.d).nnz == 0
        # Neumann inverse from a real orthonormal tensor cosine basis.
        u = np.arange(n)
        q = np.cos(np.pi*(u[:,None]+.5)*u/n)*np.sqrt(2/n)
        q[:,0] /= np.sqrt(2)
        q = np.kron(np.kron(q,q), np.kron(q,q))
        eig = np.sum(4*np.sin(np.pi*self.sites/(2*n))**2, axis=1)
        self.green = (q[:,1:]/eig[1:]) @ q[:,1:].T
        self.N = (self.d @ self.green).T
        self.N0 = self.N-self.N[self.root]

    def neumann(self):
        n = self.n
        p = 2*n
        lam = 4*np.sin(np.pi*np.arange(p)/p)**2
        den = sum(np.meshgrid(*([lam]*4), indexing="ij", sparse=True))
        den[(0,)*4] = np.inf
        table = np.fft.ifftn(1/den).real
        a = self.sites
        images = np.zeros_like(self.green)
        wrong = np.zeros_like(images)
        for flip in product([False,True], repeat=4):
            for c, out in ((1,images),(0,wrong)):
                z = np.where(flip, -a-c, a)
                out += table[tuple((a[:,None]-z[None,:]).transpose(2,0,1))]
        nerr = sup(self.N-(self.d @ images).T)
        wrongerr = sup(self.N-(self.d @ wrong).T)
        # dN and a third difference in the same input direction, including corners.
        T = self.d @ self.N
        pair = self.eindex[self.head, self.axis]
        ok = pair >= 0
        third = T[:,pair[ok]] - T[:,ok]
        dist = np.max(np.abs(self.x[:,None]-self.x[ok][None,:]), axis=-1)
        wt = sup((1.+dist)**5*third)
        res = sup(self.d.T @ T-self.d.T.toarray())
        assert max(nerr,res) < 5e-13 and wrongerr > 0.01
        print(f"C4 D2 n={n} N-error={nerr:.3e} divergence={res:.3e} "
              f"wrong-mirror={wrongerr:.5f} weighted-third={wt:.5f}")

    def source(self, table, cols):
        # Full-lattice G acting on a restricted compact plaquette boundary.
        out = np.zeros((len(self.tail), len(cols)))
        for p, sgn in enumerate((1,1,-1,-1)):
            idx = self.faces[cols,p]
            dx = np.abs(self.x[:,None]-self.x[idx][None,:])
            out += sgn * table[tuple(dx.transpose(2,0,1))] * (
                      self.axis[:,None] == self.axis[idx][None,:])
        return out


def hat(x):
    a, b, c = x.T
    z = np.zeros_like(a)
    return np.stack([z,-c,b, c,z,-a, -b,a,z],axis=1).reshape(-1,3,3)


def dexp(z):
    r = np.linalg.norm(z,axis=1)[:,None,None]
    k = hat(z)
    I = np.eye(3)
    ad = I+np.sin(2*r)/r*k + 2*np.sinc(r/np.pi)**2*(k@k)
    P = I+np.sinc(r/np.pi)**2*k + (1-np.sinc(2*r/np.pi))/r**2*(k@k)
    Pinv = I-k+(1-r/np.tan(r))/r**2*(k@k)
    assert sup(P @ Pinv - I) < 5e-14
    return P, Pinv, ad


def analytic(grid, table):
    n, d, curl = grid.n, grid.d, grid.curl
    i,j = grid.tail, grid.head
    # Distinct sources at the boundary avoid symmetry hiding a root correction.
    if n == 3:
        cols = np.arange(curl.shape[0])
    else:
        cols = np.unique(np.linspace(0,curl.shape[0]-1,45,dtype=int))
    u = grid.source(table,cols)
    vmean = grid.N @ u
    v = vmean-vmean[grid.root]
    a = u-d @ v
    assert sup(d.T @ a) < 3e-13
    if n == 3:
        D = null_space(d.T.toarray())
        sigma = np.linalg.lstsq(curl.T.toarray(), D, rcond=1e-12)[0]
        dx = np.abs(grid.x[:,None,:]-grid.x[None,:,:])
        G = table[tuple(dx.transpose(2,0,1))]*(grid.axis[:,None]==grid.axis[None,:])
        M = D.T @ G @ D
        ratio = eigvalsh(sigma.T@sigma, M)[-1]
        err = sup(D.T@a-M@(curl@D).T)
        mmin = eigvalsh(M)[0]
        varerr = sup(np.diag(curl@u)-.5)
        assert max(err,varerr,sup(curl.T@sigma-D)) < 4e-13
        assert mmin > 1/16 and ratio > 1.
        print(f"G3 C15 k={D.shape[1]} full-G eigmin={mmin:.10f} "
              f"fill-ratio={ratio:.10f} source-error={err:.3e} unit-var-error={varerr:.3e}")

    z = rng.normal(size=(len(i),3))
    z = .042*(z-d @ (grid.N0 @ z))
    assert sup(d.T @ z) < 5e-14
    P, Pinv, ad = dexp(z)
    # Every source and every colour, evaluated as 3 by 3 blocks.
    # For the exact field, (w + zeta_i - Ad zeta_j) = P a.
    identity = np.eye(3)
    w = a[:,:,None,None]*P[:,None] - v[i,:,None,None]*identity + v[j,:,None,None]*ad[:,None]
    def deriv(w, potential):
        m = w + potential[i,:,None,None]*identity - potential[j,:,None,None]*ad[:,None]
        return Pinv[:,None] @ m
    target = a[:,:,None,None]*identity
    dz = deriv(w,v)
    shift = vmean[grid.root]
    badw = w + (ad-identity)[:,None]*shift[None,:,None,None]
    bad = deriv(badw,v)
    bracket = 2*hat(z)[:,None]*shift[None,:,None,None]
    err = sup(dz-target)
    expected = sup(bad-target-bracket)
    diverr = sup(d.T @ bad.reshape(len(i),-1))
    assert max(err, expected, diverr) < 3e-13
    if n == 3:
        assert sup(shift) < 1e-13
    else:
        assert sup(shift)>1e-6 and sup(bad-target)>1e-6
    print(f"C15 n={n} directions={3*len(cols)} exact={err:.3e} "
          f"mean-root={sup(shift):.6g} wrong-root={sup(bad-target):.6g} "
          f"bracket-error={expected:.3e} residual-after-d*={diverr:.3e}")
    if n != 3:
        return
    # Direct linear solve, independent of the proposed zeta. Includes the
    # diagonal 3x3 blocks differentiated in a moving orthonormal frame.
    db = np.kron(np.delete(d.toarray(),grid.root,axis=1),identity)
    gauges = []
    for scale in (1.,.5,.25):
        P,Pinv,ad = dexp(z*scale)
        G = np.zeros((len(i),3,len(grid.sites),3))
        G[np.arange(len(i)),:,i,:] = -identity
        G[np.arange(len(j)),:,j,:] = ad
        G = np.delete(G,grid.root,axis=2).reshape(len(i),3,-1)
        rhs = np.einsum('kri,rij->krj',db.T.reshape(len(db.T),len(i),3),Pinv).reshape(db.T.shape)
        deriv_zeta = np.linalg.solve(rhs @ G.reshape(len(db),-1),rhs)
        if scale == 1:
            probe = w.transpose(0,2,1,3).reshape(len(db),-1)
            truth = np.kron(np.delete(v,grid.root,axis=0),identity)
            assert sup(deriv_zeta @ probe-truth) < 2e-13
        deriv_zeta = np.insert(deriv_zeta.reshape(-1,3,len(i),3),grid.root,0.,axis=0)
        block = deriv_zeta[i,:,np.arange(len(i)),:]
        div = np.array([2*np.trace(K @ block,axis1=1,axis2=2) for K in hat(identity)])
        gauges.append(sup(div))
    assert .4 < gauges[-1]/gauges[-2] < .6 and gauges[-1]>1e-5
    print("C8 inner diagonal divergence, amplitude 1,1/2,1/4",
          [f"{x:.6g}" for x in gauges])


if __name__ == "__main__":
    assert __debug__
    table = kernel(5,96)
    err = sup(table-kernel(5,160))
    assert max(err,abs(table[0,0,0,0]-table[1,0,0,0]-.125)) < 2e-13
    print(f"G4(0)={table[0,0,0,0]:.12f} quadrature-difference={err:.3e}")
    for b in (1,2):
        g = Grid(b)
        g.neumann()
        analytic(g,table)
