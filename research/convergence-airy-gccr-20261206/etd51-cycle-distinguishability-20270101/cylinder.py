"""W, C, CU. Small spectral diagnostics, not a continuum or interval proof."""
from itertools import product
from math import log, pi
import numpy as np


def conditional():
    # W2 in discrete finite PSD data, with nonuniform directional weights.
    rng = np.random.default_rng(77151)
    x = rng.normal(size=(18,3,4))
    x /= np.linalg.norm(x,axis=2,keepdims=True)
    x = x.reshape(len(x),-1)
    delta = x[:,None]-x[None,:]
    a = rng.random((18,7))
    D = a @ a.T
    B = np.repeat([.3,1.2,2.1],4)
    for z in rng.normal(size=(12,12)):
        f = np.exp(-.5*((x-z)**2*B).sum(1))
        joint = D * f[:,None]*f[None,:]*np.exp(-.25*(B*delta**2).sum(2))
        joint /= joint.sum()
        for t in rng.normal(size=(10,12))*.1+z*.05:
            assert log((joint*np.exp(delta@t)).sum()) <= (t*t/B).sum()+1e-12
    # Nonnegative off-diagonal swap kernel, eigenvalue -1, cannot use W2.
    assert np.cosh(2*.25) > np.exp(.25**2)
    print("W2: 120 tilted PSD comparisons and non-PSD obstruction PASS")


def shift(x,i):
    return tuple(v+int(i==k) for k,v in enumerate(x))


def check(shape,m,alpha,anis):
    v = list(product(*(range(r) for r in shape)))
    e = [(x,i) for x in v for i in range(3) if x[i]+1<shape[i]]
    ne = len(e)
    a = np.flatnonzero([any(x[i+1:]) for x,i in e])
    g = np.zeros((ne,len(v)-1))
    curl = []
    ws = []
    for k,(x,i) in enumerate(e):
        if x != v[0]:
            g[k,v.index(x)-1] = -1
        g[k,v.index(shift(x,i))-1] = 1
        for j in range(i+1,3):
            if x[j]+1 >= shape[j]:
                continue
            row = np.zeros(ne)
            row[k] = row[e.index((shift(x,i),j))] = 1
            row[e.index((shift(x,j),i))] = row[e.index((x,j))] = -1
            curl.append(row)
            ws.append((.5+.2*i+.4*j) if anis else 1.)
    W = np.sqrt([(.4+.6*i) if anis else 1. for _,i in e])
    curl = np.sqrt(ws)[:,None]*np.array(curl)
    nc = len(curl)
    k = np.diag(W)[:,a]
    grad = W[:,None]*g
    perp = np.linalg.qr(grad,mode="complete")[0][:,len(v)-1:]
    u,sig,vt = np.linalg.svd((curl/W)@perp,full_matrices=False)
    pol = perp@vt.T
    assert len(sig)==len(a) and sig.min()>1.e-8
    I = np.eye(m)
    def matrix(phi):
        P = np.roll(I,-1,axis=0).astype(complex)
        P[-1,0] = np.exp(1j*phi)
        top = np.kron(I,np.hstack((curl[:,a],np.zeros((nc,len(v)-1)))))
        bot = np.kron(P-I,np.hstack((k,np.zeros_like(grad)))) - np.kron(
            I,np.hstack((np.zeros_like(k),grad)))
        return np.vstack((top,bot))
    L = matrix(alpha)
    L0 = matrix(0)
    # Select coordinate-tree inverse: on spatial edges use the plaquette
    # lowering the last nonzero later coordinate; time rows are tree edges.
    selected = []
    child = set()
    row = 0
    for ix,(x,i) in enumerate(e):
        for j in range(i+1,3):
            if x[j]+1>=shape[j]:
                continue
            if not any(x[j+1:]):
                child.add((shift(x,j),i))
                selected.append(row)
            row += 1
    assert child=={e[ix] for ix in a} and len(selected)==len(a)
    idx = ([t*nc+r for t in range(m) for r in selected] +
           [m*nc+t*ne+i for t in range(m) for i in range(ne) if i not in a])
    T = np.linalg.solve(L[idx,:],np.eye(len(L))[idx])
    assert np.allclose(T@L0,np.eye(m*ne),rtol=0,atol=1.e-10)
    assert np.max((abs(T)>1.e-10).sum(1))<=sum(shape)
    logdet = lambda h: np.linalg.slogdet(h.conj().T@h)[1]
    omega = 2*np.arcsinh(sig/2)
    predicted = np.log((np.cosh(m*omega)-np.cos(alpha))/(np.cosh(m*omega)-1)).sum()
    assert abs(logdet(L)-logdet(L0)-predicted)<1.e-9
    # Compare actual twisted projection blocks to CU3, including wrap.
    orth = np.linalg.qr(L)[0]
    proj = orth@orth.conj().T
    loc = lambda t:list(range(t*nc,(t+1)*nc))+list(range(m*nc+t*ne,m*nc+(t+1)*ne))
    for offset in (-1,0,1):
        ref = np.zeros((nc+ne,nc+ne),complex)
        if offset==0:
            ref[nc:,nc:] = np.eye(ne)-perp@perp.T
        for theta in (alpha+2*pi*np.arange(m))/m:
            basis = np.vstack((u*sig,pol*(np.exp(1j*theta)-1)))
            basis /= np.sqrt(sig**2+4*np.sin(theta/2)**2)
            ref += np.exp(-1j*theta*offset)*(basis@basis.conj().T)/m
        for t in range(m):
            j = t+offset
            block = proj[np.ix_(loc(t),loc(j%m))]*np.exp(-1j*alpha*(j//m))
            assert np.max(abs(block-ref))<1.e-10
    return 3*m


if __name__=="__main__":
    conditional()
    count=0
    for shape in ((2,2,2),(2,3,2),(3,2,3)):
        for phi in (0.,.47,pi):
            for anis in (False,True):
                count+=check(shape,4 if shape[0]==2 else 5,phi,anis)
    print("C/CU: 18 tree inverses and determinant ratios,",
          count,"projection blocks including wrap PASS")
