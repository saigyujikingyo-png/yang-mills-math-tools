"""Finite noncommuting two-level interpolation and exterior colour tests.
This diagnostic checks the local differential identities, not the scale window.
"""
from itertools import product
import numpy as np

rng = np.random.default_rng(291604)
basis = np.array([[[1j,0],[0,-1j]], [[0,1],[-1,0]], [[0,1j],[1j,0]]])
I = np.eye(2)
d = 4
m = 4
n = 2*m+1
step = n**np.arange(d-1,-1,-1)
sites = np.indices((n,)*d).reshape(d,-1).T-m
idx = lambda x: (x+m) @ step
adj = lambda a: a.conj().swapaxes(-1,-2)
norm = lambda x: np.linalg.norm(x,axis=-1)
sup = lambda x: np.max(np.abs(x))


def exp(v):
    t = norm(v)
    return np.cos(t)[...,None,None]*I+np.sinc(t/np.pi)[...,None,None]*np.einsum("...i,ijk->...jk",v,basis)


def imag(a):
    return np.stack([a[...,0,0].imag, a[...,0,1].real, a[...,0,1].imag],axis=-1)


def log(a):
    v = imag(a)
    t = norm(v)
    return v*(np.arctan2(t,a[...,0,0].real)/np.maximum(1e-100,t))[...,None]


def transport(U, x, y):
    x = x.copy()
    out = np.broadcast_to(I,(len(x),2,2)).astype(complex)
    for i in range(d):
        delta = y[:,i]-x[:,i]
        for k in range(int(sup(delta))):
            fw, bw = delta>k, delta < -k
            x[bw,i] -= 1
            out[fw] = out[fw] @ U[idx(x[fw]),i]
            out[bw] = out[bw] @ adj(U[idx(x[bw]),i])
            x[fw,i] += 1
    assert np.array_equal(x,y)
    return out


# Pi is vertex reflection in the endpoints of [-1,1], independently by axis.
fold = idx(1-np.abs((sites+1)%4-2))
B = np.flatnonzero(np.max(abs(sites),axis=1)<=1)
root = len(B)//2
x, a = np.nonzero(sites[B]<1)
y = x + 3**(3-a)
db = np.eye(len(B))[y]-np.eye(len(B))[x]
N = np.linalg.pinv(db)
N0 = N-N[root]
l,r = np.nonzero(sites<m)
k = l+step[r]
levels = []
for h in (4,2):
    active = np.all(sites%(h//2)==0,axis=1) & np.any(sites%h!=0,axis=1)
    routes = []
    for bits in product([0,1], repeat=d):
        q = np.flatnonzero(active & np.all((sites%h!=0) | (np.array(bits)==0),axis=1))
        parent = sites[q]//h*h + np.array(bits)*h
        weight = .5**np.sum(sites[q]%h!=0,axis=1)
        routes.append((q,idx(parent),weight))
    levels.append(routes)


def frames(U):
    T = transport(U,np.zeros_like(sites),sites)
    theta = np.zeros_like(T)
    coarse = np.all(sites%4==0,axis=1)
    theta[coarse] = T[coarse]
    for routes in levels:
        for q,p,w in routes:
            theta[q] += w[:,None,None]*(theta[p] @ transport(U,sites[p],sites[q]))
    H = theta/norm(theta[:,0,:])[:,None,None]
    rot = np.zeros((len(sites),3))
    A = H[B[x]] @ U[B[x],a] @ adj(H[B[y]])
    for _ in range(80):
        R = exp(rot[B])
        z = log(R[x] @ A @ adj(R[y]))
        if sup(db.T @ z)<4e-14:
            break
        rot[B] += N0 @ z
    else:
        raise RuntimeError("rooted iteration did not converge")
    C = exp(rot[fold]) @ H
    V = C[l] @ U[l,r] @ adj(C[k])
    assert sup(C[B[root]]-I)<1.e-13
    return T,H,C,V


def time_check(U,T):
    t = np.zeros_like(sites)
    t[:,0] = sites[:,0]
    g = transport(U,sites-t,sites)
    Y = U.copy()
    Y[l,r] = g[l] @ U[l,r] @ adj(g[k])
    assert sup(Y[l[r==0],0]-I)<1e-13
    S = transport(Y,t,sites)
    v = np.flatnonzero((sites[:,0]<m) & (sites[:,2]<m))
    u = v+step[0]
    face = U[v,0] @ U[u,2] @ adj(U[v+step[2],0]) @ adj(U[v,2])
    P = T[u] @ adj(U[v,0])
    F = .5*imag(T[v] @ face @ adj(T[v])+P @ face @ adj(P))
    D = Y[u,2] @ adj(Y[v,2])
    ga = .5*imag(S[v] @ D @ adj(S[v])+S[u] @ D @ adj(S[u]))
    wrong = imag(T[v] @ face @ adj(T[v]))
    assert sup(F-ga)<1e-12 and sup(wrong-ga)>1e-5
    print(f"C13 faces={len(v)} open-gauge-error={sup(F-ga):.3e} one-route-error={sup(wrong-ga):.6g}")


def perturb(U, frame, weights, color, eps):
    A = adj(frame) @ basis[color] @ frame
    v = weights[...,None]*imag(A)[:,None,:]
    return frames(exp(eps*v) @ U)


def run():
    gauge = exp(rng.normal(size=(len(sites),3)))
    gauge[B[root]] = I
    noise = rng.normal(size=(len(l),3))
    z0 = idx(np.array([-3,-2,-1,-1]))
    diag = np.zeros((len(sites),4))
    diag[z0,3] = 1.
    weight = (1.+np.max(np.abs(sites-sites[z0]),axis=1))**-3
    weight = weight[:,None]*(sites<m)
    eps = 2.e-6
    vals = []
    for scale in (.018,.009,.0045):
        U = np.broadcast_to(I,(len(sites),d,2,2)).astype(complex)
        U[l,r] = adj(gauge[l]) @ exp(scale*noise) @ gauge[k]
        T,H,C,V = frames(U)
        if scale == .018:
            time_check(U,T)
        rot = C @ adj(H)
        errors = np.zeros(5)
        div = np.zeros(3)
        # Unit input on an exterior edge and inverse traversal in the last axis.
        for j in range(3):
            _,hp,cp,_ = perturb(U,C,diag,j,eps)
            _,hm,cm,_ = perturb(U,C,diag,j,-eps)
            Z = (cp-cm) @ adj(C)/(2*eps)
            eta = (hp-hm) @ adj(H)/(2*eps)
            pred = Z[fold] + rot @ (eta-eta[fold]) @ adj(rot)
            errors[0] = max(errors[0],sup(Z[B]))
            errors[1] = max(errors[1],sup(Z-pred))
            vec = imag(Z[z0])
            div += 2*np.cross(np.eye(3),vec)[:,j]
            errors[2] = max(errors[2],sup(np.delete(vec,j)))
        # A single-source colour direction across all original edges.
        for j in range(3):
            _,_,cp,vp = perturb(U,T,weight,j,eps)
            _,_,cm,vm = perturb(U,T,weight,j,-eps)
            zd = (cp-cm) @ adj(C)/(2*eps)
            dV = (vp-vm)/(2*eps)
            w = weight[l,r,None,None] * (C[l] @ adj(T[l]) @ basis[j] @ T[l] @ adj(C[l]))
            pred = (w+zd[l]) @ V-V @ zd[k]
            errors[3] = max(errors[3],sup(pred-dV))
            errors[4] = max(errors[4],sup(np.delete(imag(dV),j,axis=1)))
        assert max(errors[0],errors[1],errors[3])<2.e-8
        vals.append([errors[2],sup(div),errors[4]])
        print(f"C8 D3 amplitude={scale} internal-response={errors[0]:.2e} extension={errors[1]:.2e} "
              f"V-error={errors[3]:.2e} transverse-zeta={errors[2]:.5g} "
              f"diagonal-div={sup(div):.5g} transverse-V={errors[4]:.5g}")
    ratios = np.array(vals[:-1])/np.array(vals[1:])
    assert np.min(vals)>1e-7 and np.min(ratios)>1.5 and np.max(ratios)<2.5


if __name__=="__main__":
    assert __debug__
    run()
