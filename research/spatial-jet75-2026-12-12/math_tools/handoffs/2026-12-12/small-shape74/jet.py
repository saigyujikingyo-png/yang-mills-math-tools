"""Direct matrix-exponential Hessian coefficients in arbitrary small real Lie bases."""
from itertools import combinations
from math import factorial
import numpy as np


def representations():
    pauli = -1j*np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
    adj = np.array([[[0,-z,y],[z,0,-x],[-y,x,0]] for x,y,z in np.eye(3)])
    yield "SU2", pauli
    yield "SO3", np.sqrt(1.5)*adj
    mix = np.zeros((3,5,5), dtype=complex)
    mix[:,:2,:2] = pauli
    mix[:,2:,2:] = 2*adj
    yield "SU2 2+3", mix/np.sqrt(2)
    G = []
    for i,j in combinations(range(3),2):
        a = np.zeros((3,3))
        a[i,j] = 1.
        G.extend([a-a.T, 1j*(a+a.T)])
    G.extend([1j*np.diag([1.,-1.,0.]), 1j*np.diag([1.,1.,-2.])/np.sqrt(3.)])
    yield "SU3", np.sqrt(1.5)*np.array(G)


def star(a):
    return np.swapaxes(a.conj(),-2,-1)


def product(a,b):
    return np.array([np.sum(a[:k+1]@b[k::-1],axis=0) for k in range(5)])


def reciprocal(a):
    out = np.zeros_like(a)
    out[0] = np.linalg.inv(a[0])
    for k in range(1,5):
        out[k] = -out[0]@np.sum(a[1:k+1]@out[k-1::-1],axis=0)
    return out


def exponent(A,gen):
    d,r,_ = gen.shape
    e = np.zeros((5,r,r), dtype=complex)
    de = np.zeros((d,5,r,r), dtype=complex)
    d2e = np.zeros((d,d,5,r,r), dtype=complex)
    e[0] = np.eye(r)
    for k in range(5):
        if k:
            e[k] = A@e[k-1]/k
        de[:,k] = (gen@e[k]+A@de[:,k-1])/(k+1)
        tmp = gen[:,None]@de[None,:,k]
        d2e[:,:,k] = (tmp+np.swapaxes(tmp,0,1)+A@d2e[:,:,k-1])/(k+2)
    return e,de,d2e


class Probe:
    def __init__(self,gen,seed):
        d,r,_ = gen.shape
        self.d = d
        assert np.allclose(star(gen),-gen)
        assert np.allclose(-np.einsum("aij,bji->ab",gen,gen).real/r,np.eye(d))
        comm = gen[:,None]@gen[None,:]-gen[None,:]@gen[:,None]
        ad = -np.einsum("abij,cji->acb",comm,gen).real/r
        assert np.allclose(np.einsum("acb,cij->abij",ad,gen),comm)
        C = np.sum(ad*ad)/d
        assert np.allclose(np.einsum("aij,bij->ab",ad,ad),C*np.eye(d))
        Q = -np.sum(gen@gen,axis=0)
        self.C = C
        self.R = np.trace(Q@Q).real/(r*d)
        q = np.random.default_rng(seed).normal(size=(3,d))/np.sqrt(d)
        A = np.einsum("ia,ajk->ijk",q,gen)
        X = np.einsum("ia,ajk->ijk",q,ad)
        self.X = -1j*X
        self.Rot = np.array([np.linalg.matrix_power(X,k)/factorial(k) for k in range(5)])
        self.J = np.zeros((5,3*d,3*d))
        for k in range(5):
            for i in range(3):
                sl = slice(i*d,i*d+d)
                self.J[k,sl,sl] = self.Rot[k,i]/(k+1)
        e = [exponent(A[i],gen) for i in range(3)]
        self.faces = {}
        for i,j in combinations(range(3),2):
            U,D,H = zip(e[i],e[j],tuple(star(b) for b in e[i]),tuple(star(b) for b in e[j]))
            val = np.empty((5,4*d,4*d))
            for a in range(4*d):
                l,b = divmod(a,d)
                for h in range(a+1):
                    m,c = divmod(h,d)
                    factors = list(U)
                    if l==m:
                        factors[l] = H[l][b,c]
                    else:
                        factors[l] = D[l][b]
                        factors[m] = D[m][c]
                    block = product(product(*factors[:2]), product(*factors[2:]))
                    val[:,a,h] = val[:,h,a] = -np.trace(block,axis1=1,axis2=2).real/r
            self.faces[i,j] = val

    def coefficient(self,p):
        d = self.d
        I = np.eye(d)
        phase = np.exp(1j*p)
        S = np.kron(np.linalg.qr((1-phase)[:,None],mode="complete")[0][:,1:],I)
        A = (-phase[None,:,None,None]*self.Rot).reshape(5,3*d,d)
        A[0] += np.tile(I,(3,1))
        J = self.J@S
        C = product(star(A),J)
        assert np.max(np.abs(C[0]))<1.e-12
        C[0] = 0.
        M = product(star(J),J)-product(star(C),product(reciprocal(product(star(A),A)),C))
        H = np.zeros_like(M)
        for (i,j),val in self.faces.items():
            F = np.zeros((4,3),dtype=complex)
            F[0,i],F[1,j],F[2,i],F[3,j] = 1.,phase[i],phase[j],1.
            F = np.kron(F,I)@S
            H += star(F)@val@F
        W = product(reciprocal(M),H)
        u = np.sum(np.abs(1-phase)**2)
        assert np.max(np.abs(W[0]-u*np.eye(2*d)))<1.e-11
        W[0] = 0.
        g = 1/np.sqrt(u*(u+4))
        jet = [g,-(u+2)*g**3,(2*(u+2)**2+4)*g**5,-6*(u+2)*((u+2)**2+6)*g**7]
        zeta = 0j
        Y = W
        for k,val in enumerate(jet,1):
            zeta += val*np.trace(Y[4])/(2*factorial(k))
            Y = product(W,Y)
        assert abs(zeta.imag)<1.e-8*(1+abs(zeta))
        return zeta.real
