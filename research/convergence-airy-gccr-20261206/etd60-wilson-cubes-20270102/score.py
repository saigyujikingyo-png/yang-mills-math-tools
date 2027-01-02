"""SC. Small spectral tests, Gaussian score and importance cancellation."""
import numpy as np


def finite():
    rng = np.random.default_rng(641)
    count = 0
    for h in (4,6,8):
        for n in (2,3,7):
            for _ in range(8):
                D = rng.uniform(0, .8, (n,n+1))
                D[:,:n] += np.eye(n)
                D /= np.linalg.norm(D,2)
                P = D@D.T
                H = np.linalg.matrix_power(P,h//2-1)@D
                K = D.T@H
                Z = np.sum(K**2)
                w = np.sum(K**2,axis=1)/Z
                f = np.linalg.norm(H,axis=1)
                c = D.T@f
                ell = np.log(K**2/Z/np.outer(w,w))
                a = c*c/(w*Z)
                q0 = D*f[:,None]/c
                b = H[:,None,:]*c[None,:,None]/f[:,None,None]/K
                joint = K[None,:,:]**2/Z*q0[:,:,None]*b
                delta = np.sum(f*f)/Z-1
                assert np.max(abs(np.log(a)[None,:,None]-2*np.log(b)+
                              np.log(H**2/f[:,None]**2/w)[:,None,:]-ell))<1e-10
                assert abs(np.sum(b*joint)-c@c/Z)<1e-11
                assert np.dot(w,np.log(a)**2)<=delta+1e-11
                assert np.sum(joint*np.log(b)**2)<=delta+1e-11
                eig = np.linalg.eigvalsh(P)**h/Z
                for r in (.04,.25,.5):
                    cap = np.sum(eig**(1-r))
                    assert np.sum(K*K*np.exp(r*ell))/Z<=cap+1e-11
                    assert np.sum(K*K*ell**2)*r*r/Z<=cap-1+1e-11
                    count += 1
    return count


def derivative(t):
    # Three input atoms, a discrete remote record and one active Gaussian coordinate.
    prior = np.array([[1.,3.],[4.,1.],[1.,7.]])/17
    y = np.array([-1.,0.,1.3])
    u,w = np.polynomial.hermite_e.hermegauss(112)
    w /= w.sum()
    L = np.exp(np.sqrt(t)*u[:,None]*y-t*y*y/2)
    joint = L@prior
    ell = np.log(joint/np.outer(joint.sum(1),prior.sum(0)))
    num = (L*y)@prior
    diff = num/joint-(num.sum(1)/joint.sum(1))[:,None]
    G = u[:,None]-np.sqrt(t)*y
    lhs = np.sum(w[:,None]*((L*(1-G*G))@prior)*ell)
    rhs = t*np.sum(w[:,None]*joint*diff**2)
    assert abs(lhs-rhs)<1e-9 and rhs>=0


if __name__ == "__main__":
    for s in (.08,.16,.45,.72,1.,1.45):
        derivative(s)
    print(f"SC: {finite()} spectral moment checks, 72 endpoint cancellations, 6 Gaussian score identities.")

