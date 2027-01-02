"""FX. A coupled latent spin, two cut spins and continuous Gaussian increments."""
from itertools import product
import numpy as np
from numpy.polynomial.hermite import hermgauss

states = np.array(list(product([-1.,1.], repeat=3)))
y = states[:,:2]
x1,x2,h = states.T
n = len(h)
u,v = hermgauss(70)
g = np.sqrt(2)*np.array(list(product(u, repeat=2)))
mass = np.outer(v,v).ravel()/np.pi

def test(j,delta):
    pi = np.exp(j*(x1*h+.6*x2*h+.3*x1*x2)+.2*x1-.08*x2+.16*h)
    pi /= pi.sum()
    f = y-pi@y
    tag = np.column_stack((.5+.36*h,.5-.36*h))
    nu = pi@tag
    P = []
    for i in range(3):
        xx = np.delete(states,i,axis=1)
        mat = (xx[:,None]==xx).all(-1)*pi
        P.append(mat/mat.sum(1,keepdims=True))
    L = 3*np.eye(n)-sum(P)
    assert np.linalg.norm((pi*h)@(2*np.eye(n)-P[0]-P[1]))<1e-12
    assert np.linalg.norm((pi*h)@f)>1e-3
    F = np.linalg.solve(L+pi[None,:],f)
    assert np.linalg.norm(L@F-f)<1e-11
    # Product Gaussian reference, one quadrature for both conditional marginals.
    ker = np.exp(np.sqrt(delta)*g@y.T-delta)
    joint = (mass[:,None]*ker)*pi
    mu = joint.sum(1)
    assert np.max(abs(joint.sum(0)-pi))<1e-11
    post = joint/mu[:,None]
    p = (post@tag)/nu
    A = (joint.T@p)/pi[:,None]
    assert np.max(abs(A@nu-1))<1e-12
    for FF in [F,f/3,(np.eye(n)+sum(P)/3)@f/3]:
        J = FF[:,None,:]-FF[None,:,:]
        b = f-L@FF
        D = np.einsum("ij,ija,ijb->iab",P[0]+P[1],J,J)
        for w in range(2):
            a = A[:,w]
            r = p[:,w]
            ds = (post*tag[:,w])@y/(post@tag[:,w,None])-post@y
            d = (pi*tag[:,w])@f/nu[w]
            gin = np.einsum("ui,u,uia->a",joint,r,g[:,None,:]-np.sqrt(delta)*y)
            one = (mu*r)@ds
            assert np.linalg.norm(gin-np.sqrt(delta)*one)<1e-6
            assert np.linalg.norm(d-(pi*a)@f-one)<1e-6
            cost = 0.
            for i in range(3):
                pair = (pi[:,None]*P[i])*(a[:,None]-a)
                val = .5*np.einsum("ij,ija->a",pair,J)
                assert np.linalg.norm(val-(pi*a)@(FF-P[i]@FF))<1e-11
                if i==2:
                    assert np.linalg.norm(val)<1e-12
                    continue
                ent = (pi*a)@np.log(a/(P[i]@a))
                pr = (mu*r).reshape(len(u),-1).sum(i)/mu.reshape(len(u),-1).sum(i)
                ratio = r.reshape(len(u),-1)/np.expand_dims(pr,i)
                assert -1e-11<=ent<=(mu*r)@np.log(ratio.ravel())+1e-8
                cost += ent
            ell = np.linalg.eigvalsh(np.einsum("i,ijk->jk",pi*a,D))[-1]
            assert np.linalg.norm((pi*a)@(f-b))**2<=2*ell*cost+1e-10

if __name__ == "__main__":
    for j,delta in product([.15,.5,1.2,2.],[.08,.28,.7]):
        test(j,delta)
    print("FX: 12 full Poisson solves, 72 label/residual tests, cut-only obstruction, Gaussian score and local entropy.")

