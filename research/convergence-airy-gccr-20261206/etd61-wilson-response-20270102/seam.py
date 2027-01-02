"""SM: integer circles, finite products and mixed aperture. No production data."""
from math import exp, log, pi, e, sqrt, ceil
from itertools import product
import numpy as np


def matrices():
    rng = np.random.default_rng(61004)
    count = 0
    for n in (2, 3, 6):
        for _ in range(30):
            h = rng.random((n,n+1))
            y = rng.uniform(-1,1,(n,5))
            K = y@y.T/5
            u = rng.uniform(.02,2.)
            T = np.cosh(u*K)
            d = K*np.sinh(u*K)
            B = h.T@T@h
            F = (h.T@d@h)/B
            C = B@B@B
            z2 = np.sum(B**2)
            z4 = np.sum(B*C)
            z6 = np.sum(C**2)
            P = B**2/z2
            Q = B*C/z4
            A = 2*log(z2)-log(z4)
            assert abs(np.sum(Q*Q/P)-z2*z6/z4**2) < 1e-10
            assert z2*z6/z4**2 <= exp(A/2)+1e-12
            def entropy(v):
                M = h.T@np.cosh(v*K)@h
                return 2*log(np.sum(M*M))-log(np.sum((M@M)**2))
            derivative = 4*np.sum((P-Q)*F)
            t = 1e-4
            assert abs((entropy(u+t)-entropy(u-t))/(2*t)-derivative) < 1e-8
            for q in (2,3,5,10):
                pos = np.maximum(np.sum(P*F)-F,0.)
                rhs = 4*exp(A/(2*q))*np.sum(P*pos**q)**(1/q)
                assert derivative<=rhs+1e-12
            G = h@h.T
            law = T*(G@T@G)/z2
            assert abs(law.sum()-1)<1e-12
            W = np.log(T)
            cost = 2*np.sum(W*(law-np.outer(law.sum(1),law.sum(0))))
            assert cost >= A-1e-11
            edge = law/T
            assert abs(np.trace(np.linalg.matrix_power(edge@T.T,2))-exp(-A))<1e-11
            count += 1
    return count


def quaternion():
    # At degree four the Haar calculation uses each vertex twice.
    # The eight signed quaternion basis elements have the same second moments.
    def mul(x,y):
        return np.r_[x[0]*y[0]-x[1:]@y[1:], x[0]*y[1:]+y[0]*x[1:]+np.cross(x[1:],y[1:])]
    def conj(x):
        return x*np.array([1,-1,-1,-1])
    rng = np.random.default_rng(6161)
    base = np.vstack([np.eye(4),-np.eye(4)])
    for _ in range(7):
        x,y = rng.normal(size=(2,4,4))
        x /= np.linalg.norm(x,axis=1,keepdims=True)
        y /= np.linalg.norm(y,axis=1,keepdims=True)
        z = np.eye(8)
        a = b = base[0]
        for i in range(4):
            # real part of x_i * g_j * inv(y_i) * inv(g_i)
            m = np.array([mul(mul(x[i],g),conj(y[i])) for g in base])
            z = z@(base@m.T)/8
            a,b = mul(a,x[i]),mul(b,y[i])
        assert abs(np.trace(z)-a[0]*b[0]/64)<1e-12


def estimates():
    rho = 1/512
    c = 108*e*rho
    assert c**4/(1-c)<1
    assert 2*(exp(rho)-1)/(2-exp(rho))<3*rho
    assert exp(rho)*(rho+7*rho**2+6*rho**3+rho**4)/(2-exp(rho))<3*rho
    assert .5*(19/18)**12<1
    for z in (.001,.1,.3,.4,.499,.5):
        assert max(n**12*z**(n-6) for n in range(6,101))==max(n**12*z**(n-6) for n in range(6,19))
    prev = float('inf')
    for i in (30,40,50,60):
        s = 2**i
        V = s**3
        beta = log(s)
        u = sqrt(beta)*V**(-.25)/4
        z = u/rho
        assert z < .5
        lead = 9*V*u**4/(8*beta**2)
        tail = 48*(pi/2)**4*V*z**6/(beta**2*(1-z))*max(n**12*z**(n-6) for n in range(6,19))
        assert abs(lead-9/2048)<1e-14 and tail<prev
        prev = tail


if __name__ == "__main__":
    n = matrices()
    quaternion()
    estimates()
    print(f"SM: {n} integer-circle and swap identities, {4*n} moment bounds, 7 SU(2) fourth-order checks, 6 tail maxima and 4 scale controls.")
