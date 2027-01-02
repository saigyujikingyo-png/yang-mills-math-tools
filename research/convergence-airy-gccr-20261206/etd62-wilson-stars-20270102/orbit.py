"""OB finite checks. Haar S^3 quadrature and small-class conditional derivatives."""
import numpy as np

th = np.pi*np.arange(1,49)/49
s = np.cos(th)
w = 2*np.sin(th)**2/49
z0,z1 = np.polynomial.legendre.leggauss(28)

def spherical(q):
    g = w*np.exp(q[...,None]*s)
    return g.sum(-1),g@s,g@(s*s)

def compare(k,q):
    # Two coupled unit quaternions in the same external field.
    x,y,z = s[:,None,None],s[None,:,None],z0[None,None,:]
    f = x*y+np.sqrt((1-x*x)*(1-y*y))*z
    p = w[:,None,None]*w[None,:,None]*z1[None,None,:]/2*np.exp(k*f+q*(x+y))
    Z = p.sum()
    E = lambda a: (p*a).sum()/Z
    A = k*k*(1-f*f)-3*k*f
    right = q*q*(1-x*x)-3*q*x
    assert abs(E(A)-E(right))<1.e-11
    derivative = E(A*(x+y))-E(A)*E(x+y)
    # Integrate the common orbit, using f as the invariant scalar.
    length = np.sqrt(2+2*s)
    D,Dp,_ = spherical(q*length)
    a = k*k*(1-s*s)-3*k*s
    mass = w*np.exp(k*s)*D
    assert abs(mass.sum()/Z-1)<1.e-12
    mass /= mass.sum()
    m = length*Dp/D
    assert abs(mass@a-E(A))<1.e-11
    cov = mass@((m-mass@m)*(a-mass@a))
    assert abs(cov-derivative)<1.e-11
    assert derivative**2 <= (mass@(a*a))*(mass@((m-mass@m)**2))+1.e-11
    def h(t):
        v = w*np.exp(k*s)*spherical(t*length)[0]
        return v@a/v.sum()
    step=1.e-5
    assert abs((h(q+step)-h(q-step))/(2*step)-derivative)<1.e-8

def mul(a,b):
    return np.r_[a[0]*b[0]-a[1:]@b[1:],
                 a[0]*b[1:]+a[1:]*b[0]+np.cross(a[1:],b[1:])]
def conj(x):
    return x*np.array([1,-1,-1,-1])

def cancellation():
    rng = np.random.default_rng(6215)
    for _ in range(32):
        a,b,w0 = rng.normal(size=(3,4))
        a /= np.linalg.norm(a)
        b /= np.linalg.norm(b)
        w0 /= np.linalg.norm(w0)
        H = mul(conj(a),b)
        for R in (1.,17.,62.):
            d = 7.
            z1 = (R+d)*w0
            z2 = -R*mul(w0,H)
            eta = mul(z1,conj(2*a))+mul(z2,conj(2*b))
            assert np.linalg.norm(eta-2*d*mul(w0,conj(a)))<1.e-11
    D,_,Dpp = spherical(np.array([0.,32.]))
    F = Dpp/D
    assert abs(F[0]-.25)<1.e-14 and F[1]>.875
if __name__=="__main__":
    for k in (.12,.48,1.7,3.):
        for q in (.2,.7,2.,4.):
            compare(k,q)
    cancellation()
    print("OB: 16 spherical integration-by-parts and orbit derivative tests, 96 source cancellations.")
