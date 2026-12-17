"""Read-only checks for Einstein168. No samples, output files, or network.
Set OPENBLAS_NUM_THREADS=1. Use --lean for an additional read-only Lean check.
"""
from __future__ import annotations

import itertools
import math
import os
from fractions import Fraction as Fr
from pathlib import Path
import subprocess
import sys

import numpy as np


def check_slices():
    rng = np.random.default_rng(16801)
    for n in range(8, 8 * 65, 8):
        z = [j * (m - j) for m in (n // 4, 3 * n // 4) for j in range(m)]
        dz = [z[(i+1) % n]-v for i, v in enumerate(z)]
        J = Fr(sum(z), 2*n**3)
        d = Fr(sum(v*v for v in dz), 4*n**5)
        rho = Fr(sum((v+dz[i-1])**2 for i, v in enumerate(dz)),
                 4*sum(v*v for v in dz))
        assert d*n*n == J == Fr(7,192)-Fr(1,12*n*n)
        assert rho == 1-Fr(n-2,8*n*n)/J and rho >= Fr(2,3)
        # First harmonic and the variance-matched midpoint replacement.
        phi = np.array(z)/(2*n*n)
        mid = (phi+np.roll(phi,-1))/2
        mod = abs(np.fft.rfft(phi)[1])/n
        delta = 2*math.sin(math.pi/n)
        assert abs(mod - 1/(math.sqrt(2)*n*n*delta**2)) < 1.e-14
        amp = math.sqrt(phi.var()/mid.var())
        corrected = float(J) + amp*(mid-float(J))
        extra = (amp-1)**2 * mid.var()
        assert abs(np.mean(corrected**2) - np.mean(phi**2)) < 1.e-14
        for ph in (phi,np.roll(phi,-1)):
            assert abs(np.mean((ph-corrected)**2)-float(d)/4-extra) < 1.e-14
        for u, v in ((phi,phi),(phi,mid),(mid,mid)):
            # Check every shift at small n, and a fixed mesh at larger n.
            for k in range(0,n,max(1,n//32)):
                shift = k + ((u is mid)-(v is mid))/2
                dist = abs((shift+n/2) % n - n/2)
                mu = 16*math.cos(math.pi/n)**2/(n**4 * delta**4 * float(J))
                assert np.mean((u-np.roll(v,k))**2)+1.e-14 >= float(d)*mu*dist**2
        # Exact optimality of the two-arc torsion table under 16 signed variations.
        for _ in range(16):
            w = rng.integers(-43, 44, n, dtype=np.int64)
            w[0] = w[n//4] = 0
            dw = np.roll(w, -1)-w
            assert dw @ dz == 2 * int(sum(w))
            assert int(dw @ dw)*sum(v*v for v in dz) >= 4*int(sum(w))**2
    # Four-dimensional periodic face incidence and all coefficients in EX2.
    L = 8
    starts = np.indices((L,)*4).reshape(4, -1).T
    sites = np.arange(L**4).reshape((L,)*4)
    to = [np.roll(sites, -1, axis=j).ravel() for j in range(4)]
    degree = np.zeros((L**4, 4), dtype=np.int64)
    coords = starts[:, 0].astype(float)
    mids = np.zeros_like(degree, dtype=float)
    origin = np.arange(L**4)
    for i, j in itertools.combinations(range(4), 2):
        edges = [(origin, i), (to[i], j), (to[j], i), (origin, j)]
        for (x, a), (y, b) in itertools.combinations(edges, 2):
            delta = np.abs(starts[x] - starts[y])
            r2 = (np.minimum(delta, L-delta)**2).sum(axis=1)
            degree[x,a] += r2
            degree[y,b] += r2
            t = np.abs(coords[x]+0.5*(a == 0)-coords[y]-0.5*(b == 0))
            t = np.minimum(t, L-t)**2
            mids[x,a] += t
            mids[y,b] += t
    assert np.all(degree == 18) and np.all(mids == 3)
    # Weighted Gram identity without discarding the off-diagonal square.
    for _ in range(128):
        M = rng.integers(-8, 9, (12,12))
        Q = M.T @ M
        h = rng.integers(-15, 16, 12)
        assert 2 * h @ Q @ h + np.sum((h[:,None]-h)**2*Q) == 2*(h*h) @ Q.sum(1)
    print("EX1–6: 64 periods, 1024 signed variations, 8^4 face rows = 18 and 3")


def check_capacity():
    values = []
    for n in (64,128,256,512,1024):
        y = np.arange(n)
        d = np.minimum(y, n-y)
        r = np.maximum(d[:,None], d)
        R, w = n//4, 1
        h = np.maximum(0, np.log(R / np.maximum(r,w))) / math.log(R/w)
        grad = sum(float(np.sum((h-np.roll(h,1,axis=j))**2)) for j in (0,1))
        g = grad * math.log(R)
        assert g <= 16 and np.sum(h*h)*math.log(R)**2/R**2 < 16
        assert h[0,0] == 1 and h[n//2,0] == 0
        # Scalar Gaussian: exact conditional variance by Dirichlet sine expansion.
        X = 10000
        m2 = 1 / (X*n*n)
        v = 0.
        for count in (n//4, 3*n//4):
            k = np.arange(1, count, 2)
            a = np.pi*k/(2*count)
            v += (2/count)*np.sum((1/np.tan(a)**2)/(m2+4*np.sin(a)**2))
        J = 7/192-1/(12*n*n)
        assert 1-1/X < X*m2/n*v/J < 1
        values.append(round(g,5))
    print("EX7–11: grad^2 times log(R) =", values, "Gaussian arc ratios passed")


def check_templates():
    # Normalize u = A*s/l^2 and use J = I + l^2/A*(1-exp(-a*u))/b * Q.
    # J' ≤ Q*(-1 + (1 + (a-1)*exp(-a*u))/b).
    # Necessary and sufficient for this comparison on [0,∞): b ≥ max(1,a).
    choices = []
    for i, j in itertools.product(range(1,13), repeat=2):
        a, b = Fr(i,4), Fr(j,4)
        if b >= max(1,a):
            assert all(1+(a-1)*v <= b for v in (Fr(0),Fr(1)))
            choices.append((a,b))
        else:
            if a > b:
                ev = Fr(1)
            else:
                ev = (1-b)/2
            assert 0 < ev <= 1 and 1+(a-1)*ev > b
    # Exact rejection of each losing template, including gains only at large u.
    assert (1,1) in choices and len(choices) == 72
    print(f"EX15: {len(choices)} certified and {144-len(choices)} rejected templates")


def mul(a, b):
    u, v = a[...,1:], b[...,1:]
    r = a[...,0]*b[...,0] - np.einsum("...i,...i->...",u,v)
    t = a[...,:1]*v+b[...,:1]*u+np.cross(u,v)
    return np.concatenate([r[...,None], t], axis=-1)


def pure(x):
    return np.concatenate([np.zeros_like(x[...,:1]), x], axis=-1)


def expq(v):
    a = np.linalg.norm(v,axis=-1,keepdims=True)
    return np.concatenate([np.cos(a), v * np.sinc(a/np.pi)], axis=-1)


def conj(u):
    return u * np.array([1.,-1.,-1.,-1.])


def dot(u,v):
    return float(np.sum(u*v))


class Lattice:
    """Exact periodic incidences. Derivatives use the real quaternion product rule."""
    def __init__(self, L):
        self.L = L
        self.V = L**4
        grid = np.arange(self.V).reshape((L,)*4)
        self.xyz = np.indices((L,)*4).reshape(4,-1).T
        self.start = np.repeat(np.arange(self.V), 4)
        up = np.array([np.roll(grid,-1,axis=k).ravel() for k in range(4)]).T
        self.end = up.ravel()
        self.faces = []
        for i,j in itertools.combinations(range(4),2):
            self.faces.append(np.stack((4*grid.ravel()+i, 4*up[:,i]+j,
                                        4*up[:,j]+i, 4*grid.ravel()+j), axis=1))
        self.faces = np.concatenate(self.faces)
        self.orient = np.array([1,1,-1,-1])[None,:,None]
        self.factor = np.concatenate([np.ones_like(self.orient),
                                      np.repeat(self.orient,3,axis=-1)], axis=-1)
        self.inc = np.argsort(self.faces.ravel()).reshape(-1,6)
        # Sorted incoming edges at every vertex.
        self.pin = np.argsort(self.end).reshape(-1,4)

    def gauge(self, U, z):
        return (z[self.start] - mul(mul(U,pure(z[self.end])),conj(U))[:,1:])

    def adj(self, U, h):
        p = mul(mul(conj(U),pure(h)),U)[:,1:]
        return h.reshape(-1,4,3).sum(1) - p[self.pin].sum(1)

    def action(self, U, DU=None, only12=False):
        fac = self.faces
        if only12:
            fac = self.faces[3*self.V:4*self.V]  # (1,2)
        W = U[fac] * self.factor
        # q_i = W_i ... W_3 W_0 ... W_(i-1) at each insertion.
        def rotate_products(w):
            r = np.roll(w, -1, axis=1)
            return mul(w, r)
        Y = rotate_products(W)
        P = mul(Y, np.roll(Y, -2, axis=1))
        # Inverse orientation has its differentiated insertion after the factor.
        extract = lambda p: np.where(self.orient > 0, p[:,:,1:],
                                    -np.roll(p,-1,axis=1)[:,:,1:])
        Fface = extract(P)
        if only12:
            return P[:,0,0], fac, Fface
        to_edge = lambda h: h.reshape(-1,3)[self.inc].sum(axis=1)
        k = 1-P[:,0,0]
        F = to_edge(Fface)
        if DU is None:
            return k,F
        DW = DU[fac] * self.factor
        DY = mul(DW, np.roll(W,-1,axis=1)) + mul(W,np.roll(DW,-1,axis=1))
        DP = mul(DY,np.roll(Y,-2,axis=1))+mul(Y,np.roll(DY,-2,axis=1))
        return k,F,to_edge(extract(DP))


def check_flow():
    # Small finite test of identities, not the large-box hypotheses of EX14.
    lattice = Lattice(4)
    rng = np.random.default_rng(16802)
    n = 4*lattice.V
    U = expq(0.001*rng.normal(size=(n,3)))
    v = rng.normal(size=(n,3))/math.sqrt(n)
    DU = mul(pure(v),U)
    pos = lattice.xyz[lattice.start] + np.tile(np.eye(4),(lattice.V,1))/2
    q = np.prod((1+np.cos(2*np.pi*pos/lattice.L))/2,axis=1)[:,None]
    qx = np.minimum(q.reshape(-1,4).min(1), q[:,0][lattice.pin].min(1))[:,None]
    k,F,DF = lattice.action(U, DU)
    assert np.max(np.abs(lattice.adj(U,F))) < 1e-13
    eps = 1e-5
    up = mul(expq(eps*v),U)
    um = mul(expq(-eps*v),U)
    kp,Fp = lattice.action(up)
    km,Fm = lattice.action(um)
    assert abs(dot(F,v) - (kp-km).sum()/(2*eps)) < 2e-8
    assert np.max(np.abs(DF - (Fp-Fm)/(2*eps))) < 1e-8
    g = rng.normal(size=(lattice.V,3))
    assert abs(dot(g,lattice.adj(U,v)) - dot(v,lattice.gauge(U,g))) < 1e-11
    G = expq(g)
    Ug = mul(mul(G[lattice.start],U),conj(G[lattice.end]))
    kg,Fg = lattice.action(Ug)
    assert np.max(np.abs(k-kg)) < 1e-12
    assert np.max(np.abs(Fg-mul(mul(G[lattice.start],pure(F)),conj(G[lattice.start]))[:,1:])) < 1e-11
    Q = dot(q*F,F)
    _,_,BV = lattice.action(U,mul(pure(q*F),U))
    Qdot = -2*dot(q*F,BV)
    rates = []
    for t in (-eps,eps):
        a,b = lattice.action(mul(expq(-t*q*F),U))
        rates.append(np.array([a.sum(),dot(q*b,b)]))
    assert np.max(np.abs((rates[1]-rates[0])/(2*eps)-[-Q,Qdot])) < 1e-8

    def ode(state):
        A, DA, HA, Z = state
        _,B,DB = lattice.action(A,DA)
        _,_,HB = lattice.action(A,HA)
        h = mul(HA,conj(A))[:,1:]
        dz = qx*lattice.adj(A,h)
        Fq = pure(-q*B)
        return (mul(Fq,A),
                mul(Fq,DA)+mul(pure(-q*DB),A),
                mul(Fq,HA)+mul(pure(-q*HB-lattice.gauge(A,dz)),A),
                dz)

    state = (U,DU,DU.copy(),np.zeros_like(g))
    dt = 0.001
    for _ in range(6):
        def stage(y, weight):
            return ode(tuple(a+dt*weight*b for a,b in zip(state,y)))
        a=ode(state)
        b=stage(a,0.5)
        c=stage(b,0.5)
        d=stage(c,1.)
        state = tuple(u+dt/6*(x+2*y+2*z+w) for u,x,y,z,w in zip(state,a,b,c,d))
    A, DA, HA, Z = state
    a,b = lattice.action(A)
    assert a.sum()+(-math.expm1(-48*dt*6)/48)*dot(q*b,b) <= k.sum()+1e-11
    tang = mul(DA-HA,conj(A))[:,1:]
    err = np.max(np.abs(tang-lattice.gauge(A,Z)))
    assert err < 1e-9 and np.max(np.abs(tang)) > 1e-6
    assert abs(dot(b,tang)) < 1e-10
    print(f"EX12–17: 4^4 quaternion flow, tangent/gauge error {err:.3g}")


def check_control():
    lattice = Lattice(8)
    axis = np.arange(4*lattice.V) % 4
    largest = 0.
    for beta in (100., 10000., 1.e6):
        for a in (1,1.5,1.95):
            th = a*math.sqrt(math.log(beta)/beta)
            U = np.zeros((4*lattice.V,4))
            U[:,0]=1
            U[axis==1] = [0.,1.,0.,0.]
            U[axis==2] = [math.cos(th),0.,math.sin(th),0.]
            c, fac, d = lattice.action(U,only12=True)
            assert np.max(np.abs(np.arccos(c)/2-th)) < 2e-12
            grad = np.zeros((4*lattice.V,3))
            np.add.at(grad,fac.ravel(),d.reshape(-1,3)/(2*math.sin(2*th)))
            true = np.zeros_like(grad)
            true[axis==2,1]=1
            largest=max(largest,float(np.max(np.abs(grad-true))))
            assert np.allclose(grad,true,atol=1.e-11)
    print(f"SU(2) geometric control at true 8^4 slice positions, max error {largest:.3g}")


def check_faces():
    """Independent, exact numerators for the full ordered SU(2) face."""
    rng = np.random.default_rng(16803)
    misses = 0
    for q in range(240):
        v = rng.integers(-7,8,3)
        c, s, den = 1-int(v @ v), 2*v, 1+int(v @ v)
        if q == 0:
            c, s, den = -1,np.zeros(3,dtype=np.int64),1
        assert c*c + int(s @ s) == den*den
        def M(x):
            return c*x + np.cross(x,s)
        def Mt(x):
            return c*x - np.cross(x,s)
        a,b,h,d = rng.integers(-8,9,(4,3))
        S, T = int(b@b+d@d), int(a@a+h@h)
        R = int(b @ M(d))
        u, w = M(b+d), Mt(b)+M(d)
        assert int(u@u+w@w) == 2*den*den*S+4*c*R-2*int((s@b)**2+(s@d)**2)
        misses += int(int(w @ w) != int(M(b+d) @ M(b+d)))
        # Different calculation of the Hessian using -Re(v_i v_j P).
        P = np.r_[c,s]
        def pair(x,y):
            return -int(mul(mul(pure(x),pure(y)),P)[0])
        raw = -4*pair(b,d)-pair(a,b)-pair(a,d)-pair(b,h)-pair(h,d)
        assert raw == -4*R-int(a@u+h@w)
        D = Fr(raw,4*den)
        assert max(0, D-Fr(S,2))**2 <= Fr(S*T,4)  # EX37
        for t in (Fr(1,16),Fr(19,120),Fr(1,6),Fr(1,4)):
            stage = t*T+S/(32*t)-(1-Fr(c,den)/(16*t))*Fr(R,den)
            assert D <= stage <= t*T+(Fr(1,2)+Fr(den-c,den)/(32*t))*S
        C = Fr(c,den)
        t = max(1-C, (1+C)/9)/4
        stage = t*T+S/(32*t)-(1-C/(16*t))*Fr(R,den)
        assert D <= stage <= t*T+Fr(5,8)*S
        dotmid = lambda x,y: int(x@y)
        flat = -4*dotmid(b,d)-dotmid(b+d,a+h)
        assert flat == 2*S-dotmid(b+d,b+d)-dotmid(b+d,a+b+h+d)
    assert misses > 175
    t = math.sqrt(1/40)
    assert abs(6*t+3/(20*t)-3*math.sqrt(10)/5) < 1.e-14
    rho = (1+math.sqrt(797/200))/2
    assert abs(1+1.99/(16*(rho/6))-rho) < 1.e-14 and rho < 1.5
    print(f"EX31–38: 240 exact SU(2) faces, {misses} wrong-transpose controls rejected")
    # The two envelope branches of EX40, plus exact SOS and simultaneous budgets.
    q = Fr(45,19)
    assert Fr(30479,1824*399) > 2*(q+1)/192
    assert Fr(17,2016) > Fr(1,192) and Fr(3,1400) < Fr(1,128)
    tests = [Fr(j,100) for j in range(-100,101)] + [Fr(-137,912)]
    for c in tests:
        F = c-(1+c*c)/(2*(q+c))
        a = 2*(q+c)*(c-Fr(1,6)-Fr(6,7)*F)
        assert a == ((912*c+137)**2+30479)/(1824*399)
        assert max(1-c,(1+c)/9) <= Fr(5,6)-Fr(6,7)*F-Fr(1,192)
    assert Fr(7,192)/Fr(5,4) == Fr(7,240)
    print(f"EX39–42: 5/4 envelope, {len(tests)} exact values and SOS certificate")
    for x,a,b in itertools.product((Fr(j,37) for j in range(138)), (Fr(1,9),Fr(1),Fr(3)),
                                  (Fr(1,6), Fr(2))):
        assert min(x,1)*(a*x+b) <= x*(a+b)
    print("EX43–44: 828 exact spectral comparisons")


def check_wave():
    # EX21 barrier and EX22 Laplace identity for a mixed UV pair.
    import cmath
    for i in range(1, 500):
        t = i*math.pi/1000
        z = cmath.exp(1j*t)
        P=lambda z: (z-z**3+2j*z**2).real
        assert P(z) <= 1.e-14 and P(z/10) >= z.real/20
    a = np.linspace(0, 12., 16001)
    nodes = np.array([0.,0.3,2.25,17.04])
    coef = np.array([1.,-0.1,0.6,-0.6])
    t0 = 0.4
    wave = np.cos(a[:,None]*np.sqrt(nodes)) @ (coef*np.exp(-t0*nodes))
    worst = 0.
    for p in (1+0j, 1+2j, 0.5-1.5j, 0.5+5.2j):
        left = 2*(a[1]-a[0])*np.sum((wave-wave[0])*np.exp(-p*a*a))
        right = cmath.sqrt(math.pi/p)*np.sum(
            coef*np.exp(-t0*nodes)*np.expm1(-nodes/(4*p)))
        worst = max(worst,abs(left-right))
    assert worst < 1.e-11
    x = np.geomspace(1.e-8,1.e4,1000)
    for n in (1,3,7,63):
        m = np.exp(-0.01*x)*np.sinc(np.sqrt(x)/(4*n*np.pi))**(2*n)
        assert np.all(m >= 0) and np.all(m <= 1)
        assert np.max(1-m-0.51*x) < 1.e-13
        assert np.all(m[x >= (4*n)**2] <= (math.sin(1)+1.e-12)**(2*n))
        assert np.all(1-np.exp(-3*x) <= 1-m*m+3*x*m*m+1.e-13)
    # Two distinct unsmeared UV frequencies need not give a single exponential.
    def rate(t):
        mass = np.array([1.,3.])*np.exp(-t*np.array([2.,10.]))
        return (mass @ [1.,5.])/mass.sum()
    assert rate(0) > rate(0.05) > rate(0.5) > 1
    for beta in range(8, 101):
        assert 4*math.sin(math.pi*math.exp(-beta))**2 < 1/beta
    assert math.isclose(2*math.pi*4/4,2*math.pi)
    assert 2*math.pi*4/4.e6 < 1.e-5
    print(f"EX20–26: complex Gaussian transform residual {worst:.3g}, UV controls passed")


def audit():
    here = Path(__file__).resolve().parent
    base = here.parents[3]/"VerifiedCore"
    toolchain = (base/"lean-toolchain").read_text().strip()
    dirs = sorted((base/".lake"/"packages").glob("*/.lake/build/lib/lean"))
    if not dirs:
        raise RuntimeError("Read-only Lean check needs the prepared Mathlib package cache")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, dirs)))
    subprocess.run(["elan","run",toolchain,"lean","-j2","-DwarningAsError=true",
                    str(here/"Audit.lean")], env=env, check=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O, assertions are part of verification.")
    check_slices()
    check_capacity()
    check_templates()
    check_flow()
    check_control()
    check_faces()
    check_wave()
    if "--lean" in sys.argv:
        audit()

