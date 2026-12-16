#!/usr/bin/env python3
"""Finite checks for the staggered cuts, two sided pencil and flux bounds.

Requires numpy. This program does not sample a four dimensional continuum law.
"""
import os
for opt in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[opt] = "1"
from fractions import Fraction as Q
from itertools import product
from math import log, exp, sqrt
import numpy as np

rng = np.random.default_rng(148031)
la = np.linalg


def close(x, y, tol=3e-9):
    assert np.allclose(x, y, rtol=tol, atol=tol), (x, y)


def le(x, y, tol=2e-9):
    assert np.all(np.asarray(x) <= np.asarray(y) + tol * (1 + np.abs(y))), (x, y)


def invroot(m):
    d, u = la.eigh(m)
    assert min(d) > 0
    return (u / np.sqrt(d)) @ u.T


def sv(m):
    return la.svd(m, compute_uv=False)


def psd(x, tol=5e-9):
    le(-min(la.eigvalsh((x+x.T)/2)), 0, tol*(1+la.norm(x)))


def ld(x):
    sign, val = la.slogdet(x)
    assert sign > 0
    return val


def mul(x, y):
    a, b = x[0], y[0]
    u, v = x[1:], y[1:]
    return np.r_[a*b-u@v, a*v+b*u+np.cross(u, v)]


def inv(x):
    return x*np.array([1., -1, -1, -1])


def unit():
    x = rng.normal(size=4)
    return x/la.norm(x)


def geometry():
    # The only heights relevant to a single face are 0 and 1.
    cases = 0
    for h in product(range(2), repeat=4):
        ring = [min(h[i-1], h[i]) for i in range(4)]
        if max(ring) == min(ring):
            continue
        assert sum(ring[i-1] != ring[i] for i in range(4)) == 2
        for orientation in product(range(2), repeat=4):
            a = [unit() for _ in h]
            a = [inv(q) if b else q for b, q in zip(orientation, a)]
            x = y = np.array([1.,0,0,0])
            start = next(i for i in range(4) if not ring[i] and ring[i-1])
            for j in range(start, start+4):
                if ring[j % 4]:
                    y = mul(y, a[j % 4])
                else:
                    x = mul(x, a[j % 4])
            closed = mul(mul(a[0], a[1]), mul(a[2], a[3]))
            close(1-closed[0], la.norm(x-inv(y))**2/2)
            for t in (.1, .3, .7, .85):
                z = rng.normal(size=4)
                close(la.norm(z-x)**2/t+la.norm(z-inv(y))**2/(1-t),
                      la.norm(x-inv(y))**2+la.norm(z-(1-t)*x-t*inv(y))**2/(t*(1-t)))
            cases += 1
    # Fixed 16 lattice steps per unit. All radial threshold and corner cases
    # for the scalar min/max geometry appear among the following points.
    def circle(x):
        return min(x % 256, -x % 256)
    coord = sorted({(a+r*t+j) % 256 for a in (0,64,128,192)
                    for t in (-1,1) for r in (0,1,6,12,18,24)
                    for j in (-1,0,1)})
    def values(p):
        t = np.minimum(p[:,0]%256, (-p[:,0])%256)
        d = np.stack([np.min(np.minimum((p[:,1:]-a)%256,(a-p[:,1:])%256),
                              axis=1) for a in (0,64,128,192)],axis=1)
        return t, d
    total = hits = 0
    for run in range(24):
        p = rng.choice(coord, size=(8192,4))
        axis = rng.integers(0,4,len(p))
        other = (axis+rng.integers(1,4,len(p)))%4
        e = np.eye(4, dtype=int)[axis]
        f = np.eye(4, dtype=int)[other]
        corners = [values(q) for q in (p,p+e,p+f,p+e+f)]
        t0,d0 = corners[0]
        t1,d1 = corners[1]
        old = np.maximum(t0,t1) <= 1
        for i in range(4):
            r = (i+1)*6
            prev = i*6 if i else 1
            v = np.stack([t if not i else np.maximum(t, d[:,:i].max(axis=1))
                          for t, d in corners])
            assert np.max(np.ptp(v, axis=0)) <= 1
            heights = np.clip(v-prev,0,r-prev-1)
            lev = np.minimum(*heights[:2])
            now = ((np.maximum(t0,t1)<=r) &
                   (np.maximum(d0,d1)[:,:i+1].max(axis=1)<=r))
            inside = ((np.maximum(t0,t1)<=r) &
                      (np.minimum(d0[:,i],d1[:,i])>=r))
            src = old & ~now
            wall = (axis!=0) & (t0==r)
            for a in (1,2,3):
                step = (p[:,a]-i*64)%256
                wall |= (axis!=a) & ((step==r)|(step==256-r))
            dst = inside & wall & ~now
            assert np.all(~src|inside) and np.all(lev[src]==0)
            assert np.all(lev[dst]==r-prev-1)
            assert np.all(~(inside&now)|wall)
            hits += src.sum()+dst.sum()
            total += len(lev)
            old = now
        assert not old.any()
    print("CY3-4 split faces, cuts checked, endpoint hits:", cases, total, hits)


def directed_test():
    # Arbitrary noncommuting, anisotropic, inhomogeneous Gaussian Markov paths.
    # A_i is whitened transfer. Full past and future information is retained.
    cases = 0
    for d in (2,3,4,6,9):
        eye = np.eye(d)
        for steps in (2,3,5,8):
            for replica in range(8):
                matrices = []
                for k in range(steps):
                    q = la.qr(rng.normal(size=(d,d)))[0]
                    s = rng.uniform(.48,.996,size=d)
                    matrices.append((q*s)@q.T)
                pref, suf = [eye], [eye]
                for k in range(steps):
                    pref.append(matrices[k]@pref[-1])
                    suf.append(matrices[-k-1].T@suf[-1])
                suf = suf[::-1]
                left, sig, right = la.svd(pref[-1])
                for j in range(1,d+1):
                    total = -2*np.log(sig[:j]).sum()
                    price = joined = paid = 0
                    I = np.eye(j)
                    for k in range(1,steps):
                        a = matrices[k-1]
                        c = matrices[k].T
                        X = pref[k-1]@right[:j].T
                        Y = suf[k+1]@left[:,:j]
                        U = a@X
                        V = c@Y
                        p, q = invroot(U.T@U), invroot(V.T@V)
                        U, V = U@p, V@q
                        bm = p@X.T@X@p-I
                        bp = q@Y.T@Y@q-I
                        def fisher(t):
                            return t @ la.inv(eye-t.T@t) @ t.T
                        C = fisher(a)+fisher(c)
                        d_inv = la.eigvalsh(C)[::-1]
                        A = np.column_stack((U,V))
                        B = np.block([[bm,np.zeros_like(I)],[np.zeros_like(I),bp]])
                        psd(B-A.T@la.inv(C)@A)
                        Z = np.column_stack((U@invroot(bm),V@invroot(bp)))
                        psd(C-Z@Z.T)
                        l0 = np.r_[d_inv, np.zeros(2*j)][:2*j]
                        pair = np.log1p(2/(l0[:j]+l0[:j-1:-1])).sum()
                        cosines = sv(U.T@V)
                        le(sig[:j],cosines)
                        aligned = np.log1p((1+cosines)/d_inv[:j]).sum()
                        local = (ld(I+bm)+ld(I+bp))/2
                        le(max(pair,aligned),local)
                        joined += max(pair,aligned)
                        price += pair
                        paid += local
                    le(price,joined)
                    le(joined,paid)
                    le(paid,total)
                    cases += 1
    print("CY9-13 Gaussian paths with both predictors:", cases)


def sharp():
    count = 0
    for j in range(1,15):
        for _ in range(20):
            d = np.sort(np.exp(rng.uniform(-2,2,size=2*j)))[::-1]
            a, b = d[:j], d[:j-1:-1]
            U = np.vstack((np.diag(np.sqrt(a/(a+b))),np.diag(np.sqrt(b/(a+b)))))
            V = np.vstack((U[:j],-U[j:]))
            z = np.column_stack((U,V))*np.tile(np.sqrt((a+b)/2),2)
            close(z@z.T,np.diag(np.r_[a,b]))
            close(U.T@U,np.eye(j))
            close(V.T@V,np.eye(j))
            # Convex f on an orthogonal orbit. Using same order in the claimed
            # minimum would give a false inequality on every strict spectrum.
            expected = np.log1p(2/(a+b)).sum()
            assert expected < np.log1p(1/a).sum() * 0.5 + np.log1p(1/b).sum() * 0.5
            Q = la.qr(rng.normal(size=(2*j,2*j)))[0]
            mix = (np.diag(d)+(Q*d)@Q.T)/2
            le(2*expected, np.log1p(1/la.eigvalsh(mix)).sum())
            count += 1
    for d1,d2,theta in product(range(1,13),range(1,13),range(21)):
        d1,d2=map(QQ,sorted((d1,d2),reverse=True))
        t=QQ(theta,20)
        h=max(t,(d1-d2)/(d1+d2))
        r=(1+h)/d1
        assert r==max(2/(d1+d2),(1+t)/d1) and (1-h)/r<=d2
    print("CY10-12 exact opposite pairings and scalar thresholds:", count,12*12*21)


QQ = Q

def spectral_cost():
    # Compute the upper envelope of the lines j*u-P[j] as a convex hull.
    # The exponential integral is the sum of exp(-slope) over hull edges.
    def total(prices):
        points = []
        for j, x in enumerate(prices):
            while len(points) >= 2:
                i, a = points[-2]
                k, b = points[-1]
                if (x-b)*(k-i) > (b-a)*(j-k):
                    break
                points.pop()
            points.append((j,x))
        return 1+sum((j-i)*exp(-(y-x)/(j-i))
                     for (i,x),(j,y) in zip(points,points[1:]))
    count = 0
    for n in range(1,40):
        for _ in range(10):
            actual = np.sort(rng.uniform(.001, 5, size=n))
            prefix = np.r_[0,np.cumsum(actual)]
            close(total(prefix),1+np.exp(-actual).sum())
            lo = prefix*rng.uniform(0.,1.,size=n+1)
            le(total(prefix),total(lo))
            le(total(lo),n+1)
            count += 1
    print("CY15 signed-prefix envelopes:", count)


def quartic():
    # A direct derivative check for a single SU(2) plaquette with reversed
    # edges. In the test direction the bracket term may have either sign.
    def expq(w):
        t = la.norm(w)
        return np.r_[np.cos(t), np.sinc(t/np.pi)*w]
    def rotate(g,w):
        return mul(mul(g,np.r_[0.,w]),inv(g))[1:]
    pos = neg = 0
    for r in range(128):
        v = rng.normal(size=(4,3))
        q = [unit() for _ in v]
        flip = (False,False,True,True)
        def func(t):
            x=np.array([1.,0,0,0])
            for g,w,z in zip(q,v,flip):
                y=mul(expq(t*w),g)
                x=mul(x,inv(y) if z else y)
            return 1-x[0]
        a=[]
        p=np.array([1.,0,0,0])
        for g,w,z in zip(q,v,flip):
            h=inv(g) if z else g
            a.append(rotate(p,-rotate(h,w) if z else w))
            p=mul(p,h)
        b=sum(a)
        bracket=p[1:]@sum(2*np.cross(x,y) for i,x in enumerate(a) for y in a[i+1:])
        pos += int(bracket>0)
        neg += int(bracket<0)
        pred=p[0]*(b@b)+bracket
        t=.001
        actual=(-func(2*t)+16*func(t)-30*func(0)+16*func(-t)-func(-2*t))/(12*t*t)
        close(actual,pred,tol=2e-7)
        le(abs(pred),4*np.sum(v*v))
    assert min(pos,neg)>35
    print("CY7, CY26 oriented brackets (positive, negative):", pos,neg)


def weighted_sphere():
    # CY14 scalar example on the actual unit three sphere.  u = L x,
    # x is the first coordinate and p(x) proportional to exp(a*x).
    count=0
    for n in (32,65,127):
        theta=np.pi*np.arange(1,n+1)/(n+1)
        x=np.cos(theta)
        w=2*np.sin(theta)**2/(n+1)
        for a in (0.,.125,1.,2.,4.,10.):
            q=w*np.exp(a*x)
            q/=q.sum()
            c=2*a+1
            u=3*x-a*(1-x*x)
            close(q@u,0)
            rhs=(c+2)*(1-x*x)+3*x*x-u*u
            close(q@rhs,q@((c-a*x)*(1-x*x)))
            count+=1
    print("CY14 Gauss-Chebyshev sphere integrals:",count)


def algebraic():
    # Joint effect of four chained posteriors with extra observations.
    # A,B bits carry the main letter. Times j see a moving nuisance bit.
    states = list(product(range(2),repeat=7))
    weights=[Q(1+int(rng.integers(1,50))) for w in states]
    z=sum(weights)
    weights=[v/z for v in weights]
    v=[(w[0],w[1]) for w in states]
    cells=[(0,1,2),(0,1,3),(1,4),(1,5),()]
    def marg(c):
        joint={}
        d={}
        for x,a,p in zip(states,v,weights):
            y=tuple(x[i] for i in c)
            joint[y,a]=joint.get((y,a),0)+p
            d[y]=d.get(y,0)+p
        return [joint[y,a]/d[y] for x,a in zip(states,v)
                for y in (tuple(x[i] for i in c),)]
    post=[marg(c) for c in cells]
    expand=[marg(sorted(set(c)|set(d))) for c,d in zip(cells,cells[1:])]
    for i in range(4):
        assert sum(p*r/s for p,r,s in zip(weights,post[i],expand[i]))<=1
    for k in range(len(weights)):
        prod=Q(1)
        for i in range(4):
            prod*=post[i][k]/expand[i][k]
            prod*=expand[i][k]/post[i+1][k]
        assert prod==post[0][k]/post[4][k]
    print("CY16-17 exact posterior telescopes:",len(states))


def gaussian_step():
    # Variance and heat bridge for anisotropic normal wires. The singular
    # value in the linear channel is attained at equality in CY5.
    from numpy.polynomial.legendre import leggauss
    roots, weights = leggauss(192)
    t=(roots+1)/2
    count=0
    for a,b,beta in product((.7,1,3,8),(1.,1.5,4,7),(.25,1,2,10,64)):
        C=la.inv(np.array([[a+beta,-beta],[-beta,b+beta]]))
        rho=C[1,0]/sqrt(C[0,0]*C[1,1])
        V=(1-t)**2*C[0,0]+2*t*(1-t)*C[0,1]+t*t*C[1,1]+t*(1-t)/beta
        cov=(1-t)*C[0,0]+t*C[0,1]
        close(weights@(1/(beta*V))/2,-2*log(rho))
        close(weights@((cov/V)**2/beta)/2,C[0,0]*(1-rho*rho))
        count+=1
    print("CY5-6 Gaussian bridge equality:", count)


def finite_ring():
    # An exactly diagonalizable positive ring. Keep both coordinates of all
    # cuts. Validate centred singular values and the interpolation loss.
    count=0
    for n, half in product((2,3,4,5),(4,6,8,10,12)):
        for _ in range(4):
            C = rng.uniform(.05,.4,size=(n,n))+np.diag(rng.uniform(1.,2.,size=n))
            A=C@C.T
            A/=la.eigvalsh(A).max()
            power=lambda r:la.matrix_power(A,r)
            Z=power(4*half).trace()
            laws=[(power(2*i)*power(4*half-2*i)/Z).ravel() for i in range(2*half+1)]
            left=half//2
            right=2*half-left
            T=np.eye(n*n)
            for i in range(left,right):
                p=(np.kron(A,A)*power(2*i).ravel()[:,None]*
                    power(4*half-2*i-2).ravel()[None,:]/Z)
                close(p.sum(axis=1),laws[i])
                close(p.sum(axis=0),laws[i+1])
                T=T@(p/np.sqrt(laws[i][:,None]*laws[i+1][None,:]))
            truth=(np.kron(power(right-left),power(right-left))*
                   power(2*left).ravel()[:,None]*power(4*half-2*right).ravel()[None,:]/Z)
            prob=T*np.sqrt(laws[left][:,None]*laws[right][None,:])
            close(prob,truth)
            F=np.eye(n)[np.arange(n*n)//n]
            e=1-np.trace(F.T@prob@F)
            rate=F.T@laws[left]
            le(n-sv(T)[:n].sum(),e/min(rate))
            posterior=(prob.T@F)/laws[right][:,None]
            le(1-np.sum(posterior**2*laws[right][:,None]),2*e)
            count+=1
    print("CY20-23 folded paths:",count)



def indicators():
    # CY29-35. Uniform posterior gradient bound under arbitrary consistent
    # joint powers, and the charged change of the Cartesian coordinates.
    count=0
    for n,m,L in product((5,12,65),(1,2,4),(3,4,21)):
        x=np.asarray([unit() for i in range(n)])
        v=np.eye(L)[rng.integers(L,size=n)]
        y=np.asarray([unit() for i in range(n)])
        l=rng.normal(size=n)
        for t in (.25,.5,.75):
            for beta in (.3,2.299188,2.510363,7):
                z=rng.normal(size=4)
                def calc(zz):
                    h=l+beta/t*x@zz
                    p=np.exp(h-h.max())
                    p/=p.sum()
                    u=p@v
                    cov=beta/t*(v-u).T@(p[:,None]*x)
                    return u,cov
                u,du=calc(z)
                le(la.norm(du),beta/t)
                dz=y[0]
                step=1e-6
                close((calc(z+step*dz)[0]-calc(z-step*dz)[0])/(2*step),du@dz,1e-7)
                # first successful label of a D= m mixture, with sentinel 0
                Z=np.zeros(L)
                for i in rng.integers(L,size=m):
                    Z[i]+=1/m
                def read(u):
                    v=np.clip(3*m*u-1,0.,1.)
                    H=3*v**2-2*v**3
                    G=np.cumprod(np.r_[1.,1.-H])
                    return np.r_[G[-1],G[:-1]*H]
                for a in (.01,.09,.3,.65,1.):
                    F=(1-a)*Z+a*u
                    G=read(F)
                    close(G.sum(),1.)
                    assert (G>=0.).all()
                    if np.abs(F-Z).sum()<1/(3*m):
                        assert G[1+np.flatnonzero(Z)[0]]==1.
                    delta=a*du@dz
                    dg=(read(F+step*delta)-read(F-step*delta))/(2*step)
                    # telescoping through the first hit product
                    le(la.norm(dg,ord=1),9*m*la.norm(delta,ord=1)+2e-8)
                    assert np.sum(abs(dg)>1e-7)<=3*m+1
                    count+=1
    for b in range(1,50):
        # Union costs use the same collection of bad complements
        rate=Q(3949,100)*Q(113,355)**2-4
        assert rate>Q(1,1000)
        assert len({(i+s)%(16*b) for i in (2*b,6*b) for s in (0,8*b)})==4
    print("CY29-35 posterior and first-hit differentials:",count)


def run():
    indicators()
    geometry()
    directed_test()
    sharp()
    spectral_cost()
    algebraic()
    gaussian_step()
    weighted_sphere()
    finite_ring()
    quartic()


if __name__ == "__main__":
    run()
