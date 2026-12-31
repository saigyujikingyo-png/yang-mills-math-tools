"""Finite algebra and counting for IA, IS, IL, IC, IW, IM, IP, IB.  No Wilson sampling."""
from collections import Counter
from fractions import Fraction as F
import math
import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np

seed = 289241
rng = np.random.default_rng(seed)


def mul(a, b):
    r, x, y, z = np.moveaxis(a, -1, 0)
    t, u, v, w = np.moveaxis(b, -1, 0)
    return np.stack([r*t - x*u - y*v - z*w, r*u + x*t + y*w - z*v,
                     r*v - x*w + y*t + z*u, r*w + x*v - y*u + z*t], -1)


def cc(a):
    return a * np.array([1., -1., -1., -1.])


def pure(a):
    return np.concatenate([np.zeros_like(a[..., :1]), a], -1)


def unit(shape):
    a = rng.normal(size=(*shape, 4))
    return a / np.linalg.norm(a, axis=-1, keepdims=True)


def exp(v):
    t = np.linalg.norm(v, axis=-1, keepdims=True)
    return np.concatenate([np.cos(t), np.sinc(t/np.pi) * v], -1)


def inner(a, b):
    return (a * b).sum(axis=-1)


def sq(a):
    return inner(a, a)


def circ_geometry():
    """Digital half-discs, oriented arcs and flux estimate IS7."""
    count = 0
    for D in (16, 32, 64):
        # squared diameter to each cell center, multiplied by four
        disks = {(x,t): (2*x+1)**2 + 4*t*t for x in range(D+1)
                 for t in range(-D,D+1) if (2*x+1)**2 + 4*t*t <= D*D}
        levels = sorted(set(disks.values()) | {5, D*D})
        edges = {}
        coverage = Counter()
        for (x,t), value in disks.items():
            for a, b in [((x,t),(x+1,t)), ((x+1,t),(x+1,t+1)),
                         ((x+1,t+1),(x,t+1)), ((x,t+1),(x,t))]:
                if a[0] + b[0] == 0:
                    continue
                sig = 1 if a < b else -1
                key = (a,b) if sig > 0 else (b,a)
                edges.setdefault(key, {})[sig] = value
        for lo, hi in zip(levels, levels[1:]):
            if lo < 5:
                continue
            nxt = {}
            for key, sides in edges.items():
                sig = sum(s for s,v in sides.items() if v <= lo)
                if sig == 0:
                    continue
                a, b = key if sig == 1 else key[::-1]
                assert a not in nxt
                nxt[a] = b
                coverage[key] += (math.sqrt(hi)-math.sqrt(lo))/2
            r = math.isqrt((lo-1)//4)
            cur = (0,-r)
            n = len(nxt)
            assert n < 12 * (r+1)
            while cur in nxt:
                new = nxt.pop(cur)
                assert new[1] >= cur[1]
                cur = new
            assert not nxt and cur == (0,r+1)
            count += 1
        assert max(coverage.values()) <= 1 + 1e-13

    worst, checked = 0., 0
    for D in (16, 64, 256):
        for j in range(D//2+2):
            for t in range(-D//2-1,D//2+2):
                for dx, dt in ((1,0),(0,1)):
                    if j == 0 and dx == 0:
                        continue
                    x, y = j+dx/2, t-.5+dt/2
                    dl = math.hypot(x-dt/2, y+dx/2)
                    dr = math.hypot(x+dt/2, y-dx/2)
                    def prim(u):
                        u = max(math.sqrt(1.25), min(u,D/2))
                        if u <= D/3:
                            return math.log(u)
                        return math.log(D/3)+3*math.log(3*u/D)-6*(u-D/3)/D
                    flux = (prim(dr) - prim(dl))/math.pi
                    r = max(1, math.hypot(j,t-.5))
                    cut = max(0., min(1., 3-6*r/D))
                    df = cut*(math.atan2(t+dt-.5,j+dx)-math.atan2(t-.5,j))/math.pi
                    worst = max(worst, abs(flux-df)*r*r)
                    checked += 1
    assert worst < 3
    return count, checked, worst


def oriented():
    """Mixed derivative, its reflected orientation and IS10 in independent frames."""
    cases = 6000
    Y, W, L, R = unit((4,cases))
    X, Z = pure(rng.normal(size=(2,cases,3))*.3)
    T = mul(mul(L,W), cc(R))
    slope = inner(T-Y, mul(X,Y)-mul(Y,Z))
    h = 1e-5
    def cost(u):
        return .5 * sq(mul(mul(exp(u*X[:,1:]),T),exp(-u*Z[:,1:])) - Y)
    err = np.max(abs((cost(h)-cost(-h))/(2*h)-slope))
    assert err < 2e-10
    # Backward arc. Use the positive tail speed in the frame of the other end.
    backward = mul(mul(cc(L),Y),R)
    xback, zback = mul(mul(cc(L),X),L), mul(mul(cc(R),Z),R)
    assert np.max(abs(inner(backward-W, mul(xback,W)-mul(W,zback))+slope)) < 1e-13

    C0, C1 = unit((2,cases,2))
    B = mul(C1,cc(C0))
    Z0, Z1 = [mul(mul(c[:,0],W),cc(c[:,1])) for c in (C0,C1)]
    DB = mul(B[:,0],Y)-mul(Y,B[:,1])
    rhs = mul(DB,cc(B[:,1])) + mul(mul(B[:,0],Z0-Y),cc(B[:,1]))-(Z0-Y)
    assert np.max(abs(Z1-Z0-rhs)) < 1e-13
    assert np.max(sq(DB)-2*sq(Z0-Y)-2*sq(Z1-Y)) < 1e-13
    return cases, err


def dyadic():
    """Exact one-dimensional counting for IA6 and IA10."""
    npaths = 0
    for s in (1,2,4,8,16):
        hits = Counter()
        for a in range(s,2*s):
            for r in range(4*s,8*s):
                for b in range(4*s,5*s):
                    for j in range(b):
                        hits[(0,j,-a)] += 1
                        hits[(0,j,-r)] += 1
                    for t in range(-r,-a):
                        hits[(1,b,t)] += 1
                    npaths += 1
        assert max(hits.values()) <= 4*s*s
        assert min(max(j,abs(t)) for _,j,t in hits) >= s
    for n in range(1,30):
        v = [F(int(x)) for x in rng.integers(1,17,size=n)]
        lhs = sum(sum(F(1,2**(a-b))*v[b] for b in range(a+1))**2 for a in range(n))
        assert lhs <= 4 * sum(x*x for x in v)
    return npaths


def quadratic():
    """IA7, IA8, IA11's one-step reduction, IS11, IL5's weighted identity."""
    count = n_edges = 0
    err = 0.
    for n in (2,3,4,6):
        for _ in range(24):
            q = n*n
            ids = np.arange(q).reshape(n,n)
            ii = np.r_[ids[:-1,:].ravel(),ids[:,:-1].ravel()]
            jj = np.r_[ids[1:,:].ravel(),ids[:,1:].ravel()]
            Y = unit((len(ii),))
            theta = .1
            A = unit((q,))[:,1:] * theta
            def derivative(Y, X):
                return mul(pure(X[ii]),Y)-mul(Y,pure(X[jj]))
            def op(Y):
                W = np.eye(q*3).reshape(-1,q,3)
                return np.stack([derivative(Y,w).ravel() for w in W],1)
            L = op(Y)
            r = int(rng.integers(1,19))
            P = np.eye(q*3) + r*r*L.T@L
            X = np.linalg.solve(P,A.ravel()).reshape(q,3)
            assert np.linalg.norm(X,axis=-1).max() < theta+1e-13
            M = ((X-A)**2).sum()/r**2
            DX = derivative(Y,X)
            K = (DX**2).sum() + M
            err = max(err, abs(K-(A*(A-X)).sum()/r**2))
            Z = rng.normal(size=X.shape)
            trial = ((derivative(Y,Z))**2).sum() + ((Z-A)**2).sum()/r**2
            assert abs(trial - K - ((derivative(Y,Z-X))**2).sum() - ((Z-X)**2).sum()/r**2) < 1e-11
            w = rng.uniform(0,1,size=q)
            lhs = ((w[ii]**2+w[jj]**2) * sq(DX)).sum()
            rhs = 16*theta**2*(((w[ii]-w[jj])**2).sum()+(w**2).sum()/r**2)
            assert lhs < rhs
            curly = ((w[ii]-w[jj])*inner(mul(Y,pure(X[jj])),DX)).sum()
            Kw = (w*sq(A-X)).sum()/r**2 + (w[ii]*sq(DX)).sum()
            err = max(err, abs((w*inner(A,A-X)).sum()/r**2 - Kw - curly))

            G = unit((q,))
            def carry(U):
                return mul(mul(cc(G[ii]),U),G[jj])
            def transport(B):
                return mul(mul(cc(G),pure(B)),G)[:,1:]
            assert np.max(abs(derivative(carry(Y),transport(X))-carry(DX))) < 1e-13
            # IA11, with an arbitrary mismatch of the two transported inputs.
            r2 = 2*r
            Y2 = mul(carry(Y),exp(.05*rng.normal(size=(len(ii),3))))
            A2 = transport(A)+.02*rng.normal(size=A.shape)
            H = np.linalg.norm(Y2-carry(Y))
            J = np.linalg.norm(A2-transport(A))/r
            value = (derivative(Y2,transport(X))**2).sum()+((transport(X)-A2)**2).sum()/r2**2
            assert value <= K - .5*M + 4*(theta*H*math.sqrt(K)+theta**2*H**2+J**2)+1e-12
            count += 1
            n_edges += len(ii)
    assert err < 1e-12
    return count, n_edges, err


def jacobian():
    count = 0
    minimum = 1.
    # Each speed uses an ordered path of length m, including its own edge.
    for m in (1,2,3,5,7,13):
        for _ in range(8):
            U = unit((m,))
            axes = .1 * unit((m,))[:,1:]
            t = float(rng.uniform(-1,1))
            def transform(U):
                P = np.broadcast_to([1.,0.,0.,0.], U.shape)
                for i in range(m):
                    P = mul(P,np.roll(U,i,axis=0))
                V = mul(mul(cc(P),pure(axes)),P)[:,1:] / m
                return mul(exp(t*V),U), exp(t*V)
            image, rotation = transform(U)
            h = 1e-5
            mat = []
            for vec in np.eye(3*m).reshape(-1,m,3):
                plus, _ = transform(mul(exp(h*vec),U))
                minus, _ = transform(mul(exp(-h*vec),U))
                diff = mul((plus-minus)/(2*h),cc(image))
                col = mul(mul(cc(rotation),diff),rotation)
                mat.append(col[:,1:].ravel())
            mat = np.stack(mat,1)
            det = np.linalg.det(mat)
            assert det >= (1-2*.1*abs(t))**(3*m) - 1e-8
            minimum = min(minimum, det)
            count += 1
    return count, minimum


def taper():
    count = 0
    for w in (1,2,3,4,8,16,64,128):
        for u in (4,16,64,256):
            n = w*u
            def chi(r):
                return min(1.,max(0.,math.log(n/max(1,r))/math.log(n/(2*w))))
            value = sum((8*r+4)*(chi(r)-chi(r+1))**2 for r in range(n))
            assert 7 < value*math.log(n/(2*w)) < 10
            count += 1
    return count




def conditional():
    """IC1--3 and the scalar median on finite rotated laws with singular cases."""
    total = 0
    maxerr = 0.
    for m in (2,3,4,7,11,16,29):
        pgrid = np.arange(m) * (2*math.pi/m)
        T = np.stack([np.cos(pgrid),np.sin(pgrid)],1)
        for k in range(1,m):
            a = pgrid[k]
            U = np.array([[np.cos(a),-np.sin(a)],[np.sin(a),np.cos(a)]])
            for scale in (0.,1.,3.,5.):
                w = np.exp(rng.uniform(-scale,scale,m))
                w /= w.sum()
                w1 = np.roll(w,k)
                M = w@T
                S0 = (T-M).T @ (w[:,None]*(T-M))
                S = S0+U@S0@U.T
                Y = T[0]
                h = (U-np.eye(2))@Y
                d = (U-np.eye(2))@M
                H = np.sqrt(w*w1).sum()
                assert ((d-h)**2).sum() <= (w @ (((T-Y) @ (U-np.eye(2)).T)**2).sum(1))+1e-13
                assert np.max(abs(d-(w1-w)@T)) < 1e-13
                val = d @ np.linalg.pinv(S,rcond=1e-11) @ d
                assert H*H*val <= 2 + 1e-11
                v = h / np.linalg.norm(h)
                f = T@v
                idx = np.argsort(f)
                t = f[idx[np.searchsorted(w[idx].cumsum(), .5)]]
                gap = np.linalg.norm(h)/3
                prob = w@(abs(f-t)>=gap)
                twin = w @ (abs(f[:,None]-f[None,:])>=gap) @ w
                assert prob <= 2*twin+1e-13
                maxerr = max(maxerr, abs(w@((f-w@f)**2)-v@S0@v))
                total += 1
    return total, maxerr


def slot():
    """IW8--10 by periodic quadrature on two coupled circle coordinates."""
    xx, yy = np.meshgrid(np.arange(192)*2*math.pi/192,np.arange(192)*2*math.pi/192)
    err = 0.
    missing = 0.
    count = 0
    for alpha in (.04,.13,.25):
        def move(x,y,z):
            return x+z*alpha*np.sin(y), y+z*alpha*np.sin(x)
        def jac(x,y):
            return 1-alpha**2*np.cos(x)*np.cos(y)
        def weight(a,x,y):
            return np.exp(.81*np.cos(x)+.9*np.cos(a+y)+.7*np.cos(x-y))
        for a in np.arange(5)*.57:
            # actual negative endpoint is (a,xx,yy), reconstruct its unique midpoint
            x, y = xx.copy(), yy.copy()
            for _ in range(40):
                x,y = xx+alpha*np.sin(y), yy+alpha*np.sin(x)
            xp, yp = move(x,y,-1.)
            assert np.max(abs(xp-xx)+abs(yp-yy)) < 1e-12
            xm,ym = move(xx,yy,-1.)
            xp,yp = move(xx,yy,+1.)
            b0 = weight(a+alpha,xx,yy)
            bm = weight(a,xm,ym)
            bp = weight(a+2*alpha,xp,yp)
            ratio = b0*b0/(bm*bp*jac(xx,yy)**2)
            K = np.exp(30*alpha**2)
            assert ratio.max() < K
            bare = weight(a,xx,yy)
            Fword = weight(a+alpha,x,y)/(bare*jac(x,y))
            err = max(err,abs((bare*Fword).mean()-b0.mean()),
                      abs((bare*Fword**2).mean()-(b0*b0/(bm*jac(xx,yy))).mean()),
                      abs((bp*jac(xx,yy)).mean()-weight(a+2*alpha,xx,yy).mean()))
            assert (bare*Fword**2).mean() <= K*weight(a+2*alpha,xx,yy).mean()+1e-12
            missing = max(missing,abs((bare*Fword*jac(x,y)).mean()-b0.mean()))
            count += 1
    assert err < 1e-12 and missing > 1e-3
    return count, err, missing


def series():
    """IM4, powers in IM5, truncation of many small components."""
    steps = 0
    for _ in range(256):
        M = int(rng.integers(1,60))
        t = np.exp(rng.uniform(-38,0,M))
        t /= max(1.,t.sum())
        t *= .03
        L = 10.**rng.uniform(3,18)
        rho = float(rng.uniform(.1,1.))
        ell = 1+math.log(rho*L)
        R = math.sqrt(rho*L/ell)
        n = rng.uniform(1, L**.25,M)
        D = 2**np.floor(np.log2(np.minimum(R,n*np.sqrt(t))))
        m = n*n*t**3
        assert np.max(rho*m/D**2/(t*t)) <= 4.0000001
        sel = t < L**(-1/3)
        assert (rho*m[sel]).sum() <= L**(-1/6)*t.sum()
        A = 10.**rng.uniform(2,5,M)
        J = A*t
        W = J+t**3
        b = t**3 + t**1.5*np.sqrt(W)
        error = np.sqrt(b+rho*m/D**2) + (D/n)*np.sqrt(W)
        assert np.max(error / (J*(A**-1+A**-.75+A**-.5))) < 3
        steps += M
    return steps


def two_arms():
    """Abelian harmonic test of the common seam and sign of the two arm scores."""
    result = []
    for D in (16,32,64,128,256):
        N = 2*D
        A = .03*np.cos(2*math.pi*np.arange(N)/N)
        angle = np.arcsin(A)
        da,dtheta = [v-np.roll(v,1) for v in (A,angle)]
        eig = 4*math.sin(math.pi/N)**2
        scale = da@da
        r = np.arange(1,D)
        level = 1/(1+eig*r*r)
        # K_r/scale = 1/(1+eig*r*r) from the one Fourier mode.
        def prim(u):
            u = np.minimum(u,D/2)
            return np.where(u <= D/3, np.log(u), math.log(D/3)+3*np.log(3*u/D)-6*(u-D/3)/D)
        p = np.hypot(np.arange(1,D+1),.5)
        predicted = 2*np.dot(level,np.diff(prim(p)))/math.pi
        # The wall seam is included exactly once.
        score = da @ np.sin(dtheta) / scale
        j,t = np.meshgrid(np.arange(D//2+1),np.arange(-D//2,D//2+2))
        j,t = j.ravel(),t.ravel()
        rad = np.maximum(1.,np.hypot(j,t-.5))
        cut = np.maximum(0.,np.minimum(1.,3-6*rad/D))
        nodes = 2**np.arange(int(math.log2(D)))
        xhat = np.interp(rad,nodes,[level[s-1:2*s-1].mean() for s in nodes])
        for dx,dt in ((1,0),(0,1)):
            df = (np.arctan2(t+dt-.5,j+dx)-np.arctan2(t-.5,j))/math.pi
            eta = df*cut
            if dt:
                eta[j==0] = 0.
            # Exact mixed derivative in the one-axis field. All normal face derivatives vanish.
            active = np.flatnonzero(eta)
            for at in range(0,active.size,1024):
                idx = active[at:at+1024]
                slopes = np.sin(df[idx,None]*dtheta)@da
                score += 2*np.dot(eta[idx]*xhat[idx],slopes)/scale
        assert predicted > 0 and abs(score-predicted)<3
        result.append((D,round(score,6),round(predicted,6)))
    assert result[-1][1]/result[-1][2] < result[0][1]/result[0][2]
    return result


def product():
    """IP6--9 for two ordered, noncommuting rotations on a wall and a circle fibre."""
    mx = 0.
    reverse = 0.
    count = 0
    x = np.arange(1024)*(2*math.pi/1024)
    c = np.array([.6,-.8,.4,-.3])
    def density(a,x):
        return np.exp(a@c+.7*np.cos(x+a[1])+.23*np.sin(x+2*a[2]))
    for alpha in (.03,.09,.18):
        for _ in range(16):
            bj,hj = rng.normal(size=(2,3))
            bj *= alpha/np.linalg.norm(bj)
            hj *= alpha/np.linalg.norm(hj)
            b,h = exp(bj),exp(hj)
            am = unit(())
            a1 = mul(h,am)
            a = mul(b,a1)
            assert np.max(abs(a-mul(mul(b,h),am))) < 1e-13
            reverse = max(reverse,np.linalg.norm(a-mul(h,mul(b,am))))
            t = x.copy()
            for _ in range(40):
                t = x+alpha*np.sin(t)
            jac = 1-alpha*np.cos(t)
            W0 = density(a,t+alpha)
            Wm = density(am,x)
            word = W0/(Wm*jac)
            mx = max(mx,abs((Wm*word).mean()-density(a,x).mean()))
            # Cauchy on the common fibre after changing variables back to its first stage.
            W1 = density(a1,x)
            W = density(a,x+alpha)
            WH = density(am,x-alpha*np.sin(x))
            j = 1-alpha*np.cos(x)
            integral = (W**2/(WH*j)).mean()
            mx = max(mx, abs((Wm*word**2).mean()-integral))
            f4 = (W**4/W1**3).mean()
            f2 = (W1**3/(WH**2*j**2)).mean()
            assert integral**2 <= f4*f2+1e-12
            b4h = mul(mul(exp(4*bj),h),am)
            h3 = mul(exp(3*hj),am)
            assert np.max(abs(b4h-mul(exp(3*bj),a)))<1e-13
            assert np.max(abs(h3-mul(exp(2*hj),a1)))<1e-13
            # Conservative constants for these smooth finite toy weights.
            eb = 24*alpha**2
            eh = 36*alpha**2+3*alpha
            assert f4 <= math.exp(6*eb)*density(b4h,x).mean()
            assert f2 <= math.exp(6*eh)*density(h3,x).mean()
            count += 1
    assert mx < 1e-12 and reverse > .005
    return count, mx, reverse


def background():
    """IB2, noncommuting real symmetric matrices."""
    count = 0
    worst = 0.
    for n in (3,7,12,29):
        for _ in range(20):
            A = rng.normal(size=n)
            r = float(rng.uniform(.1,1.))
            I = np.eye(n)
            X, Y = rng.normal(size=(2,n,n))
            H = X.T@X+.2*I
            K = Y.T@Y+.3*I
            assert np.linalg.norm(H@K-K@H)>1.e-5
            F,G = np.split(np.linalg.solve(np.block([[H+r*I,r*I],[r*I,K+r*I]]),
                                          np.r_[r*A,r*A]),2)
            w = np.linalg.solve(I/r + np.linalg.inv(H)+np.linalg.inv(K),A)
            cost = r*np.linalg.norm(A-F-G)**2 + F@H@F + G@K@G
            worst = max(worst,abs(A@w-cost),np.linalg.norm(H@F-w),np.linalg.norm(K@G-w))
            assert cost <= min(r*(A@A),A@H@A,A@K@A)+1e-12
            # IB6 is the same infimum with only one positive form.
            ell = 14.
            F0 = np.linalg.solve(r*I+ell*H,r*A)
            projected = r*np.linalg.norm(A-F0)**2+ell*(F0@H@F0)
            spec, U = np.linalg.eigh(H)
            mode = np.dot(r*ell*spec/(r+ell*spec),(U.T@A)**2)
            assert abs(projected-mode) < 1e-11
            count += 1
    assert worst < 1e-11
    return count,worst


if __name__ == "__main__":
    print("Seed", seed)
    print("IS7 arcs, edges, maximum scaled error", circ_geometry())
    print("IS6, IS10 and reversed edges, derivative residual", oriented())
    print("IA6, IA10 paths", dyadic())
    print("IA7–11, IS11, IL5 solves, edges, maximum residual", quadratic())
    print("IS15–16 nontriangular Jacobians, minimum determinant", jacobian())
    print("IL3 logarithmic cutoffs", taper())
    print("IC1--3 and medians, checks and variance residual", conditional())
    print("IW8--10, checks, residual with/without Jacobian", slot())
    print("IM4--5 components", series())
    print("IS9--13 abelian arms, D and normalized scores", two_arms())
    print("IP6--9, checks, residual and reversed-order discrepancy", product())
    print("IB2 noncommuting forms, checks and residual", background())
