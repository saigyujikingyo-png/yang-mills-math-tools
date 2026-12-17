"""Finite deterministic checks for RA. Positive probability masses include base weights."""
from fractions import Fraction as Fr
from math import exp, log, log1p
import numpy as np

TOL = 1.2e-10


def le(x, y):
    assert float(x) <= float(y) + TOL * (1 + abs(float(y))), (x, y)


def eq(x, y):
    assert np.allclose(x, y, atol=TOL, rtol=TOL), np.max(np.abs(x-y))


def marginal(p, keep):
    drop = tuple(i for i in range(p.ndim) if i not in keep)
    return p.sum(axis=drop, keepdims=True)


def outside(p, drop):
    return p.sum(axis=tuple(drop), keepdims=True)


def kl(p, q):
    return np.sum(p * (np.log(p) - np.log(q)))


def d(p, q, drop):
    return kl(p, q) - kl(outside(p, drop), outside(q, drop))


def rootdist(p, q):
    return np.sum((np.sqrt(p)-np.sqrt(q))**2)


def tv(p, q):
    return np.sum(np.abs(p-q))/2


def make_model(n, case):
    # A has one true seed copy. Its log potential involves adjacent cells.
    I = np.indices((2,)*(2*n), sparse=True, dtype=float)
    t = [2*z-1 for z in I[:n]]
    s = [2*z-1 for z in I[n:]]
    fields = np.sin(0.7*np.arange(n) + 0.91*case)
    base = np.exp(sum(0.54*fields[i]*s[i] for i in range(n)))
    base /= base.sum()
    b = (0.006, 0.21, 0.78, 1.66)[case % 4]
    logw = sum(0.39*fields[i]*t[i] + b*(0.82*t[i]-0.24)*s[i]
               for i in range(n))
    logw += sum(0.64*t[i]*t[i+1] + b*(0.67*s[i]*s[i+1]
                 -0.92*t[i]*s[i+1]+0.59*s[i]*t[i+1]*t[i])
                for i in range(n-1))
    single = base*np.exp(logw)
    single /= single.sum()
    p = marginal(single, set(range(n)))
    ext = (1,)*n
    r = (single/p/base).reshape(single.shape + ext)
    r2 = r.transpose(tuple(range(n)) + tuple(range(2*n,3*n)) + tuple(range(n,2*n)))
    p = p.reshape(p.shape+ext)
    lam = p*base.reshape((1,)*n+(2,)*n+ext)*base.reshape(ext+ext+(2,)*n)
    a1, a2, pi = lam*r, lam*r2, lam*r*r2
    Q = np.sqrt(a1*a2)
    a = Q.sum()
    Q /= a
    return p, lam, a1, a2, pi, Q, a


def model(n, case, mode):
    p, lam, A, B, pi, Q, a = make_model(n, case)
    vt = set(range(n))
    seed = set(range(n, 2*n))
    q = marginal(Q, vt)
    delta = kl(A, lam)
    eq(kl(pi, lam), 2*delta)
    eq(kl(pi, Q), delta + log(a))
    eq(kl(Q, pi)+kl(Q, lam), -2*log(a))
    eq(kl(Q, A), -log(a))
    eq(kl(Q, B), -log(a))
    le(kl(p, q), delta+log(a))
    le(kl(q, p), -log(a))
    le(tv(q,p), 1-a)
    le((q*a-p).max(), 0)
    costs = []
    for i in range(n):
        move_t = {i} if mode != 2 else set()
        move_s = {i+n, i+2*n} if mode != 0 else set()
        step = move_t | move_s
        all_out = set(range(3*n))-step
        t = vt-move_t
        p_t = marginal(p, t)
        ao, bo, po, lo, qo = [outside(z, step) for z in (A,B,pi,lam,Q)]
        h = po*lo/(ao*bo)
        le(d(q,p,move_t), d(Q,lam,step))
        eq(d(pi,lam,step), 2*d(A,lam,step)-kl(po,ao*bo/lo))
        aff = outside(np.sqrt((pi/po)*(lam/lo)), step)
        eq(d(pi,Q,step), d(pi,lam,step)/2 + (po*np.log(aff)).sum())
        eq(d(Q,pi,step)+d(Q,lam,step), d(Q,A,step)+d(Q,B,step)+(qo*np.log(h)).sum())
        at = marginal(A, all_out | vt)/ao
        bt = marginal(B, all_out | vt)/bo
        eq(h, outside(at*bt*p_t/p, move_t))
        U = ({n+z for z in (i-1,i,i+1) if 0 <= z < n}) - move_s
        UV = U | {z+n for z in U}
        mT = marginal(A, vt|U)/p
        M = marginal(A,t|UV)*marginal(B,t|UV)/marginal(lam,t|UV)
        N = marginal(pi,t|UV)
        L = marginal(lam,t|UV)
        eq(h, N/M)
        le((a*marginal(Q,t|UV)-np.sqrt(M*L)).max(), 0)
        info = kl(p*mT, p*marginal(A,t|U)/p_t)
        rem = kl(marginal(A,t|U), marginal(lam,t|U))
        budget = kl(marginal(A,vt|U),marginal(lam,vt|U))
        eq(info+rem, budget)
        le(tv(N,M), info)
        positive = np.maximum(np.log(N/M),0)
        val = (np.sqrt(M*L)*positive).sum()
        le(val, 2*tv(N,M)+2*np.sqrt(rootdist(L,M)*rootdist(N,M)))
        le(val, 4*info+2*rem)
        le((qo*np.maximum(np.log(h),0)).sum(), 4*budget/a)
        costs.append((step, budget))
    for k in range(3):
        group = costs[k::3]
        union = set().union(*(j for j,_ in group))
        le(sum(v for _,v in group), delta)
        le(sum(d(A,lam,j) for j,_ in group),d(A,lam,union))
        eq(sum(d(Q,A,j) for j,_ in group),d(Q,A,union))
        le(sum(d(pi,Q,j) for j,_ in group), delta)
        le(sum(d(Q,pi,j)+d(Q,lam,j) for j,_ in group), (2+4/a)*delta)


def path(case):
    p, lam, A, B, pi, Q, a = make_model(2, case)
    inds = np.indices(pi.shape).reshape(6,-1).T
    moves = [{0,2,4}, {1,3,5}]
    def law(u):
        labels, masses = np.arange(u.size), u.ravel()
        for move in moves:
            rest = sorted(set(range(6))-move)
            same = (inds[:,None,rest]==inds[None,:,rest]).all(axis=2)
            i,j = np.where(same[labels])
            step = (u/outside(u,move)).ravel()
            labels, masses = j, masses[i]*step[j]
        eq(masses.sum(),1)
        return masses
    x,y,z = law(pi),law(Q),law(lam)
    delta = kl(A,lam)
    for u,v,b,c,cap in [(pi,Q,x,y,3*delta),(Q,pi,y,x,(2+2*(2+4/a))*delta),
                       (Q,lam,y,z,(2+2*(2+4/a))*delta)]:
        eq(kl(b,c),kl(u,v)+sum(d(u,v,j) for j in moves))
        le(kl(b,c),cap)
        event = b>c
        le(kl(np.array([b[event].sum(),b[~event].sum()]),
              np.array([c[event].sum(),c[~event].sum()])), kl(b,c))


def rows():
    for j in range(1,40):
        z = np.linspace(-1,1,11)
        k = np.exp(18*np.sin(0.523*j+z*2))
        k /= k.sum()
        p = np.exp(0.5*np.cos(0.41*j+z*4))
        p /= p.sum()
        lo,hi = exp(-1.1)/11,exp(1.1)/11
        a,b = 0.,1./min(k)
        for _ in range(130):
            c = (a+b)/2
            if np.clip(c*k,lo,hi).sum()<1:
                a = c
            else:
                b = c
        u = np.clip(b*k,lo,hi)
        eq(u.sum(),1)
        le(kl(u,k)+kl(p,u),kl(p,k))
        le(kl(u,p),10*kl(p,u))
    # A finite chain with all other entries pinned. The suffix is the descendant cone.
    for n in range(3,10):
        ind = np.indices((2,)*n)
        v,w = n**(-0.5),n**(-4)
        p = np.where(ind[0],v,1-v)
        q = p.copy()
        for i in range(1,n):
            p *= np.where(ind[i],w,1-w)
            q *= np.where(ind[i]!=ind[i-1],w,1-w)
        eq(kl(p,q), (v+(n-2)*w)*(1-2*w)*log((1-w)/w))
        for i in range(n):
            le(d(p,q,{i}),d(p,q,set(range(i,n))))
            a,b = p/outside(p,{i}),q/outside(q,{i})
            M = np.max(np.abs(np.log(a/b)))
            le((outside(p,{i})*b*np.log(b/a)).sum(), 4*(1+M)*d(p,q,{i}))
    for n in (10**2,10**4,10**6):
        v,w = n**(-0.5),n**(-4)
        c = (1-2*w)*log((1-w)/w)
        print("chain",n,"true histories",round((v+(n-2)*w)*c,6),
              "reverse KL lower",round((n-1)*v*exp((n-2)*log1p(-w))*c,6))


def powers():
    f = Fr
    assert 2>f(100,51) and 12>4*f(100,51)+3
    assert 2*(11-5)>3*f(100,51)
    assert f('69.5')-128*f('.51') == f('4.22')
    tail, path, gas, fine, q1, conn, q0, frz, decay, rec, H, r = map(
        f, '1.02 1.2 3.4 3.6 1.1 5.5 1.05 5.1 3 6.7 6.8 7'.split())
    assert min(path, gas, q0, conn-decay)>tail>1
    assert 2+q1<f('3.2')<gas<fine
    assert q1>q0 and q1+fine<5<frz<conn
    assert 2*(decay-path)>3 and q0+conn<rec<H<r
    assert 4*r+1<30<31
    for a,p in zip(map(f,('8.5','11.5','69.5')), (54,72,420)):
        assert a-r>1 and 6*a+3==p
    assert f('69.5')-r-31==f('31.5')


if __name__ == '__main__':
    powers()
    for j in range(12):
        for typ in range(3):
            model(5,j,typ)
        path(j)
    rows()
    print('RA OK   36 five-site tables, 180 conditional comparisons, 12 paths, 39 clipped rows')
