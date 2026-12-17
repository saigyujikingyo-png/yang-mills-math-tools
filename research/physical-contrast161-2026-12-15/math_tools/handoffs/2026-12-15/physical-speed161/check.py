"""Offline checks for SP. No files, network, Wilson ensembles or external state."""
from fractions import Fraction
from itertools import product
from math import comb, exp, log
import os

for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np

rng = np.random.default_rng(161_1217)
checks = 0


def verify(condition, where):
    global checks
    ok = np.asarray(condition)
    if not np.all(ok):
        raise AssertionError((where, np.where(~np.atleast_1d(ok))[0][:6]))
    checks += ok.size


def le(a, b, where, tol=5e-10):
    a, b = np.asarray(a), np.asarray(b)
    verify(a <= b + tol * (1 + np.abs(a) + np.abs(b)), where)


def equal(a, b, where, tol=5e-10):
    a, b = np.asarray(a), np.asarray(b)
    verify(abs(a-b) <= tol * (1 + abs(a) + abs(b)), where)


def cond_table(p, retained):
    """Rows sample the fiber indexed by retained."""
    tab = (retained[:, None] == retained[None, :]) * p[None, :]
    return tab / tab.sum(axis=1, keepdims=True)


def entropy(p, w, P):
    nz = w > 0
    return p[nz] @ (w[nz] * np.log(w[nz] / (P @ w)[nz]))


def divergence(p, w, v):
    nz = w > 0
    return p[nz] @ (w[nz] * np.log(w[nz] / v[nz]))


def jeff(v, w):
    return (v-w) * (np.log(v)-np.log(w))


def ring(n):
    states = np.arange(2**n)
    bits = (states[:, None] >> np.arange(n)) % 2
    ys = bits * 2 - 1
    field = rng.normal(size=n) * .45
    bonds = rng.normal(size=n) * .7
    p = np.exp(ys @ field + (ys * np.roll(ys, 1, axis=1)) @ bonds)
    return bits, p / p.sum()


def audit_auxiliary():
    # Exact moments of the compound geometric sum, independently from CF7.
    for p in (Fraction(1, 13), Fraction(1, 3), Fraction(7, 9)):
        m = [Fraction(1)]
        for k in range(1, 21):
            m.append(p / (1-p) * sum(comb(k, j)*m[j]/(k-j+1) for j in range(k)))
            lhs = k*(m[k-1] - (1-p if k == 1 else 0))
            rhs = p * sum(comb(k, j)*m[j] for j in range(k))
            verify(lhs == rhs, "CF7 rational moments")
    # All supports intersect. For the monotone test 1-exp(-t-sum c_i Y_i),
    # the integrated derivative and jumps have analytic Laplace transforms.
    for n in (2, 5, 9):
        for _ in range(100):
            p = rng.uniform(.01, .72, n)
            s = 2.**rng.integers(0, 7, n)
            c = s * rng.uniform(.01, 1., n)
            G = (1-p)/(1-p*(-np.expm1(-c))/c)
            truncated = (G+1-p)/2
            jumps = 0.
            for i in range(n):
                jumps += p[i] / (2*s[i]) * (-np.expm1(-c[i])) * \
                    np.prod(truncated[:i]) * np.prod(G[i:])
            le(jumps, G.prod(), "CF9 integrated jumps")
        for occupied in product((0, 1), repeat=n):
            active = np.array(occupied)
            v = 2.**(-1-np.cumsum(active)+active)
            le(active@v, 1, "CF8")
    # Collision time and the height selected in CF13-14.
    for r in (1, 2, 4, 8, 16):
        d = 4096*r
        x = np.arange(-2*r-1, 2*r+2)
        theta = abs(x-127)
        for _ in range(80):
            H = rng.uniform(0, d/16, len(x))
            offset = theta-H
            oscillation = np.ptp(H)
            Z = 1 + oscillation/r
            m = int(np.ceil(np.log2(10 + oscillation/r)))
            s = r*(2**m)
            verify(s <= d, "CF13 jump available")
            # For any contact time the leftmost possible time suffices.
            verify(np.max(offset[1:-1]) <= np.min(offset)+s, "CF13 cover")
            le(s*2.**(8*m)*np.ptp(offset), 6*20.**9*r*r*Z**10, "CF14 power")
    # Clipping over a nonempty nested set of bad events, including ties.
    total_clips = 0
    for _ in range(50):
        depth = 7
        H = rng.uniform(size=(depth+1, 160))
        idx = np.arange(depth)
        delta = .12*4.**(-idx)
        H[:-1] = np.clip(H[-1] + delta[:, None] * rng.normal(size=H[:-1].shape), 0, 1)
        H[0, ::4] = H[-1, ::4]
        bad = abs(H[:-1]-H[-1]) > delta[:, None]/2
        K = H[-1].copy()
        for i in idx[::-1]:
            K = np.clip(H[i], K-delta[i], K+delta[i])
            verify((K == H[i]) | bad[i], "CF17")
            total_clips += np.count_nonzero(K != H[i])
        events = np.vstack((np.ones(H.shape[1], bool), bad))
        bound = ((H[:, ::2]-H[:, 1::2])**2 *
                 (events[:, ::2] | events[:, 1::2])).max(axis=0)
        le((K[::2]-K[1::2])**2, bound, "CF21")
    print(f"CF auxiliary strict clips={total_clips}")


def audit_projections():
    for n in (5, 6):
        bits, p = ring(n)
        allsites = 2**n-1
        states = np.arange(2**n)
        tab = [cond_table(p, states & ~m) for m in states]
        f = np.exp(rng.normal(size=len(p)))
        f[::7] = 0
        f /= p@f
        u = rng.uniform(size=len(p))
        opening = rng.uniform(size=len(p))
        P_f, P_u = [np.array([P@a for P in tab]) for a in (f, u)]
        d = np.array([entropy(p, f, P) for P in tab])
        for B, PB in enumerate(tab):
            halo = B | ((B << 1) & allsites) | (B >> (n-1)) | \
                (B >> 1) | ((B & 1) << (n-1))
            for D, PD in enumerate(tab):
                J = B | D
                w = tab[J] @ opening
                le((p*w) @ (P_u[B]-PD@P_u[B])**2,
                   (p*w) @ (P_u[B]-P_u[J])**2, "CF13 weighted projection")
                le(entropy(p, P_f[B], PD), d[J]-d[B], "MO5 nested KL")
                if halo & D == 0:
                    equal(PD @ P_u[B], PB @ P_u[D], "CF23 far")
                    le(entropy(p, P_f[B], PD), d[D], "MO4 far")
        # A conditional average on nested bands, checked with outside weights.
        for _ in range(100):
            seq = rng.permutation(n)
            bands = np.r_[0, np.cumsum(1 << seq)]
            H, X = [], []
            for i in range(n):
                lo, hi = bands[i:i+2]
                h = .27*P_u[lo]+.73*P_u[hi]
                H.append(h)
                X.append(h-P_u[lo])
                equal(tab[hi] @ X[-1], 0., "CF18 centered band")
            X = np.array(X)
            gram = (X*p) @ X.T
            equal(gram, np.diag(np.diag(gram)), "CF18 orthogonal bands")
            le(gram.trace(), p@((u-P_u[-1])**2), "CF18 total")
            i = int(rng.integers(1, n-1))
            V = abs(X[:i].sum(axis=0)) > .05
            outer = (X[i:]**2).sum(axis=0)
            equal(tab[bands[i]] @ outer, outer, "CF25 inner conditioning")
            equal(p@(V*outer), p@((tab[bands[i]]@V)*outer), "CF25 tower")
            # WT5 and the input KL bound of MO6 without identifying p and q.
            masks = rng.integers(0, 2**n, (3, 4))
            g, charge = f.copy(), 0.
            for choices in masks:
                A = np.stack([tab[B] @ g for B in choices])
                g = np.sqrt(A).mean(axis=0)**2
                charge += d[choices].mean()
                le(divergence(p, f, g), charge, "MO6 initial KL")
                le(exp(-charge), p@g, "MO6 normalization")
                for D in (1, 3, allsites):
                    rhs = np.mean([np.sqrt(max(0., entropy(p, a, tab[D]))) for a in A])
                    le(entropy(p, g, tab[D]), 20*rhs*rhs, "MO4/WT5")
        h = np.exp(2*rng.normal(size=len(p)))
        for P in tab:
            le(p @ (f*np.log(h/(P@h))), entropy(p, f, P), "SP5")
            J = entropy(p,h,P)+divergence(p,P@h,h)
            equal(J, .5*np.sum((p[:,None]*P)*jeff(h[:,None],h[None,:])), "SP20")


def kernel_estimates(p, K, H, h, bad):
    KH = K@H
    z = h/(K@h)
    A = (H > 0) & (KH < H/2)
    u = H**2
    E = p@(H*(H-KH))
    le(p @ (u*np.log(z)), 5*E+(p[A]*u[A])@(1+np.maximum(0,np.log(z[A]))), "SP3")
    mass, b = p@bad, p[A]@u[A]
    if A.any():
        verify((K@bad)[A] >= 1/4-1e-12, "SP4 bad return")
        le(p[A]@z[A], 16*mass, "SP4 z")
        le((p[A]*u[A])@(1+np.maximum(0,np.log(z[A]))),
           b*(1+np.log1p(16*mass/b)), "SP4 Jensen")
    v = rng.normal(size=(len(p),4))
    le((p*z)@((K@v)**2), p@(v*(K@v)), "SP2")
    # The integrated generator bound also works without positive spectrum.
    le(p@(u*(1-(K@h)/h)), E, "SP11 rate")
    return 5*E+(b*(1+np.log1p(16*mass/b)) if b > 0 else 0), b


def audit_kernels():
    low_count = 0
    for n in (5, 9, 24):
        for _ in range(100):
            # Nonnegative Gram kernels, generally not projections, no prescribed hold.
            C = rng.exponential(size=(n, n+7))**1.55
            W = C@C.T
            p = W.sum(axis=1)/W.sum()
            K = W/W.sum(axis=1,keepdims=True)
            H = np.r_[np.ones(1), rng.random(n-1)**5]
            H[1::4] = 0.
            h = np.exp(rng.uniform(-22,22,n))
            _, b = kernel_estimates(p,K,H,h,np.ones(n))
            low_count += int(b>0)
            # Operator form of SP2 on the entire finite vector space.
            A = p[:,None]*K-K.T@((p*h/(K@h))[:,None]*K)
            le(0., np.linalg.eigvalsh(A), "SP2 PSD")
    verify(low_count>200, "many nonempty low sets")
    p = np.array([.98,.01,.01])
    K = np.array([[1-1/49,1/98,1/98],[1,0,0],[1,0,0]])
    equal(p@K,p,"star invariant")
    equal(np.sort(np.linalg.eigvals(K).real),[-1/49,0,1],"star spectrum")
    equal((K@np.array([0.,1.,1.]))[1:],0.,"star support")
    p = np.array([1e-12,1-1e-12])
    f = np.array([1.,0.])
    h = f+1e-40
    verify(np.log(h[0]/(p@h))>27, "rare log term")
    print(f"SP2–4 nonempty low sets on Gram tables={low_count}")


def trimmed(p, a, mass):
    order = np.argsort(-a)
    before = np.r_[0, np.cumsum(p[order])[:-1]]
    weights = np.clip(mass-before, 0, p[order])
    return (weights@a[order])/mass


def audit_adaptive_paths():
    bits, p0 = ring(7)
    states = np.arange(len(p0))
    controls = bits[:,1]
    weights = bits[:,2:].sum(axis=1)
    bad = bits[:,0].astype(bool)
    p = np.where(bad,.001*p0/(p0@bad),.999*p0/(p0@(~bad)))
    H = np.where(bad,(weights/5.)**4,controls)
    v = H**2
    alpha = p@v
    F = H**.25
    tab = {m:cond_table(p,states&~m) for m in (4,8,12,16,32,48,64,112,127)}
    allP = tab[127]
    groups = [(4,112), (8,48), (12,64), (32,12), (112,4)]
    stages = []
    low = 0
    for rep in range(10):
        for left, right in groups:
            C = np.where(controls[:,None]==0,tab[left],tab[right])
            P = tab[int(rng.choice([4,8,16,32,64]))]
            radii = np.where(controls==0,left.bit_count(),right.bit_count())/64
            gamma = float(rng.choice([0.,.01], p=[.8,.2]))
            A = .75*(1-gamma)
            lam = .25*(1-gamma)
            K = A*C+lam*P+gamma*allP
            equal(p@K,p,"SP6 adaptive invariant")
            equal(p[:,None]*K,K.T*p,"SP6 reversible")
            le(0.,np.linalg.eigvalsh(p[:,None]*K),"SP6 PSD")
            a = A*radii**2
            fixed = lam/64**6
            M = .001
            a1 = trimmed(p,a,M)
            a4 = trimmed(p,a**4,M)
            le(p@(bad*a),M*a1,"SP7 trim")
            le(a1+a4*(1+np.log1p(1/a4)),2*max(a),"SP7 row bound")
            Cosc = 64/5
            q = H - P@H
            E = p@(H*(H-K@H))
            le(E,2*lam*(p@(q*q))+.5*(4*Cosc)**2*M*a1+2*gamma*alpha, "SP9")
            h = np.exp(5*rng.normal(size=len(p)))
            cost,b = kernel_estimates(p,K,H,h,bad.astype(float))
            low += int(b>0)
            corr = 1-2**(-.25)-gamma
            loc = (H>0) & (K@H < H/2)
            verify(bad[loc],"SP10 low localization")
            le(corr*F[loc],Cosc*(fixed**(1/6)+np.sqrt(a[loc])),"SP10 root")
            le(b,2**7*(Cosc/corr)**8*M*(fixed**(4/3)+a4),"SP10 integral")
            stages.append((K,cost))
    support = H > 0
    survival = support.astype(float)
    subtotal = 0
    for K, cost in reversed(stages):
        survival = support*(K@survival)
        verify(survival[support]>0,"SP12 path positive on support")
        subtotal += cost
        le(-(p[support]*v[support])@np.log(survival[support]),subtotal, "SP12")
    # Carry a tilted initial density forward, killing at every observation.
    survivors = p*v
    for K,_ in stages:
        survivors = (survivors@K)*support
    equal(survivors.sum(), (p*v)@survival,"SP12 forward/reverse recurrence")
    verify(low>0,"SP10 actual low rows")
    # Raw rate matrix with detailed balance, generally no positive spectrum.
    for _ in range(50):
        edges = rng.exponential(size=(12,12))
        edges += edges.T
        np.fill_diagonal(edges,0.)
        q = rng.uniform(.01,1.,len(edges))
        q /= q.sum()
        k = edges/q[:,None]
        g = np.exp(rng.uniform(-8,8,len(q)))
        H = rng.random(len(q))**2
        Lg = k@g-k.sum(axis=1)*g
        le(-(q*H*H)@(Lg/g),.5*np.sum(edges*(H[:,None]-H[None,:])**2),"SP11")
    print(f"SP6–12 adaptive stages={len(stages)}, low stages={low}, "
          f"survival={(p*v)@survival/alpha:.7f}")


def audit_pooled():
    # Disjoint positive labels, rare global moves concentrated on special rows.
    M = 9
    lab, alert, bad, pos = np.array(list(product(range(M), range(2), range(2), range(5)))).T
    p = (np.where(alert,.0003,.9997)*np.where(bad,.02,.98) *
         np.take([.42,.21,.2,.1,.07],pos))/M
    equal(p.sum(),1.,"SP13b reference law")
    global_move=cond_table(p,alert)
    local=cond_table(p,lab+M*(alert+2*bad))
    H=(lab[:,None]==np.arange(M))*np.where(bad,(pos/4.)**4,1.)[:,None]
    F=H**2
    B=(lab[:,None]==np.arange(M))*bad[:,None]
    verify(B.sum(axis=1)<=1,"SP13a overlap")
    stages=[]
    for i in range(12):
        gamma=np.where(alert,1.,(i%5+1)/100)
        K=gamma[:,None]*global_move+(1-gamma[:,None])*local
        equal(p@K,p,"SP13b stationary")
        equal(p[:,None]*K,K.T*p,"SP13b reversible")
        qhigh=p@(gamma>1/16)
        low=(H>0)&(K@H<H/2)
        reg=low & (gamma[:,None]<=1/16)
        high=low & (gamma[:,None]>1/16)
        verify(reg.any() and high.any(),"SP13b both low-row classes")
        verify(B[reg],"SP13b regular low in bad")
        verify((K@B)[reg]>=1/4,"SP13b regular low support")
        h=np.exp(rng.uniform(-13,13,H.shape))
        z=h/(K@h)
        massB=(p@B).sum()
        le((p@(z*reg)).sum(),16*massB,"SP13b regular Jensen budget")
        le((p@z).sum(),M,"SP13b high Jensen budget")
        b0=(p@(reg*F)).sum()
        b1=(p@(high*F)).sum()
        le(b1,qhigh,"SP13b high mass")
        cost=5*(p@(H*(H-K@H))).sum()+b0*(1+log(1+16*massB/b0)) + \
             qhigh*(1+log(1+M/qhigh))
        le((p@(F*np.log(z))).sum(),cost,"SP13b charge")
        stages.append((K,cost))
    hold=(F>0).astype(float)
    forward=np.dot(np.diag(p),F)
    subtotal=0.
    support=F>0
    for K,cost in reversed(stages):
        hold=support*(K@hold)
        subtotal+=cost
        le(-((p[:,None]*F)[support]@np.log(hold[support])),subtotal,"SP13c")
    for K,_ in stages:
        forward=(K.T@forward)*support
    equal(forward.sum(),(p@(F*hold)).sum(),"SP13c paths")
    # Endpoint reads with the same law and nonzero static errors.
    read_start = np.eye(M)[lab]
    read_end = np.eye(M)[(lab+(pos==4))%M]
    mu = (p@F).sum()
    eta = (p@(F*(2-read_start-read_end))).sum()
    verify(0<eta<mu/2,"SP34 soft read")
    terminal = read_end.copy()
    for K,_ in reversed(stages):
        terminal = K@terminal
    matrix = read_start.T@(p[:,None]*terminal)
    agree = np.trace(matrix)
    for lam in (1.,-log(agree),12.):
        g = support*np.exp(-lam*(1-read_end))
        for K,_ in reversed(stages):
            g = support*(K@g)
        g *= np.exp(-lam*(1-read_start))
        penalty = -((p[:,None]*F)[support]@np.log(g[support]))
        le(penalty,subtotal+lam*eta,"SP36 soft penalties")
        le(mu*exp(-penalty/mu),(p@(F*g)).sum(),"SP36 Jensen")
        le((p@(F*g)).sum(),agree+(1-agree)*exp(-lam),"SP36 true endpoints")
    audit_rank(matrix)
    print(f"SP13b–c pooled labels={M}, high-row mass={qhigh:.6g}")


def audit_rank(matrix):
    p=matrix.sum(axis=0)
    M=len(p)
    equal(p,matrix.sum(axis=1),"SP37 end marginals")
    verify((p*M>=.75)&(p*M<=1.25),"SP37 ballot bound")
    B = matrix/np.sqrt(p[:,None]*p[None,:])
    sigma = np.linalg.svd(B-np.sqrt(p[:,None]*p[None,:]),compute_uv=False)
    P = np.trace(matrix)
    le(np.trace(B)**2/M-1,sigma@sigma,"SP38 Hilbert–Schmidt")
    for theta in (.0001,.03,.1,.4,.6,.9,.99,.999):
        n = (sigma>theta).sum()
        le(.8*M*P-1-M*theta,n,"SP37 matching")
        le(M-1-4*M*(1-P)/(3*(1-theta)),n,"SP37 near-one")


def audit_ranks():
    for M in (3,9,21,43):
        for _ in range(20):
            p = rng.uniform(.9,1.1,M)
            p /= p.sum()
            # A mixture of cyclic shifts need not be reversible or symmetric.
            B = np.eye(M)*min(p)
            for _ in range(6):
                shift = int(rng.integers(M))
                amount = rng.uniform(0,.2)
                B = (1-amount)*B+amount*np.roll(B,shift,axis=1)
            B += np.diag(p-min(p))
            audit_rank(B)


def logstar(x):
    n=0
    while x>1:
        n+=1
        x=log(x)
    return n


def chi(t):
    t = np.asarray(t)
    w = np.clip(t,1e-12,1-1e-12)
    return np.exp(-np.logaddexp(0.,1/w-1/(1-w)))


def profile(t,D):
    t = np.clip(t,0,1)
    N = 100+logstar(D+np.e)
    steps = [min(D,128+32*log(N))]
    while steps[-1]<D:
        b = steps[-1]/16
        steps.append(D if b>=log(D) else exp(b))
    m = len(steps)-1
    verify(m<=N,"SP15 stop")
    v = chi(t*(4 if m else 1))
    out = steps[0]*v/(1+steps[0]*(1-v))
    for i in range(m):
        v = (t-.25)*4*m/3-i
        local = steps[i]+(steps[i+1]-steps[i])*chi(2*v-1)
        out = np.where(v>=0,local,out)
    return out


def audit_profile():
    obs, largest = 0.,0.
    for D in (1.,10.,120.,270.,310.,1200.,58000.,2.e10,1.e30,1.e100,1.e300):
        N = 100+logstar(D+np.e)
        h = 1/(16*N)
        base = np.linspace(0.,1.,6001)
        T = profile(base,D)
        le(T[:-1],T[1:],"SP15 monotone")
        equal(T[[0,-1]],[0,D],"SP15 endpoints")
        a = .5*exp(-D)/(-np.expm1(-D))
        logc = log(.5+a)
        for step in (h,h/7,h/100):
            other = profile(base+step,D)
            delta = np.maximum(0.,other-T)
            nz = delta>0
            # Log of J to keep steps with D far beyond exp underflow.
            logJ = logc - T[nz]+np.log(-np.expm1(-delta[nz]))+np.log(delta[nz])
            obs = max(obs,exp(max(logJ)-2*log(step)))
            le(logJ-2*log(step),log(1e8),"SP14 J/step^2")
            le(delta,1e5*step*N*(1+D),"SP14 log derivative")
            le(abs(np.exp((logc-T)/8)-np.exp((logc-other)/8)),1e5*step,
               "SP17 eighth root")
            c1 = 1+2*a-np.exp(logc-T)
            c2 = 1+2*a-np.exp(logc-other)
            le(jeff(c1,c2),1e8*step**2,"SP14 complement")
            largest = max(largest,max(delta))
    verify(largest>1e150,"genuine high log step")
    print(f"SP14–17 maximum sampled J/step^2={obs:.3g}, "
          f"maximum sampled log jump={largest:.3g}")


def audit_backwards():
    # Finite floating-point profiles see few iterations. Check the spacing
    # condition separately up to 512 hypothetical transitions.
    for m in (1,2,3,12,35,111,512):
        n = 100+m
        rank = np.arange(m,0,-1)
        gaps = (1/n+1/rank**2)/16
        le(sum(gaps)+m/(16*n),.25,"SP22c total length")
        for p in range(1,m+1):
            le(1/(16*p*p),gaps[-p:],"SP22c terminal spacing")
    for D in (10.,510.,1e7,1e10,1e25,1e80,1e300):
        N = 100+logstar(D+np.e)
        stop = 128+32*log(N)
        steps = [D]
        while steps[0]>stop:
            steps.insert(0,max(stop,16*log(steps[0])))
        m = len(steps)-1
        verify(m<=N,"SP22a cap")
        base = np.linspace(0.,1.,5003)
        for preset in range(max(1,m)):
            lengths = np.arange(m,0,-1)
            gap = (1/lengths**2 if not preset else (lengths<=preset)/preset)
            gap = (gap+1/N)/16
            width = 1/(16*N)
            head = 1-sum(gap)-width*m
            verify(head>=.75,"SP22c head")

            def evaluate(t):
                w = chi(t/head)
                out = steps[0]*w/(1+steps[0]*(1-w))
                walk = head
                for i in range(m):
                    walk += gap[i]
                    v = chi((t-walk)/width)
                    out = np.where(t>=walk,steps[i]+(steps[i+1]-steps[i])*v,out)
                    walk += width
                equal(walk,1.,"SP22c normalized length")
                return out

            T = evaluate(base)
            equal(T[[0,-1]],[0.,D],"SP22a endpoints")
            le(T[:-1],T[1:],"SP22a monotone")
            loss = D
            for p in range(1,m):
                loss = log(np.e+loss)
                le(steps[m-p],128*loss,"SP22b inverse bound")
                if preset and preset != p:
                    continue
                width_bound=1/(16*p*(1 if preset else p))
                for h in (width_bound,width_bound/19):
                    dif = np.maximum(0,evaluate(base+h)-T)
                    use = dif>0
                    logJ = -T[use]+np.log(-np.expm1(-dif[use]))+np.log(dif[use])
                    le(logJ-2*log(h),log(1e8*loss),"SP22a logarithmic tail")
    t = np.geomspace(1.e-8,600.,10000)
    ratio = t*(1+np.exp(-t/2))/(-np.expm1(-t/2))
    le(ratio,t+4,"SP22d")


def audit_holes():
    minima=[]
    for L in (512,768,1024):
        banned=0
        for center in (-L//8,L//8):
            for r in range(-(L//16+L//256+2),L//16+L//256+3):
                banned |= 1<<((center+r)%L)
        allbits = (1<<L)-1
        mask = allbits^banned
        moved = [((mask>>i)|(mask<<(L-i)))&allbits for i in range(L)]
        # Translate one hole to zero and check every pair of other offsets.
        smallest = min(((mask&x)&y).bit_count() for x in moved for y in moved)
        le(L-6*(2*(L//16+L//256+2)+1),smallest,"SP23 union")
        minima.append((smallest/L)**4)
    verify(np.array(minima)>1e-4,"SP23 triple intersections")
    print(f"SP23 minimum triple fraction={min(minima):.7g}")


def audit_geometry():
    for k in (32,47,64,127):
        active = np.array([[(t+(pos<off))%k for pos in range(4)]
                           for t in range(k) for off in range(4)])
        verify(len(np.unique(active,axis=0))==4*k,"SP24 distinct")
        verify(((np.roll(active,-1,axis=0)-active)%k).sum(axis=1)==1,"SP24 neighbor")
        for i in range(4):
            verify(np.bincount(active[:,i])==4,"SP24 projections")
        for b in (8,16,24,64):
            L,R=k*b,3*b//4
            verify(2*R+1<2*b and R<=L//16,"SP31 no second cell")
            # All possible axial shifts including signed and wrapped cells.
            for sign in (-1,1):
                middle = np.arange(L)+sign*(b-1)/2
                mesh = np.round(middle/(b//4))*(b//4)
                verify(abs(middle-mesh)+(b-1)/2 <= R,"SP31 cover")
            q = np.arange(1,L//16+1)
            t = (2*q+1)/L
            verify(t+t**4<.2,"SP27 stable")
    print("SP24 geometry checked on 16 tori")


def audit_cycle():
    for X,d in ((2,8),(3,4),(3,6),(4,4)):
        lam = 1/(X*d)
        x = np.array(list(product(range(X),repeat=d)))
        walls = (x!=np.roll(x,-1,axis=1)).sum(axis=1)
        weights = lam**walls
        p = weights/weights.sum()
        exact = (1+(X-1)*lam)**d+(X-1)*(1-lam)**d
        equal(exact,weights.sum(),"SP26 trace")
        derivative = d*(X-1)*lam*((1+(X-1)*lam)**(d-1)-(1-lam)**(d-1))
        equal(derivative,weights@walls,"SP26 wall count")
        prob_j = p@((walls>0)&(x==0).any(axis=1))
        le(prob_j,(p@walls)/X,"SP26 single label")
        # Enumerate legal single-cell fibers on a reduced ring.
        code = np.arange(X**d)
        place = X**np.arange(d-1,-1,-1)
        f = np.exp(2*rng.normal(size=len(p)))
        f /= p@f
        whole, path = 0.,0.
        for i in range(d):
            key = code-x[:,i]*place[i]
            norm = np.bincount(key,weights=p)
            touching = (((x[:,i]==0) != (x[:,(i+1)%d]==0)) |
                        ((x[:,i]==0) != (x[:,(i-1)%d]==0)))
            nz = np.bincount(key,weights=p*(x[:,i]==0))
            conditional = nz[key]/norm[key]
            le(2*(p@(conditional*(1-conditional))),2*p@touching,
               "SP28 incident wall in one of two copies")
            mean = np.bincount(key,weights=p*f)/np.where(norm>0,norm,1.)
            whole += p@((f-mean[key])*np.log(f))
            for color in range(1,X):
                u = int(color*sum(place[:i]))
                v = u+color*place[i]
                verify(key[u]==key[v],"SP31 same outside")
                flow = p[u]*p[v]/norm[key[u]]
                le(1/(12*d*d*X**3),flow,"SP31 middle/endpoint flow",tol=1e-16)
                path += flow*jeff(f[u],f[v])
        le(path,whole,"SP32 selected edges")
    # Uniform bound on all three types of fiber with an illegal tail.
    smallest=1.
    for X in (2,7,100,10**4,10**10):
        for k in (32,64,128):
            d = 4*k
            L = 8*k
            lam = 1/(d*X)
            junk = L**(-12)*X**(-4)
            partition = (1+(X-1)*lam)**d+(X-1)*(1-lam)**d+junk
            endpoint_flow = lam**2/(1+(X-1)*lam**2+junk)/partition
            middle_flow = lam**4/((2+(X-2)*lam)*lam**2+junk)/partition
            scaled = min(endpoint_flow,middle_flow)*d**2*X**3
            verify(scaled>=1/12,"SP31 uniform flow")
            smallest=min(smallest,scaled)
    a = np.exp(rng.uniform(-22,2,50000))
    b = np.exp(rng.uniform(-25,2,50000))
    A = np.maximum(8*np.maximum(a,b),4*jeff(a,b))
    le(np.log(A/b),A/a,"SP30 exponential recurrence")
    print(f"SP26–32 minimum scaled flow={smallest:.6f}")


if __name__=="__main__":
    audit_auxiliary()
    audit_projections()
    audit_kernels()
    audit_adaptive_paths()
    audit_pooled()
    audit_ranks()
    audit_profile()
    audit_backwards()
    audit_holes()
    audit_geometry()
    audit_cycle()
    print(f"OK {checks:,} scalar comparisons")

