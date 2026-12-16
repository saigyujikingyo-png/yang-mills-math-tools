#!/usr/bin/env python3
"""Independent finite checks of LY. Uses numpy only. Never reads field data."""
import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
from math import ceil, comb, exp, factorial, log
import numpy as np

la = np.linalg
rng = np.random.default_rng(1491226)


def near(a, b, e=3e-9):
    assert np.allclose(a, b, rtol=e, atol=e), (a, b)


def bound(a, b):
    assert np.all(np.asarray(a) <= np.asarray(b)+2e-8*(1+np.abs(b))), (a, b)


def order(a, b):
    diff = b-a
    bound(-la.eigvalsh((diff+diff.T)/2)[0], 1e-9*la.norm(b))


def power_tensor(a, p):
    out = a
    for _ in range(1, p):
        out = np.kron(out, a)
    return out


def column_stochastic_rank(a, lam):
    keep = np.flatnonzero(a.sum(axis=1))
    cols = np.flatnonzero(a.sum(axis=0))
    if not len(keep):
        return 0
    sub = a[np.ix_(keep, cols)].astype(float)
    norm = sub/np.sqrt(sub.sum(axis=1)[:, None]*sub.sum(axis=0))
    return np.count_nonzero(la.svd(norm, compute_uv=False) >= 1-lam-1e-11)


def geometry():
    # Thresholds use physical length 16 and genuine multi-interval walls.
    b = 2**21
    period = 16*b
    gates = 4*b*np.arange(4)
    rad = [b//16]+[3*b*i//8 for i in range(1, 5)]
    q = 4
    delta = b//(32*q)
    times = (2*np.arange(1, 2*q+1)-2*q-1)*(delta//2)
    d = 24
    cases = [(times[:2], 1, d//4), (times, d//4, d),
             ([0], rad[2], rad[3]), ([0], rad[3], rad[4])]

    def dist(x):
        return abs((x+period//2) % period-period//2)

    def geometry_values(points, i):
        center, inner, outer = cases[i-1]
        t, space = points[:, 0], points[:, 1:]
        time = np.min(dist(t[:, None]-np.asarray(center)), axis=1)
        ds = np.min(dist(space[:, :, None]-gates), axis=1)
        old = ds[:, :i-1].max(axis=1) if i>1 else np.zeros(len(points), int)
        before = (old<=rad[i-1]) & (time<=inner)
        after = (ds[:, :i].max(axis=1)<=rad[i]) & (time<=outer)
        inside = (dist(t)<=rad[i]) & (ds[:, i-1]>=rad[i])
        wall_faces = np.column_stack([dist(t)==rad[i], dist(space-gates[i-1])==rad[i]])
        top = min(outer-inner, rad[i]-rad[i-1])-2
        height = np.clip(np.maximum(time-inner, old-rad[i-1]), 0, top)
        return before, after, inside, wall_faces, height, top

    m_count = e_count = wall_count = cross_count = total = 0
    for i in range(1, 5):
        centers, inner, outer = cases[i-1]
        for _ in range(6):
            n = 3072
            origins = rng.integers(period, size=(n,4))
            coord = np.argsort(rng.random(size=(n,3)), axis=1)
            time_dist = rng.choice([0, inner, outer, rad[i]], n)
            origins[:, 0] = np.where(time_dist==rad[i], 0, rng.choice(centers,n)) + \
                time_dist*rng.choice([-1,1], n)+rng.integers(-1,2,n)
            for k in range(3):
                offset = rng.choice([0, rad[i-1], rad[i], rad[i]+2], n)
                origins[np.arange(n), 1+coord[:, k]] = gates[k]+ \
                    offset*rng.choice([-1,1],n)+rng.integers(-1,2,n)
            direct = rng.integers(0, 4, n)
            second = (direct+rng.integers(1,4,n)) % 4
            dx, dy = np.eye(4, dtype=int)[direct], np.eye(4, dtype=int)[second]
            data = [geometry_values(points, i)
                    for points in (origins, origins+dx, origins+dx+dy, origins+dy)]
            heights = np.stack([c[4] for c in data])
            assert max(np.ptp(heights, axis=0)) <= 1
            lev = np.minimum(heights, np.roll(heights,-1,axis=0))
            changes = (lev!=np.roll(lev,1,axis=0)).sum(axis=0)
            assert not np.any((changes!=0)&(changes!=2))
            cross_count += np.count_nonzero(changes)
            all_inside = np.logical_and.reduce([c[2] for c in data])
            for j in range(4):
                a, f = data[j], data[(j+1)%4]
                ax = direct if j%2==0 else second
                wall = (a[3]&f[3]&(~np.eye(4, dtype=bool)[ax])).any(axis=1)
                c = a[1]&f[1]
                inside = a[2]&f[2]
                before = a[0]&f[0]
                start, end = before&~c, inside&wall&~c
                assert np.all(~start | (inside&~wall))
                assert np.all(~(inside&c) | wall)
                assert np.all(~inside | wall | all_inside)
                assert np.all(lev[j,start]==0)
                assert np.all(lev[j,end]==a[5])
                if i==4:
                    assert not c.any()
                m_count += start.sum()
                e_count += end.sum()
                wall_count += (inside & c).sum()
            total += n
    assert min(m_count,e_count,wall_count,cross_count)>0
    # Exact positions for a toy instance of the three groups and q pairs.
    for j in range(q):
        assert times[2*j+1]-times[2*j] == delta
    grouped = []
    T = delta//10
    for length, off in ((11,0),(7,2*T),(7,4*T)):
        centers = [(2*j+1)*T//(2*length)+off for j in range(length)]
        assert (length==1 or min(np.diff(centers))>6*d)
        assert 0 <= centers[0]-d < centers[-1]+d <= delta//2
        for t in times:
            assert abs(t)+delta//2+d <= rad[2]
            grouped.extend([(t+v-d,t+v+d) for v in centers])
    grouped.sort()
    assert all(a[1]<c[0] for a,c in zip(grouped,grouped[1:]))
    print("LY3-5,18 faces, cross faces, M, E, W, strips:",
          total, cross_count, m_count, e_count, wall_count, len(grouped))


def compression():
    # Integer weights for M -> E -> V and a nontrivial right colour.
    count = found = change = 0
    for size in range(3, 12):
        for _ in range(80):
            joint = rng.integers(1, 5, (size,size))
            transition = rng.integers(1, 4, (size,size))
            joint += np.diag(rng.integers(60, 6000, size))
            transition += np.diag(rng.integers(20, 4200, size))
            colour = rng.integers(0, 3, size)
            for ell in range(3):
                accept = (rng.random(size)<.8)
                active = (colour==ell)
                left = joint*accept[:, None]
                # Original law proportional to joint(M,E)*transition(E,V).
                me = left*(transition @ active.astype(int))
                mv = (left @ transition)*active
                if not mv.sum():
                    continue
                assert mv.sum()==me.sum()
                assert np.array_equal(mv.sum(axis=1), me.sum(axis=1))
                # Misusing an E prior that omits the right class is detectable.
                if not np.array_equal(me*left.sum(), left*me.sum()):
                    change += 1
                p,q = mv.sum(axis=1),mv.sum(axis=0)
                d = int(mv.sum()-np.trace(mv))
                for la_inv in (2, 5, 11, 51):
                    good = ((np.diag(mv)>0) &
                            (4*la_inv*np.diag(mv)>=(4*la_inv-1)*np.maximum(p,q)))
                    assert q[~good].sum() <= 8*d*la_inv
                    assert good.sum() <= column_stochastic_rank(mv, 1/la_inv)
                    assert column_stochastic_rank(mv, 1/la_inv) <= \
                        column_stochastic_rank(me, 1/la_inv)
                    count += 1
                    found += good.sum()
    assert found>500 and change>300
    print("LY6-9 integer screened tables, good columns, wrong prior detected:",
          count, found, change)


def voting():
    # Exact rational multipliers. The distribution over lists may be uneven.
    checked = misses = flags = trial = 0
    base = list(range(6))
    for s in (2, 3, 4):
        k = 2*s-1
        for run in range(18):
            number = 5
            panels = [list(map(int,rng.choice(base,size=rng.integers(0,4),
                                                replace=False))) for _ in range(number)]
            for j,row in enumerate(panels):
                if run%3==0:
                    panels[j] = [(j+run)%6]
            encoding = np.array([[int(v in panel) for v in base] for panel in panels])
            truth_rows = rng.integers(1, 10, (6,number))
            den = truth_rows.sum(axis=1)
            cnt = truth_rows @ encoding
            a = Q([1,2,3][run%3],5)
            table = (cnt*a.denominator >= a.numerator*den[:,None])
            cap = min(6, 1+run%6)
            long = table.sum(axis=0)>cap
            R = max(map(len,panels))
            assert long.sum()*cap*a.numerator <= 6*R*a.denominator
            seqs = []
            for seq in combinations_with_replacement(range(number),k):
                freq = np.bincount(seq,minlength=number)
                times = (freq @ encoding)
                coeff = factorial(k)
                for n in freq:
                    coeff //= factorial(int(n))
                which = np.flatnonzero((times>=s)&~long)
                out = table[:,which[0]].copy() if len(which) else np.zeros(6,bool)
                if len(which) and not out.any():
                    out[0] = True
                seqs.append((freq, coeff, out, times))
            for v in base:
                empty = wrong = total = aggregate = 0
                for freq,coeff,out,times in seqs:
                    weight = coeff
                    for h,z in zip(freq,truth_rows[v]):
                        weight *= int(z)**int(h)
                    if not out.any():
                        empty += weight
                    elif not out[v]:
                        wrong += weight
                    if times[v]<s and np.dot(freq, encoding.any(axis=1))>=ceil(3*k/4):
                        aggregate += weight
                    total += weight
                    trial += 1
                assert total==int(den[v])**k
                d0=Q(int(den[v]-cnt[v,v]),int(den[v]))
                fp = Q(comb(k,s)*R)*a**(s-1)
                assert Q(empty,total) <= 2*d0+int(long[v])
                assert Q(wrong,total) <= fp
                misses += int(wrong>0)
                old = int(truth_rows[v]@(encoding.any(axis=1)&(encoding[:,v]==0)))
                assert Q(aggregate,total) <= 2**k*Q(old,int(den[v]))**ceil(k/4)
                flags += 1
                checked += 1
    # In a common-noise channel every repeated vote is equal. The probability
    # of an all-wrong report equals the one-shot error, not its kth power.
    e=Q(1,10**4)
    assert e>4**5*e**4
    print("LY16,20 rows, exact exchangeable paths, false events, abstention checks:",
          checked, trial, misses, flags)


def activation():
    cases=0
    detects=0
    for m,r,d in product((7,14,23,40),(1,2,5),(3,6)):
        for _ in range(12):
            f = rng.uniform(0,1,(m,m))**d
            f = f/(1+f.sum(axis=1,keepdims=True)/r)
            V = rng.dirichlet(np.ones(m))
            t = rng.uniform(.18,.52)
            keep = (V@f <= 4*r/m)
            p = f[:,keep]
            act = np.maximum(p-t/2,0)
            z = act/np.maximum(la.norm(act,axis=1)[:,None],t/2)
            cov = z.T@(V[:,None]*z)
            assert max(la.norm(z,axis=1))<=1+1e-12
            near(la.norm(z[p.max(axis=1)>=t],axis=1), 1)
            upper = max(V@(p>t/2))
            bound(la.eigvalsh(cov)[-1],upper)
            bound(upper,8*r/(m*t))
            raw=(p>t/2).astype(float)
            if la.eigvalsh(raw.T@(V[:,None]*raw))[-1]>upper+1e-8:
                detects+=1
            cases+=1
    assert detects>0
    print("LY12-14 bounded activations, failures without normalizing:",cases,detects)



def root_space(m):
    # A positive semigroup with m almost conserved classes, two sites apiece.
    size=2*m
    e = np.arange(size)//2
    r = rng.uniform(.001,.008,(size,size))
    r += np.diag(np.repeat(rng.uniform(2,55,m),2)) @ (e[:,None]==e)
    r = (r+r.T)/2
    generator = np.diag(r.sum(axis=1))-r
    lam,a=la.eigh(generator)
    def w(t):
        out=(a*np.exp(-t*lam)) @ a.T
        assert out.min()>-1e-12
        return np.maximum(out,0)
    # Assign every ordered pair to a common symmetric category. Mixed
    # categories are arbitrarily partitioned, so the f_v need not be orthogonal.
    labels=np.minimum(e[:,None],e)
    mask = (rng.random((size,size))<.5)
    mask = np.tril(mask)|np.tril(mask,-1).T
    labels[mask] = np.maximum(e[:,None],e)[mask]
    f=[]
    for v in range(m):
        k=w(.25)*(labels==v)
        s,V=la.eigh(k)
        assert s[-1]>.5 and s[-2]<.5
        f.append(np.abs(V[:,-1]))
        near(k@f[-1],s[-1]*f[-1])
    return lam, a, w, labels, np.asarray(f)


def ring():
    total=overlap=moved=0
    for m in (2,3,4,6):
        for _ in range(14):
            lam,e,w,labels,f=root_space(m)
            F=f.T@f
            P=e[:,:m]@e[:,:m].T
            proj=[np.outer(a,a) for a in f]
            assert la.norm(F-P)>1e-7
            if la.norm(f@f.T-np.eye(m))>1e-7:
                overlap+=1
            off = f@f.T-np.eye(m)
            near(la.norm(off)**2, np.trace(F@F)-m)
            near(la.norm(off)**2, la.norm(F-P)**2-2*np.trace((np.eye(len(F))-P)@F))
            frame_maj=sum((w(.25)*(labels==v))@(w(.25)*(labels==v)) for v in range(m))
            order(F,4*frame_maj)
            for k in (4,7,11):
                seg=[.25]+list(.75*rng.dirichlet(np.ones(k-1)*4))
                kernels=[w(t) for t in seg]
                full=0
                for v in range(m):
                    R=proj[v]
                    transfer=np.eye(2*m)
                    root=np.eye(2*m)
                    for t in seg:
                        H=w(t)*(labels==v)
                        G=np.sqrt(H*R)
                        A=H-R
                        B=G-R
                        bound(la.norm(B),la.norm(A))
                        near(np.sum((A-2*B)*R), np.sum((np.sqrt(H)-np.sqrt(R))**2*R))
                        bound(np.sum((A-2*B)*R), la.norm(A)**2)
                        # Adding the missing endpoints to the cut path.
                        near(np.sum((np.sqrt(R*w(t))-R)**2*(labels!=v)),
                             np.sum((w(t)*R-2*np.sqrt(w(t)*R)*R+R**2)*(labels!=v)))
                        transfer=transfer@H
                        root=root@G
                    fixed=np.trace(transfer)
                    full+=fixed
                    ringcost=fixed+1-2*np.trace(root)
                    bound(0.,ringcost)
                    if k==4:
                        direct=0.
                        for pos in product(range(2*m),repeat=k):
                            cut=prod=1.
                            for j, t in enumerate(seg):
                                x,y=pos[j],pos[(j+1)%k]
                                cut*=kernels[j][x,y]*int(labels[x,y]==v)
                                prod*=R[x,y]
                            direct+=(cut**.5-prod**.5)**2
                        near(ringcost,direct)
                    total+=1
                bound(full,np.trace(w(1.)))
            for t in (.004,.06,.17):
                def h(v):
                    return w(t)*(labels==v)
                extra=sum(np.sum((w(t)-h(v))*proj[v]) for v in range(m))
                near(extra,np.trace(F@w(t))-.5*(la.norm(w(t))**2+m-
                     sum(la.norm(h(v)-proj[v])**2 for v in range(m))))
                moved+=1
    print("LY21-25 nonorthogonal frames, positive-ring checks, restored weights:",
          overlap,total,moved)


def leakage():
    trials=short=reverse=detected=0
    for q in (1,2,3):
        for _ in range(8):
            lam,a,w,labels,f=root_space(2)
            m=len(f)
            F=f.T@f
            gap=.038
            width=.014
            f0=la.eigvalsh(F)[-1]
            Z=np.array([power_tensor(z,q) for z in f])
            W = power_tensor(w(width),q)
            Wg = power_tensor(w(gap),q)
            # Candidate membership is a function of both ends, not symmetric.
            candidates=8
            rr=2
            keys=rng.random((*W.shape,candidates))
            included=keys<=np.sort(keys,axis=-1)[:,:,rr-1,None]
            Js=np.array([W*included[:,:,j] for j in range(candidates)])
            near(Js.sum(axis=0),rr*W)
            for u,J in enumerate(Js):
                for transpose in (False,True):
                    if transpose:
                        reverse+=1
                    B = J.T if transpose else J
                    for v,z in enumerate(Z):
                        prob=z@J@z
                        near(z@B@z,prob)
                        x=power_tensor(w(.01),q)@z
                        first=x.copy()
                        for _k in range(4):
                            x=Wg@B@x
                        val=first@B@x
                        joint=val/(z@power_tensor(w(.02+5*width+4*gap),q)@z)
                        if abs(joint-prob**5)>1e-10:
                            detected+=1
                        short+=1
            for count in (2,3,4):
                Plow=a[:,:count]@a[:,:count].T
                B=w(gap)@Plow
                qlow=power_tensor(B,q)
                fast=Wg-qlow
                bound(la.norm(fast,2),
                      exp(-gap*lam[count]) if count<len(lam) else 0)
                for rr0 in (1,rr):
                    for step in range(3):
                        # Only one candidate per v is permitted when rr0=1.
                        duration=.01+(step+1)*width+step*gap
                        U = w(duration)
                        actual=0
                        diag_terms=identity=0
                        for v,z in enumerate(Z):
                            one=np.outer(f[v],f[v])
                            gap_op=qlow-np.outer(z,z)
                            chosen=range(candidates) if rr0>1 else [(v+step)%candidates]
                            sumpsi=np.zeros_like(z)
                            for u in chosen:
                                J=Js[u]
                                y=power_tensor(w(.01),q)@z
                                for _l in range(step):
                                    y=Wg@J@y
                                psi=J@y
                                sumpsi+=psi
                                actual+=la.norm(gap_op@psi)**2
                                line=np.zeros_like(psi)
                                for arm in range(q):
                                    terms=[B]*arm+[B-one]+[one]*(q-1-arm)
                                    op=terms[0]
                                    for r in terms[1:]:
                                        op=np.kron(op,r)
                                    line+=op@psi
                                near(line,gap_op@psi)
                                near(Wg@psi,(z@psi)*z+gap_op@psi+fast@psi)
                                diag_terms+=la.norm(np.kron((B-one),
                                           np.eye(len(z)//len(f[v])))@psi)**2
                                identity+=1
                            bound(sumpsi,rr0*(power_tensor(U,q)@z))
                        G=f@U@f.T
                        overlap=la.norm(G-np.diag(G.diagonal()))**2
                        rhs=2*f0*rr0*(la.norm(B-F)**2+overlap)
                        bound(diag_terms,rhs)
                        bound(actual,q*q*rhs)
                        trials+=identity
    assert detected>20
    print("LY26-29 tensor terms, path products, transposed tests, non-iid readings:",
          trials,short,reverse,detected)


def layer_cake():
    # Interlaced subprogressions: enumerate all ballot strings with at most
    # a specified fraction of misses, and all coarsenings.
    tested=0
    for n in range(2,33):
        for r in range(1,min(n//7,3)+1):
            for bad in combinations(range(n),r):
                for m in range(2,n+1):
                    d=n//m
                    assert d*m>=n/2
                    failures=[0]*d
                    for x in bad:
                        if x<m*d:
                            failures[x%d]+=1
                    hits=sum(int(y*n<=4*r*m) for y in failures)
                    assert hits*2>=d
                    tested+=1
    # Check that a tail estimate with excess sum <= exp(am/2) yields
    # a quadratic bound without a factor equal to the histogram size.
    witnesses=0
    for trial in range(300):
        a=float(rng.uniform(.045,.29))
        v=rng.random(rng.integers(16,421))**rng.uniform(.5,5)
        n=int(rng.integers(8,46))
        t=np.exp(-a*np.arange(n+1))
        cap=max((np.maximum(v-u,0).sum()*u**.5 for u in t),default=0.)
        upper=len(v)*(2*t[n])**2
        for j in range(1,n+1):
            hits=np.count_nonzero(v>2*t[j])
            bound(hits,cap*t[j]**(-1.5))
            upper+=cap*t[j]**(-1.5)*(2*t[j-1])**2
        bound(v@v, upper)
        witnesses+=1
    # One and two genuinely independent validation panels are different.
    # The left panel proposes u as a function of its own observation.
    for i in range(3,37):
        prob=Q(1,i)
        false_pair=sum(prob**3 for _ in range(i))
        assert false_pair==prob**2 and prob>false_pair
    print("LY30-34 interlacings, histogram bounds, reuse counterexamples:",
          tested,witnesses,34)



def bridge():
    # Vector Gaussian paths with variable covariance and noncommuting D_i.
    # The path between A_i Y_{i-1} and Y_i has variance 1/beta in each axis.
    # Integrate the exact linear posterior over the two bridge time ranges.
    zz,ww=np.polynomial.legendre.leggauss(24)
    spans=updates=windows=noncomm=0
    for n,dim in product((4,6,8),(2,3,5)):
        for _ in range(3):
            beta=float(rng.uniform(80.,240.))
            total=(n+1)*dim
            x=np.eye(total).reshape(n+1,dim,total)
            links=[None]
            transport=np.zeros((total,total))
            transport[:dim,:dim]=np.eye(dim)
            for i in range(1,n+1):
                a=la.qr(rng.normal(size=(dim,dim)))[0]
                b=la.qr(rng.normal(size=(dim,dim)))[0]
                A=(a*rng.uniform(.92,1.03,dim))@b.T
                links.append(A)
                k=slice(i*dim,(i+1)*dim)
                transport[k]=A@transport[(i-1)*dim:i*dim]+x[i]/beta**.5
            law=transport@transport.T
            predict=[(x[0]@law@xi.T)@la.inv(xi@law@xi.T)@xi for xi in x]
            residual=[None]+[predict[i-1]-predict[i] for i in range(1,n+1)]
            Ds=[np.zeros((dim,dim))]+[D@law@D.T for D in residual[1:]]
            for i,j in combinations(range(1,n+1),2):
                near(residual[i]@law@residual[j].T,np.zeros((dim,dim)))
                noncomm+=int(la.norm(Ds[i]@Ds[j]-Ds[j]@Ds[i])>1e-11)
            near(sum(Ds), np.eye(dim)-predict[-1]@law@predict[-1].T)
            lam=1-la.eigvalsh(predict[-1]@law@predict[-1].T)[0]**.5
            assert 0<lam<.25
            W=[None]
            for i in range(1,n+1):
                x0,y=links[i]@x[i-1],x[i]
                b=x[0]@law@y.T
                cm=x0@law@x0.T
                B=np.zeros_like(x0)
                integral=np.zeros_like(b)
                for z,tweight in zip(zz,ww/2):
                    # Complete bridge time for the variation identity.
                    J=b@la.inv(cm+np.eye(dim)*(1+z)/(2*beta))
                    integral+=tweight*(J@J.T)
                    # Middle half for the raw two-layer test functions.
                    t=.5+z*.25
                    J=b@la.inv(cm+np.eye(dim)*t/beta)
                    B+=tweight*J@((1-t)*x0+t*y)
                near(integral,beta*Ds[i])
                order(B@B.T,48*beta*Ds[i])
                for h in range(n+1):
                    e=B-predict[h]
                    order(e@law@e.T,sum(Ds[min(i,h+1):max(i,h)+1]))
                    spans+=1
                W.append(B)
            for a,b in combinations(range(1,n),2):
                r=b-a
                B=sum(W[a+1:b+1])/r
                cut=B[:,a*dim:(b+1)*dim]
                near(cut@cut.T,B@B.T)
                order((B-x[0])@law@(B-x[0]).T,2*lam*np.eye(dim))
                c=law[a*dim:(b+1)*dim,a*dim:(b+1)*dim]
                precision=la.inv(c)
                singleton=form= B@B.T/beta
                for bits in range(1,2**(r+1)-1):
                    S=set(j for j in range(r+1) if (bits>>j)&1)
                    active=np.array([i for i in range((r+1)*dim) if i//dim in S])
                    inside=precision[np.ix_(active,active)]
                    cost=cut[:,active]@la.solve(inside,cut[:,active].T)
                    affected=[a+j for j in range(1,r+1) if {j,j-1}&S]
                    high=sum(Ds[j] for j in affected)*(len(affected)/r)**2
                    order(cost,high)
                    if len(S)==1:
                        singleton=singleton+cost
                    rate=2/len(S)**2
                    order(form+rate*cost,104*sum(Ds[a+1:b+1])/r**2)
                    updates+=1
                order(singleton,104*sum(Ds[a+1:b+1])/r**2)
                windows+=1
    assert noncomm>100
    print("LY36-40 bridge spans, windows, subset updates, noncommuting pairs:",
          spans,windows,updates,noncomm)


def stopping():
    checked=cuts=windows=losses=0
    for n,k in product((9,17,34,65),(3,5,8)):
        M=1
        while M<16*n:
            M*=2
        shift=M//3
        # Check all intervals, including those at the endpoint, in both grids.
        for a,b in combinations(range(n+1),2):
            size=1
            while size<6*(b-a):
                size*=2
            assert size<12*(b-a)
            assert min(shift%size, (-shift)%size)>=size//3 or size==M
            assert any((a-h)//size==(b-1-h)//size for h in (0,shift))
            windows+=1
        for _ in range(3):
            eta=.85
            D=np.zeros((M,k,k))
            for _j in range(1+n//8):
                d=rng.integers(n)
                x=rng.normal(size=(k,rng.integers(1,k+1)))
                D[d]+=x@x.T
            D/=la.eigvalsh(D.sum(axis=0))[-1]
            # Here 2 lambda is normalized to one by homogeneity.
            theta=4/(n*eta)
            removed=[[] for _ in range(n)]
            for start in (0,shift):
                def visit(block,V):
                    if not len(V.T) or not np.any(block<n):
                        return 0
                    qsum=D[block].sum(axis=0)/len(block)
                    e,U=la.eigh(V.T@qsum@V)
                    take=e>theta
                    discarded=V@U[:,take]
                    rem=V@U[:,~take]
                    weight=discarded.shape[1]*len(block)
                    for j in block[block<n]:
                        if discarded.shape[1]:
                            removed[j].append(discarded)
                    if len(block)>1:
                        half=len(block)//2
                        weight+=visit(block[:half],rem)+visit(block[half:],rem)
                    return weight
                cost=visit((np.arange(M)+start)%M, np.eye(k))
                bound(cost*theta,np.trace(D.sum(axis=0)))
                cuts+=cost
            prefix=np.concatenate((D[:1]*0,D[:n].cumsum(axis=0)))
            sumcodim=bad=0
            for j in range(n):
                if not removed[j]:
                    V=np.eye(k)
                else:
                    R=np.column_stack(removed[j])
                    u,x,_=la.svd(R,full_matrices=True)
                    V=u[:,np.count_nonzero(x>1e-8):]
                sumcodim+=k-V.shape[1]
                if V.shape[1]*2<k:
                    bad+=1
                    continue
                aa,bb=np.meshgrid(np.arange(j+1),np.arange(j+1,n+1))
                avg=(prefix[bb]-prefix[aa])/(bb-aa)[:,:,None,None]
                bound(la.eigvalsh(V.T@avg@V)[...,-1],12*theta)
                checked+=aa.size
                if V.shape[1]<k:
                    losses+=1
            bound(sumcodim,n*k*eta/2)
            bound(bad,n*eta)
    assert cuts and losses
    print("LY41 dyadic covers, weighted deletions, proper spaces, all-window tests:",
          windows,cuts,losses,checked)


def soft_and_relocation():
    activ=diffs=moved=wrong=0
    for m in (3,7,16,31,108):
        for _ in range(28):
            t=.18
            k=12/t*log(m)
            p=rng.random((m,m))
            p*=rng.random((m,1))
            p[0]=0
            h=rng.normal(size=p.shape)
            def evaluate(x):
                y=np.exp(k*(x-x.max(axis=1,keepdims=True)))
                z=y/la.norm(y,axis=1,keepdims=True)
                gate=np.clip(2*x.max(axis=1)/t-1,0,1)
                return z*gate[:,None]
            u=evaluate(p)
            assert np.max(la.norm(u,axis=1))<=1+1e-9
            assert np.any(la.norm(u,axis=1)<.5)
            bound(((p<t/4)*u**2).sum(axis=1),m*exp(-k*t/2))
            e=1e-7
            grad=(evaluate(p+e*h)-evaluate(p-e*h))/(2*e)
            bound(la.norm(grad,axis=1),(k+2/t)*np.abs(h).max(axis=1))
            good=p.max(axis=1)>t+1e-3
            z=u[good]
            expected=k*z*(h[good]-(h[good]*z**2).sum(axis=1,keepdims=True))
            near(grad[good],expected,3e-6)
            activ+=m
            diffs+=good.sum()
    # Old law W,E,M multiplied by a channel to C',V. New law uses the
    # same channel. A separate kernel that ignores W must fail on test data.
    for m in (2,4,5):
        for _ in range(36):
            def normal(x):
                return x/x.sum()
            old=normal(rng.integers(1,12,(m,m,m)))
            new=.85*old+.15*normal(rng.integers(1,12,old.shape))
            kernel=rng.uniform(.1,1,(m,m,m,m))
            kernel/=kernel.sum(axis=(2,3),keepdims=True)
            oldfull=old[:,:,:,None,None]*kernel[:,:,None,:,:]
            full=new[:,:,:,None,None]*kernel[:,:,None,:,:]
            dist=np.abs(old-new).sum()/2
            near(np.abs(oldfull-full).sum()/2,dist)
            wrongfull=new[:,:,:,None,None]*kernel.mean(axis=0)[None,:,None,:,:]
            wrong+=np.abs(wrongfull-oldfull).sum()/2>dist+1e-6
            c=np.arange(m)%2
            colour=rng.integers(0,3,m)
            for c0,l in product(range(2),range(3)):
                flags=(c==c0)[:,None] & (colour==l)
                g=(kernel*flags).sum(axis=(2,3))
                left=rng.integers(0,2,(m,m))
                table=(full*flags).sum(axis=(3,4))*left[:,None,:]
                near(table,new*g[:,:,None]*left[:,None,:])
                moved+=1
    assert wrong>50
    print("LY43-46 activated rows, derivatives, transported tables, wrong channels:",
          activ,diffs,moved,wrong)


def event_checks():
    count=coupled=compared=0
    # Finite row chains, random bridge alphabets, imperfect observations.
    for m,n in product((6,10,14),(3,5,8)):
        for _ in range(12):
            p=rng.dirichlet(np.ones(m)*2)
            lam=.06
            B=np.eye(m)
            steps=[]
            for i in range(n*2):
                P=rng.dirichlet(np.ones(m),m)
                a=(rng.random()+.5)*lam/(42*n)
                B=B@((1-a)*np.eye(m)+a*P)
                steps.append(p[:,None]*B)
            final=steps[-1]
            q=final.sum(axis=0)
            good=np.diag(final)>=(1-lam/4)*np.maximum(p,q)
            assert np.count_nonzero(good)>m//2
            error=p+q-2*np.diag(final)
            col=np.flatnonzero(good)
            col=col[np.argsort(-q[col])]
            tail=col[len(col)//2:]
            bound(q[tail],1/(len(col)//2))
            bound((1-lam/4)*q[tail].sum(),p[tail].sum())
            bound(error[good],lam*p[good])
            for j,U in enumerate(steps):
                weights=U.sum(axis=0)
                posterior=U/weights
                near(posterior.sum(axis=0),np.ones(m))
                mass=p-((posterior**2)*weights).sum(axis=1)
                bound(mass,error)
                zone=(posterior>.5)&(posterior<.75)
                bound(zone@weights,16*mass/3)
                for threshold in (.5001,.58,.65,.748):
                    hard=posterior>threshold
                    assert hard.sum(axis=0).max()<=1
                    bad=hard@weights+p-2*(hard*U).sum(axis=1)
                    bound(bad,8*error)
                    bound(np.abs(hard@weights-p),8*error)
                    compared+=m
                if j%2==0:
                    # Average the bridge given the full pair. Keep the
                    # initial endpoint to calculate its one-hot error exactly.
                    prev=steps[j-1] if j else np.diag(p)
                    later=steps[j+1]
                    transition=la.solve(prev,U)
                    onward=la.solve(U,later)
                    path=prev[:,:,None,None]
                    path=path*transition[None,:,:,None]*onward[None,None,:,:]
                    joint=path.sum(axis=0)
                    weight=joint.sum(axis=1)
                    smooth=np.einsum("axb,vx->vab",joint,posterior)/weight
                    near(smooth.sum(axis=0),np.ones((m,m)))
                    near((smooth*weight).sum(axis=(1,2)),p)
                    joint_v=path.sum(axis=2)
                    e1=(joint_v*(1-smooth)+(weight-joint_v)*smooth).sum(axis=(1,2))
                    near(e1,2*mass)
                    bound((smooth*(1-smooth)*weight).sum(axis=(1,2)),e1)
                    coupled+=1
                count+=1
    print("LY48-52 posteriors, adjacent-pair averages, disjoint threshold tests:",
          count,coupled,compared)


def sweeps():
    segments=profiles=products=asymmetric=costs=clippings=0
    for n in (3,4,5,6):
        states=np.asarray(list(product(range(2),repeat=n)))
        for _ in range(3):
            prob=rng.uniform(.4,.6,2)[states[:,0]]
            for j in range(1,n):
                step=rng.uniform(.02,.1,(2,2))+np.eye(2)
                prob*=step[states[:,j-1],states[:,j]]
            prob/=prob.sum()
            N=len(prob)
            eye=np.eye(N)
            def block(mask):
                frozen=[i for i in range(n) if not (mask>>i)&1]
                agree=(states[:,None,frozen]==states[None,:,frozen]).all(axis=2)
                weight=agree@prob
                return agree*np.outer(prob**.5,prob**.5)/weight[:,None]
            missing={}
            for mask in range(1,2**n-1):
                q=block(mask)
                near(q@q,q)
                near(q,q.T)
                missing[mask]=eye-q
                runs=[]
                for j in range(n):
                    if mask>>j&1:
                        if j and mask>>(j-1)&1:
                            runs[-1].append(j)
                        else:
                            runs.append([j])
                pieces=[block(sum(1<<j for j in span)) for span in runs]
                joint=eye
                for part in pieces:
                    joint=joint@part
                near(joint,q)
                order(eye-q,sum(eye-part for part in pieces))
                for j in range(1,n):
                    touched=sum(len(row)**2 for row in runs if j in row or j-1 in row)
                    assert touched<=sum(map(len,runs))**2
                    profiles+=1
                segments+=1
            for _ in range(50):
                kernels=[eye-missing[1<<i] for i in rng.permutation(n)]
                for h in range(4):
                    D=missing[rng.integers(1,2**n-1)]
                    kernels.insert(0,eye-rng.random()*D)
                product_map=eye
                budget=0*eye
                for a in kernels:
                    product_map=a@product_map
                    budget+=eye-a
                order(eye-(product_map+product_map.T)*.5,2*budget)
                if la.norm(product_map-product_map.T)>1e-6:
                    asymmetric+=1
                # Check flow out of an event for a chain started in equilibrium.
                event=states[:,1]*np.sqrt(prob)
                loss=event@(eye-product_map)@event
                assert loss>=-1e-9
                bound(loss,2*(event@budget@event))
                products+=1
    assert asymmetric>products/2
    # Two-layer buffers leave both members of any active pair strictly
    # interior. Endpoints are tested even when only one bridge remains.
    for n in range(5,50):
        touched=set(range(2,n-1))
        for i in range(n+1):
            for j in range(max(0,i-1),min(n,i+1)+1):
                if {i,j}&touched:
                    assert 0<i<n and 0<j<n
                costs+=1
    assert 39.49/np.pi**2>4
    # Mass-weighted deletion of the bad regression directions.
    for m in (11,17,29,51):
        for _ in range(23):
            B=rng.normal(size=(m,m))
            B=B@B.T
            B/=np.trace(B)
            d=1/la.eigvalsh(B)[-1]
            w,U=la.eigh(B)
            keep=(w>=1/(64*m)) & (w<=32/d)
            w,U=w[keep],U[:,keep]
            D=rng.normal(size=(m,2))
            D=D@D.T/la.norm(D)**2
            C=U/np.sqrt(w)
            T=C.T@D@C
            t,A=la.eigh(T)
            removed=A[:,t>12]
            bound(np.sum(w[:,None]*removed**2),1/12)
            rest=C@A[:,t<=12]
            near(rest.T@B@rest,np.eye(rest.shape[1]))
            order(rest.T@D@rest,12*np.eye(rest.shape[1]))
            bound(la.norm(rest,2)**2,64*m)
            clippings+=1
    print("LY53-58 block tests, affected steps, products, irreversible, buffers, cuts:",
          segments,profiles,products,asymmetric,costs,clippings)



def orbit_lists():
    checked=wrong=0
    for count in (3,4,5,8):
        for row in combinations_with_replacement(range(8),count):
            table=np.array([[(s>>j)&1 for j in range(3)] for s in row],int)
            active=np.any(table,axis=1)
            out=(2*table.sum(axis=0)>=count)&(4*active.sum()>=3*count)
            assert out.sum()<=2*table.sum(axis=1).max()
            for v in range(3):
                if not out[v]:
                    assert 4*(table[:,v]==0).sum()>=count
                    if out.any():
                        assert 4*((table[:,v]==0)&active).sum()>=count
                        wrong+=1
                checked+=1
    # Check the raw bridge under common rotations of both endpoint frames.
    for _ in range(32):
        x,y=rng.normal(size=(2,4))
        rot=la.qr(rng.normal(size=(4,4)))[0]
        t=rng.uniform(.25,.75)
        noise=rng.normal(size=4)
        z=(1-t)*x+t*y+noise
        near(rot@z,(1-t)*rot@x+t*rot@y+rot@noise)
        near(la.norm(x-y),la.norm(rot@x-rot@y))
    print("Sec.11.4 orbit letters, nonempty errors, common rotations:",
          checked,wrong,32)



def sharpness():
    digits=pairs=gauss=0
    for s in (2,3,4,5):
        values=np.array(list(product(range(s),repeat=4)))
        X=s**4
        noise=X**-3
        kernel=(1-noise)*np.eye(s)+noise/s
        near(la.svd(kernel,compute_uv=False)[1:],1-noise)
        for i in range(4):
            for times in (1,2,3):
                obs=np.array(list(product(range(s),repeat=times)))
                mat=np.prod(kernel[obs[:,:,None],np.arange(s)],axis=1)
                near(mat.sum(axis=0),np.ones(s))
                star=mat[:,values[:,i]]
                assert column_stochastic_rank(star,2*noise)==s
                for _ in range(8):
                    f=rng.integers(0,4,len(star))
                    g=rng.integers(0,4,X)
                    assert la.matrix_rank(f[:,None]*star*g)<=s
                    digits+=1
                pairs+=1
    for n,lam in product((4,13,31,66),(.004,.03,.25)):
        rho=(1-lam)**(1/n)
        beta=rho/(1-rho**2)
        near(rho**n,1-lam)
        for r in range(1,n-1):
            indices=np.arange(r+1)
            cov=rho**np.abs(indices[:,None]-indices[None,:])
            norm=la.eigvalsh(cov)[-1]
            bound((1-lam)*(r+1),norm)
            bound(norm,r+1)
            gap=1/(beta*norm)
            target=lam/(n*r)
            bound(.9*target,gap)
            bound(gap,4*target)
            # Lower and upper bounds with unit-rate full-layer Gibbs moves.
            prec=la.inv(cov)
            form=np.eye(r+1)/beta+np.diag(1/np.diag(prec))
            bound(gap,form.sum()/cov.sum())
            bound(form.sum()/cov.sum(),10*target)
            gauss+=1
    print("LY59-60 rank bounds, unfiltered ranks, Gaussian windows:",
          digits,pairs,gauss)



def run():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    geometry()
    compression()
    voting()
    activation()
    ring()
    leakage()
    layer_cake()
    bridge()
    stopping()
    soft_and_relocation()
    event_checks()
    sweeps()
    orbit_lists()
    sharpness()
    print("LY finite checks passed")


if __name__ == "__main__":
    run()

