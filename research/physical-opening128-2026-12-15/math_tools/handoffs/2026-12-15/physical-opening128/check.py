#!/usr/bin/env python3
"""Finite controls for OP1-32. No four-dimensional sampling or time-limit claims."""
from fractions import Fraction as Rat
from itertools import combinations, product
from math import exp, factorial, log
from pathlib import Path
import os
import subprocess
import sys

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np


def require(cond, what):
    if not cond:
        raise ArithmeticError(what)


def checkclose(a, b, what, tol=2e-10):
    if not np.allclose(a, b, rtol=tol, atol=tol):
        raise ArithmeticError((what, a, b))


def entropy(weights):
    p = weights[weights > 0]
    return -(p * np.log(p)).sum()


def equivariant_pairs():
    # Exact rational eigenvalue y=1-v replaces exp(-a).  Circulation length N.
    count = 0
    for n in (3, 4, 5, 7, 11, 19, 43):
        for m in (1, 2, 3, 5, 11, 19):
            nstep = 8 * m
            for top in (1, 2, 3):
                v = Rat(top, nstep)
                diag = 1 - (n-1) * v/n
                edge = v/n
                base = 1 - 2 * (n-1)*v/n
                require(base > 0 and base+(n-1)*edge == diag, "half factor")
                trial = (n-1)*edge / diag
                chi = n*diag**nstep/(1+(n-1)*(1-v)**nstep)
                require(0 < chi <= 1, "constant vertex sublaw")
                require(chi * trial**2/(2*(n-1)) <= chi*trial/2, "pair gain")
                if n <= 11:
                    power = lambda k: ((1+(n-1)*(1-v)**k)/n,
                                       (1-(1-v)**k)/n)
                    labels = [set(a) for s in (1, 2) for a in combinations(range(n), s)]
                    def column(wid, a):
                        a0, a1 = power(wid)
                        return a0 + (len(a)-1)*a1 if 0 in a else len(a)*a1
                    e1 = sum((edge if len(a)==2 else base)*column(m,a)
                             *column(nstep-1-m,a)/len(a)
                             for a in labels if 0 in a)
                    bg = (1+(n-1)*(1-v)**nstep)
                    err = 1-n*e1/bg
                    require(chi*trial/2 <= err <= chi*trial/2+1-chi, "single posterior")
                    def weight(f,l):
                        return (base if len(f)==1 else edge)*(base if len(l)==1 else edge)
                    def count_outcomes():
                        # Sum of optimal scores over ordered pairs. One remote vertex
                        # at 0, first cut after m hops, second after 3m hops.
                        total = Rat(0)
                        c0, c1 = power(2*m-1)
                        for a, b in product(labels, repeat=2):
                            mid = len(a & b)*(c0-c1)+len(a)*len(b)*c1
                            left, right = power(m), power(nstep-1-3*m)
                            best = max((len(a)*left[1]+(left[0]-left[1])*(j in a))
                                       *(len(b)*right[1]+(right[0]-right[1])*(j in b))
                                       for j in a | b)
                            total += weight(a,b)*mid*best
                        return 1-total/bg
                    if m in (1, 3) and top == 1:
                        e2 = count_outcomes()
                        require(0 <= e2 <= min(err, 1-chi+chi*trial**2/(2*(n-1))),
                                "two-cut error")
                count += 1
    print("OP25-28: rational inserted pairs", count)


def vote_test():
    rng = np.random.default_rng(128019)
    total = masks = 0
    for h, m in ((2,5),(3,5),(4,4),(2,8)):
        omega = np.array(list(product(range(h), repeat=m)))
        for sample in range(8):
            law = rng.random((h,m,h))**2 + 1e-6
            law[np.arange(h),:,np.arange(h)] += 1.33 + sample
            law /= law.sum(2,keepdims=True)
            p = rng.random(h)+1
            p /= p.sum()
            a = np.prod(law[:,np.arange(m),omega], axis=-1)
            checkclose(a.sum(1),1,"vote rows")
            joint = p[:,None] * a
            n = np.array([(omega == j).sum(1) for j in range(h)])
            conditional = a @ n.T
            for r in range(1,m+1):
                for j in range(h):
                    # A false hit on a retained letter has to be charged to the column.
                    for t in range(h):
                        b = (m-conditional[t,t]) if t == j else conditional[t,j]
                        hits = (m-n[j]) if t == j else n[j]
                        require(a[t,hits >= r].sum() <= b**r/factorial(r)+8e-14,
                                "independent votes")
            # Tilt to a pinned law using a function of all the votes and the origin.
            tilted = joint*(rng.random(joint.shape)+.01)
            tilted /= tilted.sum()
            pz = tilted.sum(1)
            u = rng.normal(size=h)
            for k in range(1,m+1):
                r = (k+1)//2
                exceptional = np.zeros((h, len(omega)))
                upper = np.zeros(h)
                for j in range(h):
                    bad = np.where((np.arange(h)==j)[:,None], m-n[j], n[j]) >= r
                    exceptional += u[j]**2 * bad
                    upper[j] = (tilted * bad).sum()
                cap = np.max(upper/pz)
                for s in combinations(range(m), k):
                    counts = np.array([(omega[:,s] == j).sum(1) for j in range(h)])
                    majority = u @ (2*counts > k)
                    cost = (u[:,None]-majority[None,:])**2
                    require((cost<=2*exceptional+1e-14).all(), "pointwise cap")
                    require((tilted*cost).sum()<=2*cap*(pz@(u*u))+5e-14, "average cap")
                    _, c = np.unique(omega[:,s],axis=0,return_inverse=True)
                    c = np.ravel(c)
                    proj = np.zeros((h, c.max()+1))
                    for j in range(h):
                        np.add.at(proj[j], c, tilted[j])
                    gram = (proj/proj.sum(0)) @ proj.T
                    loss = np.diag(pz)-gram
                    require(np.linalg.eigvalsh(2*np.diag(upper)-loss).min()>=-2e-13,
                            "all coefficients")
                    masks += 1
            total += 1
    print("OP7-12: tilted finite votes",total,"masks",masks)


def projection_kernel(prob, code):
    _, ids = np.unique(code, return_inverse=True)
    ids = np.ravel(ids)
    features = (np.arange(ids.max()+1) == ids[:,None])*np.sqrt(prob[:,None])
    return (features / (features**2).sum(0)) @ features.T


def dynamics():
    rng = np.random.default_rng(7128017)
    n = 6
    words = np.array(list(product(range(2), repeat=n)))
    nword = len(words)
    index = 1 << np.arange(n)
    fixed = np.array([True,False,True,False,False,False])
    pin = words @ (fixed * index)
    j = words[:,3]*2 + words[:,4]
    active = np.array([5,3,2])
    pcount = hcount = 0
    for m in range(10):
        t = rng.normal(size=n)*.4
        p = np.exp((np.roll(words,1,axis=1)*words)@t + words@(rng.normal(size=n)*.41))
        p /= p.sum()
        H = np.zeros((nword,nword))
        Hpin = np.zeros_like(H)
        identity = np.eye(nword)
        for b in range(1,4):
            for i in range(n):
                sel = np.arange(n)
                out = (sel-i)%n>=b
                c = rng.random()/(b**2)
                H += c*(identity - projection_kernel(p, words@(index*out)))
                Hpin += c*(identity - projection_kernel(p,words@(index*(out | fixed))))
                hcount += 1
        require(np.linalg.eigvalsh(H-Hpin).min()>=-8e-13, "restriction to pinned field")
        checkclose(Hpin[pin[:,None]!=pin[None,:]],0,"decomposition into conditional blocks")
        F = np.eye(4)[j] * np.sqrt(p[:,None])
        f = np.linalg.solve(identity+3*H, F)
        for z in np.unique(pin):
            ix = np.flatnonzero(pin==z)
            sel = np.ix_(ix,ix)
            w = p[ix].sum()
            Hz = Hpin[sel]
            q = p[ix]/w
            vals, vecs = np.linalg.eigh(Hz)
            Fz, fz = F[ix]/np.sqrt(w), f[ix]/np.sqrt(w)
            form = (Fz-fz).T@(Fz-fz)+fz.T@Hz@fz
            for theta in (.05,.4,.9,1.8):
                proj = vecs[:,vals>theta].T @ Fz
                require(np.linalg.eigvalsh(2*max(1,1/theta)*form-proj.T@proj).min()
                        >=-2.e-13, "hard window")
                kernel = (vecs*np.exp(-theta*vals))@vecs.T
                jump = np.trace(Fz.T @ (np.eye(len(q))-kernel) @ Fz)
                require(jump <= 2*max(1,theta)*np.trace(form)+1.e-13, "persistence")
                O = words[ix][:,active] @ np.array([1,2,4])
                labels = np.eye(8)[O]
                likelihood = np.sqrt(q[:,None])*labels
                joint = likelihood.T@kernel@likelihood
                p1 = q@labels
                denom = np.outer(p1,p1)
                keep = (joint>0)&(denom>0)
                mi = (joint[keep]*np.log(joint[keep]/denom[keep])).sum()
                order = np.argsort(-(joint[keep]/denom[keep]))
                for budget in (.02,.08,.15,.4):
                    Q = denom[keep][order]
                    s = np.clip((budget-np.cumsum(Q)+Q)/Q,0,1) @ joint[keep][order]
                    require(mi+log(2)+5e-13 >= s*log(1/budget), "source bound")
                    pcount += 1
    print("OP13-21: pinned updates",hcount,"source comparisons",pcount)


def mesh_check():
    # Exhaust the plaquette separation for a 2D time-space cross-section, with
    # transverse loops realized by a genuine four-periodic product geometry.
    rng = np.random.default_rng(128273)
    test = total = 0
    for sx, sy, sz, n in ((4,2,2,12),(6,2,3,16),(8,3,2,20)):
        shape = (sx,sy,sz,n)
        dims = np.array(shape)
        initial = np.indices(shape).reshape(4,-1).T
        x = initial[:,0]
        t = initial[:,3]
        mid = sx//2
        wall = (x==0)|(x==mid)
        for left_first, left_second in product((True,False),repeat=2):
            for a in range(4):
                p1,q1,p2,q2 = 1, 2+a, n-5, n-2
                cuts = np.zeros((4,len(x)),dtype=bool)
                internal = np.zeros_like(cuts)
                for d in range(4):
                    left = x < mid
                    on = wall & (d!=0)
                    def step(p,q,lr):
                        return np.where(left == lr,p,q)
                    b = step(p1,q1,left_first)
                    e = step(p2,q2,left_second)
                    if d == 3:
                        cuts[d] = on & (((t>=p1)&(t<q1))|((t>=p2)&(t<q2)))
                        internal[d] = np.where(on,(t>=q1)&(t<p2),(t>=b)&(t<e))
                    else:
                        cuts[d] = np.where(on,((t>=p1)&(t<=q1))|((t>=p2)&(t<=q2)),
                                           (t==b)|(t==e))
                        internal[d] = np.where(on,(t>q1)&(t<p2),(t>b)&(t<e))
                def verify(cuts,internal):
                    require(not (cuts&internal).any(),"one-edge assignment")
                    sign = (1-2*internal.astype(int))*(1-cuts.astype(int))
                    def shift(d):
                        return np.ravel_multi_index(((initial+np.eye(4,dtype=int)[d])%dims).T,shape)
                    for mu,nu in combinations(range(4),2):
                        sq = np.stack([sign[mu],sign[nu,shift(mu)],sign[nu],sign[mu,shift(nu)]])
                        require(not ((sq.min(0)<0)&(sq.max(0)>0)).any(),"two-side plaquette")
                    require((sign[:3,(t>=q1)&(t<=p2)]<=0).all(),"interior faces")
                    return 6*len(x)
                total += verify(cuts,internal)
                test += 1
                # Variable heights and extra coordinates of section 7.1.
                def marked(p,q):
                    height = rng.integers(p,q+1,size=(3,sx,sy,sz))
                    result = np.zeros((4,*shape),bool)
                    lo = height.min(0)
                    hi = height.max(0)
                    clock = np.arange(n)
                    for d in range(3):
                        back = np.roll(height[d],1,d)
                        lo,hi = np.minimum(lo,back), np.maximum(hi,back)
                        result[d] = height[d,...,None]==clock
                    result[3] = (lo[...,None]<=clock)&(clock<hi[...,None])
                    for d,e in combinations(range(3),2):
                        loop = np.stack([height[d],np.roll(height[e],-1,d),
                                         height[e],np.roll(height[d],-1,e)])
                        block = (loop.min(0)[...,None]<=clock)&(clock<=loop.max(0)[...,None])
                        result[d] |= block|np.roll(block,1,e)
                        result[e] |= block|np.roll(block,1,d)
                    return result.reshape(4,-1), np.concatenate([height,hi[None]]).reshape(4,-1)
                a1,b1 = marked(p1,q1)
                a2,b2 = marked(p2,q2)
                onesite = np.ravel_multi_index(initial[:,:3].T,shape[:3])
                cuts = a1|a2
                internal = (~cuts)&(t>=b1[:,onesite])&(t<b2[:,onesite])
                total += verify(cuts,internal)
                test += 1
    print("OP27: staggered and tilted cut layouts",test,"plaquettes",total)



def non_nested():
    paths = [(a,b) for a,b in product(range(2),repeat=2)]
    def weight(i,j):
        return 2 if i!=j else 3
    def full(i,j):
        return [weight(i,a)*weight(a,b)*weight(b,j) for a,b in paths]
    require(full(0,0)==[27,12,12,12] and sum(full(0,1))==62, "parallel arms")
    ends = np.cumsum(full(0,0))
    right = [0]*len(paths)
    for i in range(126):
        k = np.searchsorted(2*ends,i,side="right")
        j = np.searchsorted(2*ends,(i+63)%126,side="right")
        require(j!=k and any(a==1-b for a,b in zip(paths[k],paths[j])),"common bit")
        right[3-j] += 1
    require(right==[2*n for n in full(1,1)], "opposite bridge")
    groups = 0
    for m in range(2,51):
        for k in range(2,m+1):
            step = 1+(k-1)//2
            for start in range(0,m+1-k,step):
                stop = min(start+step-1,m-k)
                require(7*(start+k-1-stop)-4 >= k-1,"group separation")
                groups += 1
    print("OP32: nonnested half-turns 126 and common-inner groups",groups)


def check_maximum():
    rng = np.random.default_rng(502891)
    layouts = prefixes = 0
    for d in (2, 3):
        for al,bl,mid,back in product((1,2,3), (1,2,3), (1,2), (2,4)):
            mat = rng.uniform(.04, 1.8, size=(d,d))
            mat = mat @ mat.T + np.diag(rng.uniform(.25, 3.,size=d))
            mat /= np.linalg.eigvalsh(mat)[-1]
            n = al+bl+mid+back
            K = [np.linalg.matrix_power(mat,k) for k in range(n+1)]
            Z = np.trace(K[-1])
            def obj(s):
                return np.sum((K[s]*K[n-s])*np.log(K[s]))/Z
            cmi = obj(back)+obj(n-mid)-obj(back+al)-obj(back+bl)
            y = K[mid]*K[n-mid]/Z
            truekl = total = target = 0.
            def side(length,root):
                paths = np.array(list(product(range(d), repeat=length)))
                vals = np.column_stack((np.full(len(paths),root),paths))
                return paths, mat[vals[:,:-1],vals[:,1:]].prod(1)
            for i,j in product(range(d), repeat=2):
                left,lv = side(al,i)
                right,rv = side(bl,j)
                whole = lv[:,None,None] * rv[None,:,None]
                whole = whole * K[back//2][left[:,-1],None,:] * K[back//2][right[None,:,-1],:]
                whole /= K[n-mid][i,j]
                nu = whole.sum(-1)
                pi = nu.sum(1)[:,None] * nu.sum(0)[None,:]
                R = nu/pi
                require(abs(nu.sum()-1)<1e-12, "outer four-point denominator")
                direct = K[back][np.ix_(left[:,-1], right[:,-1])] * K[n-mid][i,j]
                direct /= K[bl+back][left[:,-1],j,None] * K[al+back][i,right[None,:,-1]]
                require(np.max(abs(direct-R))<5e-12, "exact cut ratio")
                truekl += y[i,j]*np.sum(nu*np.log(R))
                prior = whole.sum(axis=(0,1))
                fallback = np.argmax(prior)
                missed = np.zeros_like(whole,dtype=bool)
                target += y[i,j]*(1-prior.max())
                coeff = [R,(nu-whole[:,:,fallback])/pi]
                b = rng.lognormal(0,3,size=nu.shape)
                coeff.append(b)
                def average(f,p,q):
                    a,r = d**(al-p),d**(bl-q)
                    return np.repeat(np.repeat(f.reshape(d**p,a,d**q,r,-1).sum((1,3)),a,0),r,1)
                maxima = np.zeros_like(nu)
                for p,q in product(range(al+1),range(bl+1)):
                    U = average(whole,p,q)
                    U /= U.sum(-1,keepdims=True)
                    first = np.full(len(left),i) if p==0 else left[:,p-1]
                    last = np.full(len(right),j) if q==0 else right[:,q-1]
                    post = K[al-p+back//2][first,None,:] * K[bl-q+back//2][last[None,:],:]
                    post /= post.sum(-1,keepdims=True)
                    require(np.max(abs(post-U))<2e-12,"stopped separator posterior")
                    avg = [average(pi*f,p,q)[:,:,0]/average(pi,p,q)[:,:,0] for f in coeff]
                    require(np.max(abs((1-U[:,:,fallback])*avg[0]-avg[1]))<1e-11,"MAP quotient")
                    maxima = np.maximum(maxima,avg[-1])
                    missed |= (U.argmax(-1)[:,:,None] != np.arange(d))
                    prefixes += 1
                total += y[i,j]*whole[missed].sum()
                require(np.sum(pi*maxima**2)<=16*np.sum(pi*b*b)+1e-12,"L2 maximal")
                require(np.sum(pi*(maxima>=.25)) <=
                        64*np.sum(pi*b*(1+np.maximum(np.log(b),0)))+1e-12,"L log L")
            require(abs(truekl-cmi)<2e-12 and truekl>=-2e-12,"four-log identity")
            require(target<=total+2e-11 and total<=1024*(target+truekl)+2e-11,
                    "simultaneous error")
            layouts += 1
    # Two-state change of law with a rare high likelihood ratio.
    tiny = 0
    for r in (2,5,10,20,50):
        den = 2**r
        s = Rat(1,den)
        for m in (4,7,10):
            # Pointwise controls for a bad event that is rare in pi but tilted by R.
            pi = [s**2,1-s**2]
            nu = [s,1-s]
            number = [float(n/p) for n,p in zip(nu,pi)]
            kl = sum(float(n)*log(x) for n,x in zip(nu,number))
            require(float(s)<=2*float(s*s)+4*kl,"linear rare transfer")
            require(sum(float(p)*x*y*(1+max(0,log(x*y))) for p,x,y in
                        zip(pi,number,(1,1/m)))<=5*(kl+float(s)+1/m),"rare bound")
            tiny += 1
    print("OP29-32: actual rings",layouts,"nested pairs",prefixes,"rare ratios",tiny)

if __name__ == "__main__":
    vote_test()
    dynamics()
    mesh_check()
    equivariant_pairs()
    check_maximum()
    non_nested()
    sys.stdout.flush()
    for name in ("joint","excess","probe"):
        sub = Path(__file__).resolve().parent.parent / ("physical-" + name + "128")
        subprocess.run([sys.executable, "-B", "check.py"], cwd=sub, check=True)
