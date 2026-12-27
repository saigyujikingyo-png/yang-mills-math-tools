"""EXI. Small positive transfer networks, no production data."""
import collections
from fractions import Fraction
from itertools import product
import os
from pathlib import Path
import re
import subprocess
import sys

import numpy as np

def lean():
    here = Path(__file__).resolve().parent
    root = Path(os.environ.get("VERIFIED_CORE", here / "../../../../VerifiedCore")).resolve()
    release = (root / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libraries = sorted((root / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    if not libraries:
        raise RuntimeError("Prebuilt Lean libraries required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libraries)))
    path = here / "Audit.lean"
    result = subprocess.run(
        ["elan", "run", release, "lean", "-j2", "-DwarningAsError=true", str(path)],
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=env)
    print(result.stdout, end="")
    result.check_returncode()
    proofs = re.findall(r"'Current234\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    proofs += [(n, "") for n in re.findall(
        r"'Current234\.(\w+)' does not depend on any axioms", result.stdout)]
    names = re.findall(r"^theorem (\w+)", path.read_text(), flags=re.MULTILINE)
    assert len(proofs) == len(names) == 35
    assert sorted(names) == sorted(n for n, _ in proofs)
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in proofs)



counts = collections.Counter()
errors = collections.defaultdict(float)
rng = np.random.default_rng(234042)

def close(key, a, b, tol=2e-10):
    err = float(np.max(np.abs(np.asarray(a)-np.asarray(b))))
    assert err < tol, (key, err, a, b)
    counts[key] += 1
    errors[key] = max(errors[key], err)

def le(key, a, b):
    close(key, np.maximum(np.asarray(a)-np.asarray(b), 0), 0)

def normalize(a):
    return a / np.sum(a, axis=-1, keepdims=True)

def law(P, K):
    laws = [P]
    for a in K:
        laws.append(laws[-1] @ a)
    return laws

def sq(w, x):
    return float(np.sum(x*x/w))

def cond(A, w):
    c = np.eye(int(A.max())+1)[A]
    v = c*np.sqrt(w)[:,None]/np.sqrt(w@c)[None,:]
    return v@v.T

def connector(d, lam, K):
    joint = lam[:,None] * K
    rev = normalize(joint.T)
    T = K@rev
    s = d/lam
    v = np.linalg.solve(np.eye(len(lam))-T + lam[None,:]/lam.sum(), s)
    J = joint*(v[:,None]-(rev@v)[None,:])
    R = sq(joint, J-d[:,None]*K)
    close("local margins", J.sum(axis=1), d)
    close("local margins", J.sum(axis=0), np.zeros(K.shape[1]))
    close("local resistance", R, d@(v-s))
    B = rev@K
    nxt = lam@K
    future = np.linalg.solve(np.eye(len(nxt))-B+nxt[None,:]/nxt.sum(), rev@s)
    close("local resistance", R, (d@K)@future)
    n, m = joint.shape
    row = np.repeat(np.eye(n), m, axis=1)
    col = np.tile(np.eye(m), n)
    # Solve the constrained two-layer least-squares problem independently.
    A = np.vstack([row, col])*np.sqrt(joint.ravel())[None,:]
    y = np.linalg.lstsq(A, np.r_[d, np.zeros(m)], rcond=None)[0]
    close("local least squares", J.ravel(), y*np.sqrt(joint.ravel()))
    # Lift the positive and negative parts through one weighted common predecessor.
    d2=d@K
    signed=np.zeros_like(joint)
    plus=np.maximum(d2,0.)
    minus=np.maximum(-d2,0.)
    zeta=np.outer(plus,minus)/plus.sum()
    price=0.
    for v,w in zip(*np.nonzero(zeta)):
        cv,cw=rev[v],rev[w]
        a,b=plus[v]/nxt[v],minus[w]/nxt[w]
        lift=cv*cw/(a*cw+b*cv)
        price+=zeta[v,w]/lift.sum()
        flow=zeta[v,w]*lift/lift.sum()
        signed[:,v]+=flow
        signed[:,w]-=flow
    close("two-sided lifting",signed.sum(axis=1),np.zeros(n))
    close("two-sided lifting",signed.sum(axis=0),d2)
    le("two-sided lifting",R,sq(joint,signed))
    le("two-sided lifting",sq(joint,signed),price)
    return J, R

def bill(K, L, xi, flow):
    g = [a.sum(axis=1) for a in flow]+[np.zeros(K[-1].shape[1])]
    b = sq(L[0], xi-g[0])
    eps = 0.
    for n, z in enumerate(flow):
        b += sq(L[n][:,None]*K[n], z-g[n][:,None]*K[n])
        eps += np.maximum(0., z.sum(axis=0)-g[n+1]).sum()
    return b, eps

def run_chain(K, prior, anchor, c):
    P = law(np.eye(len(prior))[anchor], K)
    R = law(prior, K)
    L = [p + c*r for p,r in zip(P,R)]
    D = [p-r for p,r in zip(P,R)]
    Q = [p/l for p,l in zip(P,L)]
    F = np.array([p@q for p,q in zip(P,Q)])
    Z = np.array([sq(l,d) for l,d in zip(L,D)])
    close("center", F, 1/(1+c)+(c/(1+c))**2 * Z)
    h = [None]*len(L)
    h[-1] = Q[-1]
    for i in reversed(range(len(K))):
        h[i] = K[i]@h[i+1]
    flow = [(P[i][:,None] - L[i][:,None]*h[i+1][None,:])*a for i,a in enumerate(K)]
    cost, loss = bill(K, L, P[0], flow)
    close("optimal current", cost, F[-1])
    close("optimal current", loss, 0)
    close("matched terminal", P[-1]*(1-Q[-1]), c*R[-1]*Q[-1])
    cost=np.dot(P[0],h[0]**2)+c*np.dot(R[0],h[0]**2)
    for i,a in enumerate(K):
        cost+=np.sum(P[i][:,None]*a*((1-h[i+1])[None,:]-(1-h[i])[:,None])**2)
        cost+=c*np.sum(R[i][:,None]*a*(h[i+1][None,:]-h[i][:,None])**2)
    close("nonnegative selection",cost,F[-1])
    sample = [z+rng.normal(size=z.shape)*1e-3 for z in flow]
    cost, loss = bill(K, L, P[0], sample)
    le("imbalance", F[-1], cost + 2*loss)
    # Independent matrix of all centred perturbations, propagated to the last layer.
    B = np.diag(np.sqrt(L[0]))
    jlist = []
    resist = []
    for i,K0 in enumerate(K):
        n, m = K0.shape
        blocks = []
        lamK = L[i][:,None]*K0
        for row, w in zip(K0, lamK):
            blocks.append((np.eye(m)-row[:,None])*np.sqrt(w)[None,:])
        B = np.column_stack([K0.T@B]+blocks)
        close("Parseval", B@B.T, np.diag(L[i+1]))
        close("one-step variation", np.sum(lamK*(Q[i][:,None]-Q[i+1][None,:])**2),
              F[i]-F[i+1])
        # Full and partial local trial bases with terminal centering.
        trials=np.eye(n)[:,None,:]-(lamK.T/L[i+1][:,None])[None,:,:]
        b=np.einsum("ij,ijs->s",D[i][:,None]*K0,trials)
        M=np.einsum("ij,ijs,ijt->st",lamK,trials,trials)
        close("local Gram",b@np.linalg.pinv(M)@b,Z[i]-Z[i+1])
        le("local Gram",b[0]**2/M[0,0],Z[i]-Z[i+1])
        J, res = connector(D[i], L[i], K0)
        jlist.append(J)
        resist.append(res)
    y = np.linalg.lstsq(B, P[-1], rcond=None)[0]
    close("global least squares", y@y, F[-1])
    resp = np.r_[Z[0],resist]
    assert np.all(resp>0)
    w = (1/resp)/np.sum(1/resp)
    alpha = np.r_[np.cumsum(w[1:][::-1])[::-1], 0.]
    tflow = [alpha[i+1]*D[i][:,None]*a+w[i+1]*jlist[i] for i,a in enumerate(K)]
    tcost, tloss = bill(K,L,D[0],tflow)
    G = np.sum(1/np.array(resist))
    close("parallel flow", tcost, 1/(1/Z[0]+G))
    close("parallel flow", tloss, 0.)
    le("resistance bound", Z[-1], tcost)
    le("resistance bound", F[-1], (c+G)/(c+(1+c)*G))
    if max(a.shape[0] for a in K)==2:
        close("two-state equality", tcost, Z[-1])
    # Uncapped reference cost uses rho only and starts at the first layer on this finite table.
    chi = np.array([sq(r,d) for r,d in zip(R,D)])
    RR = np.array([connector(d,r,a)[1] for d,r,a in zip(D,R,K)])
    le("chi-square", chi[-1], 1/(1/chi[0]+np.sum(1/RR)))
    # The propagated positive and negative residuals cancel with their exact local minima.
    mass = np.minimum(P[0], c*R[0]).sum()
    for i,a in enumerate(K):
        xi = P[i]-c*R[i]
        x = np.maximum(xi,0.)@a
        y = np.maximum(-xi,0.)@a
        mass += np.minimum(x,y).sum()
    close("first meeting", mass, np.minimum(P[-1], c*R[-1]).sum())
    counts["chains"]+=1

def ring(d):
    # Raw integration on the ordinary returning arc. The outbound tables vary with position.
    s = rng.uniform(.1,1,(2,2))
    S = s@s.T+.55*np.eye(2)
    O = [rng.uniform(.13,1,(2,2))+.6*np.eye(2) for _ in range(d)]
    W = np.array(list(product((0,1),repeat=2*d)))
    w = np.ones(len(W))
    for i,a in enumerate(O+[S]*d):
        w *= a[W[:,i], W[:,(i+1)%(2*d)]]
    w /= sum(w)
    Z = [W[:,0]]+[2*W[:,i]+W[:,-i] for i in range(1,d)]+[W[:,d]]
    def factor(z):
        prior = np.bincount(z[0],weights=w)
        calc = prior[z[0]]
        K = []
        for u,v in zip(z,z[1:]):
            m = int(max(v)+1)
            a = normalize(np.bincount(m*u+v,weights=w).reshape((-1,m)))
            calc *= a[u,v]
            K.append(a)
        return prior,K,calc
    prior, K, calc = factor(Z)
    close("folded Markov", w, calc)
    away = W[:,:d+1].T
    _,_,miss = factor(away)
    ww = w.reshape(2**(d+1),-1).sum(axis=1)
    assert np.sum(np.abs(ww-miss.reshape(2**(d+1),-1)[:,0]))>1e-8
    counts["one arc fails"]+=1
    for grid in (list(range(d+1)),[0,2,d]):
        step=[]
        for i,j in zip(grid,grid[1:]):
            M=K[i]
            for a in K[i+1:j]:
                M=M@a
            step.append(M)
        for c in (.35,1.,7.):
            for x in range(2):
                run_chain(step, prior, x, c)
    return np.array([[w[(W[:,0]==i)&(W[:,d]==j)].sum() for j in range(2)] for i in range(2)])

def odd(p):
    x,y,u,v = np.array(list(product((0,1), repeat=4))).T
    w=p[x,y]*p[u,v]
    e=np.sqrt(w)
    t=8*x+4*v+2*u+y
    I=np.eye(len(w))
    U=np.diag(w/(w+w[t]))-np.diag(e*e[t]/(w+w[t]))@I[t]
    Q=[I-cond(2*x+u,w),I-cond(2*y+v,w)]
    C=sum(Q)
    A=C+I-U
    r=len(Q)
    close("odd projection", U@U, U)
    close("odd projection", U.T, U)
    for s in (.2,1.,4.,31.,230.):
        f=np.linalg.solve(I+s*A,e)
        full=e@f
        z=U@np.linalg.solve(I+s*U@C@U,U@e)
        free=e@z
        le("free seam",free,full)
        upper=e@U@np.linalg.solve(I+s/(4*r)*U@C@U,U@e)+np.linalg.norm(e-U@e)**2/(1+s/2)
        le("free seam",full,upper)
        for D,b,val in ((Q+[I-U],I,full),(Q,U,free)):
            L=np.hstack([b@d for d in D])
            aug = np.vstack([L,np.eye(L.shape[1])/np.sqrt(s)])
            rhs = np.r_[b@e,np.zeros(L.shape[1])]
            y0=np.linalg.lstsq(aug,rhs,rcond=None)[0]
            close("signed current",np.linalg.norm(aug@y0-rhs)**2,val)
    counts["odd networks"]+=1

def sweep(n):
    # Two true chains, direct one-shell exchanges, signed flow on a tail orbit.
    states=np.array(list(product((0,1),repeat=2*n)))
    z=states.reshape((-1,2,n))
    enc=2**np.arange(2*n-1,-1,-1)
    pri=normalize(rng.uniform(.2,1,2))
    K=[normalize(rng.uniform(.2,1,(2,2))+.8*np.eye(2)) for _ in range(n-1)]
    w=pri[z[:,0,0]]*pri[z[:,1,0]]
    for i,a in enumerate(K):
        w*=a[z[:,0,i],z[:,0,i+1]]*a[z[:,1,i],z[:,1,i+1]]
    g=rng.uniform(.1,1,len(w))
    before=g
    flux=0.
    first=2
    for i in reversed(range(first,n)):
        alt=z.copy()
        alt[:,:,i:]=alt[:,::-1,i:]
        index=alt.reshape((-1,2*n))@enc
        x,u=z[:,:,i-1].T
        y,v=z[:,:,i].T
        a=K[i-1]
        r=a[x,v]*a[u,y]/(a[x,y]*a[u,v])
        after=g[index]*w[index]/w
        close("tail ratio",after,g[index]*r)
        close("tail moment",w@after**2,w@(g*g/r))
        j=(before-after)/2
        keep=enc.copy()
        keep[[i,n+i]]=0
        close("tail current", np.bincount(states@keep,weights=w*j),0)
        le("tail visit",w@j**2,w@(before**2+after**2)/2)
        flux=flux+j
        before=after
    def U(v):
        return (w*v-w[index]*v[index])/(w+w[index])
    close("orbit conservation", U(flux),U(g))
    close("orbit norm",w@U(g)**2,.5*np.sum((w*g-w[index]*g[index])**2/(w+w[index])))
    # Pointwise cap splitting for the aggregate visit density.
    for M in (.01,.2,1.,4.):
        visit=g+before
        W=rng.uniform(-1/n,1/n,len(w))
        rhs=.5*np.sqrt((w@(np.minimum(visit,M*n)**2))*(w@(W**2)))
        rhs+=.5/n*(w@np.maximum(visit-M*n,0))
        le("visit truncation",abs(w@(flux*W)),rhs)

def exact():
    f = Fraction
    # A rare class transmitted almost without noise. The output contrast tends to zero.
    for j in range(3,16):
        a = f(1,2**j)
        t = a**3
        b = a*(1-2*t)
        D1 = b*b/(2*t+b)+b*b/(2-2*t-b)
        R = b*b/(2*t*(1-t))
        assert D1 < 2*a and R > 1/(3*a)
        counts["rare protected mode"]+=1
    for n in [2**j for j in range(2,9)]:
        # A random translation is public. The returning leg is the rank-one average.
        a = 1-f(1,n*n)
        def d(s):
            return 2*(n-1)*s*s/((2-s)*(2+(n-1)*s))
        G = f(0)
        for i in range(n):
            s = a**i
            nxt = d(s*a)
            q, u = a+(1-a)/n, (1-a)/n
            w = (2+(n-1)*s)/n
            var = w*q*(1-q)+(2-w)*u*(1-u)
            r = ((n-1)*s*a/n)**2/var
            assert 1/r == 1/nxt-1/d(s)
            G += 1/r
            counts["rank-one translated edges"]+=1
        assert G == 1/d(a**n)-1/d(f(1)) and G < f(4,n)
    # A complete path coupling can hit at an intermediate state and split again.
    coupling=[(1,1,1,1,f(1,4)),(1,1,1,0,f(1,4)),(1,0,0,0,f(1,2))]
    assert sum(q for u,x,v,y,q in coupling if u==v or x==y)==1
    assert sum(q for u,x,v,y,q in coupling if x==y)==f(3,4)
    assert sum(q for u,x,v,y,q in coupling if x==1)==f(1,2)
    assert sum(q for u,x,v,y,q in coupling if y==1)==f(1,4)
    counts["meet then split"]+=1


if __name__ == '__main__':
    for _ in range(8):
        odd(ring(4))
        for c in (.25,1.,5.):
            ks=[normalize(rng.uniform(.1,1,(2,2))+.9*np.eye(2)) for _ in range(5)]
            run_chain(ks,normalize(rng.uniform(.3,1,2)),0,c)
    for n in range(3,8):
        sweep(n)
    exact()
    for n in sorted(counts):
        print(f"{n:32s} {counts[n]:5d} {errors[n]:.3g}")
    if '--lean' in sys.argv:
        lean()
