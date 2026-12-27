"""Offline checks of the DBL finite estimates. No production sampling."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import math
import os
import re
import subprocess
import sys

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = Path(os.environ.get('VERIFIED_CORE', here.parents[3] / 'VerifiedCore'))
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError("Mathlib cache required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / 'Audit.lean'
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end='')
    proc.check_returncode()
    results = re.findall(r"'Blocks239\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Blocks239\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 41
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

rng = np.random.default_rng(23904)
stats = {}


def check(tag, val, threshold=3e-11):
    x = np.asarray(val)
    n, e = stats.get(tag, (0, 0.))
    z = float(np.max(np.abs(x)))
    assert np.isfinite(z) and z < threshold, (tag, z)
    stats[tag] = n+x.size, max(e, z)


def upper(tag, x, y):
    check(tag, np.maximum(0., np.asarray(x)-y))


def sym(a):
    return (a+a.T)*.5


def top(a):
    return np.linalg.eigvalsh(sym(a))[-1]


def shells():
    # Every positive plaquette up to y,z translation. Axis 0 is t, 1 is x.
    def faces(t,x):
        for i in range(4):
            for j in range(i+1,4):
                yield {(i,t,x),(j,t,x),(i,t+(j==0),x+(j==1)),(j,t+(i==0),x+(i==1))}
    count = proper = thin = 0
    for b0, margin in product((2,3,5,7), (3,5,8)):
        d = 4*b0+margin
        k = 4*d+10
        a = d+5
        b = a+2*d+1
        left, right = a-3*b0,b+3*b0
        def mirror(e):
            i,t,x = e
            return i,2*k-t-(i==0),x
        def identify(t0):
            def inside(e):
                _,t,x = e
                return a-d<=x<=b+d and abs(t)<=t0
            shell = set()
            reflected = set()
            n = 0
            for t in range(-d-2,d+2):
                for x in range(a-d-2,b+d+2):
                    for face in faces(t,x):
                        if any(inside(e) for e in face):
                            shell.update(e for e in face if not inside(e))
                        rev = {mirror(e) for e in face}
                        assert face == {mirror(e) for e in rev}
                        if any(inside(mirror(e)) for e in rev):
                            reflected.update(e for e in rev if not inside(mirror(e)))
                        n += 1
            assert reflected=={mirror(e) for e in shell}
            assert all(k<t<3*k for _,t,_ in reflected)
            return n,shell
        n,shell = identify(d)
        m,narrow = identify(d-1)
        count += n+m
        def on_return(e):
            _,t,x = e
            return abs(t)>d or x<left-b0 or x>right+b0
        assert all(on_return(e) for e in shell)
        # In a thinner frame a private upper or lower edge is swapped.
        leak = [e for e in narrow if abs(e[1])<=d and left+b0<e[2]<right-b0]
        assert leak and not all(on_return(e) for e in narrow)
        proper += len(shell)
        thin += len(leak)
    print("DBL15a,19a face incidences", count, "shell edges", proper, "thin leaks",thin)


def held_input():
    # The first bit lies in R0 minus R and is part of the input. A wrong
    # new draw of it produces a different operator even at a fixed R.
    for i in range(1,13):
        p = np.array([i,13-i])/13.
        cond = np.array([[.29,.71],[.67,.33]])
        rho = (p[:,None]*cond).ravel()
        inv = np.sqrt(rho)
        b = np.repeat(np.arange(2),2)
        K = np.zeros((4,4))
        for j,row in enumerate(cond):
            sel = np.s_[2*j:2*j+2]
            K[sel,sel] = .17*np.eye(2)+.79*np.tile(row,(2,1))
        Q = np.tile(rho,(4,1))
        check("DBL35a return", (b[:,None]-b[None,:])*K)
        assert np.all((K@Q)>0.) and np.linalg.norm((Q@K-K)@b)>.1
        T = K*inv[:,None]/inv[None,:]
        R = Q*inv[:,None]/inv[None,:]
        f = inv
        prod = T@R@T
        check("DBL35b", f-prod@f-((f-T@f)+T@(f-R@f)+T@R@(f-T@f)))
        upper("DBL35b", np.linalg.norm(f-prod@f),3*np.linalg.norm(f-T@f))
        assert np.linalg.norm(np.eye(4)-prod,ord=2)>3*np.linalg.norm(f-T@f)
    print("DBL35a,b complete inputs",12)


def mark_test():
    # Conditional iid microscopic noise, hidden class and a moving physical
    # label. Every single open observable is scalar on its own class.
    n = 0
    for d, r in product((2, 3, 4, 6), (2, 3, 5)):
        c = np.repeat(np.arange(2), d)
        base = np.arange(2*d)
        for _ in range(12):
            hidden = np.zeros((2*d, 2*d))
            for block in (slice(0,d), slice(d,2*d)):
                a = sym(rng.random((d, d))*.055)
                hidden[block, block] = np.diag(a.sum(axis=1)+rng.random(d)*.4)-a
            e, W = np.linalg.eigh(hidden)
            p = np.exp(-4*e)
            p /= p.sum()
            q = rng.uniform(.05, 1., size=(2, r))
            q /= q.sum(axis=1, keepdims=True)
            row = np.repeat(base, r)
            V = (W[row].T * np.sqrt(q[c].ravel())).T
            mass = (V*V) @ p
            B = V / np.sqrt(mass[:, None])
            M = lambda f: V.T @ (V*f[:,None])
            check("DBL2,4", B.T@(B*mass[:,None])-np.eye(len(p)))
            a = rng.uniform(-1.,1.,size=r)
            A = np.tile(a, 2*d)
            v = rng.normal(size=2*d)
            v /= np.linalg.norm(v)
            test = B @ v
            check("DBL7", M(test*test)-M(test)@M(test))
            check("DBL7", M(test*A)-M(test)@M(A))
            check("DBL8", sum(p[i]*M(t)@M(t) for i,t in enumerate(B.T))-np.eye(len(p)))
            assert np.linalg.norm(M(A*A)-M(A)@M(A)) > 1.e-11
            for i in range(2):
                z = (c[row] == i)
                C = M(z)
                D = A-q[i]@a
                check("DBL5", M(z*A)-(q[i]@a)*C)
                check("DBL5", M(D)@C)
                check("DBL9", np.trace((M(test*D)@M(test*D))*p)-np.linalg.norm(M(D)@v)**2)
                for m in (1, 2, 7, 31):
                    second = (1.-1./m)*M(test*D)@M(test*D)+M((test*D)**2)/m
                    upper("DBL9", abs(np.trace(second*p)-np.linalg.norm(M(D)@v)**2), 4./m)
                n += 1
    print("DBL4-10 marked trials", n)


def select():
    n = 0
    for d, u, r in product((8, 11, 15, 29), (.09, .03, .006), range(20)):
        E = np.sort(rng.random(d)*.45)
        H = np.diag(E)
        q = np.linalg.qr(np.eye(d)+rng.normal(size=(d,d))*.02)[0]
        v = q[:, :d//2]
        b, w = np.linalg.eigh(v.T@H@v)
        V = v@w
        actual = np.exp(-2*E)
        mass = np.exp(-4*b)
        centers = (np.floor(b/u)+.5)*u
        mask = abs(E[:,None]-centers[None,:]) <= u
        P = V*mask
        L0 = (V-P).T@(V-P)
        cost = np.sum((actual[:,None]*V-V*np.exp(-2*b))**2)
        upper("DBL13", mass@np.diag(L0), 4*cost/u**2)
        mats = [L0]
        for _ in range(2):
            A = rng.normal(size=(d,d))
            L = A.T@A/d
            a = P.T@L@P
            mats.append(a)
            upper("DBL14", mass@np.diag(a), 3*np.exp(6*u)*np.dot(actual**2,np.diag(L)))
        R = sum(M/(np.trace(M)+1e-8) for M in mats)
        values, vec = np.linalg.eigh(R)
        t = 2*values.mean()
        Z = vec[:,values<=t]
        assert 2*Z.shape[1]>=len(b)
        upper("DBL12-14", top(Z.T@R@Z), t)
        check("DBL12-14", (V-P).T@(V-P)-L0)
        n += 1
    print("DBL12-14 projected trials", n)


def extend():
    # Exact segment law at endpoint pairs, then a coarsening.
    n = 0
    for d, T, a in product(range(2, 6), (4,5,7,9,12), range(1,7)):
        v = np.arange(a, a+d, dtype=object)
        S = (np.eye(d, dtype=object)+np.outer(v,v)*F(1,int(v@v)))*F(1,2)
        power = lambda j: np.linalg.matrix_power(S, j)
        Z = lambda j: np.trace(power(j))
        p4 = power(2)**2/Z(4)
        pt = power(2)*power(T-2)/Z(T)
        full = np.sum(pt**2/p4)
        assert full == Z(4)*Z(2*T-4)/Z(T)**2 and full >= 1
        assert np.sum(pt) == np.sum(p4) == 1
        coarse = np.sum(pt.sum(axis=0)**2/p4.sum(axis=0))
        assert 1 <= coarse <= full
        for s in map(F, (1,2,4,16)):
            event = ((pt/p4)/(pt.sum(axis=0)/p4.sum(axis=0)) > s*s)
            assert np.sum(pt[event]) <= (1+full)/s
            n += 1
    print("DBL17 rational tests", n)


def groups(keys, mass):
    rows = (keys[:,None,:] == keys[None,:,:]).all(axis=2)*mass[None,:]
    return rows/rows.sum(axis=1, keepdims=True)


def make_swap(zz, m, sign=-1):
    # Two roots (R',G,X,seam).  Integrate out both seam bits, swap both G.
    keep = zz[:, [0,1,2,4,5,6]]
    flip = keep[:, [0,4,2,3,1,5]]
    same = (keep[:,None,:] == keep[None,:,:]).all(axis=2)*m[None,:]
    other = (flip[:,None,:] == keep[None,:,:]).all(axis=2)*m[None,:]
    return (same+sign*other)/(same+other).sum(axis=1,keepdims=True)


def signed():
    z = np.asarray(list(product(range(2), repeat=4)))
    zz = np.column_stack([np.repeat(z,len(z),axis=0), np.tile(z,(len(z),1))])
    words = [(0,1,2,3,4), (1,0,2,3,1,2,3,4), (2,3,0,1,2,3,4),
             (0,2,0,4,3,0,4,1,2,3), (3,2,4,1,0,2,4,3,1)]
    trials = 0
    exact_loops = wrong_density = 0
    def hb(state, w, color, extra):
        update = {color,color+4}
        if extra:
            update.discard(0)
        cols = sorted(set(range(8))-update)
        return groups(state[:,cols], w)
    for _ in range(6):
        p = rng.uniform(.02,1.,size=16)
        p /= p.sum()
        m = np.kron(p,p)
        U = make_swap(zz,m)
        P0 = hb(zz,m,0,False)
        P0p = hb(zz,m,0,True)
        check("DBL19-22", (zz[:,0,None]-zz[None,:,0])*U)
        check("DBL19-22", P0p@P0-P0)
        assert np.linalg.norm(P0-P0p) > .1
        for a in range(2):
            rows = zz[:,0] == a
            states, weight = zz[rows], m[rows]
            weight /= weight.sum()
            n = len(weight)
            F = np.sqrt(weight)
            def conj(Q):
                return Q*F[:,None]/F[None,:]
            Uc = make_swap(states,weight)
            check("DBL19-22", U[np.ix_(rows,rows)]-Uc)
            letters = [conj(Uc)]+[conj(hb(states,weight,i,True)) for i in range(4)]
            for Q in letters:
                check("DBL23-26", Q-Q.T)
                check("DBL23-26", Q@Q-Q)
            L = sum(letters)/5.
            l, W = np.linalg.eigh(L)
            assert -.00000001 < l[0] <= l[-1] < 1.-1e-8
            Pi = W[:,l>.72]@W[:,l>.72].T
            # The unsigned orbit update fixes constants. Dropping eigenvalue
            # one in the unsigned hard interval kills this test exactly.
            Lplus = (conj(make_swap(states,weight,1))+sum(letters[1:]))/5.
            eig, vectors = np.linalg.eigh(Lplus)
            check("DBL23 unsigned", Lplus@F-F)
            assert eig[-2] < 1.-1.e-8 and abs(eig[-1]-1.) < 1.e-12
            p_open = vectors[:,(eig>.72)&(eig<1.-1.e-8)]
            p_closed = vectors[:,eig>.72]
            check("DBL23 unsigned",p_open@(p_open.T@F))
            check("DBL23 unsigned",p_closed@(p_closed.T@F)-F)
            M = np.eye(2)[states[:,1]]
            rho = M.T@weight
            I = F[:,None]*M/np.sqrt(rho)
            check("DBL21", I.T@I-np.eye(2))
            x = rng.normal(size=n)
            x /= np.linalg.norm(x)
            w = letters[0]@x
            J = sum(np.linalg.norm(w-Q@w)**2 for Q in letters[1:])
            upper("DBL23", np.linalg.norm(w-Pi@w)**2, J/(5*.28))
            kernels = []
            for word in words:
                V = np.eye(n)
                gap = err = rhs = 0.
                v = w.copy()
                for i in reversed(word):
                    Q = letters[i]
                    V = Q@V
                    vnew = Q@v
                    e = v-vnew
                    gap += e@e
                    err += np.linalg.norm(w-Q@w)**2
                    rhs += 2*(w-Q@w)@e
                    v = vnew
                check("DBL26", gap+np.linalg.norm(w-V@w)**2-rhs)
                upper("DBL26", np.linalg.norm(w-V@w)**2,err)
                upper("DBL25", np.linalg.norm(x-V@x),2*np.linalg.norm(x-w)+np.sqrt(J*len(word)))
                K = I.T@V@I
                assert top(K)<1.-1.e-7
                kernels.append(K)
                # Uniform two-atom Haar measure. The density must be changed
                # before symmetrization on the posterior Hilbert space.
                mask = np.sqrt(np.outer(rho,rho))
                h = 2*K*np.sqrt(rho[None,:]/rho[:,None])
                c = h/(2*rho[None,:])
                check("DBL33",sym(c)*mask-sym(K))
                wrong_density += int(np.linalg.norm(sym(h)/(2*rho[None,:])*mask-sym(K)) > 1.e-10)
                R = np.eye(2)-K
                upper("DBL27", top(R.T@R-2*sym(R)),0.)
                H = (states[:,2]==0).astype(float)
                y = rng.normal(size=2)
                inp = I@y
                anchor = F*H
                trial = 4*np.linalg.norm(inp-anchor)**2+2*np.linalg.norm(anchor-V@anchor)
                upper("DBL27", y@R@y,trial)
                # Finish the signed pass with a fresh unsigned refresh.
                extra = rng.uniform(.02,.88)
                refresh = (1-extra)*np.eye(2)+extra*np.sqrt(np.outer(rho,rho))
                b = max(top(np.eye(2)-K),top(np.eye(2)-refresh))
                upper("DBL35a",top(np.eye(2)-K@refresh),4*b)
                trials += 1
            for C in [sym(K) for K in kernels]+[sym(sum(kernels)/len(kernels))]:
                # Density w.r.t. rho, explicit periodic sums vs spectral traces.
                c = C/np.sqrt(np.outer(rho,rho))
                l = np.linalg.eigvalsh(C)
                moment = {}
                for j in range(2,9):
                    yy = np.asarray(list(product(range(2), repeat=j)))
                    val = sum(np.prod(c[yy,np.roll(yy,-1,axis=1)]*rho[yy],axis=1))
                    check("DBL34", val-sum(l**j))
                    moment[j] = val
                    exact_loops += len(yy)
                for pwr in range(1,4):
                    for layers in range(3):
                        r = sum(math.comb(layers,i)*moment[2*pwr+i] for i in range(layers+1))/2**layers
                        check("DBL35", r-sum(l**(2*pwr)*((1+l)*.5)**layers))
    assert wrong_density>0
    print("DBL19-27 signed words",trials,"DBL33 reversed-order failures",wrong_density,
          "DBL34-35 explicit loops",exact_loops)


def fibers():
    # Nonuniform posterior, exact off-diagonal matrices with two private signs
    # per feature and random positive residuals from the omitted class.
    count = 0
    for d, q in product((4, 8, 16, 32), (3, 7, 11)):
        points = 2*d+1
        for _ in range(7):
            p = rng.uniform(.12, 1., size=q)
            p /= p.sum()
            prob = rng.uniform(.01,1.,size=q)
            t = prob/(p@prob)
            D = rng.uniform(.72,.98,size=d)
            base = np.linalg.qr(rng.normal(size=(d,d)))[0]
            common = (base*D)@base.T
            for a in range(q):
                E = rng.normal(size=(points,d))
                E = np.linalg.qr(E)[0]
                B = E@np.diag(np.sqrt(D*t[a]))@base.T
                R = rng.normal(size=(points,d))*1e-3
                G = B.T@B+R.T@R
                check("DBL29", B.T@B-t[a]*common)
                upper("DBL30", top(.5*t[a]*np.eye(d)-G),0.)
                Z = rng.normal(size=(d,d))
                Delta = Z.T@Z
                y,V = np.linalg.eigh(Delta)
                threshold = np.trace(Delta)*4/d
                good = V[:,y<=threshold]
                assert 4*good.shape[1]>=3*d
                b = 2*threshold/t[a]
                upper("DBL31",top(good.T@(Delta-b*G)@good),0.)
                count += 1
    # A large frozen eigenspace collapses to one constant after resetting.
    for d in (2,3,7,13):
        k = d+2
        T = np.kron(np.eye(k),np.ones((d,d))/d)
        I = np.tile(np.eye(d)/np.sqrt(k),(k,1))
        check("DBL34 control",np.trace(T@T)-k)
        check("DBL34 control",np.trace((I.T@T@I)@(I.T@T@I))-1.)
    W = np.array([[0.,1.],[1.,0.]])
    assert np.trace(W@W)==2. and np.trace(W@W@(np.eye(2)+W)*.5)==1.
    print("DBL29-31 conditional Gram trials", count)



def physical_words():
    cases = 0
    for d, k in product((3,4,7), (2,3,6)):
        w = rng.uniform(.08,.45,size=d)
        H = np.diag(w)+sym(rng.random((d,d))*.01)
        # Strictly positive transfer, diagonalize in a different basis.
        H = 2*np.diag(np.diag(H))-H
        E, Q = np.linalg.eigh(H)
        E -= E.min()
        S = (Q*np.exp(-E/k))@Q.T
        assert S.min()>0.
        def power(l):
            return np.linalg.matrix_power(S,l)
        K = np.trace(power(4*k))
        a = np.array([.31,.69])
        E0 = E[d//2]
        lengths = [k,2*k]
        letters = []
        A = np.zeros_like(S)
        for i,s in enumerate(lengths):
            D = power(s)*rng.uniform(0,.03,size=(d,d))
            T = power(s)-D
            rhs = np.trace(D@power(4*k-s))
            assert 0. < rhs < K
            for oriented in [D,D.T]:
                pad = oriented@power(2*k-s)
                check('DBL37',np.sum(pad*power(2*k))-rhs)
                upper('DBL37',np.sum(pad**2),rhs)
                u = .05
                centers = np.arange(0,E.max()+.15,u)
                count = 0.
                for center in centers:
                    mask = abs(E-center)<=u
                    count += np.exp((-4+2*s/k)*center)*np.sum((oriented@Q[:,mask])**2)
                upper('DBL38-40',count,3*np.exp(4*u)*rhs)
            for R in [T,T.T]:
                letters.append((s,R,a[i]/2))
                A += a[i]*np.exp(E0*s/k)*R/2
        for l in (2,4):
            total = 0.
            for word in product(letters, repeat=l):
                Z = np.eye(d)
                W = 0
                p = 1.
                for s,R,b in word:
                    W += s
                    Z = Z@R
                    p *= b
                z = np.trace(power(W))
                success = np.trace(Z)/z
                upper('DBL41',success,1.)
                total += p*np.exp(E0*W/k)*z*success
                cases += 1
            check('DBL41',total-np.trace(np.linalg.matrix_power(A,l)))
    print('DBL36-41 oriented ordinary words',cases)


if __name__ == '__main__':
    if sys.argv[1:] not in ([], ['--lean']):
        raise SystemExit("usage: python3 -IB check.py [--lean]")
    shells()
    held_input()
    mark_test()
    select()
    extend()
    signed()
    fibers()
    physical_words()
    print('number and largest absolute discrepancy',sum(n for n,_ in stats.values()),
          max(e for _,e in stats.values()))
    for group in sorted(stats):
        print(group, *stats[group])
    if '--lean' in sys.argv:
        lean()
