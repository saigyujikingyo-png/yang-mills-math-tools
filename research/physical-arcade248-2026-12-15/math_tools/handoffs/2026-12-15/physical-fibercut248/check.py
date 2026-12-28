"""Offline finite checks of FC3-28. No production ensembles or cache writes."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import math
import os
import re
import subprocess
import sys

import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / 'VerifiedCore'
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
    results = re.findall(r"'FiberCut248\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'FiberCut248\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 62
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)


ATOL = 5.e-11


def close(a, b):
    assert np.allclose(a, b, rtol=0, atol=ATOL), (a, b)


def hs2(a):
    return float(np.vdot(a, a).real)


def polar(a):
    u, r, v = np.linalg.svd(a, full_matrices=False)
    return (u*r)@u.T, (v.T*r)@v, u@v, (u*np.sqrt(r))@u.T, (v.T*np.sqrt(r))@v


def trace_form(a, b, m, n):
    return np.trace(a.conj().T @ m @ b @ n.conj().T)


def cp_trials(rng):
    # Several crossover values s, with different fiber sizes. Compose a
    # non-symmetric CP map with its adjoint to get a positive superoperator.
    dims = [2, 3, 4]
    cuts = np.cumsum([0]+[d*d for d in dims])
    slices = [slice(a,b) for a,b in zip(cuts, cuts[1:])]
    q = len(dims)
    checks = 0
    for turn in range(16):
        raw = [[rng.integers(1, 20, size=(d+1, w)).astype(float)
                for w in dims] for d in dims]
        cp = np.block([[np.kron(m,m) for m in row] for row in raw])
        op = cp.T @ cp
        lam = np.linalg.eigvalsh(op)[-1]
        op /= lam
        assert np.min(op)>0 and np.linalg.eigvalsh(op)[0] > -ATOL
        rebuilt = np.zeros_like(op)
        records = []
        for s, t, h in product(range(q), repeat=3):
            m = (raw[h][s].T @ raw[h][t]) / math.sqrt(lam)
            rebuilt[slices[s], slices[t]] += np.kron(m,m)
            records.append((s, t, m))
        close(rebuilt, op)
        for kind in range(3):
            aa = [rng.integers(-4, 7, size=(d,d)).astype(float) for d in dims]
            if kind == 1:
                aa = [a-a.T for a in aa]
            elif kind == 2:
                aa = [np.outer(a[:,0], a[:,1]) for a in aa]
            scale = math.sqrt(sum(map(hs2, aa)))
            aa = [a/scale for a in aa]
            xx, yy, vv, xh, yh = zip(*(polar(a) for a in aa))
            flat = lambda arr: np.concatenate([a.ravel() for a in arr])
            defects = [1-flat(h)@op@flat(h) for h in (aa,xx,yy)]
            ea, ex, ey = defects
            assert ex+ey <= 2*ea+ATOL
            if kind == 1:
                close(ex,ey)
                assert ex<=ea+ATOL
            err = 0
            b_a = b_x = b_y = 0.
            u1 = x1 = u2 = y1 = 0.
            for s,t,m in records:
                f = m*np.exp(2j*math.pi*rng.random(m.shape))
                g = m*np.exp(2j*math.pi*rng.random(m.shape))
                l = lambda h: xh[s] @ h @ xh[t]
                r = lambda h: vv[s] @ yh[s] @ h @ yh[t] @ vv[t].T
                a = trace_form(aa[s],aa[t],f,g)
                x = trace_form(xx[s],xx[t],f,f)
                y = trace_form(yy[s],yy[t],g,g)
                close(a,np.vdot(r(g),l(f)))
                close(x,hs2(l(f)))
                close(y,hs2(r(g)))
                b_a += a
                b_x += x
                b_y += y
                err += hs2(l(m)-r(m))
                u1 += trace_form(aa[s],aa[t],f,m)
                x1 += trace_form(xx[s],xx[t],f,m)
                u2 += trace_form(aa[s],aa[t],m,g)
                y1 += trace_form(yy[s],yy[t],m,g)
                checks += 1
            close(err, 2*ea-ex-ey)
            assert abs(b_a)**2 <= (b_x*b_y).real+ATOL
            assert max(abs(u1-x1),abs(u2-y1))**2 <= 2*ea+ATOL
    return checks


def purity_trials(rng):
    # Test the conditional calculation, not a purity formed after averaging.
    fibers = spectra = 0
    for trial in range(256):
        a_list = []
        for n in (3, 4, 5, 6):
            x = np.zeros((n,n))
            for _ in range(4):
                cyc = rng.permutation(n)
                x[cyc, np.roll(cyc,1)] += int(rng.integers(1,30))
            x = np.maximum(x-x.T,0)
            if trial%2:
                x *= rng.integers(1,9,(n,n))
            if not x.sum():
                x[0,1]=x[1,2]=x[2,0]=1
            a_list.append(np.sqrt(x))
        norm = math.sqrt(sum(map(hs2, a_list)))
        purity = delta = 0.
        cs,ds,ts = [],[],[]
        for a in a_list:
            a /= norm
            b2 = hs2(a)
            c,d = (a+a.T)/math.sqrt(2),(a-a.T)/math.sqrt(2)
            t = polar(d)[1]
            cs.append(c.ravel())
            ds.append(d.ravel())
            ts.append(t.ravel())
            close(t@t,-d@d)
            close(hs2(d),b2)
            assert 2*np.linalg.norm(d,2)**2 <= b2+ATOL
            e,f = c@c+d@d, c@d-d@c
            close(e,a@a+(a@a).T)
            close(f,a.T@a-a@a.T)
            p = hs2(a@a.T)
            assert 2*p <= hs2(e)+hs2(f)+ATOL
            close(hs2(f),2*p-2*hs2(a@a))
            for sign in (1,-1):
                h=c-sign*t
                close(e,h@c+sign*t@h)
                close(f,h@d-d@h)
                assert hs2(e) <= 3*b2*hs2(h)+ATOL
                assert hs2(f) <= 2*b2*hs2(h)+ATOL
            x=a*a/b2
            mu,nu=x.sum(axis=1),x.sum(axis=0)
            diff=np.abs(mu-nu).sum()/2
            if not trial%2:
                close(diff,0)
            good=(x>0).astype(float)
            both=np.einsum('ij,kl,il,kj->',x,x,good,good)
            assert p/b2**2 <= both+ATOL
            assert both <= mu@good@nu+ATOL <= .5+diff+2*ATOL
            purity+=p/b2
            delta+=b2*diff
            fibers+=1
        c,d,t=map(np.concatenate,(cs,ds,ts))
        h=float(c@t)
        eta=1-h*h
        close([c@c,d@d,t@t,c@d,t@d],[1,1,1,0,0])
        assert purity<=.5+delta+ATOL and purity<=5*(1-abs(h))+ATOL
        u=(t-h*c)/math.sqrt(eta)
        close([u@u,c@u,u@d],[1,0,0])
        # Self-adjoint PSD test spectra with two almost aligned vectors,
        # not an attempt to simulate a physical transfer.
        for rate in (0.,1.e-4,.05,.8):
            v = rng.normal(size=len(u))
            v /= np.linalg.norm(v)
            s0=np.outer(c,c)+np.outer(d,d)+np.outer(u,u)
            s=(1-rate)*s0+rate*np.outer(v,v)
            ec,ed,et,eu=[max(0.,1-w@s@w) for w in (c,d,t,u)]
            # FC19 uses eT<=eD. Assign d the larger error by lowering
            # its eigenvalue contribution through an orthogonal contraction.
            if et>ed:
                k=np.eye(len(d))-(1-math.sqrt((1-et)/(1-ed)))*np.outer(d,d)
                s=k@s@k
                ed=max(0.,1-d@s@d)
            assert et<=ed+ATOL
            loss=5*(math.sqrt(ed)+math.sqrt(ec))**2/purity
            assert eu<=loss+ATOL
            assert np.trace(s)+ATOL>=2-ed-ec+max(0.,1-loss)
            spectra+=1
    return fibers,spectra

def cyclic(rng):
    # Direct integration of the linking edges, integer mass before Haar.
    cells = moments = products = 0
    for n in (3,4):
        for m in (2,3):
            words = np.array(list(product(range(n),repeat=m)),dtype=np.int64)
            dw = words-np.roll(words,1,axis=1)
            rows = []
            for v in words:
                z=(v-words[:,None,:]+dw[None,:,:])%n
                rows.append(np.prod(1+4*n*(z==0),axis=-1).sum(axis=-1))
            rows=np.array(rows)
            lab=words.sum(axis=1)%n
            target=n**m*((5**m-4**m)+4**m*n*(lab[:,None]==lab[None,:]))
            assert np.array_equal(rows,target)
            vals=np.linalg.eigvalsh(rows/(5*n*n)**m)
            close(vals[-n:],[.8**m]*(n-1)+[1])
            close(vals[:-n],0.)
            cells+=rows.size
        shifts=np.array([np.roll(np.eye(n),b,axis=0) for b in range(n)])
        roots=shifts/math.sqrt(n)
        b=1
        a=roots[b]
        c,d=(a+a.T)/math.sqrt(2),(a-a.T)/math.sqrt(2)
        t=polar(d)[1]
        h=np.vdot(c,t).real
        eta=1-h*h
        close(hs2(a@a.T),1/n)
        coeff=np.einsum("bij,ij->b",roots,t)
        close(np.einsum("b,bij->ij",coeff, roots),t)
        close(coeff[[1,n-1]],h/math.sqrt(2))
        op=shifts/n
        if n==4:
            r=np.eye(n)[(-np.arange(n))%n]
            u=np.roll(np.eye(n),2,axis=0)
            mult=[]
            for x,y in ((1,1),(1,-1),(-1,-1),(-1,1)):
                pr=(np.eye(n)+x*r)@(np.eye(n)+y*u)/4
                close(pr@pr,pr)
                mult.append(np.trace(pr))
            close(mult,[2,1,1,0])
            close(shifts[2]@d,-d)
            close(shifts[2]@t,-t)
        f=np.exp(2j*math.pi*np.arange(n)/n)
        close(np.array([f@m@f.conj() for m in op]), f)
        powers = op.copy()
        for m in range(1,4):
            if m>1:
                powers=np.array([np.kron(x,y) for x,y in zip(powers,op)])
            avg=powers.sum(axis=0)
            close(avg,avg.T)
            assert np.linalg.eigvalsh(avg)[0]>=-ATOL
            for _ in range(20):
                f=rng.normal(size=n**m)+1j*rng.normal(size=n**m)
                g=rng.normal(size=n**m)+1j*rng.normal(size=n**m)
                q=np.array([f@k@g.conj() for k in powers])
                bound=(np.vdot(f,f)*np.vdot(g,g)).real/(n**m)**2
                assert np.max(np.abs(q))**2<=bound+ATOL
                products+=n
        for _ in range(192):
            f,g=rng.uniform(-1,1,size=(2,n))
            vals=np.array([f@m@g for m in op])
            assert abs(h*(vals[1]-vals[-1]))<=2*eta+ATOL
            h1=t+1j*d
            h2=t-1j*d
            # Diagonal half-wall words correspond to replacing M=I
            # with diag(f), diag(g) at the ends of the zero-width cut.
            left=trace_form(h1,h2,np.diag(f),np.diag(g))
            right=(coeff**2)@vals-(vals[1]+vals[-1])/2-1j*h*(vals[1]-vals[-1])
            close(left,right)
            # Integer Gaussian words. The group shift response is divided
            # by n only after the signs have been checked.
            p,q = [rng.integers(-2,3,size=(2,n)).tolist() for _ in range(2)]
            def response(p):
                x,y=p
                return [(sum(x[i]*x[i-b]+y[i]*y[i-b] for i in range(n)),
                         sum(y[i]*x[i-b]-x[i]*y[i-b] for i in range(n))) for b in range(n)]
            def times(z,w):
                a,b=z
                c,d=w
                return a*c-b*d,a*d+b*c
            v,w=response(p),response(q)
            acc=[(1,0)]*n
            for k in range(1,10):
                acc=[times(x,y) for x,y in zip(acc,v)]
                for row in (acc,[times(x,y) for x,y in zip(acc,w)]):
                    assert sum(a for a,b in row)>=0 and sum(b for a,b in row)==0
                    moments+=1
    return cells,moments,products


def loops():
    # Quaternion elements coded by signed values 1,2,3,4 for 1,i,j,k.
    q=(1,2,3,4,-1,-2,-3,-4)
    tab=((1,2,3,4),(2,-1,4,-3),(3,-4,-1,2),(4,3,-2,-1))
    def mul(a,b):
        return tab[abs(a)-1][abs(b)-1]*(1 if a*b>0 else -1)
    inv=lambda a: a if abs(a)==1 else -a
    def word(a):
        x,y,z,w=a
        v=mul(mul(x,y),mul(z,w))
        return v if abs(v)==1 else 0
    def odd(a):
        return word(a)-word(map(inv,a))
    nonzero=0
    for a in product(q,repeat=4):
        t=odd(a)
        nonzero+=int(t!=0)
        assert t==odd(tuple(-b for b in a))
        assert -t==odd(tuple(map(inv,a)))
        for h in q:
            assert odd(tuple(mul(mul(h,b),inv(h)) for b in a))==t
    assert odd((2,3,4,1))==-2
    return 8**4,nonzero


def path_model():
    # Integrate the arcsine parameter analytically for each individual
    # step string. Use integer numerators throughout the path enumeration.
    paths = entries = 0
    for n in range(2,8):
        m=2*n-2
        scale=4**m*math.factorial(m)
        num=[math.comb(2*j,j)*4**(m-j) for j in range(m+1)]
        hits=np.zeros((n*n,n*n),dtype=object)
        means=np.zeros(n*n,dtype=object)
        mass=0
        for word in product(range(2),repeat=m):
            b=sum(word)
            c=m-b
            # Probability of this particular ordered word times scale.
            wt=math.comb(2*b,b)*math.comb(2*c,c)*math.factorial(b)*math.factorial(c)
            for h in range(1-n,n):
                x,y=h,-h
                visit=[]
                for step in (None,)+word:
                    if step is not None:
                        x+=step
                        y+=1-step
                    if 0<=x<n and 0<=y<n:
                        visit.append(x*n+y)
                if visit:
                    means[visit]+=wt
                    hits[np.ix_(visit,visit)]+=wt
                mass+=wt
                paths+=1
        assert mass==(2*n-1)*scale
        assert np.all(means==scale)
        s=hits.reshape(n,n,n,n).transpose(0,2,1,3).reshape(n*n,n*n)
        for i,j,u,v in product(range(n),repeat=4):
            target=num[abs(i-j)]*num[abs(u-v)]*int((i-j)*(u-v)>=0)
            assert s[i*n+j,u*n+v]*4**(2*m)==target*scale
            entries+=1
        s=np.asarray(s,dtype=float)/scale
        ar=np.array([num[i]/4**m for i in range(n)])
        w=sum((n-r)*ar[r]**2 for r in range(1,n))
        z=math.sqrt(n/w)
        a=np.tril(ar[np.abs(np.subtract.outer(np.arange(n),np.arange(n)))],-1)/math.sqrt(w)
        basis=np.stack((a.ravel(),a.T.ravel(),np.eye(n).ravel()/math.sqrt(n)))
        comp=np.array([[1,0,z],[0,1,z],[z,z,z*z]])
        close(s/w,basis.T@comp@basis)
        plus=(1+z*z+math.sqrt(1+6*z*z+z**4))/2
        close(np.linalg.eigvalsh(comp),[-z*z/plus,1,plus])
        # Use the literal sampled first and second moments for the perturbation.
        eps=n**-10
        mu=means.astype(float)/scale
        pert=hits.astype(float)/scale + eps*(mu[:,None]+mu[None,:])+eps**2*mass/scale
        k=pert.reshape(n,n,n,n).transpose(0,2,1,3).reshape(n*n,n*n)/w
        close(k,(s+2*eps+(2*n-1)*eps**2)/w)
        close(k@(basis[0]-basis[1]),basis[0]-basis[1])
        lam=np.linalg.eigvalsh(k)[-1]
        transfer=(k@k)/lam**2
        vals=np.linalg.eigvalsh(transfer)
        close(vals[-2:],[1/lam**2,1])
        assert np.min(transfer)>0 and np.min(vals)>=-ATOL
        assert np.count_nonzero(np.abs(vals)>ATOL)<=4
    return paths,entries

def closed_records():
    # Exact finite record space. Project a two-arm one-step law onto one
    # full half, including both shared path records and the two letters.
    total=0
    for n in range(2,5):
        m=2*n-2
        weights, mats=[],[]
        for word in product(range(2), repeat=m):
            x=0
            b=sum(word)
            c=m-b
            wt=F(math.comb(2*b,b)*math.comb(2*c,c),4**m*math.comb(m,b))
            for h in range(1-n,n):
                mat=np.zeros((n,n))
                x,y=h,-h
                for step in (None,)+word:
                    if step is not None:
                        x+=step
                        y+=1-step
                    if 0<=x<n and 0<=y<n:
                        mat[x,y]=1
                mats.append(mat+n**-10)
                weights.append(float(wt))
        v=np.array(mats)*np.sqrt(weights)[:,None,None]
        raw=np.einsum("piu,pjv->ijuv",v,v).reshape(n*n,n*n)
        r=np.linalg.eigvalsh(raw)[-1]
        d=np.subtract.outer(np.arange(n),np.arange(n))
        a=np.tril(np.array([math.comb(2*j,j)/4**j for j in range(n)])[abs(d)],-1)
        a/=np.linalg.norm(a)
        x=polar(a)[0]
        err=0.
        m1=m2=0.
        for left in v:
            pair=left@v.transpose(0,2,1)/r
            mass=lambda u: pair*(u@pair@u.T)
            p,q=mass(a),mass(a.T)
            err+=np.abs(p-mass(x)).sum()
            m1+=p.sum()
            m2+=q.sum()
            total+=len(pair)
        close(m1,m2)
        s=raw@raw.T/(r*r)
        close(m1,a.ravel()@s@a.ravel())
        assert err**2<=2*(1-m1)+ATOL
    return total


def heat_and_shift():
    # Ferromagnetic nearest-neighbor circle. Two ways of evaluating its
    # ordinary 2D torus mass, including short time circles.
    cells=0
    for w in (1.05,1.4,1.8,2.5):
        spectra={}
        for length in range(1,9):
            x=np.array(list(product((0,1),repeat=length)))
            edge=(x==np.roll(x,1,axis=1)).sum(axis=1)
            link=(x[:,None,:]==x[None,:,:]).sum(axis=2)
            transfer=w**(link+(edge[:,None]+edge[None,:])/2)
            spectra[length]=np.linalg.eigvalsh(transfer)
            assert spectra[length][0] > 0
        def tr(s,l):
            v=spectra[l]
            return np.sum((v/v[-1])**s)
        def logz(s,l):
            return math.log(tr(s,l))+s*math.log(spectra[l][-1])
        for t in (4,6,8):
            for l0 in (2,3,4):
                for l in range(l0,9):
                    for s in range(1,t//2+1):
                        close(logz(s,l),logz(l,s))
                        close(logz(t,l),logz(l,t))
                        u,a=s/t,l/l0
                        lhs=math.log(tr(s,l))-u*math.log(tr(t,l))
                        rhs=a*(math.log(tr(s,l0))-u*math.log(tr(t,l0))+u*math.log(tr(l0,t)))
                        assert lhs<=rhs+ATOL
                        assert tr(s,l)<=(tr(s,l0)**2*tr(l0,t))**a+ATOL
                        cells+=1
    cycles=0
    for k in range(1,257):
        for n in range(1,4*k+1):
            if 4*k%n or 2*k%n==0:
                continue
            assert n>=(4*k & -(4*k))
            cycles+=1
    barriers=0
    for i,j in product(range(-40,41),repeat=2):
        x,t=F(i,40),F(j,40)
        h=x*x-t*t+2*abs(t)
        if abs(i)==40 or abs(j)==40:
            assert h>=1
        if j==0:
            assert h>=0
        if max(abs(i),abs(j))<=4:
            assert 4*h<=1
        barriers+=1
    return cells,cycles,barriers


def wall_information(rng):
    # Variables are s, a_middle, a_edge, reflected_middle, reflected_edge.
    # Integer factors and exact projection ratios for FC36/37.
    measures=thresholds=0
    for _ in range(64):
        shape=(3,2,2,2,2)
        q=rng.integers(1,23,size=shape)
        p=rng.integers(1,27,size=shape)
        def marginal(x,keep):
            return x.sum(axis=tuple(i for i in range(x.ndim) if i not in keep),
                         keepdims=True)
        def ratio(x,left,right,given):
            a,b,c=map(set,(left,right,given))
            return (marginal(x,a|b|c)*marginal(x,c),
                    marginal(x,a|c)*marginal(x,b|c))
        def rat_table(x,left,right,given):
            a,b=ratio(x,left,right,given)
            a,b=np.broadcast_arrays(a,b,x)[:2]
            return [F(int(u),int(v)) for u,v in zip(a.flat,b.flat)]
        full=rat_table(p,(1,2),(3,4),(0,))
        parts=(rat_table(p,(1,),(3,4),(0,)),
               rat_table(p,(1,2),(3,),(0,)),
               rat_table(p,(1,),(3,),(0,)),
               rat_table(p,(2,),(4,),(0,1,3)))
        assert all(v*c==a*b*d for v,a,b,c,d in zip(full,*parts))
        star=rat_table(q,(1,2),(3,4),(0,))
        def lik(keep):
            a=marginal(q,keep)*p.sum()
            b=marginal(p,keep)*q.sum()
            a,b=np.broadcast_arrays(a,b,q)[:2]
            return [F(int(u),int(v)) for u,v in zip(a.flat,b.flat)]
        lr=(lik(range(5)),lik((0,)),lik((0,1,2)),lik((0,3,4)))
        assert all(v*a*b==w*c*d for v,w,a,b,c,d in zip(full,star,*lr))
        measures+=q.size
        pure=aff=0.
        for block in q.reshape(3,4,4):
            y=block/block.sum()
            a=np.sqrt(y)
            pure+=hs2(a@a.T)*block.sum()/q.sum()
            aff+=np.sqrt(y.sum(axis=1))@a@np.sqrt(y.sum(axis=0))*block.sum()/q.sum()
        close(aff,sum(int(u)/math.sqrt(float(v)) for u,v in zip(q.flat,star))/q.sum())
        assert aff**4<=pure+ATOL
        for t in (F(1,8),F(1,4),F(1,2),F(1),F(2),F(4)):
            hit=F(sum(int(u) for u,v in zip(q.flat,star) if v<=t),int(q.sum()))
            assert float(hit)**4<=float(t*t)*pure+ATOL
            thresholds+=1
    return measures,thresholds


def signed_masks(rng):
    def skew(n):
        q=np.linalg.qr(rng.normal(size=(n,n)))[0]
        rank=2*(n//2)
        j=np.zeros((n,n))
        z=np.zeros(n)
        for i in range(0,rank,2):
            j[i,i+1]=1
            j[i+1,i]=-1
            z[i:i+2]=rng.uniform(.1,1.)
        z/=np.linalg.norm(z)
        proj=q[:,:rank]@q[:,:rank].T
        j=q@j@q.T
        t=(q*z)@q.T
        h=(q*np.sqrt(z))@q.T
        d=j@t
        close(j.T,-j)
        close(j@j,-proj)
        close(d.T,-d)
        close(h@h,t)
        return t,h,j,d
    checks=0
    for n,m in product(range(2,8),repeat=2):
        for _ in range(12):
            t,h,j,d=skew(n)
            b,k,u,e=skew(m)
            # A real bounded mask, with endpoint kernel already integrated.
            a=rng.uniform(-1,1,(n,m))
            ell=h@a@k
            lhs=ell-j@ell@u.T
            close(hs2(lhs),2*(trace_form(t,b,a,a)-trace_form(d,e,a,a)))
            left,sv,right=np.linalg.svd(ell,full_matrices=False)
            p,q=left[:,0],right[0,:]
            x,y=h@p,h@j@p
            z,w=k@q,k@u@q
            first,second=np.outer(x,z)-np.outer(y,w),np.outer(y,z)+np.outer(x,w)
            close(first**2+second**2,np.outer(x*x+y*y,z*z+w*w))
            close(p@lhs@q,np.sum(a*first))
            close((j@p)@lhs@q,np.sum(a*second))
            total=0.
            for v,mask in ((p,first),(j@p,second)):
                g=a*np.sign(a*mask)
                f=h@g@k
                err=f-j@f@u.T
                close(v@err@q,np.abs(a*mask).sum())
                total+=hs2(err)
            assert sv[0]**2<=2*total+ATOL
            assert hs2(ell@ell.T)<=hs2(ell)*sv[0]**2+ATOL
            # Positive, noncommuting comparison roots. No assumed sign
            # of the entries after a square root.
            for root in (h,k):
                f=rng.normal(size=root.shape)
                f=f@f.T
                f/=np.linalg.norm(f@f)
                assert hs2((f-root)@(f-root))<=hs2(f@f-root@root)+ATOL
            checks+=1
    return checks


def mixed_weight(rng):
    # Random positive-real Kraus matrices. Compose with the adjoint
    # before recovering the Perron field used in FC43.
    count=0
    for n in range(2,7):
        for _ in range(24):
            raw=rng.uniform(.2,1.,size=(3,n,n))
            masks=[x.T@y for x,y in product(raw,repeat=2)]
            cp=sum(np.kron(x,x) for x in masks)
            ev,vec=np.linalg.eigh(cp)
            phi=vec[:,-1].reshape(n,n)
            if phi.sum()<0:
                phi=-phi
            close(phi,phi.T)
            eig,basis=np.linalg.eigh(phi)
            assert eig.min()>=-ATOL
            root=(basis*np.sqrt(np.maximum(eig,0)))@basis.T
            v,w=[rng.normal(size=(n,n)) for _ in range(2)]
            v,w=v@v.T,w@w.T
            b=np.hstack((v,w))
            field=b@b.T
            b/=math.sqrt(np.linalg.norm(field))
            field=b@b.T
            eig,basis=np.linalg.eigh(field)
            h=(basis*np.sqrt(np.maximum(eig,0)))@basis.T
            alpha=np.vdot(field,phi)
            g=root@h
            close(np.vdot(g,g),alpha)
            assert np.vdot(g,phi)**2+ATOL>=alpha**3
            gamma=vp=vw=trace=0.
            for x in masks:
                m=x/math.sqrt(ev[-1])
                a=root@m@root
                l=h@m@h
                y=b.T@m@b
                close(np.linalg.svd(y,compute_uv=False)[:n],
                      np.linalg.svd(l,compute_uv=False))
                trace+=np.vdot(l,a)
                vp+=np.linalg.norm(a,2)**2
                vw+=np.linalg.norm(l,2)**2
                gamma+=hs2(a@a.T)/hs2(a)
            close(trace,g.ravel()@cp@g.ravel()/ev[-1])
            assert alpha**3<=trace+ATOL
            assert trace<=math.sqrt(vp*vw)+math.sqrt(max(0.,1-vp))+ATOL
            assert gamma<=vp+ATOL
            assert vp<=1-max(0.,alpha**3-math.sqrt(vw))**2+ATOL
            count+=1
    return count


def gram_filters(rng):
    # Positive field and paired half masks. The top vector is required
    # to be both PSD as a matrix and pointwise positive.
    count=0
    for n in (2,3,4,5):
        p=rng.uniform(.2,1.,size=(n,n))
        raw=p.T@p
        raw/=np.linalg.norm(raw,2)
        vals,vectors=np.linalg.eigh(raw)
        v=vectors[:,-1]
        phi=np.outer(v,v)
        close(raw@phi@raw.T,phi)
        for _ in range(64):
            f=raw*rng.integers(0,2,size=(n,n))
            y=f@phi@f.T
            assert np.linalg.eigvalsh(y).min()>=-ATOL
            assert y.min()>=-ATOL and (phi-y).min()>=-ATOL
            indicator=rng.integers(0,2,size=(n,n))
            trial=phi*np.maximum(indicator,indicator.T)
            d,u=np.linalg.eigh(trial)
            compressed=(u*np.maximum(0,d))@u.T
            assert hs2(trial-compressed)<=hs2(trial-y)+ATOL
            assert hs2(trial-y)<=np.vdot(phi,y)-2*np.vdot(trial,y)+hs2(trial)+ATOL
            count+=1
    return count


def third_overlap(rng):
    for _ in range(2048):
        c,t,p=rng.normal(size=(3,8))
        c,t,p=[x/np.linalg.norm(x) for x in (c,t,p)]
        if p@t<0:
            t=-t
        m=max(1-(c@t)**2,1-(c@p)**2)
        assert np.dot(t-p,t-p)<=4*m+ATOL
        assert 32*m+16*math.sqrt(m)<=48*math.sqrt(m)+ATOL
    return 2048


def coefficients():
    a=F(1)
    for j in range(1,257):
        a*=F(2*j-1,2*j)
        assert a==F(math.comb(2*j,j),4**j)
        assert F(1,4*j)<=a*a<=F(1,j+1)
    # Work only with an upper bound for n=2^(k*k), never allocate the
    # corresponding alphabet. For W/n, keep j<=n/2 and use H_m>=log(m).
    table=[]
    for k in (32,128,512,2048):
        z2=8/((k*k-1)*math.log(2))
        perturb=2.**(-k)
        upper=1+2*z2+perturb
        lower=1+upper**(-2*k)
        top=2+2*(z2+perturb)**(2*k)
        assert 1 < lower <= 2 <= top
        table.append((k,round(lower,9)))
    # Single-axis matrix-unit example, finite positive transfer.
    a=np.array([[0,1],[0,0]],dtype=float)
    x,y,*_=polar(a)
    close(x,np.diag([1,0]))
    close(y,np.diag([0,1]))
    for k in (8,16,32,64):
        eps=k**-4
        m=(1-eps)*np.eye(2)+eps/2
        s=np.kron(m,m)
        close(np.linalg.eigvalsh(s),[(1-eps)**2,1-eps,1-eps,1])
        assert np.min(s)>0
        close(np.trace(np.linalg.matrix_power(s,k)),(1+(1-eps)**k)**2)
    return table


if __name__ == '__main__':
    rng=np.random.default_rng(2482026)
    print("FC3-6 polar path terms",cp_trials(rng))
    print("FC16-19 oriented fibers, spectra",purity_trials(rng))
    print("FC10-13,20-23 cyclic cells, integer moments, tensor checks",cyclic(rng))
    print("FC24 four-loop tuples, nonzero",loops())
    print("FC25-27 path records, reshuffled entries",path_model())
    print("FC6,27 closed half-record pairs",closed_records())
    print("FC29,8b,31 torus counts, cycles, barrier values",heat_and_shift())
    print("FC28 analytic trace lower bounds, length 1",coefficients())
    print("FC34-37 probability atoms, thresholds",wall_information(rng))
    print("FC38-41 signed real matrix tests",signed_masks(rng))
    print("FC42-43 mixed Perron comparisons",mixed_weight(rng))
    print("FC44-45 paired mask checks",gram_filters(rng))
    print("FC46-47 third-direction overlaps",third_overlap(rng))
    if "--lean" in sys.argv:
        lean()
