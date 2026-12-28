"""Offline checks of the WND finite estimates. No production sampling."""
from fractions import Fraction as F
from itertools import product, combinations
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
    results = re.findall(r"'Winding260\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Winding260\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 30
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)


def closed():
    """Rational likelihoods. The closed segments overlap at the even bits."""
    total = 0
    for n in (4, 5, 6):
        alphabet = list(product(range(2), repeat=2*n))
        weight = {x: 1 + (sum((i+11)*v for i, v in enumerate(x))**2
                          + 17*x[1]*x[5] + 9*x[3]*x[7]) % 79 for x in alphabet}
        z = sum(weight.values())
        segments = [frozenset([2*i, 2*i+1, (2*i+2)%(2*n)]) for i in range(n)]
        cache = {}

        def prob(x, s):
            k = tuple(sorted(s))
            if k not in cache:
                a = {}
                for row, mass in weight.items():
                    r = tuple(row[i] for i in k)
                    a[r] = a.get(r, 0) + mass
                cache[k] = a
            return F(cache[k][tuple(x[i] for i in k)], z)

        qsum = 0
        left, j, right = segments[-1], segments[0], segments[1]
        m = {s: {} for s in segments[1:]}
        for x, w in weight.items():
            one = [prob(x, i) for i in segments]
            two = [prob(x, i | j0) for i, j0 in zip(segments, segments[1:]+segments[:1])]
            raw = math.prod(two)/math.prod(one)
            q = one[1]*math.prod(two[1:-1])/math.prod(one[1:-1])
            q *= prob(x, left|right|j)/prob(x, left|right)
            v = prob(x, left|right)/(one[-1]*one[1])
            h = prob(x, left|right|j)*one[0]/(two[0]*two[-1])
            assert F(w,z)/q == F(w,z)/raw * v/h
            qsum += q
            for s in m:
                r = tuple(x[i] for i in sorted(s))
                m[s][r] = m[s].get(r, F()) + q
            total += 1
        assert qsum == 1
        for s in m:
            assert m[s] == {x:F(p,z) for x,p in cache[tuple(sorted(s))].items()}
    print("WND1-2 closed seams, exact atoms", total)


worst = 0.


def near(a, b, tol=2e-9):
    global worst
    err = float(np.linalg.norm(a-b) / max(1.,np.linalg.norm(a),np.linalg.norm(b)))
    assert err < tol, (a,b,err)
    worst = max(worst, err)


def psqrt(x):
    e, v = np.linalg.eigh((x+x.T)/2)
    assert e.min() >= -1e-10
    return (v * np.sqrt(np.maximum(e, 0))) @ v.T


def factor(k, l, r):
    a = l @ k @ r
    g = np.sum(a*a)
    u, s, vt = np.linalg.svd(a/np.sqrt(g))
    polar = u@vt
    sqrt_s = (vt.T*np.sqrt(s))@vt
    near(polar@sqrt_s@sqrt_s, a/np.sqrt(g))
    return g, polar, sqrt_s


def glue(a, b, inv, mass):
    rr = mass/(a[0]*b[0])
    m = a[2]@inv@b[1]@b[2]/np.sqrt(rr)
    near(np.linalg.norm(a[2]@m@b[2]), 1)
    assert np.linalg.norm(m, ord=2) >= 1-1e-9
    return m


def wilson():
    """Z2 pure Wilson, three directions t,x,y of lengths 4,2,2. Counting measure."""
    signs = np.array(list(product((-1.,1.), repeat=2)))
    wall = np.array(list(product((-1.,1.), repeat=4))).reshape(-1,2,2)
    ids = range(16)
    rng = np.random.default_rng(0xdefea)
    count = 0
    for beta in (.11, .27, .61):
        # Axes are c,t,d,a,b. The opposite x half has the identical weight.
        mag = np.einsum('i,j->ij',(wall[:,0]*wall[:,1]).sum(axis=1),signs.prod(axis=1))
        electric = np.einsum('ij,aj,bj->iab',wall[:,0]*wall[:,1],signs,signs)
        ty = np.einsum('ixy,jx,kxy->ijk',wall,wall.prod(axis=2),wall)
        kernels = np.exp(beta*(.5*mag[:,None,None,:,None]+.5*mag[None,None,:,None,:]
                     +electric[None,:,None,:,:]+.5*ty[:,:,:,None,None]))
        t = np.einsum('ijlab,ijlcd->iaclbd',kernels,kernels).reshape(256,256)
        near(t,t.T)
        eig = np.linalg.eigvalsh(t)
        assert eig[0] > -1e-9
        kernels /= np.sqrt(eig[-1])
        t /= eig[-1]
        ts = [np.eye(256),t,t@t]
        ts.append(ts[-1]@t)
        traces = [np.trace(x) for x in ts]+[np.sum(ts[2]**2)]
        z = traces[4]
        def block(i,j,r):
            return ts[r][i*16:(i+1)*16, j*16:(j+1)*16]
        roots = [psqrt(np.einsum('abcb->ac',block(i,i,1).reshape(4,4,4,4))) for i in ids]
        near(sum(np.sum(x*x) for x in roots),traces[1])
        phi = [r+1.e-6*np.eye(4) for r in roots]
        ht = list(map(psqrt,phi))
        inv = list(map(np.linalg.inv,phi))
        def patch(i,j,mat,length):
            g = np.sum((ht[i]@mat@ht[j])**2)
            true = np.sum(np.kron(mat,mat)*block(i,j,4-length))/z
            assert 0 < true <= g/z*(1+1.e-7)
            return g,true
        l = [np.zeros((4,4)) for i in ids]
        l2 = [np.zeros((4,4)) for i in ids]
        table = {}
        masses = np.zeros((16,16))
        for i,o,j in product(ids, repeat=3):
            k = kernels[i,o,j]
            a = factor(k,ht[i],ht[j])
            table[i,o,j] = a
            g, value = patch(i,j,k,1)
            near(g,a[0])
            masses[i,j] += value
            s = a[2]@a[2]
            l[j] += g*s
            l2[j] += g*(s@s)
        near(masses.sum(),1.)
        vec = np.array(phi).ravel()
        near(sum(a[0] for a in table.values()), vec@t@vec)
        assert vec@t@vec < traces[1]+1
        assert vec@ts[2]@vec < traces[1]+1
        lhs = np.zeros(2)
        # Independent right sums. Never construct the n-way wall table.
        rr = np.zeros((16,4,4))
        rr2 = np.zeros_like(rr)
        for (i,o,j), (g,v,s) in table.items():
            rr[i] += g*v@s@s@v.T
            rr2[i] += g*v@s@s@s@s@v.T
        for j in ids:
            l[j] = np.linalg.inv(ht[j]) @ l[j] @ np.linalg.inv(ht[j])
            l2[j] = np.linalg.inv(ht[j]) @ l2[j] @ np.linalg.inv(ht[j])
            lhs[0] += np.trace(l[j]@np.linalg.inv(ht[j])@rr[j]@np.linalg.inv(ht[j]))
            lhs[1] += np.trace(l2[j]@np.linalg.inv(ht[j])@rr2[j]@np.linalg.inv(ht[j]))
        near(lhs[0],sum(np.sum(x*x) for x in l))
        near(lhs[1],sum(np.sum(x*x) for x in l2))
        near(lhs[1],vec@ts[2]@vec)
        assert lhs[0] >= lhs[1]-1e-11
        for row in rng.integers(0,16,(512,8)):
            obs = [(row[2*i],row[2*i+1],row[(2*i+2)%8]) for i in range(4)]
            mats = [kernels[x] for x in obs]
            base = [table[x] for x in obs]
            p = np.trace(np.linalg.multi_dot(mats))**2/z
            u = np.log(p)
            price = 0.
            savings = 0.
            ms = []
            norms = 0.
            for i in range(4):
                j = (i+1)%4
                c, _, d = obs[i]
                end = obs[j][2]
                g, true = patch(c,end,mats[i]@mats[j],2)
                g1, true1 = patch(c,d,mats[i],1)
                m = glue(base[i],base[j],inv[d],g)
                ms.append(m)
                u -= np.log(true/true1)
                price += np.log(g/g1)
                savings += np.log(g/true)-np.log(g1/true1)
                norms += .5*np.log(np.sum((m.T@m)**2))
            raw = np.log(np.trace(np.linalg.multi_dot(ms))**2)
            near(np.log(z*p),raw+price)
            near(u,raw-np.log(z)+savings)
            assert raw <= norms+1e-7
            count += 1
    print("WND8-22 Z2 4x2x2 entire single-record tables", 3*16**3,
          "cyclic records",count)


def mixed():
    rng = np.random.default_rng(321701)
    count = 0
    for d in (2,3,5):
        for n in (4,5,7,8):
            for v in range(24):
                b = rng.random((d,d))
                a = rng.random((d,d))
                c = rng.random((d,d))
                i = a.T@a+np.eye(d)*.4
                k = c.T@c+np.eye(d)*.4
                ht = [psqrt(i),psqrt(k)]
                choices = [rng.random((d,d))+.1 for _ in range(5)]
                if v%2:
                    choices[0][-1,:] = choices[0][0,:]
                sub = [factor(x,ht[0],ht[1]) for x in choices]
                right = [factor(x.T,ht[1],ht[0]) for x in choices]
                u1 = u2 = 0.
                for j,l in product(range(5), repeat=2):
                    g = np.linalg.norm(ht[0]@choices[j]@choices[l].T@ht[0])**2
                    m = glue(sub[j],right[l],np.linalg.inv(k),g)
                    u1 += g * np.sum(m*m)
                    u2 += g
                    t = np.sum(np.linalg.svd(m,compute_uv=False)**n)**(2/n)
                    assert t <= np.sum(m*m)*(1+1.e-10)
                    count += 1
                for power, value in ((2,u1),(4,u2)):
                    r = sum(g*np.linalg.matrix_power(s,power) for g,w,s in sub)
                    h = np.linalg.inv(ht[1])@r@np.linalg.inv(ht[1])
                    near(np.sum(h*h),value)
    print("WND19-20 rectangular sums including singular blocks", count)


def permute():
    from itertools import permutations
    n = 6
    cases = 0
    for d in range(2,9):
        a = F(9,10)
        moments = [0,0]
        g = 1+a**4
        gg = 1+a**6
        p = 0
        for perm in permutations(range(d)):
            f = sum(i==v for i,v in enumerate(perm))
            moments[0] += f
            moments[1] += f*f
            p += (1+a**n*(f-1))**2/(1+a**(2*n))
            cases += 1
        assert moments == [math.factorial(d),2*math.factorial(d)]
        assert p == math.factorial(d)
        if d < 6:
            p = np.full((d,d),1./d)
            eye = np.eye(d)
            b = float(a)
            phi = p+b*(eye-p)/np.sqrt(d-1)
            h = psqrt(phi)
            for p1,p2 in product(permutations(range(d)),repeat=2):
                k1 = p+b*(eye[list(p1)]-p)
                k2 = p+b*(eye[list(p2)]-p)
                m = glue(factor(k1,h,h),factor(k2,h,h),np.linalg.inv(phi),float(gg))
                near(m, np.sqrt(float(g/gg))*k2)
    print("WND23-24 exact permutation cases", cases, "max floating residual", format(worst,'.3g'))


def retained():
    # Time reflection is implemented by adjoining the transpose of every letter.
    # There is one common seam state, and the transfer is the square of a symmetric one.
    rng = np.random.default_rng(812741)
    count = 0
    for d in (2,3,4):
        for batch in range(10):
            x = rng.random((2,d,d)) + .05
            x = np.concatenate([x,x.transpose(0,2,1)],axis=0)/2
            y = sum(np.kron(i,i) for i in x)
            eig = np.linalg.eigvalsh(y)
            x /= np.sqrt(eig[-1])
            kw = [a@b for a in x for b in x]
            transfer = sum(np.kron(i,i) for i in kw)
            near(transfer,transfer.T)
            l,u = np.linalg.eigh(transfer)
            assert l[0] >= -1.e-10
            rh = psqrt(np.einsum("abcb->ac",transfer.reshape((d,)*4)))+.0002*np.eye(d)
            phi = psqrt(rh)
            h = np.linalg.inv(phi)
            inv = np.linalg.inv(rh)
            blocks = [a@b for a in kw for b in kw]
            base = [factor(k,phi,phi) for k in blocks]
            half = (u*np.sqrt(l.clip(min=0)))@u.T
            for power in (1,4,17):
                keep = [np.linalg.matrix_power(np.eye(d)-np.linalg.matrix_power(w,4),power)
                        for g,v,w in base]
                charge = 0.
                repl = []
                for i,(g,v,w) in enumerate(base):
                    s = w@w
                    z = keep[i]
                    assert .0-1e-10 <= np.trace(np.eye(d)-z) <= power+1e-10
                    charge += g*np.sum((s@z)**2)
                    repl.append(np.sqrt(g)*h@v@s@z@h)
                projected = sum(np.kron(k,k) for k in repl)
                mid = half@projected@half
                assert np.linalg.norm(mid) <= charge+1e-10
                for m in (2,3,4):
                    raw = np.trace(np.linalg.matrix_power(projected@transfer@transfer,m))
                    near(raw,np.trace(np.linalg.matrix_power(mid@transfer,m)))
                    assert -1.e-10 <= raw <= charge**m+1.e-10
                    for threshold in (.2,.02,.002):
                        pr = (u*(l>=threshold))@u.T
                        value = np.trace(np.linalg.matrix_power(pr@mid@pr@transfer,m))
                        assert abs(raw-value) <= m*threshold*charge**m + 1.e-10
                    for row in rng.integers(0,len(blocks),size=(10,2*m)):
                        matrices = []
                        filtered = []
                        physical = []
                        price = 1.
                        op = 1.
                        for i,r in enumerate(row):
                            b = row[(i+1)%(2*m)]
                            gg = np.sum((phi@blocks[r]@blocks[b]@phi)**2)
                            c = glue(base[r],base[b],inv,gg)
                            op *= np.linalg.norm(c,ord=2)
                            price *= gg/base[r][0]
                            matrices.append(c)
                            filtered.append(keep[r]@c if not i%2 else c)
                            physical.append(repl[r] if not i%2 else blocks[r])
                        tr = np.trace(np.linalg.multi_dot(matrices))
                        tr0 = np.trace(np.linalg.multi_dot(filtered))
                        near(tr0,np.trace(np.linalg.multi_dot(physical))/np.sqrt(price))
                        assert abs(tr-tr0) <= m*power*op+1.e-10
                        count += 1
    print("WND25-30 filtered closed records", count, "partial thermal traces",count*3//10)


if __name__ == "__main__":
    closed()
    wilson()
    mixed()
    retained()
    permute()
    if "--lean" in sys.argv:
        lean()
        print("WND Lean OK")
