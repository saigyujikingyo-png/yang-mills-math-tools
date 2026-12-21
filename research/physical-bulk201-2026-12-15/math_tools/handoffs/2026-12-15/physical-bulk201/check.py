"""Independent deterministic finite checks for BU. No Wilson sampling."""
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
    results = re.findall(r"'Bulk201\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Bulk201\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 53
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)










def close(x, y, tol=2e-10):
    assert np.allclose(x, y, rtol=tol, atol=tol), (x, y)


def laplace_weights():
    """BU10--15. Boundary ranges, cutoffs and the IMS defect."""
    comparisons = 0
    inv = 1 / math.log(4)
    assert inv < 1
    for n in range(5, 39):
        rng = np.random.default_rng(982010+n)
        i, j = np.triu_indices(n, 1)
        weight = rng.uniform(-1, 1, len(i))
        a, b, u = rng.random((3,n))
        q = np.eye(n) * n
        q[i,j] = weight
        q[j,i] = weight
        assert np.linalg.eigvalsh(q).min() > 0
        # scaled heat matrix a Q a, derivative of ||b u||^2 along -Q a^2 u.
        assert len(i) == n*(n-1)//2
        raw = (b*b*u) @ q @ (a*a*u)
        m = (a*b*u) @ q @ (a*b*u)
        rhs = (a[i]*b[j]-a[j]*b[i])**2 * u[i]*u[j] * weight
        close(raw-m, rhs.sum())
        chi, speed = b, a
        for ll in (0, .12, .5, 1.):
            s = speed*(1-(1-ll)*chi)
            z = speed*chi
            close(s[i]*z[j]-s[j]*z[i], speed[i]*speed[j]*(chi[j]-chi[i]))
            assert (speed**2 <= 2*(s**2 + z**2) + 1e-14).all()
            comparisons += len(i)
    for n in range(1, 10):
        for mul in (4, 5, 8):
            width = mul*n
            x = np.arange(width+3)
            h = width/(4*n)
            chi = np.clip(2*x/width-1, 0, 1)
            last = np.ones(len(x))
            for k in range(1, n+1):
                now = np.clip(x/h-2*k+2, 0, 1)
                # At exact endpoints, ignore a possible 1 ulp in the ramp.
                switch = abs(np.diff(now)) > 1e-10
                assert np.all(last[:-1][switch] >= 1-1e-10)
                assert np.all(last[1:][switch] >= 1-1e-10)
                last = now
            switch = abs(np.diff(chi))>1e-10
            assert np.all(last[:-1][switch] >= 1-1e-10)
            assert np.all(last[1:][switch] >= 1-1e-10)
            comparisons += 1
    for j in range(1, 3001):
        for z in (4096*j, 4096*(j+1)-0.1):
            log_e2 = math.log(144/z)+144/z+j*math.log(288*j*j/z)-math.lgamma(j+1)
            assert log_e2 / 2 <= math.log(4)-z/16384
            comparisons += 1
    return comparisons


def compression(rng):
    """BU18--25. Transfer and subtrees evaluated without a mixing fit."""
    nt = 0
    for n in range(2,9):
        for j in range(3, 10):
            root = rng.random(n)
            root /= np.linalg.norm(root)
            proj = np.outer(root, root)
            u = rng.uniform(.001,.999)
            step = (1-u)*proj + u*np.eye(n)
            gap = rng.integers(1,6)
            frozen = np.linalg.matrix_power(step,gap)
            nrows = rng.integers(1,6,size=j)
            for x in (-.5,-.06,.06,.5):
                mat = np.eye(n)
                for k, w in enumerate(nrows):
                    g = np.linalg.matrix_power(step,w)
                    a = rng.uniform(-1,1,g.shape)
                    m = root @ (a*g) @ root
                    insert = g*np.exp(x*(a-m))
                    assert root @ insert @ root <= math.exp(x*x/2)+1e-12
                    assert np.linalg.norm(insert,2) <= math.exp(2*abs(x))+1e-12
                    if k:
                        mat = mat @ frozen
                    mat = mat @ insert
                ceiling = math.exp(j*x*x/2)*(1+math.exp(4*abs(x))*u**gap)**(j-1)
                assert root @ mat @ root <= ceiling+1e-10
                nt += 1
    trees = 0
    for logn in range(1,13):
        for rate in (1, 2, 6, 10):
            n = 2**logn
            val = 0.
            cost = length = 0.
            for layer in range(1,logn+1):
                j = 2**layer
                val = np.logaddexp(2*val,-rate*j)
                cost += n/j * math.log1p(math.exp(-rate*j))
                length += n/j * math.sqrt(j)
            assert val <= cost+1e-10 <= n*math.exp(-2*rate)+1e-8
            assert length <= n/(math.sqrt(2)-1)
            trees += 1
    return nt, trees


def repetitions(rng):
    nt = 0
    for r in range(1,7):
        for _ in range(11):
            p = rng.random((r, 3,4))
            p /= p.sum((1,2),keepdims=True)
            q = p.sum(2,keepdims=True)*p.sum(1,keepdims=True)
            two = np.einsum('iab,icd->abcd', p,p)/r
            three = np.einsum('iab,icd,ief->abcdef',p,p,p)/r
            mix = three.sum((3,4))
            close(mix, np.einsum('iab,icd->abcd',p,q)/r)
            gram = two-mix-mix.transpose(2,3,0,1)+np.einsum('iab,icd->abcd',q,q)/r
            close(gram,np.einsum('iab,icd->abcd',p-q,p-q)/r)
            assert np.linalg.eigvalsh(gram.reshape(12,12)).min()>=-1e-14
            nt += 1
    p = np.stack([np.eye(2),np.fliplr(np.eye(2))])/2
    close(p.mean(0), np.full((2,2),.25))
    assert not np.allclose(p,np.full_like(p,.25))
    return nt


def compare(rng):
    """BU33. Pointwise endpoints, and path insertion on a circle."""
    nt = 0
    for n in range(2,12):
        for length in (3,5,7,11,19):
            for w in range(1,length):
                a = rng.random((n,n))
                a = a @ a.T + np.eye(n)
                a /= np.linalg.eigvalsh(a).max()
                b = np.linalg.matrix_power(a, w)
                c = np.linalg.matrix_power(a,length-w)
                z = np.sum(b*c)
                p = b*c/z
                q = b*b/np.sum(b*b)
                cap = np.sum(c*c)*np.sum(b*b)/z**2
                close(np.sum(p*p/q),cap)
                # Independent marks conditionally on endpoints.
                h = rng.random((n,n))
                v = rng.normal(size=(n,n))
                trial = (p*h*v).sum()
                assert trial**2 <= cap*(q*h*v*v).sum()+1e-11
                assert abs(z-np.trace(np.linalg.matrix_power(a,length)))<1e-11
                nt += 1
    return nt

def chain(rng):
    """G - X - S - Y - B. General coupled outside weights on the four strips."""
    nt = 0
    for _ in range(30):
        # Components j=1..4 of the middle three endpoints are binary.
        a = rng.uniform(.1,1,(4,2,2))
        b = rng.uniform(.1,1,(4,2,2))
        k = a @ b
        l = rng.uniform(.05,1,(3,16))
        r = rng.uniform(.05,1,(16,2))
        m, n = (np.array([[1.]]),)*2
        joint_pred = np.array([1.])
        for j in range(4):
            m = np.kron(m,a[j])
            n = np.kron(n,b[j])
            h = rng.uniform(.02,1,2)
            joint_pred = np.kron(joint_pred,h/h.sum())
        p = np.einsum('gx,xs,sy,yb->gxsyb',l,m,n,r)
        p /= p.sum()
        gxb = p.sum((2,3))
        xyb = p.sum((0,2))
        xs = p.sum((0,3,4))
        sy = p.sum((0,1,4))
        ps = xs.sum(0)
        xy = xyb.sum(2)
        gb = gxb.sum(1)
        ix = xy.sum(1)
        iy = xy.sum(0)
        ib = gb.sum(0)
        xb = gxb.sum(0)
        ix_y = xy / np.outer(ix,iy)
        ig_b = gb / np.outer(gb.sum(1),ib)
        ix_yb = xyb*ib/(xb[:,None,:]*xyb.sum(0))
        ix_bg = gxb*gxb.sum((1,2))[:,None,None]/(gxb.sum(2)[:,:,None]*gb[:,None,:])
        close(ix_y[None,:,:,None]/ig_b[:,None,None,:], ix_yb[None,:,:,:]*ix_bg[:,:,None,:])
        xsy = p.sum((0,4))
        ks = xsy/xy[:,None,:]
        # Equation BU53 in multiplicative form.
        is_xy = ks/ps[:,None]
        si_xy = xsy*iy/(sy[None,:,:]*xy[:,None,:])
        si_yx = xsy*ix[:,None,None]/(xs[:,:,None]*xy[:,None,:])
        close(is_xy,ix_y[:,None,:]*si_xy*si_yx)
        close(ks/joint_pred[:,None],is_xy*(ps/joint_pred)[:,None])
        bits = list(product(range(2),repeat=4))
        ktab = np.ones((16,16,16))
        for j in range(4):
            d = np.array([row[j] for row in bits])
            q = a[j,:,:,None]*b[j,None,:,:]/k[j,:,None,:]
            ktab *= q[np.ix_(d,d,d)]
        close(ks,ktab)
        nt += ks.size
    return nt


def involutions(rng):
    """Two-torsion endpoint flip and tilt. Markov test independent of dimension."""
    nclose = 0
    for i in range(2,7):
        for _ in range(21):
            ll = 1+2*int(rng.integers(1,5))
            A = rng.uniform(.2,1,(i,i))
            B = rng.random((i,i))
            D = np.block([[A,B],[B,A]])
            M = D @ D.T
            M /= np.linalg.eigvalsh(M).max()
            perm = np.roll(np.arange(2*i),i)
            H = M+M[perm]
            Z = M @ M
            Hfull = Z+Z[perm]
            close(H @ H, 2*Hfull)
            bridge = M[:,:,None]*M[None,:,:]/Z[:,None,:]
            neutral = H[:,:,None]*H[None,:,:]/(2*Hfull[:,None,:])
            close(neutral.sum(1),1.)
            assert (bridge/neutral<=2*Hfull[:,None,:]/Z[:,None,:]+1e-10).all()
            extra = np.linalg.matrix_power(M,ll)
            p = (M[:,:,None]*M[None,:,:])*extra[:,None,:]
            p /= p.sum()
            assert np.sum(p*Hfull[:,None,:]/Z[:,None,:])<=2+1e-11
            q = p.sum((0,2))
            ratio = neutral/q[:,None]
            close((p.sum(1)[:,None,:]*q[:,None]*ratio).sum(),1)
            a,s,c,a2,s2,c2 = rng.integers(0,2*i,size=6)
            top = ratio[a,s,c]*ratio[a2,s2,c2]
            bot = ratio[a,s2,c]*ratio[a2,s,c2]
            direct = H[a,s]*H[a2,s2]*H[s,c]*H[s2,c2]
            cross = H[a,s2]*H[a2,s]*H[s2,c]*H[s,c2]
            close(top/bot, direct/cross)
            # HS inserted segment, trace contribution and all twist masks.
            xm = np.linalg.matrix_power(M,3)
            nt = np.linalg.matrix_power(M,ll+12).trace()
            trd = (H @ M @ M)
            for mask in product((0,1),repeat=4):
                val = extra
                for k in mask:
                    val = val @ (xm[perm] if k else xm)
                assert 0 <= val.trace() <= nt+1e-10
            assert (extra @ np.linalg.matrix_power(trd,4)).trace() <= 16*nt+1e-9
            nclose += 16
    return nclose


def slit(rng):
    nt = 0
    for i in range(2,7):
        for _ in range(11):
            # Real exterior, arbitrary joint non-product weight on Z and J.
            M = rng.uniform(.1,2,(i,i,i))
            Y = rng.uniform(.1,2,(i,i,i))
            y = rng.uniform(.1,2,(i,i))
            weight = (M @ Y)*y[:,:,None]
            p = weight/weight.sum()
            k = p/p.sum(2)[:,:,None]
            first = p.sum(1)
            margin = first/first.sum(1)[:,None]
            total = float((p*np.log(k/margin[:,None,:])).sum())
            assert total>=-1e-13
            for z in range(i):
                w = p[z]/p[z].sum()
                m = np.outer(w.sum(1),w.sum(0))
                b = np.sqrt(w)
                lams = np.linalg.eigvalsh(b @ b.T)[::-1]
                for j in range(1,i+1):
                    for d in (1.,1.5,2.,4.,6.):
                        err = w[w<m*math.exp(d)].sum()
                        assert np.sqrt(lams[:j].sum())<=np.sqrt(err)+np.sqrt(j)*math.exp(-d/2)+1e-11
                wt = w[:,None,:,None]*w[None,:,None,:]
                inv = wt.transpose(0,1,3,2)
                D = np.log(wt/inv)
                root = np.sum(wt/np.cosh(D/2))
                close(lams@lams,root)
                close(root,np.sqrt(wt*inv).sum())
                close(D, np.log((k[z,:,None,:,None]*k[z,None,:,None,:])/
                                (k[z,:,None,None,:]*k[z,None,:,:,None])))
                nt += 1
    return nt

def qmul(x, y):
    b = x[...,0]*y[...,0] - (x[...,1:]*y[...,1:]).sum(-1)
    a = x[...,0,None]*y[...,1:] + y[...,0,None]*x[...,1:] + np.cross(x[...,1:], y[...,1:])
    return np.concatenate([b[...,None],a],axis=-1)


def qadj(x):
    return x*np.array([1,-1,-1,-1])


def quad(x):
    return x/np.linalg.norm(x,axis=-1,keepdims=True)


def frames(rng):
    """Open t, periodic x,y,z. Plain configuration identity in SU(2), no chain."""
    count = 0
    for n in (2,3,4,6):
        for ell in (2,3,5):
            a = quad(rng.normal(size=(n+1,ell,3,2,3,4)))
            q = quad(rng.normal(size=(n,ell,3,2,4)))
            b = np.empty_like(a)
            g = np.empty_like(q[0])
            g[...] = [1,0,0,0]
            for j in range(n+1):
                for i in range(3):
                    b[j,...,i,:] = qmul(qmul(g,a[j,...,i,:]),qadj(np.roll(g,-1,i)))
                if j < n:
                    g = qmul(g,q[j])
            for i in range(3):
                def elec(ii):
                    e = qmul(qmul(q,a[1:,...,ii,:]),qadj(np.roll(q,-1,ii+1)))
                    return qmul(e,qadj(a[:-1,...,ii,:]))[...,0]
                e = elec(i)
                close(e,(b[1:,...,i,:]*b[:-1,...,i,:]).sum(-1))
                count += e.size
                for j in range(i+1,3):
                    def mag(u):
                        left = qmul(u[...,i,:],np.roll(u[...,j,:],-1,i+1))
                        right = qmul(u[...,j,:],np.roll(u[...,i,:],-1,j+1))
                        return (left*right).sum(-1)
                    m = mag(a)
                    close(m,mag(b))
                    count += m.size
    return count


def rates():
    # A fixed hidden label in 3 positions, random replacement, two innovations.
    cnt = 0
    for d in (4,8,16,32,64):
        co = np.eye(d)
        e = 1/d**3
        w = e/d+(1-e)*co
        # S true, A,C are both noisy copies. Denominators W, W+A, W+A+C.
        s = np.arange(d)
        p = w[:,:,None]*w.T[None,:,:]/d
        den = p.sum(1,keepdims=True)
        odd = p/den
        I = (p*np.log(odd*d)).sum()
        Icond = (p*np.log(odd/w[:,:,None])).sum()
        assert I>math.log(d)-.1 and 0<Icond<.15
        assert abs(p[s,s,s].sum()-(1-e+e/d)**2)<1.e-12
        cnt += 1
    return cnt


def exact_test():
    n = 0
    for d in range(2,12):
        for j in range(1,29):
            # A strictly positive 2-state kernel with stationary law (d,1)/(d+1).
            c = F(j,30)
            p = F(d,d+1)
            ps = [p,1-p]
            e = 1-c
            K = [[c*int(i==l)+e*ps[l] for l in range(2)] for i in range(2)]
            u = [[ps[i]*K[i][l] for l in range(2)] for i in range(2)]
            assert sum(sum(row) for row in u)==1
            assert u[0][1]==u[1][0]
            assert u[1][1]*u[0][0]-u[1][0]*u[0][1] == c*p*(1-p)
            for mask in range(1,16):
                t = [[F(int(mask>>(2*i+l)&1)) for l in range(2)] for i in range(2)]
                marg = [sum(ps[l]*t[i][l] for l in range(2)) for i in range(2)]
                both = sum(u[i][k]*u[l][m]*t[i][l]*t[k][m]
                           for i,k,l,m in product(range(2),repeat=4))
                assert both>=sum(ps[i]*marg[i] for i in range(2))**2
                n += 1
    return n


def structure():
    here = Path(__file__).parent.resolve()
    raw = (here/'README.md').read_text()
    tags = [int(s) for s in re.findall(r'\\tag\{BU(\d+)\}',raw)]
    assert tags == list(range(1,1+len(tags))) and len(tags) >= 64
    assert raw.count(r'\[')==raw.count(r'\]')
    loc = [s for s in re.findall(r'\]\(([^)]+\.md)\)',raw) if '://' not in s]
    for s in loc:
        assert (here/s).is_file(), s
    return len(tags), len(set(loc))


def check():
    rng = np.random.default_rng(22012026)
    assert laplace_weights()==42543
    assert compression(rng)==(196,48)
    assert repetitions(rng)==66
    assert compare(rng)==400
    assert chain(rng)==122880
    assert involutions(rng)==1680
    assert slit(rng)==220
    print("IMS 42543, conditional exponential moments 196, tree costs 48, repeated windows 66")
    print("trace 400, four-strip point identities 122880, twist masks 1680, common-wall laws 220")
    print("SU(2) configuration plaquettes",frames(rng),"innovations",rates(),
          "exact reflection masks",exact_test(),"BU & linked texts",structure())


if __name__ == '__main__':
    assert sys.flags.optimize==0
    assert not sys.argv[1:] or sys.argv[1:]==['--lean']
    if '--lean' in sys.argv:
        lean()
    check()
