"""Finite and deterministic one-arm tests. No original-field simulation."""
from fractions import Fraction as Q
from itertools import permutations, product
from pathlib import Path
import math
import os
import re
import subprocess
import sys

for key in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[key] = '1'

import numpy as np

HERE = Path(__file__).resolve().parent


def lean():
    core = HERE.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError('Read-only Mathlib cache required for --lean')
    src = HERE / 'Audit.lean'
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    ret = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                          '-DwarningAsError=true', str(src)],
                         env=env, text=True, stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT)
    print(ret.stdout, end='')
    ret.check_returncode()
    names = re.findall(r"^theorem (\w+)", src.read_text(), re.MULTILINE)
    entries = re.findall(r"'Corner206\.(\w+)' depends on axioms: \[([^\]]+)\]", ret.stdout)
    entries.extend((n, '') for n in re.findall(
        r"'Corner206\.(\w+)' does not depend on any axioms", ret.stdout))
    assert len(set(names)) == len(entries) == 40
    assert sorted(names) == sorted(n for n, _ in entries)
    assert all(not ax or set(ax.split(', ')) <=
               {'propext', 'Classical.choice', 'Quot.sound'} for n, ax in entries)
    print('EX Lean declarations', len(entries))


def close(a, b, tol=4e-11):
    np.testing.assert_allclose(a, b, rtol=tol, atol=tol)


def exact_checks():
    # Two independent labels x and g. The complementary strip is unrelated
    # to the selected arm. Use rational unit vectors so no square roots round.
    tested = 0
    for k, l, u, v in product(range(1, 6), repeat=4):
        def unit(i):
            return [Q(2*(i+1), (i+1)**2+1), Q((i+1)**2-1, (i+1)**2+1)]
        a, b = unit(u), unit(v)
        assert sum(z*z for z in a) == sum(z*z for z in b) == 1
        d = [[Q(1+(k+3*x+j*l+2*j*x) % 11, 29)
              for j in range(3)] for x in range(2)]
        f = [[Q(1+(l+5*g+j*k+j*g) % 13, 31)
              for j in range(3)] for g in range(2)]
        m = [[sum(h*j for h,j in zip(row,col)) for col in f] for row in d]
        c = [[Q(1+((x+1)*v+(g+1)*u)%7, 13) for g in range(2)] for x in range(2)]
        z = sum(m[x][g]*c[x][g] for x,g in product(range(2), repeat=2))
        p = [[[d[x][j]*f[g][j]*c[x][g]/z for j in range(3)] for g in range(2)]
             for x in range(2)]
        assert sum(sum(sum(y) for y in t) for t in p) == 1
        pxj = [[sum(p[x][g][j] for g in range(2)) for j in range(3)] for x in range(2)]
        px = [sum(row) for row in pxj]
        for neutral in (False, True):
            h = [[d[x][j]+(d[x][2-j] if neutral else 0)
                  for j in range(3)] for x in range(2)]
            H = [[sum(r*t for r,t in zip(row,col)) for col in f] for row in h]
            A = [sum(a[x]*h[x][j] for x in range(2)) for j in range(3)]
            score = [[a[x]*h[x][j]/A[j] for j in range(3)] for x in range(2)]
            eta = [Q(1, 9), Q(1, 3), Q(5, 9)]
            for j in range(3):
                assert score[0][j]+score[1][j] == 1
            for x,g in product(range(2), repeat=2):
                Y = sum(a[t]**2 * H[t][g]/(a[t]*b[g]) for t in range(2))
                actual = sum(p[x][g][j]*(a[x]*A[j]/h[x][j]) for j in range(3))/sum(p[x][g])
                claimed = a[x]*b[g]/m[x][g] * Y
                assert actual <= claimed
                assert neutral or actual == claimed
            for x,j in product(range(2), range(3)):
                assert (score[x][j]/px[x])*(pxj[x][j]/(score[x][j]*eta[j])) == (
                    pxj[x][j]/px[x])/eta[j]
            for i,j in product(range(3), repeat=2):
                assert score[0][i]*score[1][j]/(score[0][j]*score[1][i]) == (
                    h[0][i]*h[1][j]/(h[0][j]*h[1][i]))
            tested += 1
    # A deterministic threshold count, with an arbitrarily bad single entry.
    count = 0
    for n, h, gap, i in product(range(1, 16), range(1, 6), range(1, 5), range(5)):
        z = [Q((j+i) % 7)-Q(i, n) for j in range(n)]
        z[-1] -= i*i
        missed = sum(max(h+gap-t, 0) for t in z)
        assert missed >= n*(h+gap)-sum(z)
        assert sum(z) >= n*h or missed >= n*gap
        count += 1
    print('EX rational one-arm tables', tested, 'finite chain budgets', count)


def bits(n):
    return np.asarray(list(product((0, 1), repeat=n)), dtype=np.int64)


def pack(y):
    return y @ (1 << np.arange(y.shape[-1]-1, -1, -1))


def spin_transfer(n, hor, vert):
    states = bits(n)
    half = np.sqrt(np.prod(hor[states, np.roll(states, -1, axis=1)], axis=1))
    step = np.prod(vert[states[:, None, :], states[None, :, :]], axis=2)
    T = half[:, None]*step*half[None, :]
    assert np.linalg.eigvalsh(T)[0] > -2e-11
    return T


def spin_strip(width, height, hor, vert):
    # A direct enumeration at fixed bottom, top and two sidewalls.
    n = width+1
    B = bits(n)
    ids = np.arange(len(B))
    rim = np.sqrt(hor[B[:, :-1], B[:, 1:]].prod(axis=1))
    out = np.empty((len(B), len(B), 4**(height-1)))
    for j, walls in enumerate(bits(2*(height-1))):
        arm = np.eye(len(B))
        for t in range(height):
            if t+1 == height:
                end = ids
            else:
                end = np.flatnonzero((B[:, 0] == walls[2*t]) &
                                     (B[:, -1] == walls[2*t+1]))
            weights = vert[B[:,None], B[None,end]]
            links = np.sqrt(weights[:,:,0]*weights[:,:,-1])*np.prod(weights[:,:,1:-1], axis=2)
            if t+1 < height:
                links *= (rim[end]**2)[None]
            T = np.zeros((len(B),len(B)))
            T[:,end] = links
            arm = arm@T
        out[:,:,j] = rim[:,None]*arm*rim[None]
    return out


def spin_test(d, total):
    n = 6
    hor = np.array([[1.40,.39],[.39,1.20]])
    ver = np.array([[1.31,.29],[.29,1.18]])
    T = spin_transfer(n, hor, ver)
    z = np.trace(np.linalg.matrix_power(T, total))
    close(z, np.trace(np.linalg.matrix_power(spin_transfer(total, ver, hor), n)))
    tau = np.linalg.eigvalsh(T)[-1]
    S = T/tau
    K = z/tau**total
    M = np.linalg.matrix_power(S,d)
    rest = np.linalg.matrix_power(S,total-d)
    P = M*rest/K
    close(P.sum(), 1)
    pi = P.sum(0)
    close(P.sum(1), pi)
    # Here X is site 2, G is site 5, and the rims at 0,4 both belong to C.
    allstates = bits(n)
    I = pack(allstates[:,:5])
    O = pack(allstates[:,[4,5,0]])
    X = allstates[:,2]
    G = allstates[:,5]
    C = pack(allstates[:,[0,1,3,4]])
    D = spin_strip(4,d,hor,ver)/tau**d
    outer = spin_strip(2,d,hor,ver)
    flip = pack(bits(2*(d-1)).reshape(-1,d-1,2)[:,:,::-1].reshape(-1,2*(d-1)))
    local = D[I[:,None],I[None,:]]
    side = outer[O[:,None],O[None,:]][:,:,flip]
    close(np.sum(local*side,axis=2),M)
    pjoint = local*side*rest[:,:,None]/K
    close(pjoint.sum(2),P)
    # The leaf variables are B on I, C, X and J. Sum out B on O and G.
    p = np.zeros((32,16,2,len(flip)))
    np.add.at(p,(I[:,None], C[None,:], X[None,:]),pjoint)
    close(p.sum(),1)
    pcx = np.zeros((16,2))
    pcg = np.zeros_like(pcx)
    np.add.at(pcx,(C,X),pi)
    np.add.at(pcg,(C,G),pi)
    pc = pcx.sum(1)
    close(pcg.sum(1),pc)
    a = np.sqrt(pcx/pc[:,None])
    b = np.sqrt(pcg/pc[:,None])
    lookup = np.zeros((16,2),dtype=int)
    lookup[C,X] = I
    h = D[:,lookup]
    Z = (h*a[None,:,:,None]).sum(2)
    score = h*a[None,:,:,None]/Z[:,:,None,:]
    close(score.sum(2), np.ones_like(Z))
    denom = np.sqrt(pi[:,None]*pc[C][None,:])*a[C,X][None,:]*b[C,G][None,:]
    Y = M/denom
    close(np.sum(P/Y), np.sum(rest*denom)/K)
    assert np.sum(P/Y) <= 1/K+1e-12
    Ybar = np.zeros((64,16,2))
    for j in range(64):
        np.add.at(Ybar[j], (C,G), Y[j]*a[C,X]**2)
    assert np.sum(Ybar*pi[:,None,None]*pcg[None,:,:]) <= 1+1e-12
    # Average the inverse score on the true conditional arm, before
    # forgetting any wall or summing the real complementary-time transfer.
    cond = pjoint/P[:,:,None]
    inverse = a[C,X][None,:,None]*Z[I[:,None],C[None,:]]/local
    close(np.sum(cond*inverse, axis=2),Ybar[:,C,G]/Y)
    zprob = p.sum((2,3),keepdims=True)
    p_x = p.sum(3,keepdims=True)/zprob
    p_j = p.sum(2,keepdims=True)/zprob
    gain = p/(zprob*p_x*p_j)
    close((score/p_x)*(p/(zprob*score*p_j)),gain)
    close((p/gain).sum(),1)
    close(np.sum(zprob*p_x*p_j*score/p_x,axis=(2,3)), zprob[:,:,0,0])
    if d == 3:
        # In time order B -> V, report the side values at layer one as
        # R. Keep only the last layer, adjacent to V, as the unknown wall.
        new_shape = (32,16,2,4,4)
        partial = p.reshape(new_shape).transpose(0,1,3,2,4)
        predictor = score.reshape(new_shape).transpose(0,1,3,2,4)
        mass = partial.sum((3,4),keepdims=True)
        xmid = partial.sum(4,keepdims=True)/mass
        jmid = partial.sum(3,keepdims=True)/mass
        close(predictor.sum(3),1.)
        close(partial/(mass*xmid*jmid),
              predictor/xmid * (partial/(mass*predictor*jmid)))
        # Moving R to the conditions changes the true conditional kernel.
        assert np.max(np.abs(xmid-p_x[:,:,None])) > 1e-6
    for x in (0,1):
        eq = (score[:,:,x,:,None]*score[:,:,1-x,None,:]/
              (score[:,:,1-x,:,None]*score[:,:,x,None,:]))
        raw = h[:,:,x,:,None]*h[:,:,1-x,None,:]/(h[:,:,1-x,:,None]*h[:,:,x,None,:])
        close(eq,raw)
    # Separately verify the two-copy cross tests and purity on the true posterior.
    joint = p/zprob
    root = np.sqrt(joint)
    gram = root@root.transpose(0,1,3,2)
    pure = np.sum(gram**2,axis=(2,3))
    repl = np.zeros_like(pure)
    for x,t in product((0,1), repeat=2):
        one = joint[:,:,x,:,None]*joint[:,:,t,None,:]
        two = joint[:,:,t,:,None]*joint[:,:,x,None,:]
        repl += np.sum(np.sqrt(one*two),axis=(2,3))
    close(pure,repl)
    assert np.any(np.abs(pure-1) > 1e-10)
    # Replacing true wall sharing by leaving the outside wall order intact fails.
    if d > 1:
        wrong = (local*outer[O[:,None],O[None,:]]).sum(2)
        assert np.max(np.abs(wrong-M)) > 1e-5
    print(f'EX finite spin d={d}, total={total}, checked t-arm entries {M.size}, '
          f'local joint entries {p.size}, common two-copy conditions {pure.size}, K={K:.7f}')
    if d == 2 and total == 5:
        adaptive(allstates,pi,M,rest,P,K,local,cond)


def adaptive(states, pi, M, rest, P, K, local, cond):
    # Choose any of the three interior gaps using the endpoint pair.
    # Each table has one common full-slice distribution and a different
    # leaf distribution for each of the three gaps.
    n = len(states)
    e = pack(states[:,[0,4]])
    G = states[:,5]
    tables = []
    for gap in (1,2,3):
        X = states[:,gap]
        C = pack(np.delete(states[:,:5], gap, axis=1))
        pcg = np.zeros((16,2))
        np.add.at(pcg,(C,G),pi)
        p = (1+((np.arange(16)*gap+2) % 11))/14
        a = np.sqrt(np.stack((p,1-p),axis=1))
        rem = np.arange(n)^(1<<(5-gap))
        u = np.sqrt(pcg[C,G])*a[C,X]
        denom = np.sqrt(pi[:,None])*u[None]
        y = M/denom
        avg = y*a[C,X]**2 + y[:,rem]*a[C,1-X]**2
        norm = local*a[C,X][None,:,None]+local[:,rem]*a[C,1-X][None,:,None]
        inv = a[C,X][None,:,None]*norm/local
        close(np.sum(inv*cond,axis=2),avg/y)
        close(avg,avg[:,rem])
        tables.append((u,avg))
    count = 0
    for choices in product(range(3),repeat=4):
        labels = np.asarray(choices)[e]
        u = np.asarray([tables[i][0][j] for j,i in enumerate(labels)])
        avg = np.stack([tables[i][1][:,j] for j,i in enumerate(labels)],axis=1)
        close(np.dot(u,u),1.)
        denom = np.sqrt(pi[:,None])*u[None]
        close(np.sum(P*denom/M),np.sum(denom*rest)/K)
        close(np.sum(avg*pi[:,None]*pi[None,:]),np.sum(M*denom))
        assert np.sum(M*denom) <= 1+1e-12
        count += 1
    # Deliberately read the first gap and then announce it as unread.
    bad = np.where(states[:,1] == 1,tables[0][0],tables[1][0])
    assert abs(np.dot(bad,bad)-1) > 1e-3
    print('EX adaptive tables',count,'invalid read-then-hide controls',1)


def horizontal_gaps():
    # X at V3, Y at (V1,V5,B1,B5), and Z0 at all other horizontal sites
    # inside I. The cuts are at 0 and 6. The complete sidewalls are shared.
    hor = np.array([[1.33,.61],[.61,1.22]])
    ver = np.array([[1.31,.42],[.42,1.18]])
    T = spin_transfer(8,hor,ver)
    M = T@T
    D = spin_strip(6,2,hor,ver)
    F = spin_strip(2,2,hor,ver)
    v = bits(8)
    i = pack(v[:,:7])
    o = pack(v[:,[6,7,0]])
    ext = F[o[:,None],o[None,:]][:,:,[0,2,1,3]]
    arm = D[i[:,None],i[None,:]]*ext
    close(arm.sum(2),M)
    joint = arm*M[:,:,None]/np.sum(M*M)
    p = np.zeros_like(D)
    np.add.at(p,(i[:,None],i[None,:]),joint)
    close(p.sum(),1.)
    # Axes in order Z0, X, Y, J. Slots 0..6 are B, 7..13 are V.
    order = [0,2,3,4,6,7,9,11,13,10,8,12,1,5,14]
    def view(a):
        return a.reshape((2,)*14+(4,)).transpose(order).reshape(512,2,16,4)
    p, h = view(p), view(D)
    def pred(a,axes):
        m = a.sum(axes,keepdims=True)
        return m/m.sum(1,keepdims=True)
    base, y, j, both = [pred(p,axes) for axes in ((2,3),(3,),(2,),())]
    close(np.log(both/j)-np.log(y/base),np.log(both/y)-np.log(j/base))
    assert np.max(np.abs(np.log(both/j)-np.log(y/base))) > .0001
    close(np.sum(p*base/j),1.)
    # Check a_C^2 = pi(X|V2,V4) using only the inner lower slice.
    pi = np.diag(M@M)/np.sum(M*M)
    pcx = np.zeros((4,2))
    np.add.at(pcx,(pack(v[:,[2,4]]),v[:,3]),pi)
    c = pack(bits(9)[:,[6,7]])
    a = np.sqrt(pcx[c]/pcx[c].sum(1,keepdims=True))[:,:,None,None]
    q = a*h
    q = q/q.sum(1,keepdims=True)
    close(q.sum(1),1.)
    close(np.sum(p*(a**2/j)),1.)
    close(np.sum(p.sum(1,keepdims=True)*j*q/j),1.)
    ratio = q[:,0]/q[:,1]
    raw = h[:,0]/h[:,1]
    close(ratio[:,:,None]/ratio[:,None,:],raw[:,:,None]/raw[:,None,:])
    print('EX horizontal four-gap joint entries',p.size,
          'paired ratio tests',int(ratio.size*16))
    # Prefixes of Y with genuinely different marginals and a common
    # starting law. Verify the full four-prefix likelihood chain.
    r = p.transpose(0,3,1,2).reshape(-1,2,16)
    def information(a):
        return a*a.sum((1,2),keepdims=True)/(
            a.sum(1,keepdims=True)*a.sum(2,keepdims=True))
    joint = information(r)
    chain = np.ones_like(joint)
    count = 0
    for h in range(4):
        prefix = r.reshape(-1,2,2**h,2,2**(3-h)).sum(-1)
        prefix = prefix.transpose(0,2,1,3).reshape(-1,2,2)
        ratio = information(prefix)
        reinstate = ratio.reshape(-1,2**h,2,2).transpose(0,2,1,3)
        chain *= np.repeat(reinstate.reshape(-1,2,2**(h+1)),2**(3-h),axis=2)
        true = prefix.sum((1,2),keepdims=True)
        independent = prefix.sum(1,keepdims=True)*prefix.sum(2,keepdims=True)/true
        close(np.sum(prefix/ratio),1.)
        close(np.sum(independent*ratio),1.)
        close(ratio[:,0,0]*ratio[:,1,1]/(ratio[:,0,1]*ratio[:,1,0]),
              prefix[:,0,0]*prefix[:,1,1]/(prefix[:,0,1]*prefix[:,1,0]))
        count += len(prefix)
    close(joint,chain)
    print('EX single-gap conditional prefix tables',count)


def gauge_circle(width):
    rows = bits(width)
    w = np.array([5,1], dtype=object)
    t = np.zeros((len(rows),len(rows)),dtype=object)
    for v in rows:
        val = rows[:,None]^rows[None,:]^v^np.roll(v,-1)
        t += w[val].prod(axis=2)
    return t


def gauge_cylinder(width, d):
    rows = bits(width)
    w = np.array([5,1],dtype=object)
    t = np.zeros((4,len(rows),len(rows)),dtype=object)
    for v in bits(width+1):
        val = rows[:,None]^rows[None,:]^v[:-1]^v[1:]
        t[2*v[0]+v[-1]] += w[val].prod(axis=2)
    strips = []
    for j in bits(2*d).reshape(-1,d,2):
        raw = np.eye(len(rows),dtype=object)
        for left,right in j:
            raw = raw @ t[2*left+right]
        strips.append(raw)
    return np.stack(strips)


def exact_gauge():
    count = 0
    height = 5
    # Each x-column has one binary edge per time step, and each t-row
    # has one spatial bit per face. No boundary bit is fixed to the identity.
    for n,d,cut in ((4,1,3),(5,2,3),(5,3,3)):
        T = gauge_circle(n)
        M = np.linalg.matrix_power(T,d)
        rest = np.linalg.matrix_power(T,height-d)
        Z = (M*rest).sum()
        assert Z == np.trace(np.linalg.matrix_power(gauge_circle(height),n))
        assert Z == (2**(n*height))*(6**(n*height)+4**(n*height))
        assert np.linalg.eigvalsh(np.asarray(T,dtype=float))[0] >= -1e-7
        A = gauge_cylinder(cut,d)
        F = gauge_cylinder(n-cut,d)
        s = np.arange(2**n)
        i = s >> (n-cut)
        o = s % (2**(n-cut))
        D = A[:,i[:,None],i[None,:]]
        rev = pack(bits(2*d).reshape(-1,d,2)[:,:,::-1].reshape(-1,2*d))
        E = F[rev][:,o[:,None],o[None,:]]
        assert np.array_equal((D*E).sum(0),M)
        j = np.arange(len(D))
        left, right = 1 << (2*d-1), 1 << (2*d-2)
        H = D+D[j^left]
        assert np.array_equal(H,H[j^left]) and np.array_equal(H,H[j^right])
        assert np.array_equal(D,D[j^left^right])
        for k in range(d):
            assert np.array_equal(H,D+D[j^(left >> (2*k))])
        # Replacing a single time key on one side of the cut is a genuine
        # time-transfer twist. The plain torus remains the sampling law.
        twist = M[s^(1<<(n-1))]
        assert np.array_equal((H*E).sum(0), M+twist)
        assert np.any(twist != M)
        # Flipping an interior x-bond also interchanges the two sectors.
        flip_x = s^(1<<(n-2))
        assert np.array_equal(D[:,:,flip_x],D[j^left])
        assert np.array_equal(H[:,:,flip_x],H)
        for a in (D,H):
            Tsum = a+a[:,:,flip_x]
            for b,v in product(s,repeat=2):
                actual = sum(Q(int(D[k,b,v]*E[k,b,v]*Tsum[k,b,v]),
                               int(M[b,v]*2*a[k,b,v])) for k in j)
                upper = Q(int((Tsum[:,b,v]*E[:,b,v]).sum()),int(2*M[b,v]))
                assert actual <= upper
                assert a is not D or actual == upper
                count += 1
    print('EX binary gauge exact t-key, side flip and twist checks', count)


def nonabelian_arm():
    # S3 is used only as an independent finite check of the time gauge.
    # Each x site also has a spectator self-loop. Its two boundary
    # values in the middle time layer are the remaining spatial wall.
    elems = list(permutations(range(3)))
    table = np.array([[elems.index(tuple(a[i] for i in b)) for b in elems] for a in elems])
    inv = np.argmin(table,axis=1)
    weight = np.array([5 if a == elems[0] else 3 if any(a[i] == i for i in range(3))
                       else 1 for a in elems])
    def face(a,b,c,d):
        return weight[table[table[a,b],table[inv[c],inv[d]]]]
    interiors = np.asarray(list(product(range(6),repeat=3)))
    # A row consists of two x edges and three transverse loops.
    left = np.array([0,1,0,1,2])
    right = np.array([1,2,0,1,2])
    def move(row,g):
        return table[table[g[left],row],inv[g[right]]]
    def value(bottom, top, walls, time):
        mid = np.empty((len(interiors),5),dtype=np.int64)
        mid[:,[0,1,3]] = interiors
        mid[:,[2,4]] = walls
        first = face(bottom,time[0,right],mid,time[0,left])
        last = face(mid,time[1,right],top,time[1,left])
        tangent = face(mid[:,:2],mid[:,3:],mid[:,:2],mid[:,2:4])
        return (first.prod(1)*last.prod(1)*tangent.prod(1)).sum()
    count = mismatch = 0
    base = np.zeros((2,3),dtype=np.int64)
    for k in range(1,25):
        # Integer recurrence, reproducible without random sampling.
        digits = []
        u = 97*k**3+41
        for r in range(16):
            u = (u*2441+31+r) % 104729
            digits.append(u % 6)
        time = np.array(digits[:6]).reshape(2,3)
        V,B = np.array(digits[6:]).reshape(2,5)
        H = time[0]
        top = move(B,table[time[0],time[1]])
        for j1,j2 in product(range(6),repeat=2):
            walls = np.array([j1,j2])
            h = H[[0,2]]
            w = table[table[h,walls],inv[h]]
            true = value(V,B,walls,time)
            assert true == value(V,top,w,base)
            mismatch += true != value(V,B,w,base)
            count += 1
    assert mismatch > count//2
    print('EX nonabelian time-gauge arm checks',count,
          'unchanged-top mismatches',int(mismatch))


def filtered_response():
    # Exact finite Dirichlet chain. In this model D u and D v are the
    # two distant unit vectors, and the inner product is the Green entry.
    tests = restricted = 0
    for b,m,beta in product((32,64,128),(1,2,3,7),(1.,200.)):
        n = b+1
        matrix = np.eye(n)*(2+1/n**2)
        matrix -= np.eye(n,k=1)+np.eye(n,k=-1)
        lam, vec = np.linalg.eigh(matrix)
        direct = np.linalg.solve(matrix,np.eye(n)[:,0])[-1]
        coeff = vec[0]*vec[-1]/lam
        close(coeff.sum(),direct,1e-10)
        B = (1+beta)**(1/b)
        top = (64*m*B/b)**2
        g = np.sinc(b*np.sqrt(lam)/(32*m*B*math.pi))**(2*m)
        tail = lam > top
        if tail.any():
            restricted += 1
            assert g[tail].max() < 4**(-m)
        close((g*coeff).sum(),direct,1e-10)
        assert abs((g*coeff)[~tail].sum()-direct) <= 4**(-m)/top+1e-10
        tests += 1
    assert restricted
    print('EX filtered mixed-response chains',tests,'nonempty cut tails',restricted)


def gaussian():
    # Matrix of the original rectangular scalar action, independently
    # compared to the Dirichlet sine expansion along the physical time.
    tests = 0
    for a,n,mass,omega in product((1/8,1/12,1/16),(2,3,4,6),(0.1,0.8),(0.,1.2)):
        m = int(round(4/a))
        p0 = a*a*(mass**2+omega**2)
        steps = np.arange(1,n)
        k = np.arange(1,n)
        sine = np.sqrt(2/n)*np.sin(np.pi*steps[:,None]*k[None,:]/n)
        eta = np.arccosh(1+0.5*(p0+4*np.sin(np.pi*k/(2*n))**2))
        x = np.arange(int(1/a),int(3/a)+1)
        sh = np.sinh((m-x[:,None])*eta[None,:])/np.sinh(m*eta)[None,:]
        left = (sh*sine[0])@sine.T
        # The incidence of each boundary variable in the quadratic form is
        # entered directly. Local diagonal terms drop out of the mixed block.
        size = (m+1)*(n+1)
        L = np.eye(size)*p0
        def pos(i,t):
            return i*(n+1)+t
        for i,t in product(range(m+1),range(n+1)):
            u = pos(i,t)
            for h,r in ((i+1,t),(i,t+1)):
                if h > m or r > n:
                    continue
                v = pos(h,r)
                L[u,u] += 1
                L[v,v] += 1
                L[u,v] -= 1
                L[v,u] -= 1
        inside = [pos(i,t) for i in range(1,m) for t in steps]
        select = [pos(i,0) for i in x]
        walls = [pos(i,t) for i in (0,m) for t in steps]
        cross = L[np.ix_(select,inside)]@np.linalg.solve(
            L[np.ix_(inside,inside)],L[np.ix_(inside,walls)])
        close(cross,np.concatenate((left,left[::-1]),axis=1),8e-12)
        bound = 2*np.sum(np.linalg.norm(sh,axis=0)*np.abs(sine[0]))
        assert np.linalg.svd(cross,compute_uv=False).sum() <= bound+1e-13
        y = np.r_[1:int(.5/a)+1,m-int(.5/a):m]
        idx = [pos(j,t) for t in (0,n) for j in y]
        direct = L[np.ix_(select,inside)]@np.linalg.solve(
            L[np.ix_(inside,inside)],L[np.ix_(inside,idx)])
        lo = np.minimum(x[:,None],y[None,:])
        hi = np.maximum(x[:,None],y[None,:])
        green = np.sinh(lo[:,:,None]*eta)*np.sinh((m-hi[:,:,None])*eta)
        green /= np.sinh(eta)*np.sinh(m*eta)
        compare = np.concatenate([green@(sine[0]*sine[t]) for t in (0,-1)],axis=1)
        close(direct,compare,8e-12)
        assert np.linalg.norm(direct) > 0
        # The nearest missing edge and all nonzero temporal modes stay in.
        assert np.linalg.norm(cross) > 0
        tests += 1
    print('EX scalar rectangle Schur and sine tests', tests, 'four-gap tests', tests)


def thermal_orbits():
    # A tensor product gives a nontrivial shift with all real nonnegative
    # eigenvalues. This checks the estimates, not the disappearance branch.
    count = 0
    for n, N, steps, alpha in product((4,8),(8,12),(1,2),(.008,.042)):
        row = bits(n)
        S = np.array([[1-alpha,alpha],[alpha,1-alpha]])
        def propagate(t):
            f = np.linalg.matrix_power(S,t)
            return np.prod(f[row[:,None],row[None,:]],axis=2)
        M = propagate(steps)
        rest = propagate(N-steps)
        full = propagate(N)
        K = np.trace(full)
        pi = np.diag(full)/K
        P = M*rest/K
        Q = pi[:,None]*pi[None,:]
        close(P.sum(0),pi)
        f = propagate(N//2)/np.sqrt(np.diag(full))[:,None]
        G = f@f.T
        dist2 = np.maximum(0.,2*(1-G))
        close(np.diag(G),1.)
        Delta = np.trace(rest)/K-1
        assert np.sum(P*dist2) <= 12*Delta+1e-13
        close(np.sum(Q*G**2),np.trace(propagate(2*N))/K**2)
        i = np.arange(len(row))
        half = pack(np.roll(row,n//2,axis=1))
        close(np.sum(pi*G[i,half]),full[i,half].sum()/K)
        good = dist2[i,half] >= 1
        assert np.any(good)
        for q in (2,4,8):
            if n % q:
                continue
            for j in range(1,q):
                rotated = pack(np.roll(row,j*n//q,axis=1))
                assert np.min(dist2[i,rotated][good]) >= 1/q**2-1e-12
            E = good[:,None] & (dist2 <= (1/(3*q))**2)
            assert np.max(np.sum(pi[:,None]*E,axis=0)) <= 1/q+1e-12
            threshold = math.log(q)-.5
            miss = np.sum(P[np.log(P/Q) < threshold])
            assert miss <= np.sum(P[~E])+math.exp(threshold)*np.sum(Q[E])+1e-12
            count += 1
    print('EX heat-column and translation orbit tests',count)


def marker_checks():
    # Independent block-diagonal positive transfers. A third, low-weight
    # block illustrates why a blanket probability-one transfer is not used.
    tests = 0
    for theta, length, period in product((.06,.17,.27),(1,2,3),(5,7)):
        A = np.array([[1-theta,theta],[theta,1-theta]])
        B = np.array([[1-.5*theta,.5*theta],[.5*theta,1-.5*theta]])
        T = np.zeros((6,6))
        T[:2,:2],T[2:4,2:4],T[4:,4:] = A,B,.7*A
        S = np.linalg.matrix_power(T,length)
        ext = np.linalg.matrix_power(T,period-length)
        total = np.trace(np.linalg.matrix_power(T,period))
        pair = S*ext/total
        close(pair.sum(),1.)
        visible = np.trace(np.linalg.matrix_power(T[:4,:4],period))/total
        assert 2/total < visible < 1
        bias = np.diag(T)/np.trace(T)
        success = np.array([.7,.8,.9,.6,.1,.2])
        for k in (0,2):
            xi = np.zeros(6)
            xi[k:k+2] = 1/math.sqrt(2)
            open_law = S*xi[:,None]*xi[None,:]
            close(open_law.sum(),1.)
            marker = xi**2 >= .1*bias
            assert pair[marker][:,~marker].sum() == 0.
            roots, vectors = np.linalg.eigh(T)
            for lam,phi in zip(roots,vectors.T):
                bound = math.sqrt(np.trace(T)/(.1*lam))*xi
                assert np.all(np.abs(phi*marker) <= bound+1e-13)
            select = marker[:,None] & marker[None,:]
            score = np.sqrt(success[:,None]*success[None,:])
            mass = np.sum(pair*select)
            one = np.sum(pair*select*score)
            two = np.sum(pair*select*score**2)
            assert one**2 <= mass*two+1e-12
            assert mass-2*(mass-one) <= two+1e-12
            tests += 1
    print('EX visible-sector wall and double-draw bounds',tests)


def controls():
    count = 0
    for n in (2,3,5,7,11,13):
        # X, C and J1 are independent. J2 receives the masked parity.
        # Strict positivity is obtained with uniform noise of weight 1/n^2.
        p = np.full((n,n,n,n),1/n**6)
        for x,c,s in product(range(n),repeat=3):
            p[x,c,s,(x+c+s)%n] += (1-1/n**2)/n**3
        close(p.sum(),1.)
        close(p.sum(1),1/n**3)
        close(p.sum(2),1/n**3)
        close(p.sum(3),1/n**3)
        assert np.sum(p*np.log(p*n**4)) > .2
        # The same full short-wall signal can come only from the local slit.
        local = np.full_like(p,1/n**6)
        for x,c,s in product(range(n),repeat=3):
            local[x,c,s,(c+s)%n] += (1-1/n**2)/n**3
        close(local.sum(0)[None,:,:,:]/n,local[:1])
        close(local,np.broadcast_to(local.sum(0)[None,:,:,:]/n,local.shape))
        assert np.sum(local*np.log(local*n**4)) > .2
        count += 1
    print('EX strictly positive joint and pure-contact controls', count)

    # Free-field and shape calibrations only. A compact rotor retains
    # nonzero winding and momentum sums, which satisfy Poisson summation.
    checks = 0
    for z in (0.05,0.2,0.8,1.,4.,16.):
        modes = sum(math.exp(-z*j*j) for j in range(-120,121))
        turns = math.sqrt(math.pi/z)*sum(
            math.exp(-math.pi**2*k*k/z) for k in range(-120,121))
        close(modes,turns)
        assert modes > 1.
        checks += 1
    for Y in (1.,2.,8.,32.):
        a = Y/16384
        def energy(x):
            return 2*math.asinh(math.sin(math.pi*a/x))/a
        close(Y*energy(Y),2*math.pi,4e-8)
        assert Y*energy(1024*Y) < .007
        helicity_spectrum = np.repeat([energy(Y),energy(1024*Y)],3*2)
        assert np.count_nonzero(helicity_spectrum < .007/Y) == 6
        for m in (2,6,10):
            assert (Y/2**m)/Y == 2**(-m)
            checks += 1
    print('EX compact rotor, Maxwell scaling and fixed short-edge controls', checks)


def main():
    if sys.argv[1:] not in ([],['--lean']):
        raise SystemExit('usage: python3 -IB check.py [--lean]')
    exact_checks()
    for d,t in ((2,4),(2,5),(3,5)):
        spin_test(d,t)
    horizontal_gaps()
    exact_gauge()
    nonabelian_arm()
    filtered_response()
    gaussian()
    thermal_orbits()
    marker_checks()
    controls()
    if sys.argv[1:]:
        lean()


if __name__ == '__main__':
    main()

