"""EX200 离线复算。真实极限及逐号提取仍按正文。"""
import argparse
from fractions import Fraction as F
from itertools import combinations, permutations, product
from pathlib import Path
import math
import os
import re
import subprocess

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent


def manuscript():
    src = (HERE / 'README.md').read_text()
    tags = re.findall(r'\\tag\{EX([0-9]+)\}', src)
    assert tags == [str(i) for i in range(1, 107)], tags
    refs = re.findall(r'\]\(([^()]+)\)', src)
    for ref in refs:
        assert ref.startswith(('../', './')) and (HERE / ref).is_file(), ref
    assert src.count(r'\[') == src.count(r'\]') >= len(tags)
    assert src.count(r'\(') == src.count(r'\)')
    for env in ('aligned', 'gathered', 'split', 'array'):
        assert src.count(r'\begin{'+env+'}') == src.count(r'\end{'+env+'}')
    assert not re.search(r'[\x00-\x09\x0b-\x1f]', src)
    assert '134 条定理' in src
    assert len(re.findall(r'^#print axioms ', (HERE / 'Audit.lean').read_text(), re.M)) == 134
    print('EX', len(tags), 'ordered equations,', len(refs), 'local references')


def lean():
    core = HERE.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake/packages').glob('*/.lake/build/lib/lean'))
    assert any('mathlib' in p.parts for p in libs)
    target = HERE / 'Audit.lean'
    src = target.read_text()
    assert not re.search(r'\b(sorry|sorryAx|admit|axiom|unsafe|native_decide|set_option)\b', src)
    names = re.findall(r'^theorem (\w+)', src, re.M)
    assert len(names) == len(set(names)) == 134
    assert names == re.findall(r'^#print axioms (\w+)', src, re.M)
    res = subprocess.run(['elan', 'run', release, 'lean', '-j1', '-DwarningAsError=true', str(target)],
                         env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if res.returncode:
        print(res.stdout)
        res.check_returncode()
    out = re.findall(r"'Slit200\.(\w+)' depends on axioms: \[([^\]]+)\]", res.stdout)
    out += [(name, '') for name in re.findall(
        r"'Slit200\.(\w+)' does not depend on any axioms", res.stdout)]
    assert sorted(name for name, _ in out) == sorted(names)
    for name, deps in out:
        assert not deps or set(deps.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}, name
    print('Lean', len(names), release, 'warnings fatal, single thread, standard axioms only')


def close(a, b, tol=2e-10):
    np.testing.assert_allclose(a, b, atol=tol, rtol=tol)


def prob(xs):
    tot = sum(xs)
    assert tot > 0
    return [F(x, tot) for x in xs]


def reflection():
    """对非乘积 Gram 的每个事件核对同低界，并核对负例。"""
    for g in (1, 2, 3):
        m = 6
        rows = [[1+(i+j*g+i*j*j) % 11 for j in range(4)] for i in range(m)]
        j = [[sum(x*y for x, y in zip(a, b)) for b in rows] for a in rows]
        v = [1+(i+g)**2 for i in range(m)]
        w = [[j[a][b]*v[a]*v[b] for b in range(m)] for a in range(m)]
        norm = sum(map(sum, w))
        assert np.linalg.matrix_rank(w) > 1
        for flags in product((0, 1), repeat=m):
            one = sum(sum(w[a])*flags[a] for a in range(m))
            two = sum(w[a][b]*flags[a]*flags[b] for a, b in product(range(m), repeat=2))
            assert one**2 <= two*norm
    # 逐元正且对称并不够。这个双臂律的单臂边缘皆为 1/2。
    assert F(1, 10) < F(1, 2)**2
    print('Gram reflection, 192 exact events, symmetry alone fails')


def complex_columns():
    """四维张量值列空间用最大体积基。单边二阶矩按真实条件律。"""
    rng = np.random.default_rng(200)
    ng, nt, ns, dim = 5, 2, 4, 2
    nz = ns*nt
    l = np.arange(ng)+1.
    v = np.exp(rng.normal(size=(ng, nz)))
    h = 1.+rng.random((nz, 6))
    j = h@h.T
    w = l[:, None, None] * v[:, :, None] * v[:, None, :]
    law = w*j[None, :, :]
    law /= law.sum()
    k = w/w.sum(axis=0)
    close(law/law.sum(axis=0), k)
    marg = law.sum(axis=2)
    assert np.max(abs(law.sum(axis=0)-np.outer(marg.sum(axis=0), marg.sum(axis=0)))) > 1e-4
    mu = marg.reshape(ng, nt, ns)
    mu = (mu/mu.sum(axis=-1, keepdims=True)).reshape(ng, nz)
    bases = rng.normal(size=(nt, ns, dim))+1j*rng.normal(size=(nt, ns, dim))
    fs = np.zeros((ng, nz, dim), complex)
    for g, t in product(range(ng), range(nt)):
        sl = slice(ns*t, ns*t+ns)
        m = bases[t]/v[g, sl, None]
        gram = (m.conj().T*mu[g, sl])@m
        vals, vecs = np.linalg.eigh(gram)
        fs[g, sl] = bases[t]@((vecs/np.sqrt(vals))@vecs.conj().T)
        o = fs[g, sl]/v[g, sl, None]
        close((o.conj().T*mu[g, sl])@o, np.eye(dim))
        # 复系数组合，逐个端点验证评价范数可取到。
        for row in o:
            col = row.conj()/np.linalg.norm(row)
            close(abs(row@col), np.linalg.norm(row))
        projected = np.sum(mu[g, sl, None]*o, axis=0)
        close(np.sum(mu[g, sl]*abs(1-o@projected.conj())**2),
              1.-np.linalg.norm(projected)**2)
    lev = np.linalg.norm(fs, axis=-1)/v
    close(np.sum(marg*lev**2), dim)
    dual_norm = np.sum(k*lev[:, :, None]*lev[:, None, :], axis=0)
    avg = np.sum(law.sum(axis=0)*dual_norm)
    assert 0 < avg <= dim+1e-12
    masks = {}
    for a, b in product(range(nt), repeat=2):
        pairs = list(product(range(a*ns, (a+1)*ns), range(b*ns, (b+1)*ns)))
        z = np.array([w[:, x, y].sum() for x, y in pairs])
        Y = np.asarray([
            [l[g]*np.kron(fs[g, x], fs[g, y]) for g in range(ng)] for x, y in pairs
        ])
        norm = np.linalg.norm(Y, axis=-1).sum(axis=-1)
        close(norm/z, [dual_norm[x, y] for x, y in pairs])
        YY = Y/norm[:, None, None]
        mat = YY.reshape(len(pairs), -1)
        u, s, _ = np.linalg.svd(mat, full_matrices=False)
        rank = int((s>1e-11).sum())
        assert rank == dim**2
        idx = max(combinations(range(len(pairs)), rank), key=lambda c: abs(np.linalg.det(u[list(c), :rank])))
        basis = list(idx)
        co = u[:, :rank]@np.linalg.inv(u[basis, :rank])
        close(mat, co@mat[basis])
        assert np.max(abs(co)) <= 1.+1e-10
        q = np.linalg.norm(YY[basis], axis=-1).mean(axis=0)
        close(q.sum(), 1.)
        for x, y in pairs:
            assert np.all(k[:, x, y]*lev[:, x]*lev[:, y] <= rank*dual_norm[x, y]*q+1e-11)
            masks[x, y] = q
    for t in (0.25, 0.5, 1., 2., 3.):
        bad = ((lev[:, :, None] >= t) & (lev[:, None, :] >= t))
        assert (np.sum(marg*(lev >= t)))**2 <= np.sum(law*bad)+1e-13
        for x, y in product(range(nz), repeat=2):
            high = (k[:, x, y] > dim**2*dual_norm[x, y]*masks[x, y]/t**2 + 1e-10)
            assert not np.any(high & bad[:, x, y])
    print('real-law leverage, 4 complex tensor spaces, dual mean', f'{avg:.7f}', '<=', dim)


def posterior():
    """一份记录只定两个候选。第二份独立同号记录几乎总可定号。"""
    for n in (4, 7, 13, 26):
        pairs = list(combinations(range(n), 2))
        raw = F(1, n*(n-1))
        joint = {(i, b): raw for b in pairs for i in b}
        assert sum(joint.values()) == 1
        fail_one = sum(v for (i, b), v in joint.items() if i != min(b))
        fail_two = F()
        for (i, b), v in joint.items():
            for d in pairs:
                if i in d:
                    fail_two += v*int(i != min(set(b)&set(d)))/(n-1)
        assert fail_one == F(1, 2) and fail_two == F(1, 2*(n-1))
        hell = F(1, n-1)
        assert n*(n-1)*hell**2 <= 2
        assert 1+(n-1)*hell == 2
        assert sum(F(1, n)*hell**2 for _ in pairs) == fail_two
    for n in (3, 6, 9):
        pri = prob([(j+2)**2 for j in range(n)])
        m = prob([j+3 for j in range(n)])
        for j in range(n):
            orig = prob([1+(k-j)**2 for k in range(n)])
            norm = [1+(3*k+j) % n for k in range(n)]
            w = [orig[k]/m[k]/norm[k] for k in range(n)]
            for s in range(n):
                v = [1+(k*s+3*j+1) % (n+2) for k in range(n)]
                b = sum(orig[k]*v[k]/norm[k] for k in range(n))
                assert sum(m[k]*w[k]*v[k]/b for k in range(n)) == 1
        assert sum(pri[j]*sum(m) for j in range(n)) == 1
    print('exact mixed-prior normalization, one-sheet ambiguity and two-sheet error')


def bridge_scan():
    """四条下片行、变动的空间层与同一批权。逐路径检验首次停时。"""
    n = 4
    order = tuple(range(n))
    H = [[[10000+13*t+5*x if x == y else 1+(x*y+2*y+t)%4 for y in order]
          for x in order] for t in range(4)]
    weights = (3, 5, 4, 6)
    V = [None]*(len(H)+1)
    V[-1] = [[10**6 if x == g else 1+g+x for x in order] for g in order]
    for t in reversed(range(len(H))):
        V[t] = [[sum(H[t][x][y]*V[t+1][g][y] for y in order)
                 for x in order] for g in order]
    paths = list(product(order, repeat=len(V)))
    laws = []
    worst = 0.
    for g in order:
        outer = [1+(g+z*z)%3 for z in order]
        norm = sum(a*b for a, b in zip(outer, V[0][g]))
        law = []
        for path in paths:
            p = F(outer[path[0]]*V[-1][g][path[-1]], norm)
            for t, h in enumerate(H):
                p *= h[path[t]][path[t+1]]
            law.append(p)
        assert sum(law) == 1
        laws.append(law)
        def likelihood(t, x):
            return F(sum(weights[k]*V[t][k][x] for k in order if k != g),
                     weights[g]*V[t][g][x])
        for t, h in enumerate(H):
            for x in order:
                p = [F(h[x][y]*V[t+1][g][y], V[t][g][x]) for y in order]
                assert sum(p) == 1
                assert sum(p[y]*likelihood(t+1,y) for y in order)==likelihood(t,x)
                for k in order:
                    assert sum(p[y]*F(V[t+1][k][y],V[t+1][g][y]) for y in order)==F(V[t][k][x], V[t][g][x])
        for x in order:
            for threshold in (F(1, 100), F(1, 2), F(8)):
                mass = hit = expected = F()
                for path, p in zip(paths, law):
                    if path[0] != x:
                        continue
                    scores = [likelihood(t, y) for t, y in enumerate(path)]
                    first = next((u for u in scores if u >= threshold), None)
                    hit += p*(first is not None)
                    expected += p*(first if first is not None else scores[-1])
                    mass += p
                assert expected == mass*likelihood(0,x)
                assert threshold*hit <= expected
        loss = sum(p for path, p in zip(paths, law) if any(
                       likelihood(t, y) > F(1, 30) for t,y in enumerate(path)))
        worst = max(worst, float(loss))
    assert worst < 0.02
    for cuts in product(range(len(V)), repeat=n):
        M = np.array([[V[cuts[i]][j][i] for j in order] for i in order], dtype=float)
        scaled = M*np.array(weights)
        scaled /= np.diag(scaled)[:, None].copy()
        ratio = np.max(scaled.sum(axis=1)-1.)
        assert ratio < 1/30
        for cycle in permutations(order):
            w = math.prod(M[i,j]/M[i,i] for i,j in zip(cycle,cycle[1:]+cycle[:1]))
            assert w <= (ratio+1e-15)**n
        normalized_det = np.linalg.det(M)/np.prod(np.diag(M))
        assert (1-ratio)**n <= normalized_det <= (1+ratio)**n
    for t in range(len(V)):
        prob_rows = np.array([[float(sum(p for path, p in zip(paths, laws[g]) if path[t] == x))
                              for x in order] for g in order])
        close(prob_rows.sum(axis=1), 1.)
        for m in (1, 2):
            sq = np.sqrt(np.tile(prob_rows, (m, 1)))
            vals = np.linalg.eigvalsh(sq@sq.T)[::-1]
            N = n*m
            close(vals.sum(), N)
            for k in range(1, N+1):
                assert vals[:k].sum() <= (math.sqrt(m*k)+math.sqrt(2*N*worst))**2
            if m == 1:
                assert np.sum(abs(vals-1)) <= (4*math.sqrt(2*worst)+4*worst)*N
            else:
                assert vals[0] > 1.9 and abs(vals[-1]) < 1e-12
    print('exact nested scan', n*len(paths), 'paths,', len(V)**n, 'adaptive minors, loss', f'{worst:.7f}')


def noncommuting_gauge():
    """非交换顺序、两侧保留、内部列不变性。三个空间点两条边。"""
    group = tuple(permutations(range(3)))
    I = range(len(group))
    index = {g:i for i,g in enumerate(group)}
    mul = [[index[tuple(a[r] for r in b)] for b in group] for a in group]
    inv = [next(r for r in I if mul[u][r] == 0) for u in I]
    def word(*args):
        x = 0
        for y in args:
            x = mul[x][y]
        return x
    weight = [1+sum(x == j for j, x in enumerate(a)) for a in group]
    count = 0
    wrong = 0
    for h,k,a,b,u,v in product(I, repeat=6):
        aa = word(h,a,inv[k])
        bb = word(h,u,b,inv[word(k,v)])
        face = word(a,v,inv[b],inv[u])
        assert word(aa,inv[bb]) == word(h,face,inv[h])
        assert weight[face] == weight[word(aa,inv[bb])]
        wrong += weight[face] != weight[word(a,u,inv[b],inv[v])]
        count += 1
    assert wrong > 0
    states = tuple(product(I, repeat=2))
    number = {s:i for i,s in enumerate(states)}
    def transfer(l,m,r):
        return np.array([[weight[word(a,m,inv[c],inv[l])]
                        *weight[word(b,r,inv[d],inv[m])] for c,d in states] for a,b in states],
                        dtype=np.int64)
    one = transfer(0,0,0)
    ref = one@one@one
    left, right = (1,4,3), (3,2,1)
    left_end, right_end = word(*left), word(*right)
    cache = {(t,x): transfer(left[t],x,right[t]) for t,x in product(range(3),I)}
    fixed = {}
    errors = 0
    for column in product(I, repeat=3):
        raw = cache[0,column[0]]@cache[1,column[1]]@cache[2,column[2]]
        h = word(*column)
        b = [number[word(left_end,c,inv[h]),word(h,d,inv[right_end])] for c,d in states]
        assert np.array_equal(raw, ref[:,b])
        if h in fixed:
            assert np.array_equal(raw, fixed[h])
        else:
            fixed[h] = raw
        errors += np.count_nonzero(raw!=ref)
    assert errors and len(fixed)==6
    # 逐步沿内部列取平均。长列后积密度趋于一，但有限长度并非恒等。
    def column_ratio(n):
        A = np.linalg.matrix_power(one.astype(float)/one[0].sum(), n)
        mats = []
        for h in I:
            b = [number[word(c,inv[h]),word(h,d)] for c,d in states]
            mats.append(A[:,b])
        prob = np.array(mats)/np.mean(mats,axis=0)
        close(prob.mean(axis=0), 1.)
        return np.max(abs(prob-1.))
    dist = [column_ratio(n) for n in (1,2,3,5,8)]
    assert all(x>y>0 for x,y in zip(dist,dist[1:]))
    print('noncommuting time gauge', count, 'faces,', len(group)**3,
          'internal histories, wrong-word failures', wrong, 'column deviations', np.round(dist,7))


def spatial_curl(nx, ny, nz, open_x=False):
    """从三个方向的空间边和逐正向基本面装配；开边界给切向节点半权。"""
    lengths = (nx, ny, nz)
    sites = tuple(product(*(range(l) for l in lengths)))
    edges = [(site,axis) for site in sites for axis in range(3)
             if not (open_x and axis==0 and site[0]==nx-1)]
    idx = {e:j for j,e in enumerate(edges)}
    faces = []
    weights = []
    def advance(s,d):
        r = list(s)
        r[d]=(r[d]+1)%lengths[d]
        return tuple(r)
    for s in sites:
        for a,b in combinations(range(3),2):
            if open_x and a==0 and s[0]==nx-1:
                continue
            vec = np.zeros(len(edges))
            vec[idx[s,a]]+=1.
            vec[idx[advance(s,a),b]]+=1.
            vec[idx[advance(s,b),a]]-=1.
            vec[idx[s,b]]-=1.
            faces.append(vec)
            weights.append(.5 if open_x and a!=0 and s[0] in (0,nx-1) else 1.)
    curl = np.array(faces)
    Q = (curl.T*np.array(weights))@curl
    mass=np.diag([.5 if open_x and axis and s[0] in (0,nx-1) else 1. for s,axis in edges])
    return edges,Q,mass


def time_precision(q, mass, n):
    L = 2*np.eye(n-1)-np.eye(n-1,k=1)-np.eye(n-1,k=-1)
    return np.kron(np.eye(n-1),q)+np.kron(L,mass)


def choose(edges, n, xs):
    return [len(edges)*j+i for j in range(n-1)
            for i,(s,axis) in enumerate(edges) if s[0] in xs and axis!=0]


def logdet(a):
    s, v = np.linalg.slogdet(a)
    assert s > 0
    return v


def central_strip(r, n, ny, nz):
    edges,q,mass=spatial_curl(2*r+1,ny,nz,True)
    A=time_precision(q,mass,n)
    u=choose(edges,n,[r])
    ends=choose(edges,n,[0,2*r])
    free=[i for i in range(len(A)) if i not in ends]
    uu=[free.index(i) for i in u]
    marg=np.linalg.inv(A)[np.ix_(u,u)]
    cond=np.linalg.inv(A[np.ix_(free,free)])[np.ix_(uu,uu)]
    info=.5*(logdet(marg)-logdet(cond))
    modes=[]
    for j,k,h in product(range(1,n),range(ny),range(nz)):
        m=2*math.sin(math.pi*j/(2*n))
        kp=4*(math.sin(math.pi*k/ny)**2+math.sin(math.pi*h/nz)**2)
        gamma=2*math.asinh(math.sqrt(m*m+kp)/2)
        theta=1/math.cosh(r*gamma)
        for c in (1.,m*m/(m*m+kp)):
            d=c*math.sinh(gamma)/math.tanh(r*gamma)
            modes.append((1/(2*d), 1/(2*d*(1-theta**2)), -.5*math.log1p(-theta**2)))
    close(info,sum(x[2] for x in modes))
    close(np.linalg.eigvalsh(cond),sorted(x[0] for x in modes))
    close(np.linalg.eigvalsh(marg),sorted(x[1] for x in modes))
    return info


def gaussian():
    """常距先验与短桥分开装配。用直接消元对照等距父律和空间模公式。"""
    nx,ny,nz,period=24,2,2,24
    edges,q,mass=spatial_curl(nx,ny,nz)
    k=len(edges)
    vals,vecs=np.linalg.eigh(q)
    assert vals.min() > -1e-10
    alpha=2*np.arcsinh(np.sqrt(np.maximum(vals,0))/2)
    # 真时间链逐层 Schur 补，端点各分一半磁面。
    D=mass+q/2
    fr={1:D}
    for j in range(2,period):
        fr[j]=D-np.linalg.inv(fr[j-1]+D)
    def precision(n):
        P=fr[n]+fr[period-n]
        hs=np.array([1/n+1/(period-n) if x<1e-6 else
                     math.sinh(x)*(1/math.tanh(n*x)+1/math.tanh((period-n)*x)) for x in alpha])
        close(P,(vecs*hs)@vecs.T)
        return P
    # 下底未给区域有一个中心缺口和一处外口，均距所读 x=6,18 至少四格。
    holes={0,1,11,12,13,23}
    unknown=[j for j,(s,axis) in enumerate(edges)
             if s[0] in holes or (axis==0 and (s[0]+1)%nx in holes)]
    def conditional(P):
        return np.linalg.inv(P[np.ix_(unknown,unknown)])
    d=period//2
    long=conditional(precision(d))
    track=[]
    for b in (2,3,4):
        short=conditional(precision(b))
        c=d/b
        assert np.linalg.eigvalsh(c*short-long).min() > -1e-9
        assert np.linalg.eigvalsh(long-short).max() > 1e-5
        obs=choose(edges,b,[6,18])
        P=time_precision(q,mass,b)
        G=np.linalg.inv(P)
        noise=G[np.ix_(obs,obs)]
        K=G[np.ix_(obs,unknown)]
        def info(C):
            return .5*(logdet(noise+K@C@K.T)-logdet(noise))
        il,ib=info(long),info(short)
        max_i=2*central_strip(3,b,ny,nz)
        assert 0<ib<=max_i+1e-10 and ib<il<=c*ib+1e-10
        track.append((b,ib,il,max_i))
    print('noncompact Maxwell, n / parent / far prior / local upper')
    for b,ib,il,upper in track:
        print(f'  {b}  {ib:.8g}  {il:.8g}  {upper:.8g}')



def two_walls():
    """定两张真外片后装配整个圆环。内外各两道截面构成联合高斯链。"""
    nx, ny, nz = 16, 2, 2
    edges,q,mass=spatial_curl(nx,ny,nz)
    k=len(edges)
    def intersects(s, axis, target):
        return s[0]==target or (axis==0 and (s[0]+1)%nx==target)
    def whiten(M):
        v,U=np.linalg.eigh(M)
        assert v.min()>0
        return (U/np.sqrt(v))@U.T
    def precision(C,A,B):
        cols=A+B
        return np.linalg.inv(C[np.ix_(cols,cols)])
    def info(K, a):
        return (logdet(K[:a,:a])+logdet(K[a:,a:])-logdet(K))/2
    for left,right in ((3,2),(2,3),(4,2),(3,1)):
        m=left+right
        M=time_precision(q,mass,m)
        base=k*(left-1)
        # 除 G 和 E 外，中心时刻整张 R 固定，D 和 B 已在时间差分中作 Dirichlet。
        ids=lambda x:[base+j for j,(s,a) in enumerate(edges) if intersects(s,a,x)]
        slit,ext=ids(0),ids(8)
        free=[j for j in range(len(M))
              if not base<=j<base+k or j in slit or j in ext]
        C=np.zeros_like(M)
        C[np.ix_(free,free)]=np.linalg.inv(M[np.ix_(free,free)])
        def wall(x):
            return [j for j in choose(edges,m,[x,nx-x]) if not base<=j<base+k]
        X,Y=wall(1),wall(3)
        Z=ext+[j for j in wall(4) if j>=base+k]
        # 用条件协方差逐块检查 G - X - Y - Z。
        def conditional_zero(A,B,D):
            close(C[np.ix_(A,B)],C[np.ix_(A,D)]@
                  np.linalg.solve(C[np.ix_(D,D)],C[np.ix_(D,B)]))
        conditional_zero(slit,Y+Z,X)
        conditional_zero(slit+X,Z,Y)
        H=precision(C,X,Y)
        n=len(X)
        a=whiten(H[:n,:n])@H[:n,n:]@whiten(H[n:,n:])
        sv=np.linalg.svd(a,compute_uv=False)
        bound=[]
        for height in (left,right):
            for j,p,s in product(range(1,height),range(ny),range(nz)):
                q2=sum(4*math.sin(math.pi*x/y)**2 for x,y in
                       ((j,2*height),(p,ny),(s,nz)))
                gamma=2*math.asinh(math.sqrt(q2)/2)
                bound.extend([1/math.cosh(2*gamma)]*4)
        assert len(bound)==len(sv) and np.all(sv<=np.sort(bound)[::-1]+2e-10)
        high=-.5*np.log1p(-np.square(bound)).sum()
        mid=info(H,n)
        close(mid,-.5*np.log1p(-sv**2).sum())
        K=precision(C,slit,Z)
        g=len(slit)
        joint=info(K,g)
        assert 0<joint<=mid+1e-10 and mid<=high+1e-10
        # 逐个加上四因子的二次型独算 EX84 的积分。
        d=K.shape[0]
        T=np.zeros((2*d,2*d))
        for j,t in product((0,1),repeat=2):
            cols=list(range(j*d,j*d+g))+list(range(t*d+g,(t+1)*d))
            T[np.ix_(cols,cols)]+=K/2
        purity=math.exp(logdet(K)-.5*logdet(T))
        close(purity,math.exp(-joint))
        print(f'  anchored {left}+{right}, G:Z={joint:.8g}, X:Y={mid:.8g}, '
              f'strip bound={high:.8g}, purity={purity:.9g}')


def projected_spectrum():
    """对全表积分及随机删减后的有限表，分别检验 EX62、67、68 的逐表上端。"""
    rng = np.random.default_rng(20021)
    for rows, cols in ((12,7),(24,11),(18,5)):
        p = rng.random(rows)
        p /= p.sum()
        A = np.exp(3*rng.normal(size=(rows,cols)))
        Q = A/A.sum(axis=1,keepdims=True)
        f = np.sqrt(Q)
        Gamma = (f.T*p)@f
        val,u = np.linalg.eigh(Gamma)
        close(val.sum(),1.)
        for r in range(1,cols+1):
            basis = u[:,-r:]
            q = (basis**2).sum(axis=1)/r
            close(q.sum(),1.)
            projection = ((f@basis)**2).sum(axis=1)
            close(projection@p,val[-r:].sum())
            for d in (.5,2.,6.):
                err = np.sum(Q*(Q < math.exp(d)*q),axis=1)
                assert np.all(projection <= 2*r*math.exp(-d)+2*err+1e-13)
        rho = p@Q
        info = np.sum(p[:,None]*Q*np.log(Q/rho))
        assert val[-1] >= math.exp(-info)-1e-11
    # 在标签分组内保留互不交的区域，各组之间允许重用。
    for counts in ((3,5,8), (17,1,1,2), (8,8,8)):
        N = sum(counts)
        k = max(counts)+2
        mass = np.concatenate([np.eye(k)[:n] for n in counts],axis=0)
        noise = rng.random((N,k))
        F2 = .996*mass+.004*noise/noise.sum(axis=1,keepdims=True)
        F0 = np.sqrt(F2)*mass
        F1 = np.sqrt(F2)
        R = sum(math.sqrt(n/N) for n in counts)
        err = np.sum((F1-F0)**2)/N
        vals = np.linalg.eigvalsh(F1@F1.T)[::-1]
        close(vals.sum(),N)
        for m in range(1,N+1):
            w = np.linalg.eigvalsh(F0@F0.T)[::-1][:m].sum()/N
            assert w <= sum(min(n,m) for n in counts)/N + 1e-11
            assert vals[:m].sum()/N <= 2*R*math.sqrt(m/N)+2*err
        kl = sum(v*math.log(v)/N for v in vals if v>0)
        assert -1e-10<kl<=4*R+2*err*math.log(N)
    print('conditional square-root spectrum and retained class trace bounds')


def one_slit():
    """完整一缝干预。首格变量和两切口的条件均值从完整路径独立枚举。"""
    S = range(3)
    # 恒外权、可变下片 g、贴下底的首格层 u、内截口 s、外截口 t。
    def V(g,u):
        return 1+5*(g==u)+((g+1)*(u+2))%4
    def inner(u,s):
        return 3+(u+1)*(s+1)+4*(u==s)
    def band(s,t):
        return 4+s+t+6*(s==t)
    def outer(e,t):
        return 2+3*(e==t)+e*t
    raw = {}
    end = {}
    z = {}
    for e,g in product(S,repeat=2):
        omega = [(u,s,t) for u,s,t in product(S,repeat=3)]
        vals = [V(g,u)*inner(u,s)*band(s,t)*outer(e,t) for u,s,t in omega]
        z[e,g]=sum(vals)
        raw[e,g]=dict(zip(omega,prob(vals)))
        end[e,g]=[sum(p for (u,s,t),p in raw[e,g].items() if t==j) for j in S]
    score = 0
    for e,g,j in product(S,repeat=3):
        change = lambda u: F(V(j,u),V(g,u))
        price = sum(p*change(u) for (u,s,t),p in raw[e,g].items())
        assert price==F(z[e,j],z[e,g])
        for t in S:
            law=raw[e,g]
            rt = sum(p*change(u) for (u,s,k),p in law.items() if k==t)/end[e,g][t]
            assert rt/price == end[e,j][t]/end[e,g][t]
            avg=F()
            for s in S:
                old=sum(V(g,u)*inner(u,s) for u in S)
                new=sum(V(j,u)*inner(u,s) for u in S)
                ms=sum(p for (u,x,k),p in law.items() if k==t and x==s)
                cond=sum(p*change(u) for (u,x,k),p in law.items() if k==t and x==s)/ms
                assert cond==F(new,old)
                avg+=ms*cond
                score+=1
            assert avg/end[e,g][t]==rt
        H = sum(math.sqrt(float(x*y)) for x,y in zip(end[e,g],end[e,j]))
        def opening(a,t):
            return sum(V(a,u)*inner(u,s)*band(s,t) for u,s in product(S,repeat=2))
        close(H,sum(outer(e,t)*math.sqrt(opening(g,t)*opening(j,t)) for t in S)
               /math.sqrt(z[e,g]*z[e,j]))
    # 真联合 p(g,e,t)。逐点查 EX74，不能无代价去掉静态项 J。
    ge=dict(zip(product(S,repeat=2),prob([2+g+6*(g==e) for g,e in product(S,repeat=2)])))
    P={(g,e,t):ge[g,e]*end[e,g][t] for g,e,t in product(S,repeat=3)}
    G={g:sum(ge[g,e] for e in S) for g in S}
    E={e:sum(ge[g,e] for g in S) for e in S}
    for g,e,t in product(S,repeat=3):
        pt=sum(P[a,b,t] for a,b in product(S,repeat=2))
        gt=sum(P[g,b,t] for b in S)
        et=sum(P[a,e,t] for a in S)
        q=sum(end[e,u][t] for u in S)/3
        lhs=ge[g,e]/E[e]/G[g]*end[e,g][t]/q
        rhs=gt/G[g]/pt*(P[g,e,t]*pt/(gt*et))*(et/E[e]/q)
        assert lhs==rhs
    print('one-slit intervention,',score,'exact first-link conditional responses and 27 chain ratios')



def heat_anchor():
    """用正转移表独算 EX77–88 的消因子、幅度谱、二行和整阶子式。
    用一个离散的底 (g,E) 与一个给定顶点 B。V、O 各自有独立磁面权。"""
    S=range(4)
    G=range(3)
    U=range(3)
    # u[g,e] 为起点 A 的半磁因子，b 为固定 B 的半磁因子。
    b=7
    u={(g,e): (2+3*g)*(e+1) for g,e in product(G,U)}
    d=lambda g,e: 1+(g+2*e)**2+7*(g==e)
    v=lambda g,s: 1+g*s+9*(g==s)+g
    o=lambda e,s: 1+(s+2*e)%5+2*(s==e)
    right={(g,e):sum(v(g,s)*o(e,s) for s in S) for g,e in product(G,U)}
    short={(g,e):F(z*u[g,e],b) for (g,e),z in right.items()}
    dl=sum(d(g,e)*short[g,e] for g,e in product(G,U))
    joint={}
    for g,e,s in product(G,U,S):
        a=d(g,e)*short[g,e]/dl
        q=F(v(g,s)*o(e,s),right[g,e])
        joint[g,e,s]=a*q
        assert joint[g,e,s]==F(d(g,e)*u[g,e]*v(g,s)*o(e,s),b*dl)
    assert sum(joint.values())==1
    nu={g:sum(joint[g,e,s] for e,s in product(U,S)) for g in G}
    weighted={g:(2+3*g)/nu[g] for g in G}
    m={(e,s):sum(joint[g,e,s] for g in G) for e,s in product(U,S)}
    W=lambda g,e,s:d(g,e)*v(g,s)
    def ratio(g,h,e,s):
        return weighted[h]*W(h,e,s)/(weighted[g]*W(g,e,s))
    aff=0.
    for g,e,s in product(G,U,S):
        assert sum(nu[h]*ratio(g,h,e,s) for h in G)==nu[g]*m[e,s]/joint[g,e,s]
        for j,t,k in product(G,U,S):
            crossed=F(W(j,e,s)*W(g,t,k),W(g,e,s)*W(j,t,k))
            assert crossed==joint[j,e,s]*joint[g,t,k]/joint[g,e,s]/joint[j,t,k]
            aff+=float(joint[g,e,s]*joint[j,t,k])*math.sqrt(float(crossed))
    M=np.array([[math.sqrt(float(joint[g,e,s])) for e,s in product(U,S)] for g in G])
    singular=np.linalg.svd(M,compute_uv=False)
    close(sum(singular**2),1.)
    close(sum(singular**4),aff)
    close(np.trace((M@M.T)@(M@M.T)),aff)
    # 一般改变三个值，任何循环与行列式相对对角积都消去单端磁因子。
    count=0
    for y in product(S,repeat=3):
        kernel=np.array([[W(h,e,y[e]) for h in G] for e in U],float)
        raw=np.array([[float(joint[h,e,y[e]]) for h in G] for e in U])
        close(np.linalg.det(kernel)/np.diag(kernel).prod(),
              np.linalg.det(raw)/np.diag(raw).prod())
        count+=1
    print('heat anchor, 1296 full pair ratios,',count,'minors, purity',f'{aff:.8f}')


def short_slit():
    """有限损失链，逐个原子核对 EX97 与删缝的概率费用。"""
    S=range(3)
    labels=tuple(product(S,repeat=5))
    K=lambda a,b,t:1+t+4*(a==b)+(t*a+3*b+b*b)%7
    scale=lambda x:math.prod(K(u,v,t+1) for t,(u,v) in enumerate(zip(x,x[1:])))
    P=dict(zip(labels,prob([scale(x) for x in labels])))
    from functools import lru_cache
    @lru_cache(maxsize=None)
    def marg(idx,key):
        return sum(p for x,p in P.items() if all(x[i]==k for i,k in zip(idx,key)))
    for atom in labels:
        def mass(s):
            return marg(tuple(map(int,s)),tuple(atom[i] for i in map(int,s)))
        def LR(a,b,c=''):
            return mass(a+b+c)*mass(c)/(mass(a+c)*mass(b+c))
        assert LR('1','3')/LR('0','4')==LR('1','3','4')*LR('1','4','0')
        assert LR('2','13')/LR('1','3')==LR('2','1','3')*LR('2','3','1')
        g,x,u,y,z=atom
        assert mass('01234')/mass('0134')==mass('123')/mass('13')
        assert mass('123')/mass('13')==F(K(x,u,2)*K(u,y,3),
                          sum(K(x,j,2)*K(j,y,3) for j in S))
        # 将 0,4 当两处输入，2 为联合输出，公共条件为 1,3。
        assert LR('2','0','134')*LR('2','4','130')==(
            LR('2','04','13')*LR('0','4','132')/LR('0','4','13'))
    # (u,C,E) 非独立，另取乘积只换 E。预测可有零点。
    mu={t:sum(p for (g,x,u,y,z),p in P.items() if t==(u,x,z))
        for t in product(S,repeat=3)}
    a={(u,x):sum(mu[u,x,z] for z in S) for u,x in product(S,repeat=2)}
    b={z:sum(mu[u,x,z] for u,x in product(S,repeat=2)) for z in S}
    q={(x,z):prob([(u+1)*int((u+x+z)%3>0) for u in S]) for x,z in product(S,repeat=2)}
    avg={(u,x):sum(b[z]*q[x,z][u] for z in S) for u,x in product(S,repeat=2)}
    TV=sum(abs(p-a[u,x]*b[z]) for (u,x,z),p in mu.items())/2
    for u,x in product(S,repeat=2):
        assert sum(b[z]*q[x,z][u]/avg[u,x] for z in S)==1
    for t in (F(6,5),F(2),F(3),F(20)):
        bad=[(u,x,z) for u,x,z in mu if q[x,z][u]>t*avg[u,x]]
        assert sum(mu[i] for i in bad)<=1/t+TV
    print('short slit,',len(P),'exact Markov identities, averaged prediction in product law')


def physical():
    x,y=(1/math.tanh(math.pi*j/32) for j in (1,3))
    affinity=4*x*y/(x+y)**2
    assert .759395 < affinity < .759397 and .437929 < affinity**3 < .437931
    assert (F(2)**2/3)**3 == F(64,27)
    for u,v,m,n in product((F(1),F(2,3),F(1,8)),(F(1),F(3,4)),(1,3),(1,7)):
        a,b,c=(m*u**s+n*v**s for s in range(1,4))
        assert a*c-b*b==m*n*u*v*(u-v)**2
    energy=lambda n,l:2*n*math.asinh(math.sin(math.pi/l))
    close(energy(10**6,10**6),2*math.pi)
    assert 2*energy(10**6,10**6)<32 and energy(1000,10**9)<1e-5
    for l in (16,32,128):
        for k in (1,2,l//4):
            t=2*math.pi*k*np.arange(l)/l
            ss, cc = np.sin(t), np.cos(t)
            close(ss**2+cc**2,1.)
            close(np.sum((np.roll(ss,1)-ss)**2)/np.sum(ss**2),4*math.sin(math.pi*k/l)**2)
    close(8*math.sin(math.pi/4)**2,4)
    assert 4*math.sin(math.pi/10**6)**2*math.log(10**6)<1e-8
    assert 2-40*F(1,20)==0
    assert 3*F(5,12)==F(5,4) and 2*F(5,8)==F(5,4)
    print('compact U(1), three colors',f'{affinity:.6f}', f'{affinity**3:.6f}',
          'Maxwell 64/27, two-root and UV checks')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--lean',action='store_true')
    args=parser.parse_args()
    manuscript()
    reflection()
    complex_columns()
    posterior()
    bridge_scan()
    noncommuting_gauge()
    gaussian()
    two_walls()
    projected_spectrum()
    one_slit()
    heat_anchor()
    short_slit()
    physical()
    if args.lean:
        lean()
    print('EX checks pass')


if __name__=='__main__':
    main()
