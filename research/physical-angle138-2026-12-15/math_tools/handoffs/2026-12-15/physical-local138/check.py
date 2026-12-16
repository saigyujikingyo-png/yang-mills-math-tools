"""第138轮 FL 的独立有限核验。用 NumPy 与 SciPy，不写文件。"""
from functools import lru_cache
from itertools import product, combinations
from math import sqrt, pi, exp, log, ceil
from pathlib import Path
import re

import numpy as np
from scipy import sparse
from scipy.linalg import cho_factor, cho_solve, solve, cholesky, solve_triangular
from scipy.sparse.linalg import splu
from scipy.special import ive, roots_chebyu, roots_legendre, logsumexp

rng = np.random.default_rng(13820261216)


def close(x, y, atol=5e-10):
    np.testing.assert_allclose(x, y, rtol=atol, atol=atol)


def norm(v):
    return np.linalg.norm(v)


def docs():
    path = Path(__file__).resolve().parent
    doc = (path / "README.md").read_text(encoding="utf-8")
    tags = re.findall(r"\\tag\{FL(\d+)\}", doc)
    assert tags == [str(i) for i in range(1, 156)]
    for a, b in ((r"\[", r"\]"), (r"\(", r"\)")):
        assert doc.count(a) == doc.count(b)
    for env in ("split", "array", "aligned", "cases"):
        assert doc.count(r"\begin{%s}" % env) == doc.count(r"\end{%s}" % env)
    refs = set(re.findall(r"\]\(([^)]+)\)", doc))
    for url in refs:
        if "://" not in url:
            assert (path / url.split("#")[0]).is_file(), url
    print("文稿", len(tags), "个编号，", len(refs), "项链接")


def nearby_masks():
    cells = list(product((-1, 0, 1), repeat=3))
    checks = []
    for base in product((-1, 0), repeat=3):
        incident = tuple(tuple(x[i]+base[i] for i in range(3))
                         for x in product((0, 1), repeat=3))
        orders = []
        for orientation in product((-1, 1), repeat=3):
            orders.append([(p, q) for p in incident for q in incident
                           if sum(abs(a-b) for a,b in zip(p,q)) == 1
                           and all(o*(a-b) < 1 for a,b,o in zip(p,q,orientation))])
        checks.append(orders)

    @lru_cache(None)
    def examine(mask):
        m = set(mask)
        for orders in checks:
            assert any(all(p in m or q not in m for p,q in pairs) for pairs in orders)
        if not m:
            return False
        reached = {next(iter(m))}
        while True:
            updated = reached | {p for p in m if any(
                sum(abs(a-b) for a,b in zip(p,q)) == 1 for q in reached)}
            if reached == updated:
                break
            reached = updated
        if reached != m:
            return False
        assert any(sum(abs(a) for a in p) == 1 for p in m)
        return True

    nall = nexc = 0
    parents = set()
    for shape in product(range(4, 7), repeat=3):
        for gap in range(2):
            bad = []
            for center in product(*(range(n) for n in shape)):
                def earlier(d):
                    if gap and not 0 <= center[0]+d[0] < shape[0]:
                        return True
                    n = tuple((i+j) % k for i,j,k in zip(center,d,shape))
                    return n[::-1] < center[::-1]
                mask = tuple(d for d in cells if earlier(d))
                if not examine(mask):
                    bad.append(center)
                    parents.add(mask)
                nall += 1
            expected = [(shape[0]-1, 0, 0)]
            if not gap:
                expected += [(0, 0, 0), (0, shape[1]-1, 0), (0, 0, shape[2]-1)]
            assert sorted(bad) == sorted(expected), (shape, gap, bad)
            nexc += len(bad)
    print("邻域与下集", nall, "处，", examine.cache_info().currsize,
          "种掩码，例外", nexc, "处")
    seen = set()
    while parents-seen:
        mask = next(iter(parents-seen))
        seen.add(mask)
        bad = []
        for child in product(range(2),repeat=3):
            def child_earlier(d):
                x = tuple(i+j for i,j in zip(child,d))
                parent = tuple(i//2 for i in x)
                if parent==(0,0,0):
                    return x[::-1]<child[::-1]
                return parent in mask
            sub = tuple(d for d in cells if child_earlier(d))
            if not examine(sub):
                bad.append(child)
                parents.add(sub)
        assert len(bad)==1, (mask,bad)
    print("例外递分闭包",len(seen),"种，每种恰留一只")


def shift(p, i):
    return tuple(v+int(j == i) for j,v in enumerate(p))


def inside(p, lo, hi):
    return all(x <= a <= y for a,x,y in zip(p,lo,hi))


def sites(lo, hi):
    return list(product(*(range(a,b+1) for a,b in zip(lo,hi))))


def edge_cells(lo, hi, boundary=False):
    out = set()
    for p in sites(lo,hi):
        for i in range(4):
            if p[i] >= hi[i]:
                continue
            if not boundary or any(p[j] in (lo[j],hi[j]) for j in range(4) if j != i):
                out.add((p,i))
    return out


def cubical(n):
    points = sites((0,)*4, (n,)*4)
    cells = [[(p,dirs) for p in points for dirs in combinations(range(4), k)
              if all(p[j] < n for j in dirs)] for k in range(4)]
    idx = [{cell: q for q,cell in enumerate(rows)} for rows in cells]
    ds = []
    for k in range(3):
        row, col, val = [], [], []
        for i, (p,dirs) in enumerate(cells[k+1]):
            for j, axis in enumerate(dirs):
                order = dirs[:j]+dirs[j+1:]
                row.extend((i,i))
                col.extend((idx[k][(p,order)], idx[k][(shift(p,axis),order)]))
                val.extend((-(-1)**j, (-1)**j))
        ds.append(sparse.csr_matrix((np.array(val, float),(row,col)),
                   shape=(len(cells[k+1]), len(cells[k]))))
    assert not (ds[1] @ ds[0]).nnz and not (ds[2] @ ds[1]).nnz
    edges = [(p,dirs[0]) for p,dirs in cells[1]]
    return points, edges, cells[2], ds


def build(n=5):
    points, edges, faces, (d0,d1,d2) = cubical(n)
    ids = {e:i for i,e in enumerate(edges)}
    qwall = edge_cells((0,)*4,(n,)*4,True)
    a,b = (1,)*4,(4,)*4
    local = edge_cells(a,b)
    wall = edge_cells(a,b,True)
    def slice_cells(lo,hi):
        return edge_cells((2,)+lo,(2,)+hi)
    P = slice_cells((1,1,1),(2,4,4))
    A = slice_cells((2,2,2),(3,3,3)) - P
    Y = wall - P
    assert not (A & Y) and not ((P | A | Y) - local)

    parent = {x:x for x in points}
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    tree = set()
    def add(E):
        for e in sorted(E):
            p,k = e
            u, v = find(p), find(shift(p,k))
            if u != v:
                tree.add(e)
                parent[u] = v

    def connected(E):
        vertices = {p for p,k in E} | {shift(p,k) for p,k in E}
        assert len(E & tree) == len(vertices)-1

    spatial_zero = {e for e in edges if e[0][0]==2 and e[1]!=0}
    for E in (P,A,Y&spatial_zero,Y,local,qwall&spatial_zero,qwall,
              spatial_zero,edges):
        add(E)
    for E in (P, P|A, P|Y, P|A|Y, local, qwall):
        connected(E)
    assert len(tree) == len(points)-1
    ids_of = lambda es: np.array(sorted(ids[e] for e in es), dtype=int)
    inner = set(edges) - qwall - tree
    free = ids_of(inner)
    P0, A0, Y0 = (ids_of(G-tree) for G in (P,A,Y))
    p,a0,y = (np.searchsorted(free, x) for x in (P0,A0,Y0))
    R = d1[:,free].tocsc()
    K = (R.T @ R).toarray()
    factor = cho_factor(K)
    # 大盒边界和内盒的线性条件模型
    fixed = ids_of(qwall-tree)
    x = np.zeros(len(edges))
    x[fixed] = rng.normal(size=len(fixed))
    x[free] = -cho_solve(factor, R.T @ (d1 @ x))
    m = d1 @ x
    close(R.T @ m,0)
    close(d2 @ m,0)
    faceidx = {f:i for i,f in enumerate(faces)}
    for (u,dirs), ix in faceidx.items():
        if not all(0 < u[i] < n-int(i in dirs) for i in range(4)):
            continue
        plus = sum(m[faceidx[(shift(u,i),dirs)]] for i in range(4))
        minus = sum(m[faceidx[(tuple(v-int(j == i) for j,v in enumerate(u)),dirs)]]
                    for i in range(4))
        close(8*m[ix], plus+minus)

    base = np.arange(len(free))
    I = np.setdiff1d(base,p)
    J = np.setdiff1d(I,y)
    ia,iy,ja = np.searchsorted(I,a0),np.searchsorted(I,y),np.searchsorted(J,a0)
    def cols(index, ci):
        return solve(K[np.ix_(index,index)], np.eye(len(index))[:,ci], assume_a='pos')

    ci = cols(I,np.r_[ia,iy])
    mg = ci[np.r_[ia,iy]]
    C, Z, G = mg[:len(ia),:len(ia)], mg[:len(ia),len(ia):], mg[len(ia):,len(ia):]
    cg = cho_factor(G)
    reg = cho_solve(cg,Z.T).T
    S = cols(J,ja)[ja]
    close(C - reg @ Z.T, S)
    L = cholesky(S,lower=True)
    whitener = lambda v: solve_triangular(L,v,lower=True)
    Lc = cholesky(C,lower=True)
    Ly = cholesky(G,lower=True)
    canon = solve_triangular(Lc,reg @ Ly,lower=True)
    corr = np.linalg.svd(canon,compute_uv=False)
    assert 0 < corr.max() < 1
    T = whitener(reg @ Ly)
    close(np.sum(T*T), np.sum(corr**2/(1-corr**2)))
    # Q 的全部外部弦不会进入给定 P,Y 的中心盒回归
    act = np.searchsorted(free, ids_of((local-wall-tree)-P))
    extra = np.setdiff1d(J,act)
    assert len(extra)>0
    close(K[np.ix_(act,extra)],0)
    close((R[:,act].T @ d1[:,fixed]).toarray(),0)
    aa = np.searchsorted(act,a0)
    S_local = cols(act,aa)[aa]
    close(S_local,S)

    def regress(mu,obs,val,idx):
        return (mu[idx]-solve(K[np.ix_(idx,idx)], K[np.ix_(idx,obs)] @
            (val-mu[obs]),assume_a='pos'))
    def local_mean(pv,yv):
        r = K[np.ix_(act,p)] @ pv + K[np.ix_(act,y)] @ yv
        return -solve(K[np.ix_(act,act)],r,assume_a='pos')[aa]

    xu = x.copy()
    xu[free] += solve_triangular(cholesky(K,lower=False), rng.normal(size=len(free)))
    obs = xu[P0]
    mx = regress(x[free],p,obs,I)
    val = local_mean(obs,xu[Y0])
    close(local_mean(obs,mx[iy]),mx[ia])
    close(val-mx[ia],reg @ (xu[Y0]-mx[iy]))

    # 从已给磁面最小二范重建一个调和均值
    Pfaces = np.array([j for j in range(len(faces)) if set(d1.indices[
        d1.indptr[j]:d1.indptr[j+1]]).issubset(set(ids_of(P)))])
    assert len(Pfaces)>2
    Hcols = ids_of(set(edges)-tree)
    Hall = d1[:,Hcols].tocsc()
    Rall = splu((Hall.T @ Hall).tocsc())
    moment = np.zeros((len(faces),3))
    moment[Pfaces] = rng.normal(size=(len(Pfaces),3))/len(Pfaces)
    Bm = Hall @ Rall.solve(Hall.T @ moment) - R @ cho_solve(factor,R.T @ moment)
    close(R.T @ Bm,0)
    close(d2 @ Bm,0)
    hhat = Bm @ np.linalg.lstsq(moment.T @ Bm, moment.T @ (d1 @ xu), rcond=1e-12)[0]
    close(moment.T @ hhat,moment.T @ (d1 @ xu))
    xh = np.zeros(len(edges))
    xh[Hcols] = Rall.solve(Hall.T @ hhat)
    close(d1 @ xh,hhat)
    mean0 = regress(xh[free],p,obs,I)
    close(local_mean(obs,mean0[iy]),mean0[ia])
    delta = whitener(val-local_mean(obs,mean0[iy]))
    close(delta, T @ solve_triangular(Ly, xu[Y0]-mx[iy],lower=True)
          + whitener(mx[ia]-mean0[ia]))
    # 固定 A 增加的最小能量，换前缀预报壁后只改平移量
    def increment(yv):
        z = np.zeros(len(edges))
        z[P0], z[Y0] = obs, yv
        z[free[act]] = -solve(K[np.ix_(act,act)],R[:,act].T@(d1@z),assume_a='pos')
        before = norm(d1 @ z)**2
        other = np.setdiff1d(act,a0)
        z[A0] = xu[A0]
        z[free[other]] = 0
        z[free[other]] = -solve(K[np.ix_(other,other)], R[:,other].T@(d1@z),assume_a='pos')
        return norm(d1 @ z)**2-before
    u = whitener(xu[A0]-val)
    close(increment(xu[Y0]),u@u)
    close(increment(mean0[iy]),(u+delta)@(u+delta))
    close(increment(mean0[iy])-increment(xu[Y0]), 2*u@delta+delta@delta)

    # 自由 Hodge 势减去 P 上的点梯度，再按面检查截断公式
    Floc = np.array([j for j,(v,dirs) in enumerate(faces)
                  if inside(v,a,b) and all(v[i]<b[i] for i in dirs)])
    pts = {s:i for i,s in enumerate(points)}
    vi = np.array([pts[t] for t in sites(a,b)])
    ee = ids_of(local)
    d = d0[ee][:,vi].toarray()
    curl = d1[Floc][:,ee]
    close(curl @ d,0)
    z = np.zeros(len(edges))
    z[free[I]] = ci[:,len(ia):] @ rng.normal(size=len(y))
    F = d1 @ z
    close(R[:,act].T @ F, 0)
    close(z[ids_of(P)],0)
    phi = np.zeros(len(vi))
    phi[1:] = solve(d[:,1:].T@d[:,1:],d[:,1:].T @ z[ee], assume_a='pos')
    a0free = z[ee]-d @ phi
    close(d.T @ a0free,0)
    close(curl @ a0free,F[Floc])
    ipt = {p:i for i,p in enumerate(sites(a,b))}
    ext = np.array([phi[ipt[(2,min(p[1],2),p[2],p[3])]] for p in sites(a,b)])
    pot = a0free + d @ ext
    close(pot[np.searchsorted(ee,ids_of(P))],0)
    chi = np.array([float(edges[i] not in wall) for i in ee])
    ep = np.asarray([max(chi[el.indices]) for el in curl])
    h = chi**2*pot
    Ftest = curl @ h
    close(Ftest @ F[Floc],0)
    close((ep*F[Floc])@(ep*F[Floc]), (ep**2*F[Floc]-Ftest)@F[Floc])
    # 回到同一个树规以检查 A 弦
    def regauge(w):
        tt = np.searchsorted(ee,ids_of(local&tree))
        val = np.zeros(len(vi))
        val[1:] = solve(d[tt,1:],w[tt])
        return w-d @ val
    close(regauge(h)[np.searchsorted(ee,A0)],z[A0])
    # FL139 额外给中片所有盒外弦，检验新条件中的传递及给定方向的响应。
    outside = ids_of(spatial_zero - local - tree - qwall)
    assert len(outside)>0
    ext = np.searchsorted(free,outside)
    II = np.setdiff1d(I,ext)
    jj = np.searchsorted(II,a0)
    Cext = cols(II,jj)[jj]
    yy = np.searchsorted(II,y)
    Gext = cols(II,yy)[yy]
    Wext = whitener(reg @ cholesky(Gext,lower=True))
    close(Cext-reg@Gext@reg.T,S)
    ss = np.linalg.svd(Wext,compute_uv=False)
    assert ss[-1]>0 and np.all(ss<=np.linalg.svd(T,compute_uv=False)+1e-10)
    fix = ids_of(tree)
    gau = splu(d0[fix,1:].tocsc())
    def restore(z_):
        return z_-d0[:,1:]@gau.solve(z_[fix])
    h0 = np.zeros(len(edges))
    for k_,(v_,i_) in enumerate(edges):
        if edges[k_] in local and i_==3:
            h0[k_] = v_[2]-2.5
    harm = restore(h0)
    close(R[:,act].T @ (d1@harm),0)
    close(local_mean(harm[P0],harm[Y0]),harm[A0])
    stream = d1[faceidx[((2,3,2,2),(2,3))]].toarray()[0]
    close(d0.T@stream,0)
    assert all(edges[k_] in A for k_ in np.flatnonzero(stream))
    h1 = h0.copy()
    h1[ids_of(spatial_zero)] = stream[ids_of(spatial_zero)]
    test = restore(h1)
    close(test[np.r_[P0,outside]],0)
    assert norm(local_mean(test[P0],test[Y0]))>1e-7
    print("加给盒外",len(ext),"根弦后的传递奇异值",np.round(ss,7))
    print("四维外盒",len(points),"点",len(edges),"边",len(faces),"面，自由弦",len(free))
    print("P,A,Y 弦数",len(p),len(a0),len(y),"最大条件相关 %.8f，传递平方和 %.8f" %
          (corr.max(), np.sum(T*T)))
    return points,edges,faces,tree,d1


def qmul(x,y):
    x,y = np.broadcast_arrays(x,y)
    r,s = x[...,0:1],y[...,0:1]
    u,v = x[...,1:],y[...,1:]
    return np.concatenate((r*s-np.sum(u*v,axis=-1,keepdims=True),
                           r*v+s*u+np.cross(u,v)),axis=-1)


def qi(x):
    return np.asarray(x)*np.array([1.,-1.,-1.,-1.])


def qexp(x):
    t = np.linalg.norm(x,axis=-1,keepdims=True)
    return np.concatenate((np.cos(t),np.sinc(t/np.pi)*x),axis=-1)


def qlog(u):
    v = u[...,1:]
    s = np.linalg.norm(v,axis=-1,keepdims=True)
    return v*np.arctan2(s,u[...,0:1])/np.maximum(s,1e-30)


def su2_tree(points,edges,faces,tree,d1):
    ids = {e:i for i,e in enumerate(edges)}
    pts = {s:i for i,s in enumerate(points)}
    src = np.array([pts[p] for p,j in edges])
    dst = np.array([pts[shift(p,j)] for p,j in edges])
    z = rng.normal(size=(len(edges),3))/4
    z[[ids[e] for e in tree]] = 0
    root = pts[(2,1,1,1)]
    g = rng.normal(size=(len(points),4))
    g /= np.linalg.norm(g,axis=1)[:,None]
    adj = [[] for _ in points]
    for e in tree:
        i = ids[e]
        adj[src[i]].append((dst[i],i,1))
        adj[dst[i]].append((src[i],i,-1))
    face = np.array([[ids[(p,i)],ids[(shift(p,i),j)],
                      ids[(shift(p,j),i)],ids[(p,j)]] for p,(i,j) in faces])

    def wilson(u):
        a,b,c,d = (u[v] for v in face.T)
        return qmul(qmul(a,b),qi(qmul(d,c)))

    err = []
    for beta in (64.,256.,1024.,4096.):
        u = qexp(z/sqrt(beta))
        v = qmul(qmul(qi(g[src]),u),g[dst])
        h = np.zeros_like(g)
        h[root,0] = 1
        stack = [root]
        while stack:
            i = stack.pop()
            for j,k,sign in adj[i]:
                if norm(h[j]) > .5:
                    continue
                h[j] = qmul(h[i],v[k] if sign==1 else qi(v[k]))
                stack.append(j)
        close(h,qmul(qi(g[root]),g))
        re = qmul(qmul(h[src],v),qi(h[dst]))
        close(re,qmul(qmul(qi(g[root]),u),g[root]))
        close(qlog(re)*sqrt(beta),
              qmul(qmul(qi(g[root]),np.c_[np.zeros(len(z)),z]),g[root])[:,1:])
        p = wilson(u)
        close(np.linalg.norm(p,axis=1),1)
        close(wilson(v)[:,0],p[:,0])
        close(beta*np.sum(1-p[:,0]),beta/2*norm(p-np.array([1,0,0,0]))**2)
        residual = sqrt(beta)*(p-np.array([1,0,0,0])) - np.c_[np.zeros(len(p)),d1@z]
        sup = np.linalg.norm(z,axis=1).max()
        assert norm(residual) <= 18*sqrt(len(p))*sup**2/sqrt(beta)
        err.append(norm(residual))
        haar = 2*np.log(np.sinc(np.linalg.norm(z,axis=1)/(pi*sqrt(beta))))
        assert np.max(haar) <= 1e-12 and -haar.sum() < np.sum(z*z)/beta
    for a,b in zip(err,err[1:]):
        assert 1.95 < a/b < 2.05
    print("群树规、非交换面及共同旋转",len(faces)*len(err),"项，二次余项二范",
          np.round(err,5))


def su2_slab():
    # 邻接的两个活动空间键，第三层键为壁，其余原边固定为一。
    # 第一个活动键有5个额外单位钉，第二个有4个。Haar方向沿第一轴。
    u,uw = roots_chebyu(256)
    v,vw = roots_legendre(80)
    w = np.outer(uw*2/pi,vw/2).reshape(-1)
    x = np.repeat(u,len(v))
    z = np.multiply.outer(np.sqrt(1-u*u),v).reshape(-1)
    close(w.sum(),1)
    close(w @ x,0)
    close(w @ (z*z),.25)
    def logZ(t):
        return t+np.log(2*ive(1,t)/t)

    close([logsumexp(np.log(uw*2/pi)+u*t) for t in (1,10,100)],
          logZ(np.array([1,10,100])))
    def law(beta,ang):
        # |a + y + 4e_0|^2=18+2a·y+8(a_0+y_0)
        c,s = np.cos(ang),np.sin(ang)
        t = beta*np.sqrt(18+2*(x*c+z*s)+8*(x+c))
        val = np.log(w) + 5*beta*x + logZ(t)
        return val-logsumexp(val)

    limit, vals = 4.5**2/210, []
    for beta in (20.,60.,180.,540.,1080.):
        lp,lq = law(beta,4.5/sqrt(beta)),law(beta,0.)
        p,q = np.exp(lp),np.exp(lq)
        R = lp-lq
        idx = np.argsort(R)
        # 若 D'<=D 则通过概率 exp(D'-D)，若 D'>D 则为一
        sp = np.cumsum(p[idx])
        sq = np.cumsum(q[idx][::-1])[::-1]
        prob = np.zeros_like(p)
        prob[idx] = np.exp(-R[idx])*sp+np.r_[sq[1:],0]
        assert (prob > 0).all()
        X = -np.log(prob)
        J, tv = (p-q)@R, np.abs(p-q).sum()/2
        assert min(X) >= -5e-10 and min(X-R)>= -5e-10
        assert p@X <= J+sqrt(J/2) and tv <= sqrt((p@R)/2)
        assert np.max(X-np.maximum(R,0)+q@R) <= 1/exp(1)+1e-8
        for i in np.linspace(0,len(p)-1,11,dtype=int):
            close(q@np.exp(np.minimum(0,R-R[i])),prob[i],5e-9)
        vals.append((J,p@X,tv))
    assert abs(vals[-1][0]-limit)<8e-4
    assert abs(vals[-1][0]-limit)<abs(vals[0][0]-limit)/20
    print("双键真 Haar 积分，5 组，末组 J、E X、TV",
          np.round(vals[-1],8),"线性极限 %.8f"%limit)


def moments():
    # 空间帽截矩阵。闭式检验一维 Newton 余量和采样矩良定性。
    d = 3
    ntested = 0
    from math import comb
    for w in (12,24,48):
        t = np.arange(w+1)/w
        chi = (np.maximum(0,1-3*np.abs(t-.5)))**2
        M = np.stack([chi*t**k/w for k in range(d+1)])
        B = np.array([t**k for k in range(d+1)])
        gram = M @ B.T
        assert np.linalg.eigvalsh(gram).min()>1.e-8
        # 给任意多项式系数后反演加权矩
        c = rng.normal(size=d+1)
        close(np.linalg.solve(gram,M@(B.T@c)),c,5e-9)
        for _ in range(20):
            h = np.cumsum(rng.normal(size=w+1))
            for n in range(w+1):
                a = sum(comb(n,k)*np.diff(h,k)[0] for k in range(d+1))
                assert abs(h[n]-a) <= comb(n,d+1)*np.abs(np.diff(h,d+1)).max()+2e-10
                ntested += 1
    # 以有限维投影检查误差不能因还原为相容壁而放大
    tests = 0
    for n in (2,4,9):
        A = rng.normal(size=(n,2*n))
        u,s,_ = np.linalg.svd(A,full_matrices=False)
        for _ in range(80):
            b = rng.normal(size=2*n)
            b /= max(norm(b),1)
            z = A@b
            test = rng.normal(size=n)*3
            y = u.T@test
            def objective(t):
                return np.sum((y*s/(s*s+t))**2)-1
            if objective(0)>0:
                lo,hi = 0.,1.
                while objective(hi)>0:
                    hi *= 2
                for _ in range(80):
                    mid = (lo+hi)/2
                    if objective(mid)>0:
                        lo=mid
                    else:
                        hi=mid
                y = y*s*s/(s*s+hi)
            v = u@y
            assert norm(v-z)<=norm(test-z)+5e-11
            assert norm(np.linalg.lstsq(A,v,rcond=None)[0])<=1+5e-11
            tests += 1
    print("矩阵及 Newton 余量",ntested,"项，相容壁椭球投影",tests,"项")


def contact():
    # 三个半移轨道，奇块三条边的符号不能由顶点反号同时消去。
    B = .58*np.eye(3)+.42/3
    D = .34*np.eye(3)+.074*np.array([[0,1,1],[1,0,-1],[1,-1,0]])
    T = np.block([[B+D,B-D],[B-D,B+D]])/2
    U = np.roll(np.arange(6),3)
    close(T.sum(axis=1),1)
    assert np.linalg.eigvalsh(T).min()>0 and T.min()>0
    N = 6
    tr = [np.linalg.matrix_power(T,j) for j in range(N+1)]
    diff = [h-h[:,U] for h in tr]
    L = [np.maximum(v,0) for v in diff]
    for i in range(1,N):
        for j in range(1,N+1-i):
            A = L[i]@L[j]
            assert (A >= L[i+j]-2e-14).all()
            close(A-A[:,U],diff[i+j])
    M = np.array([np.trace(h)/2 for h in diff])
    K = np.trace(tr[N])
    R = M[3]/M[6]
    allp = np.indices((6,)*N).reshape(N,-1)
    rho = np.prod(T[allp,np.roll(allp,-1,axis=0)],axis=0)/K
    close(rho.sum(),1)
    X = [None]+[L[t]/tr[t] for t in range(1,N+1)]
    def score(i,j):
        return X[j-i][allp[i],allp[j%N]]
    s = score(0,3)*score(3,6)
    m = rho@s
    close(m,2*M[6]/K)
    tau = rho*s/m
    q = tau.copy()
    C = np.zeros_like(q)
    seen = [(0,3),(3,6)]
    allrows = set(seen)
    free = None
    shortpay = np.zeros_like(q)
    maxgain = 0
    for i,k,j in ((0,1,3),(3,5,6),(1,2,3),(3,4,5)):
        x = score(i,j)
        b = ((L[k-i]@L[j-k])/tr[j-i])[allp[i],allp[j%N]]
        alive = q>0
        assert np.all(b>=x-1e-15)
        maxgain = max(maxgain,np.max((b-x)[alive]))
        C[alive] += np.log(b[alive]/x[alive])
        if j-i<=2:
            if free is None:
                free = q.copy()
            shortpay[alive] += np.log(b[alive]/x[alive])
        multiplier = score(i,k)*score(k,j)
        q[alive] *= multiplier[alive]/b[alive]
        close(q.sum(),1)
        seen.remove((i,j))
        seen.extend(((i,k),(k,j)))
        allrows.update(((i,k),(k,j)))
        A = np.prod([score(l,r) for l,r in seen],axis=0)
        ids = q>0
        close(q[ids]/rho[ids],A[ids]*np.exp(-C[ids])/m)
        assert q[ids]@np.expm1(C[ids]-np.log(A[ids]))<=(1-m)/m+1e-10
        close(q[ids]/tau[ids],A[ids]*np.exp(-C[ids])/s[ids])
        cost = q[ids]@(np.log(q[ids]/tau[ids])+C[ids]-np.log(A[ids]))
        close(cost, -tau[s>0] @ np.log(s[s>0]))
        assert cost<=2*log(R)+1e-10 and tau[ids] @ ((q[ids]/tau[ids])**1.5)<=R+1e-10
    assert maxgain>1e-5
    ids = q>0
    qa = q[ids]
    # FL150–151 在首次出现时去掉 x 因子。所有短父换回普通桥。
    rhs = 0.
    lhs = 0.
    for i,j in sorted(allrows):
        l = j-i
        w = tr[l][allp[i],U[allp[j%N]]]/tr[l][allp[i],allp[j%N]]
        close(rho@w,1-m)
        local = rho@np.minimum(w,1)/m
        charged = qa@(1/score(i,j)[ids]-1)
        assert charged<=local+1e-12
        if l<=2:
            rhs+=local
            lhs+=charged
    kl = qa@np.log(qa/free[ids])
    assert kl>=-1e-15 and kl+qa@shortpay[ids]<=lhs+1e-10<=rhs+2e-10
    close((1+1/27-2/8)/(2-1/8),34/81)
    print("整树短父改回真桥 KL %.8f，加费用 %.8f，截断和上界 %.8f" %
          (kl,kl+qa@shortpay[ids],rhs))
    def rec(tree):
        if len(tree)==2 and isinstance(tree[0], int):
            i,j = tree
            a = -np.log(score(i,j)[ids])
            return i,j,a,a*a,a,np.expm1(a/2),np.zeros_like(a)
        i,k,r0,r1,r2,r3,r4 = rec(tree[0])
        l,j,s0,s1,s2,s3,s4 = rec(tree[1])
        assert k==l
        a = -np.log(s[ids] if (i,j)==(0,6) else score(i,j)[ids])
        r = np.maximum(a*a,r1+s1)
        maxa = np.maximum(a,np.maximum(r2,s2))
        F = np.expm1(a/2)
        cross = r4+s4+r1*s1
        assert np.all(r*r<=maxa**4+3*cross+1e-9)
        F1, F2 = np.expm1(r0/2),np.expm1(s0/2)
        return i,j,a,r,maxa,r3+s3+F1*F2,cross
    tree = (((0,1),((1,2),(2,3))),(((3,4),(4,5)),(5,6)))
    _,_,a,r,maxa,S,cross = rec(tree)
    assert qa@S<=R-1+1e-9 and qa@r<=1024*(min(R,1/sqrt(m))-1)
    pair=6*allp[0,ids]+allp[3,ids]
    checks=0
    for k in np.unique(pair):
        h = pair==k
        w = qa[h]/qa[h].sum()
        u = a[h][0]
        assert w@r[h]<=1024*np.expm1(u/2)
        for t in np.unique(np.sqrt(r[h])):
            assert w[np.sqrt(r[h])>=t-1e-12].sum()<=u/t+5e-10
            checks+=1
    for u,v,t in [(1,2,4),(3,4,10),(.1,.2,.4)]:
        b = sqrt(t*t-v*v)
        def I(x):
            return -sqrt(t*t-x*x)/(t*t*x)
        f = u/b+u*v*(I(b)-I(u))
        close(f,(u*b+v*sqrt(t*t-u*u))/(t*t))
        assert f <= (u+v)/t
    close(4*128+(768+3*1024**2)/128**2,704.046875)
    print("LO 定向复核",len(qa),"条正权树路，",checks,"个条件尾门槛，最大 b-x %.6f"%maxgain)


def sweep():
    T = np.array([[.69,.045,.18,.085],
                  [.045,.69,.085,.18],
                  [.18,.085,.68,.055],
                  [.085,.18,.055,.68]])
    U = np.array([1,0,3,2])
    close(T[U][:,U],T)
    assert np.linalg.eigvalsh(T).min()>0
    length = 8
    n = length//2
    paths = np.indices((4,)*length).reshape(length,-1)
    p = np.prod(T[paths,np.roll(paths,-1,axis=0)],axis=0)
    p /= p.sum()
    @lru_cache(None)
    def label(removed):
        z = np.zeros(len(p),int)
        for k in range(length):
            if k not in removed:
                z = z*4 + paths[k]
        return z
    def P(h,*drop):
        z = label(tuple(sorted(drop)))
        return (np.bincount(z,p*h)/np.bincount(z,p))[z]
    def Q(h,i):
        return h-P(h,i)
    def squared(h):
        return p @ (h*h)
    def energy(h, I=range(length)):
        return sum(squared(Q(h,i)) for i in I)
    Tn = np.linalg.matrix_power(T,n)
    f = np.maximum(0,1-Tn[:,U]/Tn)
    ft = [f[paths[i],paths[i+n]] for i in range(n)]
    m = squared(ft[0])
    Z = np.mean(ft,axis=0)
    b = 20.
    ys=[]
    for i,g in enumerate(ft):
        x,y = i,i+n
        u = P(g,x,y)
        v = P(g,x)+P(g,y)-2*u
        a = g-u-v
        h = u+v/(1+1/b)+a/(1+2/b)
        close(g,h+(Q(h,x)+Q(h,y))/b)
        assert h.min()>=-1e-10 and h.max()<=1+1e-10
        close(p@h,p@g)
        ys.append(h)
    Y=np.mean(ys,axis=0)
    for k in (0,1):
        I=tuple(range(k,length,2))
        O=tuple(range(1-k,length,2))
        z=np.mean(ft[k::2],axis=0)
        h=np.mean(ys[k::2],axis=0)
        close(z,h+sum(Q(h,i) for i in I)/b)
        close(squared(z-P(z,*I)),sum(squared(t-P(t,*I)) for t in ft[k::2])/4)
        assert energy(h,O)<=energy(h,I)+1e-11
        assert energy(h,I)<=b/4*squared(z-P(z,*I))+1e-12
    F=Y+m
    norm2=squared(F)
    pi0=p*F**2/norm2
    ent=pi0 @ np.log(pi0/p)
    assert -2*log((p@F)/sqrt(norm2))<=ent+1e-11<=log((1+m)**2/norm2)+1e-10
    nblocks=0
    for w in (1,2,3):
        for i in range(length):
            D=tuple(sorted((i+k)%length for k in range(w)))
            z=label(D)
            rp=np.bincount(z,p)
            sp=np.bincount(z,pi0)
            lp=np.log(pi0/p)-np.log(sp[z]/rp[z])
            J=pi0@lp-(sp[z]/rp[z]*p)@lp
            lF=2*np.log(F)
            sym=(pi0@lF-p@(P(F**2,*D)*P(lF,*D))/norm2)
            close(J,sym)
            assert -1e-12<=J<=(4+2*log(F.max()/F.min()))*squared(F-P(F,*D))/norm2+1e-11
            assert squared(Y-P(Y,D[0]))<=squared(Y-P(Y,*D))+1e-11
            nblocks+=1
    # 真分段斜率上端及几何平移块总速率
    nslopes=0
    for H0 in (1.,10.,100.,500.):
        m0=exp(-H0)
        for j in (1,2,5,13):
            L=[1+H0]
            for _ in range(j):
                L.append(1+log(L[-1]))
            delta=.3/j
            alphas=np.r_[np.reciprocal(np.sqrt(L[:-1])),1.]
            def g(x):
                return m0+sum(alpha*min(delta,max(0.,x-i*delta))
                              for i,alpha in enumerate(alphas[:-1]))+max(x-.3,0.)
            for i in range(4*j+3):
                v=i*delta/4
                u=v+delta/2
                a1,a2=g(u),g(v)
                J=(a1*a1-a2*a2)*2*log(a1/a2)
                assert J<=10*L[-1]*(u-v)**2
                nslopes+=1
    degree=0
    for r,w in ((1,1),(1,3),(2,2),(2,5)):
        boxes=[]
        for t,x in product(range(8),range(5)):
            boxes.append({((t+i)%8,(x+j)%5) for i,j in product(range(r),range(w))})
        v=r*w
        for B in boxes:
            touches={((t+u)%8,(x+d)%5) for t,x in B for u,d in product(range(-1,2),repeat=2)}
            degree=max(degree,sum(bool(touches&C) for C in boxes)/v)
            assert not all(any(t%(2*r)==i for t,x in B) for i in (0,r))
    assert degree<=9
    print("SW 两组预解",len(p),"条路径，",nblocks,"次双向 KL，",nslopes,"次变斜率")


def cylinder(R,ns,theta):
    shape = (R,*ns)
    points = list(product(*(range(n) for n in shape)))
    cells = [[(p,dirs) for p in points for dirs in combinations(range(4),k)
              if all(j==0 or p[j]+1<shape[j] for j in dirs)] for k in range(4)]
    idx = [{item:i for i,item in enumerate(rows)} for rows in cells]
    def step(p,j):
        return tuple((x+(a==j))%n for a,(x,n) in enumerate(zip(p,shape)))
    ds = []
    for k in range(3):
        rr,cc,vv = [],[],[]
        for i,(p,J) in enumerate(cells[k+1]):
            for a,j in enumerate(J):
                rem = J[:a]+J[a+1:]
                val = np.exp(1j*theta) if j==0 and p[0]==R-1 else 1
                rr.extend([i,i])
                cc.extend([idx[k][(p,rem)],idx[k][(step(p,j),rem)]])
                vv.extend([-(-1)**a,(-1)**a*val])
        ds.append(sparse.csr_matrix((vv,(rr,cc)),shape=(len(idx[k+1]),len(idx[k]))))
    d0,d1,d2 = ds
    assert not (d1@d0).nnz and not (d2@d1).nnz
    # 先走时间，再走三条空间轴。另固定原点的时间缝键。
    keep = np.array([any(p[j+1:]) for p,(j,) in cells[1]])
    assert (~keep).sum()==len(points)
    a = d1[:,keep]
    gram = (a.getH()@a).toarray()
    fact = cholesky(gram,lower=True)
    logdet = 2*np.log(fact.diagonal().real).sum()
    inv = cho_solve((fact,True),np.eye(len(gram)))
    assert max(inv.diagonal().real)<=sum(ns)
    # 直接用自由端点空间频率与扭转角计算所得锚定行列式。
    expected = 0.
    for k in product(*(range(n) for n in ns)):
        if not any(k):
            continue
        x = pi*np.array(k)/np.array(ns)
        co = 1+2*np.sum(np.sin(x/2)**2)
        w = np.arccosh(co)
        argument = 2*(np.cosh(R*w)-np.cos(theta))
        close(argument,np.prod(2*(co-np.cos((2*pi*np.arange(R)+theta)/R))))
        expected += (sum(v>0 for v in k)-1)*log(argument)
    close(logdet,expected)
    # 任意边界调和中心的闭性和内部 Laplace 方程。
    spatial = range(1,4)
    interior = np.array([not any(i not in dirs and p[i] in (0,shape[i]-1)
                                 for i in spatial) for p,dirs in cells[1]])
    v = d1[:,interior].toarray()
    F = d1@(rng.normal(size=d1.shape[1])+1j*rng.normal(size=d1.shape[1]))
    F -= v@np.linalg.lstsq(v,F,rcond=None)[0]
    close(d2@F,0)
    close((d1.getH()@F)[interior],0)
    H = d1@(d1.getH()@F)+d2.getH()@(d2@F)
    for p,dirs in cells[2]:
        if not all(0<p[j] and p[j]+(j in dirs)+1<shape[j] for j in spatial):
            continue
        i = idx[2][(p,dirs)]
        close(H[i],0)
        q = 8*F[i]
        for j in range(4):
            for sign in (-1,1):
                r = list(p)
                r[j]+=sign
                mult = 1
                if not j and r[0]%R!=r[0]:
                    mult = np.exp(1j*theta*sign)
                    r[0]%=R
                q -= mult*F[idx[2][(tuple(r),dirs)]]
        close(q,H[i])
    # 直接以 SU(2) 绕圈元素验算缝上旋度的一阶项。
    edges = idx[1]
    fidx = np.array([[edges[(p,(i,))],edges[(step(p,i),(j,))],
                      edges[(step(p,j),(i,))],edges[(p,(j,))]] for p,(i,j) in cells[2]])
    seam = np.array([j==0 and p[0]==R-1 for p,(j,) in cells[1]])
    z = rng.normal(size=(len(edges),3))
    z[~keep] = 0
    h = qexp(np.array([0.,0.,theta/2]))
    def mc(t):
        u = qexp(t*z)
        u[seam] = qmul(u[seam],h)
        a,b,c,d = [u[j] for j in fidx.T]
        return qmul(qmul(a,b),qi(qmul(d,c)))[:,1:]
    eps=1e-5
    y = (mc(eps)-mc(-eps))/(2*eps)
    close(y[:,0]+1j*y[:,1],d1@(z[:,0]+1j*z[:,1]),2e-8)
    return logdet,len(gram)


def twist_tests():
    count = rows = 0
    intervals = []
    for R,ns in ((2,(3,3,3)),(3,(4,3,3)),(4,(3,4,3)),(4,(4,4,4))):
        values = []
        for theta in (0.,.01,.87,pi):
            v,n = cylinder(R,ns,theta)
            values.append(v)
            count += 1
            rows += n
        assert np.all(np.diff(values)>0)
        intervals.append(round(values[-1]-values[0],6))
    print("绕圈原场、调和方程与行列式",count,"组，弦",rows,"列，首末对数差",intervals)


def trace_tests():
    # 每个空间格点两种独立比特，一个作中心反号，时间核正、半正定。
    n = 7
    x = np.arange(n)
    K = np.exp(1.7*(np.cos(2*pi*(x[:,None]-x[None,:])/n)-1))
    K /= K.sum(axis=1)[:,None]
    C = np.array([[.88,.12],[.12,.88]])
    T = np.kron(K,C)
    N = 2*n
    assert np.linalg.eigvalsh(T).min()>0
    powers = [np.linalg.matrix_power(T,j) for j in range(61)]
    traces = np.trace(np.array(powers),axis1=1,axis2=2)
    f = np.log(traces)
    assert min(np.diff(f,n=2))>=-5e-13
    tests = 0
    for m in (1,2,3,5):
        heat = powers[m]**2/traces[2*m]
        g = heat.sum(axis=1)
        prod = np.outer(g,g)
        affinity = np.sqrt(heat*prod).sum()
        close(affinity,np.sqrt(g)@powers[m]@np.sqrt(g)/sqrt(traces[2*m]))
        I = np.sum(heat*np.log(heat/prod))
        assert f[2*m]-1e-12<=-2*log(affinity)<=I+1e-12
        for R in (3*m,4*m,9*m):
            p = powers[m]*powers[R-m]/traces[R]
            q = np.diag(powers[R-m])/traces[R-m]
            rn = p.sum(axis=1)
            prod = np.outer(rn,rn)
            I = np.sum(p*np.log(p/prod))
            bound = min(3*f[2*m],f[2*m]+2*(f[R-m]-f[R]))
            assert I<=log(np.sum(p*p/np.outer(q,q)))+1e-12<=bound+2e-12
        tr = np.zeros((n,2))
        for k,chi in product(range(n),range(2)):
            move = (np.arange(N)[:,None]//2+k)%n*2
            shift = move[:,0]+((np.arange(N)+chi)%2)
            tr[k,chi] = np.trace(powers[2*m][:,shift])/traces[2*m]
            close(tr[k,chi],np.sqrt(heat*heat[:,shift]).sum())
            a,b = powers[m],powers[m][:,shift]
            accepted = np.minimum(a*a,a*b).sum()/traces[2*m]
            assert tr[k,chi]/2-1e-12<=accepted<=tr[k,chi]+1e-12
            close(accepted,np.minimum(b*b,a*b).sum()/traces[2*m])
            tests += 1
        fft = np.fft.fftn(tr).real/(2*n)
        spec = np.outer(np.fft.fft(K[0]).real,[1,.76])**(2*m)
        close(fft,spec/traces[2*m])
        assert np.max(np.abs(n*fft-fft.sum(axis=0)))<=tr[1:].sum()/2+1e-9
        assert fft[:,0].sum()>=.5
        assert f[2*m]-f[4*m]>=(f[2*m]-f[12*m])/5-1e-10
    print("两片熵、热迹凸性及平移中心 Fourier 反演",tests,"组")



def magnetic_tests():
    # 三空间方向周期 Fourier 格，时间求和用两种独立表达。
    vals = []
    weak = []
    nt = 0
    for m in (1,2,4,8,12):
        a = np.arange(m,dtype=float)
        b = 6*(a+1)*(m-a)/(m*(m+1)*(m+2))
        close(b.sum(),1.)
        b2 = np.convolve(b,b)
        d = 3
        line = b2
        for _ in range(d+1):
            line = np.pad(line,(0,m))-np.pad(line,(m,0))
        for k in range(d+1):
            close(line@((np.arange(len(line))/m)**k),0.)
        # 采用中点网，避开分母在原点的可去问题。
        g = 48
        x = 2*pi*((np.arange(g)+.5)/g-.5)
        f = abs(np.exp(1j*x[:,None]*a)@b)**4
        f = m**4*f[:,None,None]*f[None,:,None]*f[None,None,:]
        f *= abs(1-np.exp(1j*m*x[:,None,None]))**(2*d+2)
        k = 2*(1-np.cos(x))
        pair = k[:,None,None]+k[None,:,None]
        lam = pair+k[None,None,:]
        w = np.arccosh(1+lam/2)
        y = f*pair/(2*np.sinh(w))
        v = y.mean()
        c = (y*np.exp(-m*w)).mean()
        assert 0<c<v
        vals.append((round(v,6),round(c,6)))
        # 选择一批三维频率直接对时间频率求和。
        ws = rng.choice(w.reshape(-1),size=512,replace=False)
        for theta in (0.,.13,2.,pi):
            p = (2*pi*np.arange(2*m)+theta)/(2*m)
            q = 1/(2*(np.cosh(ws[:,None])-np.cos(p[None,:])))
            u = np.exp(-2*m*ws)
            den = 1-2*u*np.cos(theta)+u*u
            A = (1-u*u)/den
            B = np.exp(-m*ws)*(1-u)*(1+np.exp(1j*theta))/den
            close(q.mean(axis=1)*2*np.sinh(ws),A)
            close((q*np.exp(1j*m*p)).mean(axis=1)*2*np.sinh(ws),B)
            nt += len(ws)
            if m<4:
                continue
            u = np.exp(-2*m*w)
            den = 1-2*u*np.cos(theta)+u*u
            dm = y*np.exp(-m*w)*(1-u)*abs(1+np.exp(1j*theta))/den
            eq = y*(1-u*u)/den
            displacement = x[:,None,None]-x[None,:,None]
            s = np.sin(displacement)*m
            L = (dm*np.cos(displacement)).mean()
            D = (dm*s*s/m).mean()
            p0 = dm.mean()
            assert L>=-1e-13 and D>=0
            # 通过对权作两次平移，独立核对奇、偶两种交叉项。
            phase = np.exp(1j*displacement)
            for sign in (-1,1):
                multiplier = 1+sign*m*(phase-phase.conj())/2
                val = np.mean(dm*multiplier)
                close(val,p0)
                close(np.mean(dm*phase*multiplier),L-sign*D)
                close(np.mean(eq*abs(multiplier)**2),np.mean(eq*(1+s*s)))
            if theta==0:
                assert L>0 and D>0
                weak.append((round(L,7),round(m*D,7)))
            if theta==pi:
                assert p0<1e-12
    print("磁面帽和高阶差分，长圆方差、交叉项",vals)
    print("扭转频率",nt,"组，轴向 (L,mD)",weak)


def pressure_tests():
    x,b = roots_legendre(88)
    x = (x+1)*pi/2
    b /= 2
    w = b[:,None,None]*b[None,:,None]*b[None,None,:]
    k = 1-np.cos(x)
    om = np.arccosh(1+k[:,None,None]+k[None,:,None]+k[None,None,:])
    vals = []
    for t in (4,8,16,32,64):
        vals.append(-6*t**3*(w*np.log(-np.expm1(-t*om))).sum())
    assert np.max(np.diff(vals))<0
    a = pi*pi/15
    assert abs(vals[-1]-a)<.001
    close(15/8*a,pi**2/8)
    for y in np.geomspace(.01,100.,101):
        s = (3*a/y)**.25
        value = 4*a*(y/(3*a))**.75
        close(s*y+a/s**3,value)
        assert min(u*y+a/u**3 for u in (s*.7,s*1.3))>value
    print("无穷格 Fourier 热项乘 t^3",np.round(vals,8),"极限",round(a,8))



def shear_symbol():
    # 空间非零 Fourier 频率上直接构造直步、斜步、路径和像体积。
    total = 0
    err = 0.
    for R in (2,3,4,5,8):
        for theta in (0.,.2,1.8,pi):
            for rep in range(9):
                x = rng.uniform(-pi,pi,size=3)
                if rep==0:
                    x[:] = [pi/7,0,0]
                ell = rng.integers(-2,3,size=(R,3))
                eye = np.eye(R,dtype=complex)
                H = np.roll(eye,-1,axis=0)
                H[-1] *= np.exp(1j*theta)
                spatial = np.exp(1j*x)-1
                road = np.zeros((R,3),dtype=complex)
                # P 沿三轴逐格走，负向边要先减坐标再读。
                for b in range(R):
                    z = np.zeros(3,dtype=int)
                    for j in range(3):
                        sign = 1 if ell[b,j]>=0 else -1
                        for _ in range(abs(ell[b,j])):
                            if sign<0:
                                z[j]-=1
                            road[b,j] += sign*np.exp(1j*x@z)
                            if sign>0:
                                z[j]+=1
                phase = np.exp(1j*ell@x)
                close(road@spatial,phase-1)
                def op(shift):
                    r = [shift-eye,*[v*eye for v in spatial]]
                    rows = []
                    for i,j in combinations(range(4),2):
                        row = [np.zeros_like(eye) for _ in range(4)]
                        row[i],row[j] = -r[j],r[i]
                        rows.append(row)
                    return np.vstack(r),np.block(rows)
                G,d = op(H)
                Gs,ds = op(phase[:,None]*H)
                B = np.eye(4*R,dtype=complex)
                B[:R,R:] = np.hstack([np.diag(road[:,i])@H for i in range(3)])
                close(B@G,Gs)
                close(d@G,0)
                close(ds@Gs,0)
                # 电面改动只用下一片三个磁面。det B=1。
                close(np.linalg.det(B),1.)
                delta = ds@B-d
                close(delta[3*R:],0.)
                torch = delta[:3*R]@np.linalg.pinv(d[3*R:])
                close(torch@d[3*R:],delta[:3*R])
                Q = np.eye(6*R,dtype=complex)
                Q[:3*R,3*R:] = torch
                close(ds@B,Q@d)
                W = np.linalg.qr(G,mode="complete")[0][:,R:]
                img = np.linalg.qr(d@W)[0]
                def ld(M):
                    return np.linalg.slogdet(M.conj().T@M)[1]
                logratio = ld(ds@B@W)-ld(d@W)
                close(logratio,ld(Q@img))
                om = np.arccosh(1+np.sum(1-np.cos(x)))
                ch = np.cosh(R*om)
                expected = 2*log((ch-np.cos(theta+ell.sum(axis=0)@x))/(ch-np.cos(theta)))
                close(logratio,expected)
                err=max(err,abs(logratio-expected))
                total+=1
    print("整数剪切符号与投影体积",total,"组，最大对数差",f"{err:.2e}")


def tree_charge():
    # 数出所有根下每张面被基本环面带使用的次数，开盒和时间柱都验。
    from collections import Counter
    result=[]
    for n in (2,3,4):
        for cyclic in (False,True):
            shape=(n,n,n,n)
            uses=Counter()
            allsites = list(product(range(n),repeat=4))
            roots = [p for p in allsites if not cyclic or p[0]==0]
            for r in roots:
                for x in allsites:
                    for i in range(4):
                        if (not cyclic or i) and x[i]==n-1:
                            continue
                        for j in range(i+1,4):
                            for z in range(min(x[j],r[j]),max(x[j],r[j])):
                                y = x[:j]+(z,)+r[j+1:]
                                uses[(y,i,j)] += 1
            assert max(uses.values())<=n*len(roots)
            result.append(round(max(uses.values())/len(roots),6))
    print("开盒与绕圈盒的最大平均面带计数",result)


def open_determinant():
    for n in (1,2,3):
        points,edges,faces,ds = cubical(n)
        d = ds[1]
        keep=np.array([any(p[j+1:]) for p,j in edges])
        A = d[:,keep]
        M = (n+1)**4
        assert (~keep).sum()==M-1
        g = (A.T@A).toarray()
        expected=log(M)
        for k in product(range(n+1),repeat=4):
            if not any(k):
                continue
            expected += (sum(v>0 for v in k)-2)*log(
                       4*np.sum(np.sin(pi*np.array(k)/(2*(n+1)))**2))
        close(np.linalg.slogdet(g)[1],expected)
    print("四个自由端方向的开盒行列式三组")


def lattice_check():
    # 用原始设定的一条短周期 w，切换到最大分量轴，核对投影和每步漂移。
    nb = 0
    for t in (2,4,7):
        sizes = np.array([10007,11003,12007])
        for k in (1,2,3,4,5):
            ns = sizes*k
            for d in ((0,0,0),(3,-5,1),(1,2,-1),(9,-1,0)):
                delta=np.array(d)+np.array([sizes[0],0,0])
                known=k*np.r_[t,-np.array(d)]
                # 求最短宁可带平衡代表，也不默认 k 一定给最短。
                cand = []
                for l in range(1,1+int(np.ceil(norm(known)/t))):
                    y=(-delta*l+ns//2)%ns-ns//2
                    cand.append(np.r_[l*t,y])
                w=min(cand,key=norm)
                close(w,known)
                j=np.argmax(abs(w))
                w=np.roll(w,-j)*np.sign(w[j])
                R=int(w[0])
                shift=w[1:]
                z = np.arange(R+1)[:,None]*shift[None,:]//R
                ell = z[:-1]-z[1:]
                close(ell.sum(axis=0),-shift)
                assert abs(ell).max()<=1
                # 整体积归一与笛卡尔积分的旋转主项。
                expected=(t/norm(known))**4
                close((t/R)**4/(1+(norm(shift)/R)**2)**2,expected)
                basis=np.zeros((4,4),dtype=np.int64)
                basis[0]=np.r_[t,-delta]
                basis[1:,1:]=np.diag(ns)
                basis=np.roll(basis,-j,axis=1)
                # w=k*b_0+b_1，故保 b_0,b_2,b_3 三个投影。
                v=basis[[0,2,3]]
                P = v[:,1:]-v[:,:1]*shift[None,:]/R
                close(abs(np.linalg.det(P))*R,t*float(np.prod(ns)))
                nb+=1
    close((pi**2/15)*(1-2**(-4))/8,pi**2/128)
    close((pi**2/15)*(1-4**(-4))/8,17*pi**2/2048)
    print("最短周期、漂移、换轴与余体积",nb,"组")



def exterior_and_streams():
    # 限制像的外幂乘积。每一层的慢子空间都可另选方向。
    counts = 0
    for q in range(1,8):
        for k in range(1,9):
            size = 3*k+1
            A = np.eye(size)
            for _ in range(q):
                Q = np.linalg.qr(rng.normal(size=(size,size)))[0]
                s = np.r_[rng.uniform(.5,1.,size=k),rng.uniform(.1,.5,size=size-k)]
                A = s[:,None]*(Q@A)
            singular = np.linalg.svd(A,compute_uv=False)
            assert np.prod(singular[:2*k]) <= 2.**(-q*k)*(1+1e-10)
            assert singular[2*k-1] <= 2.**(-q/2)+1e-10
            counts+=1
    # 空间二维旋度的伴随造三维无散流，作频率截断及 cosh 时间延拓。
    kk = []
    for n in (16,24,32):
        x = np.arange(n)/n
        g = np.maximum(1-((x-.5)/.22)**2,0)**3
        a = g[:,None,None]*g[None,:,None]*g[None,None,:]
        b = np.stack([a-np.roll(a,1,axis=1),np.roll(a,1,axis=0)-a,a*0])
        b /= norm(b)
        div = lambda v: sum(np.roll(v[i],1,axis=i)-v[i] for i in range(3))
        close(div(b),0)
        hat = np.fft.fftn(b,axes=(1,2,3),norm="ortho")
        k = 4*np.sin(pi*np.arange(n)/n)**2
        lam = k[None,None,:]+k[None,:,None]+k[:,None,None]
        G = (np.abs(hat)**2*lam).sum()
        vhat = hat*(lam<=(36/n)**2)
        assert norm(vhat-hat)<=sqrt(G)*n/36+1e-10
        om = np.arccosh(1+lam/2)
        def lift(t):
            return np.fft.ifftn(vhat*np.cosh(t*om),axes=(1,2,3),norm="ortho").real
        v = lift(0)
        close(div(v),0)
        close((b*v).sum(),norm(v)**2)
        for t in (0,1,2):
            u = lift(t)
            lap = sum(2*u-np.roll(u,1,axis=i)-np.roll(u,-1,axis=i)
                      for i in (1,2,3))
            close(lap+2*u-lift(t+1)-lift(t-1),0)
        kk.append(round(norm(v)**2,7))
    print("外幂收缩",counts,"次，低频无散流保留平方",kk)


def posterior_tests():
    # 一色四盒。每盒有一只已给前缀比特、真壁位和当前位。
    n = 4
    grid = np.indices((2,)*(3*n)).reshape(3*n,-1).T
    P,Y,A = grid.T.reshape(3,n,-1)
    wp = .1+.8*Y
    yp = .35+.30*P
    rho = np.prod(.5*np.where(Y,yp,1-yp)*np.where(A,wp,1-wp),axis=0)
    close(rho.sum(),1)
    ntest = 0
    records = 0
    def labels(rows):
        return 2**np.arange(len(rows))@np.array(rows)
    def cond(L,bit,tag):
        pos = np.bincount(tag,L*bit)
        tot = np.bincount(tag,L)
        return (pos/np.maximum(tot,1e-200))[tag]
    def binKL(p,q):
        return p*np.log(p/q)+(1-p)*np.log((1-p)/(1-q))
    lows = []
    for beta in (0.,.04,.1,.2,.4,.8):
        density = beta*(np.sum(A*np.roll(Y,1,axis=0),axis=0)+
                      np.sum((2*A-1)*np.roll(A,1,axis=0),axis=0))
        L = rho*np.exp(density)
        L /= L.sum()
        D = L@np.log(L/rho)
        Gsum = 0.
        cost = 0.
        mutual = 0.
        for i in range(n):
            y,a = Y[i],A[i]
            prefix = [*P,*A[:i]]
            tag = labels(prefix)
            pp = cond(L,a,labels([*prefix,y]))
            vv = cond(L,a,tag)
            ww = wp[i]
            close(cond(rho,a,labels([*prefix,y])),ww)
            close(cond(rho,y,tag),yp[i])
            close(cond(L,a,labels([*prefix,y])),pp)
            cost += L@binKL(pp,ww)
            mutual += L@binKL(pp,vv)
            hard = abs(ww-vv)>.3
            assert (cond(rho,hard,tag)>=.35-1e-12).all()
            Gsum += L@hard
            assert np.min(binKL(pp,vv)+binKL(pp,ww)-.3**2*hard)>-1e-12
            # FL137 同一通过位的反向核对。
            W = np.array([1-ww,ww])
            V = np.array([1-vv,vv])
            matrix = W[:,None,:]*V[None,:,:]
            ratio = matrix.swapaxes(0,1)/matrix
            accepted = (V[None,:,:]*np.minimum(1,ratio)).sum(axis=1)
            reject = (W*(1-accepted)).sum(axis=0)
            tv = abs(matrix-matrix.swapaxes(0,1)).sum(axis=(0,1))/2
            close(reject,tv)
            assert np.min(tv-abs(ww-vv))>=-1e-12
            ntest+=1
        assert Gsum>=.35*n-sqrt(n*D/2)-1e-12
        assert cost<=D+1e-12
        assert mutual>=.3**2*Gsum-cost-1e-12
        lows.append(round(mutual/n,7))
        # FL146 的两种真实支付。共同记录看全场，局部信道只读前序与本盒壁。
        for rep in range(3):
            theta = np.clip(.5+.25*np.sin(grid@rng.normal(size=grid.shape[1])),.01,.99)
            b_all = L@binKL(theta,L@theta)
            past = [*P]
            init = cond(L,theta,labels(past))
            trcost = L@binKL(init,L@theta)
            datacost = 0.
            for i in range(n):
                y,a = Y[i],A[i]
                pre = labels([*P,*A[:i]])
                h0 = labels(past)
                h1 = labels([*past,y])
                h2 = labels([*past,y,a])
                trcost += L@binKL(cond(L,theta,h2),cond(L,theta,h0))
                datacost += L@binKL(cond(L,y,h0),yp[i])
                datacost += L@binKL(cond(L,a,h1),wp[i])
                private = .15+.6*y+.05*(pre%3)
                close(cond(L,private,h2),private)
                q = cond(L,private,pre)
                trueinfo = L@binKL(private,q)
                close(L@binKL(cond(L,private,h2),q),trueinfo)
                close(L@binKL(cond(L,private,h2),cond(L,private,h0))+
                      L@binKL(cond(L,private,h0),q),trueinfo)
                past.extend((y,a))
                records+=1
            close(trcost,b_all)
            lp = np.bincount(labels(P),L)
            rp = np.bincount(labels(P),rho)
            close(datacost+lp@np.log(lp/rp),D)
    print("真实前序条件、通过率与倾斜熵",ntest,"组，逐块互信息",lows)
    print("局部随机报告与全场共同记录的条件链",records,"次")



def controls():
    f = lambda u: 1/np.tanh(pi*u/32)
    for b in (1,3):
        v = (2*sqrt(f(1)*f(3))/(f(1)+f(3)))**(2*b)
        assert 0<v<1
    flux=np.array([1.,1/8,1/27])
    close(flux[0]*flux[2]/flux[1]**2,64/27)
    for k in (1.,2.,4.):
        x=256*k
        assert 8*(2*pi/x)<1
        close(x*(2*pi/x),2*pi)
    e=np.array([0.,1.,2.,2.,5.])
    K=np.exp(-np.outer([1,2,3],e)).sum(axis=1)
    assert K[0]*K[2]>K[1]**2
    # 周长二的横截面中每对近邻按两个方向计重，定义完全明确。
    states = 2*np.indices((2,)*4).reshape(4,-1).T-1
    space = states.reshape(-1,2,2)
    h=sum((space*np.roll(space,1,k)).sum(axis=(1,2)) for k in (1,2))
    for beta in (.1,.22165,.4):
        W=np.exp(beta*(states@states.T+(h[None,:]+h[:,None])/2))
        vals=np.linalg.eigvalsh(W)
        assert vals.min()>0
        vals/=vals.max()
        T=np.linalg.matrix_power(W,6)
        R=T*T/np.sum(T*T)
        g=R.sum(axis=0)
        affinity=np.sqrt(R*np.outer(g,g)).sum()
        X=(vals**12).sum()**2/(vals**24).sum()
        assert affinity<1 and X>=affinity**(-2/3)-1e-12
    print("紧圆、Maxwell、共形有限表和三组 12×2×2 Ising 对照")


if __name__ == "__main__":
    docs()
    nearby_masks()
    su2_tree(*build())
    su2_slab()
    moments()
    contact()
    sweep()
    magnetic_tests()
    twist_tests()
    trace_tests()
    pressure_tests()
    shear_symbol()
    tree_charge()
    open_determinant()
    lattice_check()
    exterior_and_streams()
    posterior_tests()
    controls()
    print("FL 有限复核通过")

