"""第 162 轮 TD，离线有限例复算。只读当前稿和相对链接。"""
import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

from itertools import product, combinations
from math import exp, log, pi, sqrt, sin, cos, comb
from pathlib import Path
import re
import numpy as np


def near(left, right, tol=3.0e-10):
    np.testing.assert_allclose(left, right, atol=tol, rtol=tol)


def check_le(left, right, tol=2.0e-9):
    assert np.all(np.asarray(left) <= np.asarray(right) + tol * (1 + np.abs(right))), (left, right)


def squared(a):
    return float(np.vdot(a, a).real)


def op(a):
    return float(np.linalg.norm(a, ord=2))


def tr4(a):
    return squared(a @ a)


def triangular(a, b):
    return 0.5 * np.sum(np.divide((a-b)**2, a+b, out=np.zeros_like(a), where=a+b > 0))


def pair_weight(matrix):
    return np.einsum('ij,kl->ijkl', matrix**2, matrix**2)


def check_tags(raw, tags, m, marked=None, enumerate_cycle=False):
    size = len(raw)
    u = raw * (m/tr4(raw))**0.25
    B = u @ u
    h = [u*(tags == i) for i in range(m)]
    J = [item @ item for item in h]
    C = sum(J)
    R = B-C
    near(R, sum((h[i] @ h[j] for i in range(m) for j in range(m) if i != j), np.zeros_like(B)))
    q = np.array([squared(v) for v in J])
    nij = np.array([[np.sum(a*b) for b in J] for a in J])
    np.fill_diagonal(nij, 0)
    N = np.sqrt(nij)
    eta, zeta = np.sum(nij), squared(R)
    delta, A = m-q.sum(), squared(q-1)
    near(delta, eta + zeta + 2*np.sum(C*R))
    if enumerate_cycle:
        x, y, z, t = np.indices((size,)*4)
        w = u[x, y]*u[y, z]*u[z, t]*u[t, x]
        i, j, k, l = tags[x, y], tags[y, z], tags[z, t], tags[t, x]
        near(w.sum(), m)
        near(w[(i != j) & (k != l)].sum(), zeta)
        for a in range(m):
            for b in range(m):
                part = w*((i == a) & (j == a) & (k == b) & (l == b))
                near(part.sum(axis=(1, 3)), J[a]*J[b])
                near(part.sum(), q[a] if a == b else nij[a, b])
    # 子概率质量未另归一，以下四片律都乘 m^2。
    P = sum(pair_weight(v) for v in J)
    PS = P.swapaxes(1, 3)
    aff = np.sqrt(P*PS).sum()
    E = 0.5*squared(np.sqrt(P)-np.sqrt(PS))
    near(np.dot(q, q), P.sum())
    near(np.dot(q, q)-E, aff)
    tri = triangular(P, PS)
    check_le(E, tri)
    check_le(tri, 2*E)
    d = np.array([t**2 - tr4(v) for t, v in zip(q, J)])
    cross = sum(np.trace(a @ b @ a @ b) for a in J for b in J)
    check_le(aff, cross)
    check_le(cross, tr4(B))
    check_le(E, d.sum())
    check_le(d.sum(), E+squared(nij))
    check_le(squared(nij), eta*q.max())
    # TD15 测试用任意反对称实函数的指数，不用最优配对权。
    PF = pair_weight(R)
    x, y, z, t = np.indices(PF.shape)
    f = np.exp((x-z)*(y-t)/size**2)
    near(f*f.swapaxes(1, 3), 1.0)
    near(np.sqrt(PF*PF.swapaxes(1, 3)).sum(), tr4(R))
    check_le(tr4(R), (f*PF).sum())
    s = tr4(R)**0.25
    ell = np.linalg.eigvalsh(np.diag(np.sqrt(q))+N)[-1]+s
    den = tr4(B)/m
    W = aff/m
    check_le(W, den)
    check_le(op(B), ell)
    eig = np.linalg.eigvalsh(B)**2
    V0 = squared(B @ B @ B-den*B)/den**3
    near(V0, np.dot(eig, (eig-den)**2)/den**3)
    X = m/den
    c = log(max(eig)/den)
    thermal = lambda t: np.sum((eig/max(eig))**t)
    Jhot = 0.5*log(thermal(1)*thermal(32))-log(thermal(16.5))
    near(c, log(thermal(1)/thermal(2)))
    near(X, thermal(1)**2/thermal(2))
    check_le(2*X*Jhot, 15.5**2 * (1+sqrt(V0))**29 * V0)
    check_le(V0, X*exp(2*(1-1/15.5)*Jhot)*np.expm1(2*Jhot),tol=1.e-7)
    y = eig/den
    keep = y>=0.5
    rank = int(keep.sum())
    check_le(squared(np.sqrt(y)-keep),4*V0)
    check_le(abs(X-rank),8*V0)
    check_le(squared(np.sqrt(y*rank/X)-keep),16*V0)
    check_le(1/sqrt(2+16*V0),np.sqrt(y[keep]).sum()/sqrt(rank*X))
    num = sqrt(2*q.max()*max(0, A+d.sum())) + (1+3*ell**2)*(sqrt(eta)+sqrt(zeta))
    if W > 1.0e-15:
        check_le(V0*W**3, num**2)
        for j in (2, 8):
            check_le(thermal(1)**j*(thermal(1)-thermal(2))*W**(j+2),
                     m**(j+1)*(ell**2-W), tol=1.0e-6)
    if marked is not None:
        proj = marked
        u_i = np.minimum(q, np.divide(np.maximum(0, d), q, out=np.zeros(m), where=q > 0))
        for j, cost in zip(J, u_i):
            near(j @ proj, proj @ j)
            check_le(squared(proj @ j), cost)
        check_le(u_i.sum(), 2*d.sum()+2*A)
        m1 = (sqrt(u_i.sum()+eta)+sqrt(zeta))**2
        m2 = (np.linalg.eigvalsh(np.diag(np.sqrt(u_i))+N)[-1]+s)**2
        check_le(squared(proj @ B), m1)
        check_le(op(proj @ B)**2, m2)
    return float(d.sum()-E), float(A+delta+E), V0


def test_tags():
    count = 0
    nonzero = 0
    for n in range(3, 10):
        x, y = np.indices((n, n))
        for j in range(1, 9):
            a = np.exp(np.sin((j+3)*(x+1)+(y+2)**2)) + (j*j/3)*np.eye(n)
            raw = a @ a.T
            m = j % 4 + 1
            tags = (x*y+j*(x+y)+(x-y)**2) % m
            difference, *_ = check_tags(raw, tags, m, enumerate_cycle=True)
            nonzero += difference > 1.0e-10
            count += 1
    for j in range(1, 17):
        m = 1+j % 5
        n = 2*m
        x, y = np.indices((n, n))
        swap = np.eye(n)[np.arange(n) ^ 1]
        proj = (np.eye(n)-swap)/2
        raw = (1+j/7)*np.eye(n) + (x//2 == y//2) + 0.2/(1+(x//2-y//2)**2)
        tags = np.minimum(x//2, y//2)
        check_tags(raw, tags, m, marked=proj, enumerate_cycle=True)
        count += 1
    for m in range(2, 11):
        x, y = np.indices((m, m))
        raw = np.diag(np.where(np.arange(m) == 0, 1, 0.63))**0.25
        _, trial, V = check_tags(raw, np.minimum(x, y), m, enumerate_cycle=True)
        assert trial > 0 and V > 0
        _, trial, V = check_tags(np.eye(m), np.minimum(x, y), m)
        near(trial, 0)
        near(V, 0)
        count += 2
    assert nonzero >= 4
    print("TD1–19  核、同号筛选、抹号、分母", count, "严格交叉损失", nonzero)


def eye_gibbs(prob, digits):
    """有限二元隐边逐根投影、正逆整扫和随机扫描。"""
    n = len(prob)
    i = np.arange(n)
    result = []
    for j in range(digits):
        k = i ^ (1 << j)
        a = np.zeros((n, n))
        a[i, k] = prob[k]/(prob[k]+prob[i])
        a[i, i] = 1-a[i, k]
        near(a @ a, a)
        near(prob @ a, prob)
        result.append(a)
    return result


def path_loss(weights, kernel, size):
    """按原正反联合路逐项求和。隐藏维数 16，5 步，分首状态计算。"""
    norm = weights.sum(axis=1, keepdims=True)
    prob = weights/norm
    da, db = norm[0, 0], norm[-1, 0]
    base = (da-db)**2/(2*(da+db))
    Aprod = np.prod(np.sum(np.sqrt(prob[:-1]*prob[1:]), axis=1))
    ratio = weights[1:]/weights[:-1]
    pf = pr = aff = tri = one_way = common = forward_aff = 0.0
    for first in range(size):
        f = np.array([weights[0, first]])
        g = np.array([1.0])
        r = np.array([ratio[0, first]])
        index = np.array([first])
        for j, K in enumerate(kernel, 1):
            # 分别乘正向 K(x,y) 与反向 K(y,x)。
            f = (f[:, None]*K[index, :]).ravel()
            g = (g[:, None]*K.T[index, :]).ravel()
            r = (r[:, None]*ratio[j]).ravel()
            index = np.tile(np.arange(size), len(index))
        g *= weights[-1, index]
        near(g, f*r, tol=1.0e-13)
        pf += f.sum()
        pr += g.sum()
        aff += np.sqrt(f*g).sum()
        tri += triangular(f, g)
        one_way += np.dot(f, np.tanh(0.5*np.log(r))**2)
        forward_aff += np.dot(f,2*np.sqrt(r)/(1+r))
        common += np.minimum(f,g).sum()
    near((pf, pr), (da, db))
    check_le(base, tri)
    check_le(((da+db)/2-common)**2,0.5*(da+db)*tri)
    return tri, one_way, aff, base, Aprod, forward_aff


def test_path():
    # 两个真实四步圆的二态表。交换各第三片，共四个可动隐变量。
    cost = np.array([[0.05, 0.48], [0.48, 0.21]])
    beta = 2.7
    eps = 0.017
    state = np.array(list(product((0, 1), repeat=4)))
    sq = state[:, [0, 3, 2, 1]] @ np.array([8, 4, 2, 1])
    outer = np.empty((16, 16))
    inner = outer.copy()
    event = outer.copy()
    for i, (x, z, u, w) in enumerate(state):
        for j, (y, t, v, q) in enumerate(state):
            outer[i, j] = cost[x, y]+cost[t, x]+cost[u, v]+cost[q, u]
            inner[i, j] = cost[y, z]+cost[z, t]+cost[v, w]+cost[w, q]
            labels = [min(a, b) for a, b in
                      [(x,y),(y,z),(z,t),(t,x),(u,v),(v,w),(w,q),(q,u)]]
            event[i, j] = float(len(set(labels)) == 1)
    mu = np.exp(-beta*(outer+inner))
    norm = mu.sum()
    mu /= norm
    near(mu.sum(), 1)
    nm = event+eps
    h = nm*mu
    hh = h[sq]
    P = (event*mu).sum(axis=1)
    D = 0.5*squared(np.sqrt(P)-np.sqrt(P[sq]))
    a = h.sum(axis=1)
    a0 = a.sum()
    T = triangular(a, a[sq])
    check_le(D, (sqrt(T)+sqrt(2*eps))**2)
    check_le(T, 2*(D+eps))
    # 离散条件零均值余项的正交投影。
    post = (a-a[sq])/(a+a[sq])
    tv = ((h+hh)*post[:, None]-(h-hh))/(2*mu)
    near((mu*tv).sum(axis=1), 0)
    g = ((h+mu*tv)-(h+mu*tv)[sq])/(h+hh)
    near(g, np.broadcast_to(post[:, None], g.shape))
    near(np.sum(h*g**2), T)
    inh = np.exp(-beta*outer)/norm
    weights = np.array([h, nm*inh*np.exp(-inner), nm*inh,
                        nm[sq]*inh, nm[sq]*inh*np.exp(-inner[sq]), hh])
    near(weights[::-1, sq], weights)
    k_ind = k_local = 0.0
    one_ind = one_local = 0.0
    scalar = np.zeros(5)
    affinities = np.zeros((2,2))
    errors = []
    for i in range(len(state)):
        weight = weights[:, i, :]
        ind, local = [], []
        for row in weight[1:-1]:
            prob = row/row.sum()
            ind.append(np.tile(prob, (16,1)))
            scans = eye_gibbs(prob, 4)
            sweep = np.linalg.multi_dot(scans)
            rev = np.linalg.multi_dot(scans[::-1])
            K = sweep @ (sum(scans)/4) @ rev
            near(K*prob[:, None], K.T*prob)
            near(K.sum(axis=1), 1)
            local.append(K)
        iz, fy, aind, base, ap, fw = path_loss(weight, ind, 16)
        affinities[0] += aind,fw
        near(aind, ap*sqrt(a[i]*a[sq[i]]))
        check_le(iz-base, 4*a[i]*a[sq[i]]/(a[i]+a[sq[i]])*(1-ap))
        k_ind += iz
        one_ind += fy
        lz, ly, alocal, _, _, fw = path_loss(weight, local, 16)
        affinities[1] += alocal,fw
        k_local += lz
        one_local += ly
        prior = (h[i]+hh[i])/2
        g0 = (h[i]-hh[i])/(h[i]+hh[i])
        prob = prior/prior.sum()
        scan = sum(eye_gibbs(prob, 4))/4
        for t, j in enumerate((0,1,10,100,1000)):
            scalar[t] += np.dot(prior, (np.linalg.matrix_power(scan,j) @ g0)**2)
        errors.append(a[i]*log(weights[1, i].sum()/a[i]))
    near((one_ind, one_local), (k_ind, k_local))
    near(affinities[:,0],affinities[:,1])
    check_le(a0-affinities[:,0],np.array([k_ind,k_local]))
    check_le(affinities[:,0],np.sqrt(a*a[sq]).sum())
    check_le(np.dot(np.sqrt(a*a[sq]),np.log(weights[1].sum(axis=1)/a)),
             a0*(log(weights[1].sum()/a0)+2/exp(1)))
    check_le(T, min(k_ind, k_local))
    check_le(np.diff(scalar), 0)
    near(scalar[-1], T)
    check_le(sum(errors), a0*log(weights[1].sum()/a0))
    assert scalar[0] > T and k_ind > T
    print("TD22–33、63–65  正反路逐项", 2*16**6, "条件、独立窗、有限扫",
          *(f"{v:.8g}" for v in (T,k_ind,k_local)))


def quatmul(a, b):
    a = np.asarray(a)
    b = np.asarray(b)
    r = a[..., 0]*b[..., 0] - np.sum(a[..., 1:]*b[..., 1:], axis=-1)
    s = a[..., :1]*b[..., 1:] + b[..., :1]*a[..., 1:] + np.cross(a[..., 1:], b[..., 1:])
    return np.concatenate((r[..., None], s), axis=-1)


def qinv(a):
    return a*np.array([1.0,-1.0,-1.0,-1.0])


def qexp(v):
    n = np.linalg.norm(v, axis=-1, keepdims=True)
    return np.concatenate((np.cos(n),np.sinc(n/pi)*v),axis=-1)


def adj(q, v):
    return quatmul(quatmul(q,np.concatenate((np.zeros_like(v[..., :1]),v),axis=-1)),qinv(q))[...,1:]


def shift(a, j):
    return np.roll(a,-1,axis=j)


def fd(a, j):
    return shift(a,j)-a


def bd(a, j):
    return np.roll(a,1,axis=j)-a


edges = tuple(range(4))
squares = tuple(combinations(edges,2))
boxes = tuple(combinations(edges,3))


def d1(a):
    return {(i,j): fd(a[j],i)-fd(a[i],j) for i,j in squares}


def d2(f):
    return {(i,j,k): fd(f[j,k],i)-fd(f[i,k],j)+fd(f[i,j],k) for i,j,k in boxes}


def d1star(f):
    z = {i: np.zeros_like(f[0,1]) for i in edges}
    for i,j in squares:
        z[j] += bd(f[i,j],i)
        z[i] -= bd(f[i,j],j)
    return z


def d2star(f):
    z = {ij: np.zeros_like(f[0,1,2]) for ij in squares}
    for i,j,k in boxes:
        z[j,k] += bd(f[i,j,k],i)
        z[i,k] -= bd(f[i,j,k],j)
        z[i,j] += bd(f[i,j,k],k)
    return z


def inner(a, b):
    return sum(float(np.sum(a[i]*b[i])) for i in a)


def q_lattice():
    shape = (7,)*4
    xx = np.moveaxis(np.indices(shape),0,-1)
    f = {ij: np.sin((xx+np.array((2,3,5,7))).prod(axis=-1)*(k+1))
         for k,ij in enumerate(squares)}
    a = d1star(f)
    b = d2(f)
    df, db = d1(a),d2star(b)
    near(inner(df,f),inner(a,a))
    near(inner(db,f),inner(b,b))
    for ij in squares:
        lap = sum(bd(fd(f[ij],i),i) for i in edges)
        near(lap,df[ij]+db[ij])
    for value in d2(df).values():
        near(value,0)
    p = {ij:x.copy() for ij,x in f.items()}
    q = {ij:np.zeros(shape) for ij in squares}
    for _ in range(37):
        for ij in squares:
            q[ij] += p[ij]/16
            p[ij] -= sum(bd(fd(p[ij],i),i) for i in edges)/16
    a,b = d1(d1star(q)),d2star(d2(q))
    for ij in squares:
        near(a[ij]+b[ij]+p[ij],f[ij])
    check_le(inner(f,a),inner(f,f))
    print("TD40–42  离散 Hodge 分解", len(squares)*np.prod(shape), "格分量")


def coordinate_paths(links):
    shape = links[0].shape[:-1]
    xx = np.indices(shape)
    p = np.zeros_like(links[0])
    p[...,0] = 1
    for i in edges:
        for j in range(shape[i]-1):
            w = tuple(xx[k] if k < i else (j if k == i else 0) for k in edges)
            z = links[i][w]
            if i:
                assert z.shape == p.shape
            p = np.where((xx[i] > j)[...,None],quatmul(p,z),p)
    return p


def squares_lattice(links,beta):
    p = coordinate_paths(links)
    g = {}
    action = 0.
    identity = np.array((1,0,0,0))
    for i,j in squares:
        x = quatmul(links[i],shift(links[j],i))
        y = quatmul(links[j],shift(links[i],j))
        b = quatmul(x,qinv(y))
        g[i,j] = sqrt(beta)*adj(p,b[...,1:])
        action += 0.5*beta*squared(identity-b)
    return action,p,g


def quaternion_lattice():
    shape = (5,)*4
    xx = np.moveaxis(np.indices(shape),0,-1)
    # 非交换一般方向，整格任意点规变。
    def field(i):
        return np.sin((xx + np.array((2,3,5,7))).prod(axis=-1,keepdims=True)
                      *np.array((i+2,i+3,i+4))+i)
    gauge = qexp(field(4))
    a = {i:field(5+i) for i in edges}
    c = {ij:field(j+9) for j,ij in enumerate(squares)}
    errors = []
    for beta in (1.e4,1.e6,1.e8):
        raw = {i:qexp(field(i)/sqrt(beta)) for i in edges}
        links = {i:quatmul(quatmul(gauge,raw[i]),qinv(shift(gauge,i))) for i in edges}
        ar,pr,gr = squares_lattice(raw,beta)
        s,p,g = squares_lattice(links,beta)
        near(s,ar,1.e-10)
        root = gauge[(0,)*4]
        near(p,quatmul(quatmul(root,pr),qinv(gauge)))
        for ij in squares:
            near(g[ij],adj(root,gr[ij]),2.e-9)
        direction = {i:adj(qinv(p),a[i])/sqrt(beta) for i in edges}
        def evaluate(t):
            new = {i:quatmul(qexp(t*direction[i]),links[i]) for i in edges}
            action,_,gnew = squares_lattice(new,beta)
            return np.array((action,inner(c,gnew)))
        h = 0.0001
        der_action,der_xi = (evaluate(h)-evaluate(-h))/(2*h)
        errors.append([max(np.max(np.abs(v)) for v in d2(g).values()),
                       abs(der_action-inner(d1(a),g)),
                       abs(der_xi-inner(d1(a),c))])
    errors = np.array(errors)
    check_le(errors[1:],0.23*errors[:-1])
    print("TD43–44  β=10^8 立方、作用、试量的一阶余差",
          *(f"{v:.5g}" for v in errors[-1]))


def fourier_lattice():
    n = 60
    q = 2*pi*np.arange(n)/n
    H = 4*np.sin(q/2)**2
    hij = H[:,None,None]+H[None,:,None]
    d = hij+H[None,None,:]
    d[0,0,0] = 1
    kap = np.arccosh(1+d/2)
    values = []
    for p in (3,8):
        for s in (1,2,4,8):
            x = np.minimum(np.arange(n),n-np.arange(n))
            b = np.maximum(0.,1.-x/s)
            bh = np.fft.fft(b)
            formula = s*(np.sinc(s*q/(2*pi))/np.sinc(q/(2*pi)))**2
            near(bh,formula)
            diff = b.copy()
            for _ in range(p):
                diff = (diff-np.roll(diff,s))/2
            near(np.fft.fft(diff),bh*((1-np.exp(-1j*q*s))/2)**p)
            c = bh[:,None,None]*bh[None,:,None]*np.fft.fft(diff)[None,None,:]/s
            w = np.abs(c)**2*hij/np.sqrt(d*(d+4))
            rho = np.array([np.mean(w*np.exp(-r*kap)) for r in range(s+1)])
            assert np.all(rho>0) and np.all(np.diff(rho)<0)
            gamma = exp(-rho[0])*(np.sinh(rho[-1])/rho[-1]-1)
            assert gamma > 0
            values.append((rho[0],rho[-1],gamma))
    T = 71
    q0 = 2*pi*np.arange(T)/T
    for z in (0.003,0.02,0.4,1.3,2.5,9.3):
        kap = np.arccosh(1+z/2)
        for r in (0,1,4,7,21):
            direct = np.mean(np.cos(r*q0)/(z+4*np.sin(q0/2)**2))
            pred = (exp(-r*kap)+exp(-(T-r)*kap))/((1-exp(-T*kap))*sqrt(z*(z+4)))
            near(direct,pred)
    print("TD45–46  有限频率对照",len(values),"组，最后 σ²、ρ、γ",
          *(f"{v:.6g}" for v in values[-1]))


def graph_blocks(n):
    a,d = 1/log(n),log(n)**(4/3)
    b = 1-1/(n-1)
    def roots(z):
        lp = 2*a*d*(z-1)/(d+a+sqrt((d-a)**2+4*a*d*z))
        lm = -d-a-lp
        near((a+lp)*(d+lp),a*d*z)
        t = sqrt(a*d)/(d+lp)
        w = (exp(lp)-exp(lm))/(1+z*t*t)
        return np.array((exp(lm)+w,t*w,(exp(lm)-exp(-d))/z+t*t*w,lp,lm))
    top,side = roots(2),roots(b)
    ii = side[0]+(top[0]-side[0])/n
    ie = (side[1]+2*(top[1]-side[1])/n)/sqrt(n-1)
    ee = exp(-d)+2*(side[2]+2*(top[2]-side[2])/n)/(n-1)
    mult = np.array((1.,1.,n-1,n-1,comb(n,2)-n),dtype=float)
    eig = np.exp(np.array((top[3],top[4],side[3],side[4],-d)))
    Z = mult @ eig
    X = Z**2 / (mult @ eig**2)
    near(n*ii+comb(n,2)*ee,Z)
    G = ie**2/(ii*ee)
    lower = X**2*2*n*(n-1)*ii*ee*G*(1-G)/Z**2
    y = eig*(X/Z)
    V0 = mult @ (y*(y-1)**2)
    return np.array((ii,ie,ee,Z,X,V0,G,lower))


def graph_test():
    for n in (4,5,6):
        pairs = list(combinations(range(n),2))
        F = np.zeros((len(pairs),n))
        for row,(i,j) in enumerate(pairs):
            F[row,i] = F[row,j] = 1/sqrt(n-1)
        b = 1-1/(n-1)
        near(F.T @ F,b*np.eye(n)+np.ones((n,n))/(n-1))
        a,d = 1/log(n),log(n)**(4/3)
        L = np.block([[-a*np.eye(n),sqrt(a*d)*F.T],
                      [sqrt(a*d)*F,-d*np.eye(len(pairs))]])
        roots,vec = np.linalg.eigh(L)
        u = (vec*np.exp(roots/4)) @ vec.T
        M = np.linalg.matrix_power(u,4)
        assert np.min(u)>0
        candidates = [{j} for j in range(n)]+[set(pair) for pair in pairs]
        tags = np.array([[min(A&B,default=0) for A in candidates] for B in candidates])
        _,_,V0 = check_tags(u,tags,n)
        ii,ie,ee,Z,X,v,g,lower = graph_blocks(n)
        near((M[0,0],M[0,n],M[n,n],np.trace(M),Z**2/squared(M),V0),(ii,ie,ee,Z,X,v))
        G = M**2 / np.outer(M.diagonal(),M.diagonal())
        near(g,G[0,n])
        check_le(lower,X**2*np.sum(np.outer(M.diagonal(),M.diagonal())*G*(1-G))/Z**2)
    v_all = []
    for j in (4,8,16,32):
        n = 10**j
        ii,ie,ee,Z,X,v,g,lower = graph_blocks(n)
        a,d = 1/log(n),log(n)**(4/3)
        v_all.append((v,g,lower,lower/(n*a/d)))
    assert np.all(np.diff(np.array(v_all)[:,0])<0)
    assert np.all(np.diff(np.array(v_all)[:,2])>0)
    near(v_all[-1][1],0.5,0.001)
    near(v_all[-1][3],1,0.001)
    print("TD50–53  N=10^32 的 V₀、G、Ξ下端、与 Na/d 的比",
          *(f"{v:.7g}" for v in v_all[-1]))


def physical_test():
    def osc(w):
        A = lambda t: -np.expm1(-w*t)
        J = log(A(16.5)**2/(A(1)*A(32)))
        c = 2*log(1+exp(-w))
        X = 1/np.tanh(w/2)**2
        return np.array((X,c,J))
    vals = [osc(w) for w in (pi,pi/2,1e-8)]
    near(vals[-1]*[1e-16,1,1],(4,2*log(2),log(33**2/128)),tol=1.e-7)
    assert np.all(np.array(vals)>0)
    for ratio in (1,6,72,1.e9):
        t = log(2)/32
        assert t < (100/121)/6
        assert exp(-2*pi*t/ratio)>0.5
    print("TD20–21、§8.3  自由振子对 J",
          *(f"{v[-1]:.8g}" for v in vals))


def pivot_labels(pi1,G):
    n = len(pi1)
    # 在每步选支出减 210 倍当步预算最小者，先检查随机中心的期望。
    labels = np.full(n,-1)
    p = np.outer(pi1,pi1)
    budget = p*G*(1-G)
    ball = 1-G<=1/16
    for j in range(n):
        active = labels<0
        if not np.any(active):
            break
        acts = active[:,None]&active[None,:]
        gap = np.full(n,np.inf)
        for k in np.nonzero(active)[0]:
            group = ball[k]
            inside = group[:,None]&group[None,:]
            removed = (group[:,None]|group[None,:])&acts
            loss = np.where(inside,1-G,G)
            gap[k] = np.sum((p*loss-210*budget)[removed])
        check_le(np.dot(pi1[active],gap[active]),0)
        labels[active&ball[np.argmin(gap)]] = j
    assert np.all(labels>=0)
    check_le(np.sum(p*np.abs(np.equal.outer(labels,labels)-G)),210*np.sum(budget))
    return labels


def check_one_label(raw):
    n = raw.shape[0]
    F = raw/np.linalg.norm(raw)
    M = F @ F
    pi1 = M.diagonal()
    p2 = np.outer(pi1,pi1)
    G = M**2/p2
    H = np.sum(p2*G)
    ell = G @ pi1
    highest = op(M)
    near(ell,np.diag(F @ M @ F)/pi1)
    check_le(ell,highest)
    D0 = np.sum(p2*G*(1-G))
    S2 = np.dot(pi1,(ell-H)**2)
    Xi = D0/H**2+S2/H**3
    labels = pivot_labels(pi1,G)
    freq = np.bincount(labels,weights=pi1)
    small = freq < H/2
    if small.all():
        labels.fill(0)
    else:
        labels[small[labels]] = np.argmax(freq)
    labels = np.unique(labels,return_inverse=True)[1]
    freq = np.bincount(labels,weights=pi1)
    m = len(freq)
    check_le(H/2,freq)
    L = np.equal.outer(labels,labels)
    eps = np.sum(p2*np.abs(G-L))
    C = squared(freq)
    opp = np.sum(F[~L]**2)
    D1 = np.sum(p2*L*(1-G))
    B2 = np.dot(freq,(freq-C)**2)
    L1 = (sqrt(max(freq))+sqrt(opp))**2
    B1 = D1+4*L1*opp
    # 直接枚举四张片上的比较，矩阵 F 已包含两端单片根密度。
    P = pair_weight(F)*L[:,None,:,None]
    PS = P.swapaxes(1,3)
    near(C,P.sum())
    near(D1,0.5*squared(np.sqrt(P)-np.sqrt(PS)))
    check_le(D1,triangular(P,PS))
    check_le(triangular(P,PS),C-(C-D1)**2/C)
    check_le(highest,L1)
    check_le(C-D1,H)
    check_le(D0,eps)
    check_le(eps,B1)
    check_le(sqrt(S2),sqrt(B2)+sqrt(max(0,L1*B1)))
    check_le(Xi,B1/(C-D1)**2+(sqrt(B2)+sqrt(max(0,L1*B1)))**2/(C-D1)**3)
    check_le(np.dot(freq,(freq-H)**2),2*S2+2*max(max(freq),max(ell))*eps)
    near(squared(freq-H),C-2*H+m*H**2)
    P = L*np.sqrt(p2)/freq[labels,None]
    Q = P*np.sqrt(freq[labels,None])
    near(P @ P,P)
    near(Q @ Q,L*np.sqrt(p2))
    check_le(squared(M-Q @ Q),eps)
    check_le(squared((F-Q) @ Q),squared(M-Q @ Q))
    near(squared((F-Q) @ (np.eye(n)-P)),np.trace((np.eye(n)-P) @ M))
    check_le(opp,squared(F-Q))
    check_le(squared(F-Q),4*eps/H)
    return m,Xi


def single_label_test():
    counts = []
    for n in range(3,12):
        x,y = np.indices((n,n))
        for j in range(1,12):
            a = np.exp(np.sin((j+2)*x+(y+4)**2))
            a += (1+j**2/10)*np.eye(n)+j**2*(x//(j%4+1)==y//(j%4+1))
            counts.append(check_one_label(a @ a.T))
        counts.append(check_one_label(np.eye(n)))
        counts.append(check_one_label(np.ones((n,n))))
    many = sum(1 for m,Xi in counts if m>1 and Xi>1e-8)
    assert many>=20
    print("TD54–62  单片硬分组、普通圆对径错号及同一分母",len(counts),"非平凡多类",many)


def transport_test(A,R,hidden,tilt,sigma):
    # 单位区间等宽格表示单隐变量，加辅助片后作整体升降及保留片交换。
    n = len(A)
    weight = (R.ravel()**2+sigma/(n*n))/(1+sigma)
    b = R.ravel()/np.sqrt(weight)
    sign = np.outer(b,b)
    mass = np.outer(A.ravel()**2,weight)
    near(mass.sum(),1)
    near(squared(R),1)
    check_le(np.abs(sign),1+sigma)
    # 每个保留片的近似条件表定义一份可逆分块映射。
    approx = hidden*(1-tilt)+tilt/n
    hi = np.cumsum(approx,axis=1)
    lo = hi-approx
    overlap = (np.minimum(hi[:,None,:,None],hi[None,:,None,:])-
               np.maximum(lo[:,None,:,None],lo[None,:,None,:])).clip(min=0)
    near(overlap.sum(axis=(2,3)),np.ones_like(mass))
    transported = hidden/approx
    density = mass[:,:,None]*transported[:,None,:]
    f = overlap*density[:,:,:,None]
    g = f.transpose(1,0,3,2)
    near(f.sum(axis=(2,3)),mass)
    r = density.transpose(1,0,2)[:,:,None,:]/density[:,:,:,None]
    near(g,f*r)
    forward = np.sum(f*2*np.sqrt(r)/(1+r),axis=(2,3))
    joint = np.sum(np.sqrt(f*g),axis=(2,3))
    base = np.sqrt(mass*mass.T)
    near((forward+forward.T)/2,joint)
    check_le(joint,base)
    tau = np.sum(base-joint)
    omega = np.max(np.abs(np.log(transported)))/2
    check_le(tau,2*np.expm1(omega)**2)
    true = np.sum(A*R)**2
    near(np.sum(sign*base),true)
    signed = np.sum(sign*forward)
    check_le(abs(signed-true),(1+sigma)*tau)
    absolute = np.sum(np.abs(sign)*forward)
    check_le(absolute,np.sum(A*np.abs(R))**2)
    lower = np.sum(np.maximum(sign,0)*forward+np.minimum(sign,0)*mass)
    check_le(lower,true)
    check_le(true-lower,(1+sigma)*(tau+2*squared(A-R)+sigma))
    if tilt==0:
        near(signed,true)
    return float(signed),float(absolute),float(tau)


def projected_marks():
    count = 0
    strict = 0
    for m in (1,2,3):
        n = 3*m
        x,y = np.indices((n,n))
        labels = np.arange(n)//3
        group = [np.arange(n).reshape(m,3)[:,[(i+j)%3 for i in range(3)]].ravel()
                 for j in range(3)]
        proj = np.eye(n)-sum(np.eye(n)[g] for g in group)/3
        near(proj @ proj,proj)
        parts = (np.arange(m)[:,None]==labels).astype(float)
        for j in range(1,5):
            raw = (np.exp(np.sin((j+1)*x+(y+1)**2))/3+
                   j*np.eye(n)+j*(x//3==y//3))
            raw = raw @ raw.T
            U = sum(raw[g][:,g] for g in group)/3
            B = U @ U
            A = B/np.linalg.norm(B)
            M = A @ A
            pi1 = M.diagonal()
            gram2 = M**2
            freq = parts @ pi1
            P = parts @ (A**2) @ parts.T
            d = np.outer(freq,freq)-parts @ gram2 @ parts.T
            D = (np.outer(freq,freq)-d)/np.sqrt(np.outer(freq,freq))
            t = d.diagonal()/freq
            C = np.sqrt(np.minimum(P,np.minimum.outer(t,t))).clip(min=0)
            mark = proj @ A
            gamma = squared(mark)
            blocks = parts @ (mark**2) @ parts.T
            check_le(op(D),op(M))
            check_le(blocks,C**2)
            check_le(blocks.sum(axis=1),t)
            check_le(gamma,t.sum())
            check_le(op(mark),op(C))
            bygroup = sum(parts @ (A*(A-A[g])) @ parts.T for g in group)/3
            near(bygroup,blocks)
            near(gamma,1-sum(np.sum(A*A[g]) for g in group)/3)
            # 两个真实小圆弧 U(x,u)U(u,z) 的一条隐坐标。另一路已精确积分。
            hidden = (U[:,None,:]*U[None,:,:]/B[:,:,None]).reshape(n*n,n)
            near(hidden.sum(axis=1),1)
            roots,vec = np.linalg.eigh(A)
            f = np.abs(vec[:,-1])
            pf = np.outer(f,f)
            H = squared(M)
            V = squared(A @ M-H*A)/H**3
            keep = roots**2 >= H/2
            r = int(keep.sum())
            trial = (vec[:,keep] @ vec[:,keep].T)/sqrt(r)
            for tilt in (0.,0.02,0.25):
                den,_,_ = transport_test(A,pf,hidden,tilt,1)
                cert,abs_cert,tau = transport_test(A,trial,hidden,tilt,1/r)
                a = max(sqrt(max(0,cert-2*tau)),
                        1-0.5*(sqrt(max(0,2*(1-sqrt(abs_cert))))+
                               2*sqrt(squared(np.minimum(trial,0))))**2)
                check_le(a,np.sum(A*trial))
                dist = sqrt(max(0,2*r*(1-a)))
                check_le(a**4,r*H)
                check_le(V*a**12,(1+3*(1+dist)**2)**2*dist**2)
                R = mark/sqrt(gamma)
                signed,_,loss = transport_test(A,R,hidden,tilt,1)
                a_R = sqrt(max(0,signed-2*loss))
                check_le(a_R,sqrt(gamma))
                # 这里 Γ 用精确群平均，核对优化公式与饱和值。
                s = op(R)
                t_opt = max(0,a_R-s*sqrt(max(0,gamma-a_R*a_R)/(1-s*s)))
                root = t_opt*s+sqrt(max(0,gamma+t_opt*t_opt-2*t_opt*a_R))
                closed = (sqrt(gamma) if a_R<=s*sqrt(gamma) else
                          s*a_R+sqrt(max(0,(1-s*s)*(gamma-a_R*a_R))))
                near(root,closed,tol=1.e-7)
                check_le(gamma/op(M),gamma/den)
                check_le(op(mark)**2/op(M),root**2/den)
                if tilt==0:
                    near(den,op(M))
                    near(root**2/den,op(mark)**2/op(M),tol=2.e-7)
                elif loss>1.e-8:
                    strict += 1
                count += 1
    assert strict>=5
    print("TD66–81  标记、辅助片、可逆分箱",count,"组，严格亏量",strict)


def subcoupling_test():
    count = 0
    for n in range(2,10):
        x,y = np.indices((n,n+1))
        for j in range(1,7):
            prob = np.exp(np.sin(j*(x+2)*(y+3))+(j+1)*(x==y))
            prob /= prob.sum()
            aux = np.exp(np.cos((j+3)*np.arange(n)))
            aux /= aux.sum()
            K = np.sqrt(prob)
            W = K @ K.T
            pair = np.einsum("ij,kl->ijkl",prob,prob)
            moved = pair.swapaxes(0,2)
            aff = np.sum(np.sqrt(pair*moved))
            near(aff,squared(W))
            pf = np.einsum("ij,k->ikj",prob,aux)
            pr = pf.swapaxes(0,1)
            a1 = np.sum(np.sqrt(pf*pr))
            near(a1,np.sqrt(aux) @ W @ np.sqrt(aux))
            check_le(a1,sqrt(aff))
            common = np.minimum(pf,pr).sum()
            check_le(a1**2,common*(2-common))
            # 分层量化前后把所有隐值放进两个区间，亲和度方向只增。
            coarse = np.column_stack((prob[:,::2].sum(axis=1),prob[:,1::2].sum(axis=1)))
            check_le(aff,squared(np.sqrt(coarse) @ np.sqrt(coarse).T))
            # 首根分母与缺失移动份额，取独立的数值参数查代数方向。
            lam = op(W)
            gamma = (1-lam)*j/6
            miss = (1-gamma)*n/(n+1)
            hat = 1-miss
            move = 1-sqrt(1-miss**2)
            L = (hat-gamma)/lam
            check_le(1-miss/lam,L)
            check_le(0.5*max(0.,(1-L)*lam)**2,move)
            count += 1
    print("TD83–89  两圆到任意辅助表的亲和度、共同质量及标记比例",count)


def q8_torus():
    # Q8 仅用于有限群代数检查。两点沿环方向周期等距，每点一条横向自环。
    basis = np.concatenate((np.eye(4),-np.eye(4)),axis=0)
    mult = np.argmax(quatmul(basis[:,None,:],basis[None,:,:]) @ basis.T,axis=-1)
    inv = np.argmax(qinv(basis) @ basis.T,axis=-1)
    conj = mult[mult,np.broadcast_to(inv[:,None],mult.shape)]
    np.testing.assert_array_equal(mult[np.arange(8),inv],0)
    # 树规固定第一根环边为单位，剩余坐标为 U,V0,V1，商去同时共轭。
    def orbit(t):
        return min(map(tuple,conj[:,t]))
    orbits = {}
    for t in product(range(8),repeat=3):
        key = orbit(t)
        orbits[key] = orbits.get(key,0)+1
    idx = {key:i for i,key in enumerate(orbits)}
    p = np.array(list(orbits.values()))/8**3
    trans = np.array([idx[orbit((u,y,conj[u,x]))] for u,x,y in orbits])
    n = len(p)
    np.testing.assert_array_equal(trans[trans],np.arange(n))
    near(p,p[trans])
    perm = np.eye(n)[trans]
    proj = (np.eye(n)-perm)/2
    u,x,y = np.array(list(orbits)).T
    links = (np.zeros(n,dtype=int),u,x,y)
    endpoints = ((0,1),(1,0),(0,0),(1,1))
    cost = 1-basis @ basis.T
    mag = cost[x,y]+cost[y,conj[u,x]]
    near(mag[trans],mag)
    # 逐一平均两点的全部 64 种时间键。
    elec = []
    for h in product(range(8),repeat=2):
        total = np.zeros((n,n))
        for edge,(i,j) in zip(links,endpoints):
            moved = mult[mult[h[i],edge],inv[h[j]]]
            total += cost[edge[:,None],moved[None,:]]
        elec.append(total)
    elec = np.array(elec)
    labels = np.unique(mag,return_inverse=True)[1]
    parts = (np.arange(labels.max()+1)[:,None]==labels).astype(float)
    stats = []
    for beta in (0.5,1.4,3.2):
        v = np.exp(-0.5*beta*mag)*np.sqrt(p)
        T = np.outer(v,v)*np.exp(-beta*elec).mean(axis=0)
        near(T,T.T)
        near(T[trans][:,trans],T)
        assert np.linalg.eigvalsh(T)[0] > -1.e-12
        B = T @ T
        Z = squared(B)
        A = B/sqrt(Z)
        M = A @ A
        aff = np.sum(A*A[trans])
        raw = squared(np.sqrt(T*T[trans]) @ T)/Z
        gamma = squared(proj @ A)
        near(gamma,(1-aff)/2)
        check_le(raw,aff)
        near(squared(proj @ T @ T)/Z,gamma)
        roots = np.linalg.eigvalsh(T)
        Q = op(proj @ T)/roots[-1]
        near(Q**4,op(proj @ A)**2/op(M))
        near(gamma/op(M),np.sum((roots/roots[-1])**4)-np.sum((np.linalg.eigvalsh(T-proj @ T)/roots[-1])**4))
        # 同一标记分母上的试验 TD66。
        freq = parts @ M.diagonal()
        P = parts @ (A**2) @ parts.T
        d = np.outer(freq,freq)-parts @ (M**2) @ parts.T
        D = (np.outer(freq,freq)-d)/np.sqrt(np.outer(freq,freq))
        t = d.diagonal()/freq
        C = np.sqrt(np.maximum(0,np.minimum(P,np.minimum.outer(t,t))))
        check_le(gamma/op(M),sum(t)/op(D))
        check_le(Q**4,op(C)**2/op(D))
        stats.append((gamma,(1-raw)/2,Q**4))
    assert all(0<a<b for a,b,_ in stats)
    print("Q8 两点周期格，规轨道",n,"β=1.4 时 Γ、未动隐片上端、Q⁴",
          *(f"{v:.8g}" for v in stats[1]))


def readme_test():
    path = Path(__file__).resolve().parent
    md = (path/"README.md").read_text()
    references = re.findall(r"\]\((\.\./[^)]+)\)",md)
    assert references
    for ref in references:
        assert (path/ref).is_file(),ref
    tags = re.findall(r"\\tag\{TD(\d+[a-z]?)\}",md)
    assert tags == [str(i) for i in range(1,50)]+["49a","49b"]+[str(i) for i in range(50,90)],tags
    assert md.count(r"\[") == md.count(r"\]")
    assert md.count(r"\(") == md.count(r"\)")
    for formula in re.findall(r"\\\[(.*?)\\\]",md,re.S):
        assert formula.count("{")==formula.count("}"),formula
        assert re.findall(r"\\begin\{(\w+)\}",formula) == re.findall(r"\\end\{(\w+)\}",formula)[::-1],formula
    print("章节及相对引文",len(tags),len(set(references)))


def main():
    test_tags()
    test_path()
    q_lattice()
    quaternion_lattice()
    fourier_lattice()
    graph_test()
    physical_test()
    single_label_test()
    projected_marks()
    subcoupling_test()
    q8_torus()
    readme_test()
    print("TD 复算通过")


if __name__ == "__main__":
    main()

