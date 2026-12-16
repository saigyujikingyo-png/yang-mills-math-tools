"""第 133 轮无墙及整串前缀的有限复算。无生产数据，仅读标准库、NumPy。"""
import os
for item in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[item] = "1"
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
import math
import numpy as np

rng = np.random.default_rng(202612160133)
totals = Counter()
largest = 0.0


def check(tag, ok):
    if not ok:
        raise AssertionError(tag)
    totals[tag] += 1


def compare(tag, x, y, eps=4e-11):
    global largest
    e = float(np.max(np.abs(np.asarray(x) - np.asarray(y)))) / max(
        1.0, float(np.max(np.abs(x))), float(np.max(np.abs(y))))
    largest = max(e, largest)
    check(tag, e < eps)


def frob2(x):
    return float(np.sum(x * x))


def geometry():
    # 半格为单位，固定每面四根边的中点相对时间。其余三向自由。
    for n in (16, 32, 64, 256):
        d = n // 4
        for time in range(-16*n, 16*n, 2):
            for a, b in combinations(range(4), 2):
                dt = int(a == 0)
                du = int(b == 0)
                radial = [abs(time+i) for i in (dt, dt+2*du, du, du+2*dt)]
                v = [max(0, min(1, Q(2*n-2-t, n-4))) for t in radial]
                check("WS2_共面", max(v)-min(v) <= Q(1, d))
                if min(radial) < n:
                    check("WS2_快内组", min(v) == 1)
                if max(radial) > 2*n:
                    check("WS2_快外组", max(v) == 0)
                if any(n <= t <= 2*n for t in radial):
                    check("WS2_全部邻边", max(radial) < 3*n)


def heat_bath(p):
    # 以概率平方根从带权范数搬到普通欧氏空间。
    count = len(p)
    idx = np.arange(count)
    L = np.zeros((count, count))
    for shift in range(count.bit_length()-1):
        nbr = idx ^ (1 << shift)
        s = p + p[nbr]
        L[idx, idx] += p[nbr]/s
        L[idx, nbr] -= np.sqrt(p*p[nbr])/s
    return L


def prefixes():
    # 三根外边逐根揭开，第二根位置根据第一根的真值决定。
    # 在每个前缀先积掉未报外边，仅对六个内点的条件边缘更新。
    m, n = 3, 6
    ext = np.array(list(product((0, 1), repeat=m)))
    inside = np.array(list(product((0, 1), repeat=n)))
    first = np.arange(2**n)
    labels = inside[:, 2]
    f = np.eye(2)[labels]
    h = 0.94*f + 0.03*np.eye(2)[inside[:, 1]] + 0.03*np.eye(2)[inside[:, 3]]
    prefixes = []
    for start in (0, 1, 2):
        tree = []
        for row in ext:
            rest = [i for i in range(m) if i != start]
            if row[start]:
                rest.reverse()
            order = [start] + rest
            tree.append([tuple((i, int(row[i])) for i in order[:j])
                         for j in range(m+1)])
        prefixes.append(tree)

    informative = False
    different = False
    for rate in (2.0, 6.0, 24.0, 95.0):
        common = np.where(inside[:, 1:] == inside[:, :-1], rate, 1.0).prod(1)
        weight = np.array([common * np.where(inside[:, 0] == y[0], rate, 1) *
                           np.where(inside[:, -1] == y[2], rate, 1) *
                           np.where(inside[:, 0] == y[1], 1.7, 1.0) *
                           (1 + 2*y[0] + y[1] + 3*y[2]) for y in ext])
        weight /= weight.sum()
        # 用完整样本先求内部试函数的原单点残差。
        energy = np.zeros((len(ext), 2**n, len(f[0])))
        for shift in range(n):
            nbr = first ^ (1 << shift)
            a = weight[:, nbr]/(weight+weight[:, nbr])
            energy += (a[:, :, None] * (h[None, :, :]-h[None, nbr, :]))**2
        compare("WS2_边缘不改残差", energy, energy[0])
        full_success = np.max(weight @ f, axis=1).sum()
        cache = {}
        for tree in prefixes:
            nodes = {}
            for j in range(m+1):
                for key in set(row[j] for row in tree):
                    matches = [a for a, row in enumerate(tree) if row[j] == key]
                    if tuple(matches) not in cache:
                        p = weight[matches].sum(0)
                        mass = p.sum()
                        p /= mass
                        L = heat_bath(p)
                        v, W = np.linalg.eigh(L)
                        check("WS3_常数方向", abs(v[0]) < 1e-10 and v[1] > 0)
                        root = np.sqrt(p)[:, None]
                        compare("WS4_共同能量", np.diag((root*h).T @ L @ (root*h)),
                                p @ energy[0])
                        coeff = W.T @ (root*f)
                        cache[tuple(matches)] = v, coeff, p, mass
                    nodes[key] = cache[tuple(matches)]
            for bound in (0.001, 0.02, 0.1, 0.24, 0.45, 0.8):
                xi = 2*(h-f)**2 + 2*energy[0]/bound
                mean_xi = (weight.sum(0) @ xi).sum()
                report = {}
                for key, (v, coeff, p, mass) in nodes.items():
                    low = v <= bound
                    cnt = int(low.sum())
                    q = p @ f
                    lost = (coeff[~low]**2).sum(0)
                    deficit = lost/q
                    check("WS4_逐号", np.all(lost <= p @ xi + 5e-11))
                    check("WS4_预算", (1-deficit).sum() <= cnt + 5e-11)
                    check("WS4_名单", 1-sum(sorted(q, reverse=True)[:cnt]) <=
                          (p @ xi).sum()+5e-11)
                    report[key] = cnt, deficit, int(np.argmax(q)), mass
                for delta in (0.15, 0.5, 0.8):
                    ever = 0.
                    for a, path in enumerate(tree):
                        bad = np.zeros(2, bool)
                        for key in path:
                            cnt, deficit, _, _ = report[key]
                            bad |= deficit > delta
                            check("WS5_长度", sum(deficit <= delta) <= cnt/(1-delta))
                        ever += (weight[a] @ f) @ bad
                    check("WS5_全前缀", ever <= mean_xi/delta + 2e-10)
                # 首次秩为一时的实际错误，逐原子重放。
                hit = 0.
                fail = 0.
                times = set()
                for a, path in enumerate(tree):
                    for j, key in enumerate(path):
                        cnt, _, pred, _ = report[key]
                        if cnt <= 1:
                            hit += weight[a].sum()
                            fail += (weight[a] @ f)[1-pred]
                            times.add(j)
                            break
                check("WS6_同一费用", fail <= mean_xi + 2e-10)
                check("WS6_终端名单", hit <= full_success + mean_xi + 2e-10)
                check("WS6_规则重放", hit-fail <= full_success+2e-10)
                informative |= full_success+mean_xi < 1-1e-5
                different |= len(times) > 1
    check("WS6_非平凡上端", informative)
    check("WS6_不同分支", different)


def posterior():
    # 在严格正的有限后验表上计算投影谱和所有截取秩。
    for m in range(2, 16):
        for j in range(5):
            ny = int(rng.integers(2, 13))
            z = int(rng.integers(2, 10))
            p = rng.uniform(.01, 2., m)
            p /= p.sum()
            K = rng.uniform(.0001, 1., (m, z))**(1+j)
            K /= K.sum(1, keepdims=True)
            R = rng.uniform(.0001, 1., (z, ny))**(2+j)
            R /= R.sum(1, keepdims=True)
            pz, py = p @ K, p @ K @ R
            table = p[:, None]*(K @ R)
            post = table/py
            A = (post*py) @ post.T / np.sqrt(np.outer(p, p))
            eig = np.linalg.eigvalsh(A)[::-1]
            kappa = np.sum(py * np.sum(post**2, axis=0))
            compare("WS8_碰撞", kappa, p @ np.diag(A))
            for L in range(1, m+1):
                s = (np.sort(post, axis=0)[-L:].sum(0) @ py)
                check("WS8_夹界", kappa <= s + 1e-12 and s*s <= L*kappa+1e-12)
            UZ = np.sqrt(p[:, None]/pz)*K
            ZY = np.sqrt(pz[:, None]/py)*R
            compare("WS12_整壁分解", A, (UZ @ ZY) @ (UZ @ ZY).T)
            sg = np.linalg.svd(ZY, compute_uv=False)
            for level in (.001, .03, .2, .5, .92):
                check("WS12_逐根", (eig > level).sum() <= (sg > math.sqrt(level)).sum())
            L = np.sqrt(np.outer(p,p)) * (A @ A)
            cond = post @ (K @ R).T
            compare("WS13_条件均值", (cond*p)@cond.T, L)
            V = np.linalg.qr(rng.normal(size=(m,m)))[0]
            for r in range(m+1):
                P = V[:, r:] @ V[:, r:].T
                cost = np.trace(P @ L)
                check("WS13_尾平方", cost+1e-12 >= p.min()*(eig[r:]**2).sum())
                for level in (.001, .03, .2):
                    check("WS13_维数", cost+1e-12 >=
                          p.min()*level**2*max(0,(eig>level).sum()-r))

    # 确定分组，含只见常数和全部读回的端点。有限场的平移取恒等。
    for m in (4, 12, 24):
        for g in (1, 2, 4, m):
            B = np.eye(g)[np.arange(m) % g]
            P = B @ np.diag(1/B.sum(0)) @ B.T
            la, V = np.linalg.eigh(P)
            dark = V[:, la < .25] * math.sqrt(m)
            d = dark.shape[1]
            check("WS9_端点", d+g == m)
            check("WS7_逐场", (dark**2).sum(1).max() <= m+1e-12)
            if d:
                compare("WS7_投影", P @ dark, np.zeros_like(dark))
            check("WS10_标签上端", d <= m-np.count_nonzero(la > .35))
            compare("WS14_合计", d + sum(la > .25), m)


def transfer():
    # R20 的正半群。单片为完整图的顶点或边，边的两端各分一半。
    for m in (5, 7, 9):
        ends = list(combinations(range(m), 2))
        ne = len(ends)
        F = np.zeros((ne, m))
        for j, (i, k) in enumerate(ends):
            F[j,i] = F[j,k] = 1.
        F /= np.sqrt(m-1)
        M = np.vstack((np.eye(m), F*math.sqrt(m-1)/2))
        size = m + ne
        for D in (14., 33., 95.):
            gen = np.block([[-np.eye(m),np.sqrt(D)*F.T],
                            [np.sqrt(D)*F,-D*np.eye(ne)]])
            lam, C = np.linalg.eigh(gen)
            def W(t):
                return (C * np.exp(t*lam)) @ C.T if t else np.eye(size)
            P = C[:, lam >= -1] @ C[:, lam >= -1].T
            check("WT1_近根", sum(lam>=-1)==m)
            compare("WT1_半群", W(.5) @ W(.5), W(1))
            s = .5
            T = 4.
            U = W(s)
            check("WT1_逐元正", U.min() > 0)
            S = np.stack([(U*M[:, i]) @ U / (U @ U) for i in range(m)])
            compare("WT2_中点合计", S.sum(0), np.ones_like(U))
            J = np.stack([(P*M[:, i]) @ P for i in range(m)])
            compare("WT2_等迹分割", np.trace(J,axis1=1,axis2=2), np.ones(m))
            cutoff = np.array([.8 if min(abs(np.linalg.eigvalsh(a)-.8)) >= .05
                               else .9 for a in J])
            for i in range(m):
                check("WT2_门槛", min(abs(np.linalg.eigvalsh(J[i])-cutoff[i])) >= .05-1e-12)
            mask = S > cutoff[:, None, None]
            H = mask * U
            check("WT2_互斥", mask.sum(0).max() <= 1)
            Bs = []
            for i in range(m):
                ev, vec = np.linalg.eigh(H[i])
                check("WT2_秩一", (ev>.5).sum() == 1)
                bi = np.abs(vec[:, -1])
                compare("WT3_非负向量", H[i] @ bi, ev[-1]*bi)
                Bs.append(bi)
            Bs = np.stack(Bs, axis=1)
            us, sv, vt = np.linalg.svd(P @ Bs, full_matrices=False)
            v = us @ vt
            compare("WT3_极分解", v.T @ v, np.eye(m))
            compare("WT3_真投影", P @ v, v)
            check("WT3_极分解误差", frob2(v-P@Bs) <=
                  frob2(Bs.T@P@Bs-np.eye(m))+2e-11)
            # 每列各自选带宽、插入与补弧。零宽包含对角乘法。
            z = np.empty_like(v)
            w = np.empty_like(v)
            ell = T/2-s
            misses = []
            for i in range(m):
                b = (.0, .125, .25, .375)[i % 4]
                u = v[:, i]
                Hi = H[i]
                w[:,i] = W(b) @ np.abs(u)
                chosen = rng.choice(np.array([-1.,1.]), size=(size,size))
                G = W(b)*chosen
                z[:,i] = G @ u
                check("WT5_正支配", np.min(w[:,i]-np.abs(z[:,i]))>=-1e-12)
                Qm = U-Hi
                check("WT6_剩余非负", np.min(Qm)>=0.)
                check("WT6_逐列", np.linalg.norm(Qm @ z[:,i]) <=
                      np.linalg.norm(Qm @ w[:,i])+1e-12)
                d = (ell-b)*((i+1)/(m+1))
                A = W(d) @ G @ W(ell-b-d)
                double_tag = np.trace(Hi @ A @ Hi @ W(ell))
                single_tag = np.trace(Hi @ A @ W(T/2))
                mismatch = np.trace(Hi @ W(ell) @ Qm @ W(ell))
                check("WT8_删去次号", abs(single_tag-double_tag) <= mismatch+1e-11)
                misses.append(mismatch)
                Tri = np.outer(u,u)
                E = np.linalg.norm(Hi-Tri)
                op = np.linalg.norm
                bound = (op(A,2)*op(W(ell),2)*E*(op(Hi)+1) +
                         op(G,2)*max(1.,op(W(T),2))**2 * (2*ell) * op(gen@u))
                check("WT8_迹差", abs(double_tag-u @ G @ u) <= bound+1e-11)
                # 单号的圆律直接按四个端点相乘后求和。
                if i == 0:
                    direct = np.einsum("ij,jk,kl,li->",Hi,A,Hi,W(ell),optimize=False)
                    compare("WT8_四端点", double_tag, direct)
            check("WT4_总漏率", 0 <= sum(misses) <= np.trace(W(T))+1e-10)
            check("WT5_列算子", np.linalg.norm(z,2) <= np.linalg.norm(w,2)+1e-12)
            # 每次插入后留正空弧，在全空间核验逐段替换。
            for i in range(m):
                src = v[:,i]
                for k in (1,2,4,8):
                    cur = src
                    value = 1.
                    total = .0
                    loss = .0
                    A = np.eye(size)
                    for j in range(k):
                        b = ((j+i)%3)*.0625
                        gap = .25+((i+2*j)%3)*.0625
                        sig = np.fromfunction(lambda x,y:1-2*((x*y+i*x+y+j)%3==0),
                                              (size,size))
                        G = W(b)*sig
                        scalar = (src@G@src)/max(1.,np.linalg.norm(G,2))
                        B = W(gap)@G
                        loss += frob2(B@src-scalar*src)
                        cur = B@cur
                        value *= scalar
                        total += b+gap
                        A = B@A
                        check("WT13_连乘支配", np.all(np.abs(A)<=W(total)+1e-11))
                    bound = math.exp(2*total*max(0.,lam[-1]))*k*loss
                    check("WT13_全输出", frob2(cur-value*src)<=bound+1e-11)
            for R in (1.,D-1,D+.25,D+8):
                cols = C[:, lam >= -R]
                PR = cols @ cols.T
                check("WT5_上端", frob2((PR-U) @ z) <=
                      frob2(PR-U) * np.linalg.norm(z,2)**2+1e-11)
                e1 = frob2((PR-U) @ z)
                e2 = sum(frob2((U-H[i]) @ w[:,i]) for i in range(m))
                e3 = sum(frob2((H[i]-np.outer(v[:,i],v[:,i])) @ z[:,i])
                         for i in range(m))
                leak = PR @ z - v * np.sum(v*z,axis=0)
                check("WT5_逐列泄漏", frob2(leak) <= 3*(e1+e2+e3)+1e-11)
                x = rng.normal(size=m)
                trace_norm = np.linalg.svd((leak*x)@v.T,compute_uv=False).sum()
                check("WT9_迹范数", trace_norm <= np.linalg.norm(x)*np.linalg.norm(leak)+1e-11)


def neutral():
    # 三位平移中心的真实置换平均。非整轨道组同时投影后可以重叠。
    for blocks in (4, 8, 12):
        n = blocks * 8
        Pi = np.zeros((n,n))
        for g in range(8):
            Pi += np.eye(n)[np.arange(n) ^ g]/8
        compare("WT10_中心平均", Pi@Pi,Pi)
        for _ in range(21):
            order = rng.permutation(n)
            span = []
            for group in order.reshape((-1,16)):
                T = Pi[:,group]
                U,vals,_ = np.linalg.svd(T,full_matrices=False)
                good = vals >= .25
                check("WT11_组维数", sum(good)>=2)
                keep = U[:, good]
                lost = U[:, ~good]
                # 再与同一个窄窗取交。显式解出不在窗内的坐标约束。
                E = np.eye(n)[:,:8] @ np.ones(8)/np.sqrt(8)
                surviving = (keep.shape[1]-int(np.linalg.norm(E @ keep)>1e-9))
                check("WT11_取交", surviving >= 16/15-1)
                if lost.size:
                    check("WT11_舍去", (vals[~good]**2).sum() <= 1.+1e-12)
                span.append(keep)
            check("WT11_联合", np.linalg.matrix_rank(np.hstack(span),tol=1e-8) >= n/16)



def cube_signs():
    # 开时间、三向周期。负号为一，所有上链均在模二上。
    T = 7
    L = 7
    shape = (T, L, L, L)
    def shift(a, j):
        return np.roll(a, -1, axis=j)
    def grad(site):
        e = np.stack([site ^ shift(site, i) for i in range(4)], axis=-1)
        e[-1, ..., 0] = False
        return e
    def curl(e):
        faces = {}
        for a, b in combinations(range(4), 2):
            u, v = e[..., a], e[..., b]
            tab = u ^ shift(v,a) ^ shift(u,b) ^ v
            if a == 0:
                tab[-1] = False
            faces[a,b] = tab
        return faces
    def period(s):
        ans = []
        for a in (1,2,3):
            cycles = np.logical_xor.reduce(s[..., a],axis=a-1)
            check("WC2_平坦周期一致", cycles.max() == cycles.min())
            ans.append(int(cycles.flat[0]))
        return tuple(ans)
    def lift(faces):
        e = np.zeros(shape+(4,),dtype=bool)
        for a in (1,2,3):
            e[1:,...,a] = np.logical_xor.accumulate(faces[0,a][:-1],axis=0)
        for key, value in curl(e).items():
            check("WC2_时间柱递推", np.array_equal(value, faces[key]))
        return e
    def flat(bits):
        e = np.zeros(shape+(4,),dtype=bool)
        for j,k in enumerate(bits,1):
            sl = [slice(None)]*4
            sl[j] = L-1
            e[(*sl,j)] = bool(k)
        return e
    for case in range(8):
        # 一块离两端有余量的扰动，空间投影不绕圈。
        s = np.zeros(shape+(4,),dtype=bool)
        s[2:5,2:5,2:5,2:5] = rng.integers(2,size=(3,3,3,3,4),dtype=np.int8)
        for j in (1,2,3):
            s = np.roll(s,int(rng.integers(L)),axis=j)
        F = curl(s)
        for a,b,c in combinations(range(4),3):
            x,y,z = F[a,b], F[a,c], F[b,c]
            cob = x ^ shift(x,c) ^ y ^ shift(y,b) ^ z ^ shift(z,a)
            check("WC2_立方闭合", not np.any(cob[:-1] if a == 0 else cob))
        theta = lift(F)
        check("WC2_右端周期", period(theta[-1]) == (0,0,0))
        sites = np.zeros(shape,dtype=bool)
        for coord in product(range(L),repeat=3):
            for i in range(3):
                if coord[i]:
                    before = list(coord)
                    before[i] -= 1
                    sites[(-1,*coord)] = sites[(-1,*before)] ^ theta[(-1,*before,i+1)]
                    break
        theta ^= grad(sites)
        check("WC2_固定两端", not np.any(theta[[0,-1],...,1:]))
        for key, value in curl(theta).items():
            check("WC2_修补后面号", np.array_equal(value,F[key]))
        for bits in product((0,1),repeat=3):
            site = rng.integers(2,size=shape,dtype=np.int8).astype(bool)
            eps = s ^ flat(bits) ^ grad(site)
            ratio = theta ^ eps
            check("WC2_内段平坦", not any(np.any(x) for x in curl(ratio).values()))
            check("WC2_中心不丢", period(ratio[2]) == period(ratio[4]) == bits)
    # 反查。时间界面插入一整张非平凡截口，终端周期不能用顶点号消掉。
    for bits in product((0,1),repeat=3):
        if not any(bits):
            continue
        jump = flat(bits)
        jump[:3] = False
        F = curl(jump)
        z = lift(F)
        check("WC2_跨带阻挠", period(z[-1]) == bits and period(z[0]) == (0,0,0))
        check("WC2_远壁均平坦", all(not np.any(u[:2]) and not np.any(u[4:])
                              for u in F.values()))
    # 局部概率估价使用简单路而非连通动物数。
    check("WC2_激活底数", (2*2048)**2 * Q(12,2**40) < Q(1,4))


def code_count():
    # 轨道大小 1、2、4、8 混合。无噪声时中心固定空间与中性重数相同。
    for n in range(1,13):
        sizes = [1 << int(x) for x in rng.integers(0,4,size=n)]
        m = sum(sizes)
        actions = []
        for g in range(8):
            off = 0
            perm = []
            for t in sizes:
                perm += [off+(j ^ (g % t)) for j in range(t)]
                off += t
            actions.append(np.eye(m)[perm])
        E = sum(actions)/8
        compare("WC5_固定空间", E@E, E)
        compare("WC5_中性重数", np.trace(E), n)
        check("WC5_八分之一", 8*int(np.trace(E)) >= m)
        for a in range(4):
            Z = rng.uniform(.1,2,(m,5+a))
            Z = E @ Z
            Z /= Z.sum(1,keepdims=True)
            R = rng.uniform(.01,1,(5+a,3+a))
            R /= R.sum(1,keepdims=True)
            U = Z @ R
            H = (Z/Z.sum(0)) @ Z.T
            Y = (U/U.sum(0)) @ U.T
            compare("WC8_中性可见", E@H@E, H)
            for threshold in (.0001, .002, .03, .6):
                r = int(sum(np.linalg.eigvalsh(H) > threshold))
                r2 = int(sum(np.linalg.eigvalsh(Y) > threshold))
                check("WC7_传递", r2 <= r)
                dark = sum(np.linalg.eigvalsh(E-H) >= 1-threshold)
                check("WC8_分配", r+dark == n)



def coded_rows():
    # 各行使用互不相同的最佳概率表。列矩阵的对角和只花一份公共秩。
    for n in range(1,22):
        weights = [1 << int(i) for i in rng.integers(0,4,size=n)]
        p = [Q(x,sum(weights)) for x in weights]
        for r in range(1,n+1):
            columns = []
            for _ in range(r):
                nums = [int(i) for i in rng.integers(1,40,size=n)]
                columns.append([Q(x,sum(nums)) for x in nums])
            best = [max(row[i] for row in columns) for i in range(n)]
            check("WC11_按不同轨道", sum(best)<=r)
            check("WC9_平均", sum(x*y for x,y in zip(best,p))<=sum(sorted(p,reverse=True)[:r]))
            check("WC9_最坏", min(best) <= Q(r,n))
            # 取固定 r 个参考点质量可达平均上界。
            support = sorted(range(n),key=p.__getitem__,reverse=True)[:r]
            check("WC9_平均锐度",sum(p[i] for i in support)==sum(sorted(p,reverse=True)[:r]))
            if n%r==0:
                laws = [[Q(r,n) if i%r==j else Q(0) for i in range(n)] for j in range(r)]
                check("WC9_最坏锐度", all(sum(row)==1 for row in laws) and
                      min(max(row[i] for row in laws) for i in range(n)) == Q(r,n))
            # 反查带误差的起终配对，联合律在各起点可有不同噪声。
            rates = [Q(int(t),100) for t in rng.integers(0,17,size=n)]
            reals = [[(1-rates[i])*int(i==j)+rates[i]*p[j] for j in range(n)]
                     for i in range(n)]
            res = [max(sum(min(x,y) for x,y in zip(reals[i],row)) for row in columns)
                   for i in range(n)]
            failure = sum(p[i]*(1-reals[i][i]) for i in range(n))
            check("WC9_漏率", sum(x*y for x,y in zip(res,p))<=
                  failure + sum(sorted(p,reverse=True)[:r]))
            # 有符号组合和距任意余维子空间的一范下端。
            s = [int(i) for i in rng.integers(-7,8,size=n)]
            radius = max(1-reals[i][i] for i in range(n))
            length = sum(abs(sum(u*v for u,v in zip(s,col))) for col in zip(*reals))
            check("WC12_一范下端", (1-2*radius)*sum(map(abs,s)) <= length <= sum(map(abs,s)))
            if r<n:
                for i in range(n):
                    for j in range(i):
                        sep = sum(abs(u-v) for u,v in zip(reals[i],reals[j]))/2
                        check("WC12_成对", sep >= 1-2*radius)
                # n-r 个支撑互斥的法向。每组改最大坐标实现一范最短距离。
                sets = [list(range(i,n,n-r)) for i in range(n-r)]
                normal = [int(x) or 1 for x in rng.integers(-8,9,size=n)]
                diag = [Q(0)]*n
                for group in sets:
                    den = sum(normal[i]**2 for i in group)
                    for i in group:
                        diag[i] = Q(normal[i]**2,den)
                check("WC13_余维", sum(diag)==n-r)
                dist = []
                for i,row in enumerate(reals):
                    q = row.copy()
                    d = Q(0)
                    for group in sets:
                        pivot = max(group,key=lambda k:abs(normal[k]))
                        correction = sum(row[k]*normal[k] for k in group)/normal[pivot]
                        d += abs(correction)
                        q[pivot] -= correction
                        check("WC13_有符号行", sum(q[k]*normal[k] for k in group)==0)
                    check("WC13_一范距离", d==sum(abs(u-v) for u,v in zip(q,row)))
                    check("WC13_投影下端", d+2*(1-row[i]) >= diag[i])
                    dist.append(d)
                check("WC13_最坏", max(dist) >= 1-2*radius)
                check("WC13_平均", sum(x*y for x,y in zip(dist,p)) + 2*failure >=
                      1-sum(sorted(p,reverse=True)[:r]))


if __name__ == "__main__":
    geometry()
    prefixes()
    posterior()
    transfer()
    neutral()
    cube_signs()
    code_count()
    coded_rows()
    for name, n in sorted(totals.items()):
        print(f"{name}  {n}")
    print(f"合计 {sum(totals.values())}，最大归一化等式残差 {largest:.3g}")
