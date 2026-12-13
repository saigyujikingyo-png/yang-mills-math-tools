"""有限浮点交叉核验，仅用标准库。不以数值替代渐近或谱的证明。"""

from itertools import combinations, product
from math import (atan2, atanh, cos, exp, fsum, isfinite, log, log1p, prod,
                  sin, sqrt)


def need(condition, tag):
    if not condition:
        raise AssertionError(tag)


def flat(A):
    return [v for row in A for v in row]


def norm(A):
    return sqrt(fsum(v*v for v in flat(A)))


def close(A, B, tag, tol=3e-9):
    if isinstance(A, (int, float)):
        A, B = [[A]], [[B]]
    need(len(A) == len(B) and len(A[0]) == len(B[0]), (tag, "shape"))
    err = norm(linear(A, B, -1))
    need(isfinite(err) and err <= tol*max(1, norm(B)), (tag, err))
    return err


def mat(m, n, fn):
    return [[fn(i, j) for j in range(n)] for i in range(m)]


def diag(v):
    return mat(len(v), len(v), lambda i, j: v[i] if i == j else 0.0)


def eye(d):
    return diag([1.0]*d)


def tr(A):
    return list(map(list, zip(*A)))


def linear(A, B, factor=1):
    return [[a+factor*b for a, b in zip(aa, bb)] for aa, bb in zip(A, B)]


def mul(A, *args):
    for B in args:
        need(len(A[0]) == len(B), "matrix product")
        cols = tr(B)
        A = [[fsum(a*b for a, b in zip(row, col)) for col in cols] for row in A]
    return A


def block(A, B, C, D):
    return [a+b for a, b in zip(A, B)] + [c+d for c, d in zip(C, D)]


def quadratic(A):
    return mul(tr(A), A)


def eig(A):
    # 实对称矩阵的 Jacobi 对角化，由剩余非对角项验收。
    d = len(A)
    V = eye(d)
    H = [row[:] for row in A]
    for _ in range(200*d*d):
        p, q = max(combinations(range(d), 2), key=lambda a: abs(H[a[0]][a[1]]))
        if abs(H[p][q]) < 2e-15:
            break
        theta = atan2(2*H[p][q], H[p][p]-H[q][q])/2
        R = eye(d)
        R[p][p] = R[q][q] = cos(theta)
        R[p][q], R[q][p] = -sin(theta), sin(theta)
        H = mul(tr(R), H, R)
        V = mul(V, R)
    w = [H[i][i] for i in range(d)]
    close(quadratic(V), eye(d), "eigen orthogonality", 2e-12)
    close(mul(V, diag(w), tr(V)), A, "eigen residual", 2e-12)
    return w, V


def symmetric_power(A, p):
    vals, V = eig(A)
    need(min(vals) > -1e-11, "PSD")
    return mul(V, diag([v**p if v > 1e-11 else 0 for v in vals]), tr(V))


def singular(A):
    vals, V = eig(quadratic(A))
    keep = sorted((i for i, x in enumerate(vals) if x > 1e-12),
                  key=lambda i: -vals[i])
    s = [sqrt(vals[i]) for i in keep]
    V = [[row[i] for i in keep] for row in V]
    U = mul(A, V, diag([1/x for x in s]))
    close(mul(U, diag(s), tr(V)), A, "singular residual")
    close(quadratic(U), eye(len(s)), "singular orthogonality")
    return s, U, V


def centered(K, mu, nu):
    m, n = len(mu), len(nu)
    left = mat(m, m, lambda i, j: (i == j)-mu[j])
    right = mat(n, n, lambda i, j: (i == j)-nu[j])
    return mul(diag([sqrt(x) for x in mu]), left, K, tr(right),
               diag([sqrt(y) for y in nu]))


def positive_log(K):
    return [[log(v) for v in row] for row in K]


def bridge_check(T, T2):
    # 两格时距，直接积分 (30)。双 Simpson 在 48、96 网格上作一次外推。
    left, right = (0, 1), (2, 0)
    l, ll = left
    r, rr = right
    target = log(T2[l][r]*T2[ll][rr]/T2[l][rr]/T2[ll][r])
    a = [log(T[l][i]/T[ll][i]) for i in range(3)]
    b = [log(T[i][r]/T[i][rr]) for i in range(3)]
    def cov(u, v):
        weights = [T[ll][i]*T[i][rr]*exp(u*a[i]+v*b[i]) for i in range(3)]
        def mean(q):
            return fsum(x*y for x, y in zip(weights, q))/sum(weights)
        return mean([x*y for x, y in zip(a, b)])-mean(a)*mean(b)
    def integral(n):
        grid = [(i/n, 1 if i in (0, n) else (4 if i % 2 else 2)) for i in range(n+1)]
        return fsum(p*q*cov(u, v) for u, p in grid for v, q in grid)/(9*n*n)
    val = (16*integral(96)-integral(48))/15
    return close(val, target, "bridge", 1e-8)


def compare_tilts(P, S, reference, A):
    """独立检查 (70) 的两个熵恒等式。采用真边缘积以外的乘积参考。"""
    n = len(P)
    def prob(weight):
        total = fsum(flat(weight))
        return mat(n, n, lambda i, j: weight[i][j]/total)
    def kl(p, q):
        return fsum(a*log(a/b) for a, b in zip(flat(p), flat(q)))
    def mean(p, f):
        return fsum(a*b for a, b in zip(flat(p), flat(f)))
    def tilted(p, scale):
        return mat(n, n, lambda i, j: p[i][j]*exp(scale*A[i][j]))
    R = prob(reference)
    L = prob(tilted(P, -1))
    B = tilted(S, 1)
    J = mat(n, n, lambda i, j: log(P[i][j]/R[i][j])-A[i][j])
    close(kl(P, R), kl(P, L)+mean(P, J)-mean(L, J)+kl(L, R),
          "product reference", 3e-13)
    close(kl(P, prob(B)), kl(P, S)-mean(P, A)+log(fsum(flat(B))),
          "forward tilt", 3e-13)
    need(kl(P, R) > kl(P, S)+1e-5 and kl(L, R) > 1e-5, "nontrivial references")
    # 从不同的底分布正反倾斜，二阶导应为对应方差。
    for base in (P, S):
        step = 1/128
        def derivative(h):
            return (log(fsum(flat(tilted(base, h))))+
                    log(fsum(flat(tilted(base, -h)))))/h**2
        var = mean(base, [[a*a for a in row] for row in A])-mean(base, A)**2
        close((4*derivative(step/2)-derivative(step))/3, var, "curvature", 3e-9)


def check_transfer():
    # 3 状态格步。空弧 2、3 步，两带 1、2 步。使用计数底。
    T = [[19/32, 6/32, 1/320], [6/32, 21/32, 10/32], [1/320, 10/32, 22/32]]
    need(min(eig(T)[0]) > 0.29, "transfer positive")
    m, R = 3, 8
    power = [eye(m)]
    for _ in range(R):
        power.append(mul(power[-1], T))
    K = fsum(power[R][i][i] for i in range(m))
    pi = [power[R][i][i]/K for i in range(m)]
    def corr(s):
        return mat(m, m, lambda i, j:
                   (power[s][i][j]*power[R-s][i][j]/K-pi[i]*pi[j])/sqrt(pi[i]*pi[j]))
    def log_kernel(s):
        return centered(positive_log(power[s]), pi, pi)
    D2, D3 = log_kernel(2), log_kernel(3)
    C0, C1, C2, C3, C4 = [corr(s) for s in range(5)]
    comm = norm(linear(mul(C1, D2), mul(D2, C1), -1))
    need(comm > .04, "noncommuting")
    need(min(eig(D2)[0]) < -.01 and min(eig(D3)[0]) < -.008, "negative directions")
    for s in (1, 2, 3, 4):
        vals = eig(corr(s))[0]
        need(min(vals) > -1e-11 and max(vals) < 1, ("correlation", s))
    pairs = list(product(range(m), repeat=2))
    n = len(pairs)
    b, d, p, q = 2, 3, 1, 2
    def raw(x, y):
        x0, x1 = x
        y0, y1 = y
        return (power[p][x0][x1]*power[b][x1][y0]*power[q][y0][y1]
                * power[d][y1][x0]/K)
    P = [[raw(x, y) for y in pairs] for x in pairs]
    mu, nu = list(map(fsum, P)), list(map(fsum, tr(P)))
    close(sum(mu), 1, "probability")
    SX = diag([sqrt(v) for v in mu])
    SY = diag([sqrt(v) for v in nu])
    S = mat(n, n, lambda i, j: mu[i]*nu[j])
    reference = [[power[p][x[0]][x[1]]*power[q][y[0]][y[1]]
                  for y in pairs] for x in pairs]
    a0 = sum(j*w for j, w in enumerate(pi))
    A0 = [[.4*(x[1]-a0)*(y[0]-a0) for y in pairs] for x in pairs]
    compare_tilts(P, S, reference, A0)
    logp = mat(n, n, lambda i, j: log(P[i][j]/S[i][j]))
    full = centered(logp, mu, nu)
    def embedding(marg, order):
        def value(i, j):
            axis = order[j//m]
            index = j % m
            return sqrt(marg[i]/pi[index])*((pairs[i][axis] == index)-pi[index])
        return mat(n, 2*m, value)
    AX, AY = embedding(mu, [1, 0]), embedding(nu, [0, 1])
    GX, GY = block(C0, C1, C1, C0), block(C0, C2, C2, C0)
    close(quadratic(AX), GX, "GX")
    close(quadratic(AY), GY, "GY")
    zero = diag([0.0]*m)
    arcs = block(D2, zero, zero, D3)
    close(mul(AX, arcs, tr(AY)), full, "log factorization")
    CP = mat(n, n, lambda i, j: (P[i][j]-S[i][j])/sqrt(S[i][j]))
    J = block(C2, C4, C3, C3)
    close(mul(tr(AX), CP, AY), J, "two-arc J")
    W = mul(symmetric_power(GX, .5), arcs, symmetric_power(GY, .5))
    s, h, k = singular(W)
    full_values = singular(full)[0]
    need(len(s) == 4, "four modes")
    close([s], [full_values], "merged singular values")
    iGX, iGY = symmetric_power(GX, -.5), symmetric_power(GY, -.5)
    U, V = mul(AX, iGX, h), mul(AY, iGY, k)
    M = mul(tr(h), iGX, J, iGY, k)
    close(M, mul(tr(U), CP, V), "polar product")
    width = len(s)
    R0 = diag([sqrt(t) for t in s])
    cov = mul(R0, linear(linear(eye(width), eye(width)), linear(M, tr(M))), R0)
    f = mul(diag([1/u[i] for i, u in enumerate(SX)]), U, R0)
    g = mul(diag([1/v[i] for i, v in enumerate(SY)]), V, R0)
    offsets = [0.2, -1.25, .75, 1.9]
    def signal(i, j):
        return [a+b for a, b in zip(f[i], g[j])]
    def direct(a, b0):
        return fsum(P[i][j]*signal(i, j)[a]*signal(i, j)[b0]
                    for i, j in product(range(n), repeat=2))
    close(cov, mat(width, width, direct), "true covariance")
    def shifted(i, j):
        return logp[i][j]+fsum(z*e-e*e/2 for z, e in zip(offsets, signal(i, j)))
    resid = centered(mat(n, n, shifted), mu, nu)
    need(norm(resid) < 1e-12, "positive Gaussian product")
    Bstar = .5*fsum(log1p(v) for v in eig(cov)[0])
    B = .5*fsum(log1p(cov[i][i]) for i in range(width))
    H = .5*fsum(cov[i][i] for i in range(width))
    Jeffreys = fsum((a-b0)*l for a, b0, l in zip(flat(P), flat(S), flat(logp)))
    close(H, sum(s)+Jeffreys, "minimum average")
    need(0 < Bstar <= B+1e-12 and B <= H <= 2*sum(s)+1e-12, "budgets")
    # (29) 对四个端点逐项直接验算。
    diffs = mat(n, m, lambda i, j: sqrt(pi[pairs[i][0]]*pi[pairs[i][1]]/(2*pi[j]))
                *((pairs[i][0] == j)-(pairs[i][1] == j)))
    close(quadratic(diffs), C0, "difference isometry")
    def ratio(i, j):
        x, xx = pairs[i]
        y, yy = pairs[j]
        T2 = power[2]
        return (.5*sqrt(pi[x]*pi[xx]*pi[y]*pi[yy])
                *log(T2[x][y]*T2[xx][yy]/T2[x][yy]/T2[xx][y]))
    close(mul(diffs, D2, tr(diffs)), mat(n, n, ratio), "cross ratio")
    err = bridge_check(T, power[2])
    print(f"三态不对易转移，交换子范数 {comm:.6f}，合并奇异值 {[round(t, 7) for t in s]}")
    print(f"高斯生成 B*={Bstar:.8f} <= B={B:.8f} <= EH={H:.8f}，桥积分差 {err:.3g}")


def check_slope():
    # 枚举 4 对二元变量的全部 Walsh 方向，以及优化前后的全部 256 项。
    theta = [.42, .24, .08, .025]
    n = len(theta)
    def phi(x):
        return ((1+x)*log1p(x)+(1-x)*log1p(-x))/2
    states = list(product([-1, 1], repeat=n))
    def density(x, y, u):
        return prod(1+a*b*v for a, b, v in zip(x, y, u))
    for t in [.005, .04, .16, .31, .5]:
        v = [max(x-t, 0) for x in theta]
        F = sum(phi(x)-phi(y) for x, y in zip(theta, v))
        slope = sum(atanh(y) for y in v)
        kl = 0
        for x, y in product(states, repeat=2):
            p, q = density(x, y, theta), density(x, y, v)
            kl += p*log(p/q)/4**n
        close(kl, F-t*slope, "intercept", 2e-12)
        op = max(prod(x for x, b in zip(theta, mask) if b)
                 -prod(y for y, b in zip(v, mask) if b)
                 for mask in product([0, 1], repeat=n))
        close(op, min(t, max(theta)), "Walsh operator")
        need(kl <= 2/3*sum(min(x, t)**2 for x in theta)+1e-12, "slope tail")
    print("二元 4 模态，5 个半径的全部 Walsh 方向、256 项相对熵和截距")


def check_gaussian():
    # 直接用环协方差验证精度矩阵的典型相关结论。
    def inverse(A):
        d = A[0][0]*A[1][1]-A[0][1]*A[1][0]
        return [[A[1][1]/d, -A[0][1]/d], [-A[1][0]/d, A[0][0]/d]]
    def det(A):
        return A[0][0]*A[1][1]-A[1][0]*A[0][1]
    total = 0
    for b, d, p, q in product([.25, .6, 2.0], [.35, 1.2, 2.4], [.3, 1, 1.9], [.3, 1, 1.9]):
        R = b+d+p+q
        def corr(s):
            return (exp(-s)+exp(s-R))/(1+exp(-R))
        def diagblock(s):
            return [[1, corr(s)], [corr(s), 1]]
        cross = [[corr(b), corr(b+q)], [corr(b+p), corr(d)]]
        D = mul(inverse(diagblock(p)), cross, inverse(diagblock(q)), tr(cross))
        trace = D[0][0]+D[1][1]
        disc = sqrt(max(0, trace**2-4*det(D)))
        vals = [sqrt(max(0, (trace+s*disc)/2)) for s in [-1, 1]]
        W = sum(atanh(x) for x in vals)
        upper = atanh(exp(-b))+atanh(exp(-d))
        need(atanh(corr(b)) <= W+1e-10 and W <= upper+1e-10, "Gaussian arcs")
        if p == q:
            close(W, upper, "same width", 2e-11)
        total += 1
    for c in [.001, .1, 1.0, 3.0]:
        for M in [1, 3, 19, 200]:
            s = sqrt(1-exp(-2*c/M))
            phi = ((1+s)*log1p(s)+(1-s)*log1p(-s))/2
            close((M*phi+c)/s, M*atanh(s), "entropy optimizer", 1e-11)
            need(M*atanh(s) <= c+sqrt(2*M*c), "entropy budget")
    print(f"高斯原圆 {total} 组协方差，等宽 27 组，熵参数 16 组")
