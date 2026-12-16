#!/usr/bin/env python3
"""WL1–37 确定性有限复算。仅用标准库，直接运行不写文件。"""
from fractions import Fraction as F
from itertools import product
from math import (acos, cos, cosh, exp, fsum, isfinite, log, pi, sin,
                  sinh, sqrt, tanh)


def eq(x, y, tol=2e-11):
    if not isfinite(x+y) or abs(x-y) > tol*(1+max(abs(x), abs(y))):
        raise ValueError((x, y, abs(x-y)))


def le(x, y, tol=2e-11):
    if not isfinite(x+y) or x > y + tol*(1+abs(y)):
        raise ValueError((x, y))


def normrow(x):
    s = fsum(x)
    return [a/s for a in x]


def dot(x, y):
    return fsum(a*b for a, b in zip(x, y))


def vec(*terms):
    return tuple(fsum(c*x[i] for c, x in terms) for i in range(4))


def diff(x, y):
    return vec((1, x), (-1, y))


def unit(x):
    t = sqrt(dot(x, x))
    return tuple(a/t for a in x)


def quat(i):
    return unit(tuple(sin((i+2)*(j+1.73)) + cos(.31*i+.6*j) for j in range(4)))


def bar(x):
    return (x[0], -x[1], -x[2], -x[3])


def mul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def mv(M, v):
    return [dot(row, v) for row in M]


def mm(A, B):
    cols = list(zip(*B))
    return [[dot(row, col) for col in cols] for row in A]


def transpose(A):
    return list(zip(*A))


def trace(A):
    return fsum(A[j][j] for j in range(len(A)))


def test_mirrors():
    # 非对称插入，镜像改变次序。底核为一个实正定的真有限状态转移。
    count = 0
    for n in range(2, 8):
        t = [[1 + 7*(i == j) + ((i+1)*(j+1) % 4)/4 for i in range(n)]
             for j in range(n)]
        t2 = mm(t, t)
        z = trace(mm(t2, t2))
        for shift in range(6):
            ins = [[[((i+2*j+3*k+shift) % 7)/7 for k in range(n)]
                    for j in range(n)] for i in range(n)]
            v = [[fsum(t[i][k]*t[k][j]*ins[i][j][k] for k in range(n))
                  for j in range(n)] for i in range(n)]
            a = trace(mm(v, t2))/z
            b = trace(mm(v, transpose(v)))/z
            actual = fsum(t[i][k]*t[k][j]*t[j][l]*t[l][i] *
                          ins[i][j][k]*ins[i][j][l]
                          for i, j, k, l in product(range(n), repeat=4))/z
            eq(actual, b)
            var = fsum(t2[i][j]**2 * (v[i][j]/t2[i][j]-a)**2
                       for i, j in product(range(n), repeat=2))/z
            eq(b-a*a, var)
            h = .31
            high = fsum(t2[i][j]**2 for i,j in product(range(n), repeat=2)
                        if v[i][j] > h*t2[i][j])/z
            le(max(0, a-h)**2, high*b)
            # WL10a–d 只需 D 由一张端片决定。粗化到一端后再用 Markov。
            dz = [fsum(t2[i][j]**2 for i in range(n))/z for j in range(n)]
            u = [fsum(v[i][j]*t2[i][j] for i in range(n))/z/dz[j]
                 for j in range(n)]
            le(dot(dz,[p*p for p in u]), b)
            dset = [j for j in range(n) if (2*j+shift) % 5 < 2]
            dm = fsum(dz[j] for j in dset)
            cut = fsum(dz[j]*u[j] for j in dset)
            le((a-cut)**2, (1-dm)*b)
            le(dm, fsum(dz[j] for j in range(n) if u[j] <= h) + cut/h)
            count += 1
    # 平移严格不动 J，位置指标循环。逐份检查 WL6 正部与有界例外。
    for n in range(3, 12):
        u = normrow([1+i*i for i in range(4)])
        a = [[((i+4*j)**2 % 19)/19 for j in range(n)] for i in range(4)]
        b = [[((i+2*j)**2 % 31)/31 for j in range(n)] for i in range(4)]
        plus = lambda x: max(0., x)
        lhs = fsum(u[i]*plus(b[i][x]-fsum(a[i])/n)
                   for i,x in product(range(4), range(n)))/n
        mid = fsum(u[i]*plus(b[i][x]-a[i][j])
                   for i,x,j in product(range(4), range(n), range(n)))/(n*n)
        rhs = fsum(u[i]*plus(b[i][(x+j) % n]-a[i][j])
                   for i,x,j in product(range(4), range(n), range(n)))/(n*n)
        le(lhs, mid)
        eq(mid, rhs)
    print('mirror_traces', count, 'translation_tables', 9)


def test_halves():
    # 实际两侧墙边缘刻意不分解。直接从母表积分与 WL11–16 比较。
    tests = nontrivial = actual = 0
    for n in range(3, 10):
        l, r, v = range(4), range(5), range(n)
        wt = [exp(.2*i) for i in v]
        K = [[exp(2*cos(i+2*j+n)) for j in v] for i in l]
        J = [[exp(3*sin(i+3*j+n)) for j in v] for i in r]
        left = [normrow([t*t*w for t,w in zip(row, wt)]) for row in K]
        right = [normrow([t*t/w for t,w in zip(row, wt)]) for row in J]
        mass = [exp(1.8*sin(a+3*b)+.03*a*b)*dot(K[a], J[b])
                for a,b in product(l,r)]
        probs = dict(zip(product(l,r), normrow(mass)))
        lm = [fsum(probs[a,b] for b in r) for a in l]
        rm = [fsum(probs[a,b] for a in l) for b in r]
        full = {(a,b): normrow([x*y for x,y in zip(K[a], J[b])])
                for a,b in product(l,r)}
        pl = [[fsum(probs[a,b]*full[a,b][i] for b in r)/lm[a]
               for i in v] for a in l]
        pr = [[fsum(probs[a,b]*full[a,b][i] for a in l)/rm[b]
               for i in v] for b in r]
        pv = [fsum(lm[a]*pl[a][i] for a in l) for i in v]
        rl = fsum(lm[a]*pl[a][i]**2/pv[i] for a,i in product(l,v))
        rrtrue = fsum(rm[b]*pr[b][i]**2/pv[i] for b,i in product(r,v))
        aa, bb, info, entropy, laws = [], [], [], [], []
        for a,b,i in product(l,r,v):
            p = full[a,b][i]
            prob = p*probs[a,b]
            ov = fsum(sqrt(x*y) for x,y in zip(left[a], right[b]))
            az = sqrt(pl[a][i]*pr[b][i])/pv[i]
            bz = sqrt(left[a][i]*right[b][i]/(pl[a][i]*pr[b][i]))
            eq(p/pv[i], az*bz/ov)
            aa.append(prob*az)
            bb.append(prob*bz)
            info.append(prob*log(p/pv[i]))
            laws.append((prob, log(p/pv[i]), ov))
            actual += 1
        def kl(x,y):
            return fsum(t*log(t/s) for t,s in zip(x,y))
        for m,w,u in ((lm,pl,left),(rm,pr,right)):
            entropy.append(.5*fsum(x*(kl(row,pv)-kl(row,z))
                                    for x,row,z in zip(m,w,u)))
        entropy.append(fsum(-p*log(ov) for p,_,ov in laws))
        eq(fsum(info),fsum(entropy))
        le(fsum(aa),sqrt(rl*rrtrue))
        le(fsum(bb),1.)
        for t,s in product((.3, .7, 1.3, 2, 3.5), (0., .1, .5, 1)):
            le(fsum(p for p,d,ov in laws if d>t and ov>=exp(-s)),
               sqrt(sqrt(rl*rrtrue)*exp(s-t)))
        nu = [fsum(lm[a]*left[a][i] for a in l) for i in v]
        m2sq = [fsum(left[a][i]**2/nu[i] for i in v) for a in l]
        back = [[fsum(left[a][i]*left[c][i]*lm[c]/nu[i] for i in v)
                 for c in l] for a in l]
        for row in back:
            eq(fsum(row), 1)
        eq(trace(back), dot(m2sq, lm))
        for a,b in product(l,r):
            rr, ss = left[a], right[b]
            ov = fsum(sqrt(x*y) for x,y in zip(rr, ss))
            z = dot(K[a], J[b])
            eq(ov, z/sqrt(fsum(t*t*w for t,w in zip(K[a], wt)) *
                          fsum(t*t/w for t,w in zip(J[b], wt))))
            post = [x*y/z for x,y in zip(K[a], J[b])]
            for i in v:
                eq(post[i]*ov, sqrt(rr[i]*ss[i]))
            for t in (.01, .15, .55, 1, 2):
                hot = [i for i in v if post[i] > nu[i]*exp(t)]
                pp = fsum(post[i] for i in hot)
                for p in (1.25, 2, 3, 7, float('inf')):
                    k = 1-1/p
                    q = (max(x/y for x,y in zip(rr,nu)) if p == float('inf')
                         else fsum(x*(x/y)**(p-1) for x,y in zip(rr,nu))**(1/p))
                    cap = (exp(-k*t)*q/ov**2)**(1/(2-k))
                    le(pp, cap)
                    nontrivial += cap < 1
                    tests += 1
                for m in (.3, 1., 2., 50.):
                    le(fsum(post[i] for i in hot if rr[i] <= m*nu[i]), m*exp(-t)/ov**2)
                # 取前 j 个坐标的投影，不使用最优奇异向量。
                for j in (1, n-1):
                    tail = fsum(rr[j:])
                    bad = fsum(post[i] for i in v if i >= j or post[i] > exp(t)/j)
                    le(ov*bad, sqrt(j*exp(-t))+sqrt(tail))
        for t, s in product((.3, 1.3, 3, 5, 7), (0., .05, .3, 1)):
            vals = []
            for a,b in product(l,r):
                ov = fsum(sqrt(x*y) for x,y in zip(left[a], right[b]))
                post = normrow([x*y for x,y in zip(K[a], J[b])])
                if ov >= exp(-s):
                    vals.append(probs[a,b]*fsum(post[i] for i in v if post[i] > nu[i]*exp(t)))
            le(fsum(vals), (trace(back)*exp(4*s-t))**(1/3))
    for a,b in product(range(1,9), repeat=2):
        eq(log(a*b), log(a)-2*log(1/sqrt(b)))
        eq(log(a*b), log(sqrt(a*a*b))-log(1/sqrt(b)))
    if nontrivial < 20:
        raise ValueError('no nontrivial bound')
    print('positive_halves', tests, 'strict_caps', nontrivial, 'sharp_blocks', 64,
          'actual_marginal_atoms', actual)


def gauss(n):
    # [0,1] 上的 Gauss–Legendre 节点和权，自行递推多项式。
    out = []
    for j in range(n):
        x = cos(pi*(j+.75)/(n+.5))
        for _ in range(20):
            p0, p1 = 1., x
            for i in range(2, n+1):
                p0, p1 = p1, ((2*i-1)*x*p1-(i-1)*p0)/i
            deriv = n*(x*p1-p0)/(x*x-1)
            delta = p1/deriv
            x -= delta
            if abs(delta) < 3e-16:
                break
        out.append(((1+x)/2, 1/((1-x*x)*deriv*deriv)))
    eq(fsum(w for _, w in out), 1., 4e-14)
    return out


NODES = gauss(48)


def zz(h):
    # Haar(S^3) 指数矩的正幂级数。
    v = dot(h,h)/4
    terms = [1.]
    for j in range(1, 120):
        terms.append(terms[-1]*v/(j*(j+1)))
    return fsum(terms)


def cap(h, n, threshold):
    # 未归一 exp(h·x) 在 n·x > threshold 上的三球积分。
    norm = sqrt(dot(n,n))
    if threshold >= norm:
        return 0.
    a = acos(max(-1., threshold/norm))
    para = dot(h,n)/norm
    perp = sqrt(max(0., dot(h,h)-para*para))
    def weight(theta):
        b = sin(theta)*perp
        return (2/pi)*sin(theta)**2*exp(para*cos(theta))*(sinh(b)/b if b else 1.)
    return fsum(w*a*weight(t*a) for t,w in NODES)


def test_sphere():
    # 两个相邻 tx 面。固定上下四条边和左右时间边，积分公共时间边。
    tests = 0
    for j in range(28):
        a,b,c,d,l,r,v,w,g = [quat(9*j+i+1) for i in range(9)]
        h = mul(mul(bar(a), l), b)
        k = mul(mul(c, r), bar(d))
        eq(dot(h,v), mul(mul(mul(a, v), bar(b)), bar(l))[0])
        eq(dot(k,v), mul(mul(mul(c, r), bar(d)), bar(v))[0])
        beta = 1+.35*(j % 9)
        left = vec((2*beta,h),(1,w))
        right = vec((2*beta,k),(-1,w))
        mid = vec((beta,h),(beta,k))
        z = zz(mid)
        o = z/sqrt(zz(left)*zz(right))
        eq(cap(mid,g,-2.), z)
        for t,p in product((.02,.3,1.,2.5,6.), (1.25,2,3,5)):
            pr = cap(mid,diff(mid,g), t+log(z/zz(g)))/z
            m = (log(zz(vec((p,left),(1-p,g)))) +
                 (p-1)*log(zz(g))-p*log(zz(left)))/p
            le(pr, exp((m-2*log(o)-(1-1/p)*t)/(1+1/p)))
            tests += 1
    print('su2_two_faces', tests, 'orientation_checks', 56)


def test_gaussian_identity():
    # x,z=±1。把输出改成 y=λx+sqrt(λ)G 再精确积去 λ。
    # 等权正负号方向上每个原子因子为 1 或 t=e^{-2|y|}。
    worst = 0.
    for j in range(1,13):
        p = normrow([1+(a*(j+1)+3*j*j) % 17 for a in (1,5,11,16)])
        px = [p[0]+p[1],p[2]+p[3]]
        py = [p[0]+p[2],p[1]+p[3]]
        info = fsum(p[2*a+b]*log(p[2*a+b]/px[a]/py[b])
                    for a,b in product(range(2), repeat=2))
        blocks = []
        det = p[0]*p[3]-p[1]*p[2]
        for i,k in product(range(2),repeat=2):
            def val(t,u):
                total = (p[2*i+k] + t*p[2*(1-i)+k] +
                         u*p[2*i+1-k] + t*u*p[2*(1-i)+1-k])
                # Cov=4 det t u / total^2，含密度、两个雅可比与 1/2。
                return 2*det**2*t*u/total**3
            blocks.append(fsum(s*w*val(t,u) for t,s in NODES for u,w in NODES))
        worst = max(worst, abs(fsum(blocks)-info))
        eq(fsum(blocks), info, 1e-12)
    print('gaussian_mixed_integrals', 12, 'max_abs', '%.2g' % worst)


def cubature(h):
    # 极轴沿 h，其余三维的 6 个对称点精确到二次。
    axis = unit(h)
    frame = [axis]
    for j in sorted(range(4), key=lambda i: abs(axis[i]))[:3]:
        u = tuple(float(i == j) for i in range(4))
        for a in frame:
            u = vec((1,u),(-dot(a,u),a))
        frame.append(unit(u))
    for t,w in NODES:
        z = pi*t
        weight = w*sin(z)**2/3*exp(cos(z)*sqrt(dot(h,h)))/zz(h)
        for u in frame[1:]:
            for sign in (1,-1):
                yield weight, vec((cos(z),axis),(sign*sin(z),u))


def five_force(j, hidden, beta):
    # 已知旁路、观测与精度在 hidden 各值上共用，只有另五个旁路改变。
    root = quat(53*j+7)
    u = (.07, .22, .43, .66, .76)[j % 5]
    c = 1/sqrt(beta)
    a,b = sqrt(u), sqrt(1-u)
    z = vec((.53,quat(77*j+1)),(.29,quat(j+2)))
    w = vec((a,z),(b*b,root))
    legs = [quat(j+13*i+3*hidden+30) for i in range(5)]
    five = vec(*[(beta, y) for y in legs])
    all_legs = vec((1,five),(beta,root))
    h = vec((1,all_legs),(a/(b*b*c*c),z))
    points = []
    for weight,x in cubature(h):
        noise = vec((1/(b*c),z),(-a/(b*c),x))
        d = vec((b/c, diff(x,root)),(-a,noise))
        def tang(y):
            return vec((1,y),(-dot(x,y),x))
        f5 = tang(five)
        f = tang(all_legs)
        rr = vec((c,f5),(-3*c,x),(c*dot(x,d),d),(.5*c*dot(d,d),w))
        lhs = vec((b*b*c,rr))
        rhs = vec((1,x),(-.5*(3-dot(w,w)),w),
                  (b*b*c*c,f),(-3*b*b*c*c,x),(a,tang(z)))
        if max(map(abs,diff(lhs,rhs))) > 2.e-13:
            raise ValueError('orientation or tangency')
        points.append((weight,x,rr))
    eq(fsum(point[0] for point in points), 1.)
    def mean(k):
        return tuple(fsum(p[0]*p[k][i] for p in points) for i in range(4))
    mx, mr = mean(1),mean(2)
    const = vec((1.,mx),(-b*b*c,mr),(-.5*(3-dot(w,w)),w))
    le(max(map(abs,const)), 0., 4.e-12)
    return mx,mr,b*b*c,zz(h)


def test_five_force():
    worst = 0.
    cases = 10
    for j in range(cases):
        # 两个不共面的根，经有限隐变量相关；给隐变量的两根条件独立。
        h = range(4)
        beta = 1 + .11*j
        first = [five_force(2*j+1, i, beta) for i in h]
        second = [five_force(2*j+2, (i+1) % 4, beta) for i in h]
        p = normrow([(1+i)*first[i][3]*second[i][3] for i in h])
        def cov(k):
            def term(a,b):
                x = [v[k][a] for v in first]
                y = [v[k][b] for v in second]
                return fsum(p[i]*x[i]*y[i] for i in h)-dot(p,x)*dot(p,y)
            return [term(a,b) for a,b in product(range(4), repeat=2)]
        x, r = cov(0),cov(1)
        k = first[0][2]*second[0][2]
        for a,b in zip(x,r):
            worst = max(worst, abs(a-k*b))
            eq(a,k*b,1e-12)
        def replica(table,i,j,k,l):
            return dot(diff(table[i][1],table[j][1]),diff(table[k][1],table[l][1]))
        signed = fsum(p[i]*p[v]*p[w]*p[z]*replica(first,i,v,w,z)*
                      replica(second,i,v,w,z)
                      for i,v,w,z in product(h, repeat=4))/4
        eq(signed,dot(r,r),1e-12)
    print('two_root_force', cases, 'ibp_points', cases*8*len(NODES)*6,
          'replica_terms', cases*256, 'max_abs', '%.2g' % worst)


def test_colours():
    # 所有几何面四条边不同色，并检查每个同色更新在 x 方向的支撑。
    checks = 0
    periods = (4,6,4,8)
    def step(x,i):
        p = list(x)
        p[i] = (p[i]+1) % periods[i]
        return tuple(p)
    def colour(x, i):
        return 2*i+((sum(x)-x[i]) % 2)
    for x in product(*(range(n) for n in periods)):
        for a,b in product(range(4),repeat=2):
            if a >= b:
                continue
            sides = ((x,a),(step(x,a),b),(step(x,b),a),(x,b))
            if len({colour(y,i) for y,i in sides}) != 4:
                raise ValueError('improper colouring')
            for (y,i),(z,j) in product(sides,repeat=2):
                if (y[1]-z[1]) % periods[1] not in (0,1,periods[1]-1):
                    raise ValueError('x expansion')
            checks += 1
    print('four_dimensional_faces', checks)


def test_fejer():
    # T_a(2x−1) 递推，保留有理系数；另比较双钟多项式。
    total = 0
    for j in range(99):
        x = F(j,98)
        u,v = F(1),2*x-1
        for a in range(1,34):
            if a >= 2:
                z = F(1) if x == 1 else (1-v)/(2*a*a*(1-x))
                n = 1+(a*a-1)//4
                t = F(1) if x == 1 else (1-x**n)/(n*(1-x))
                if not 0 <= z <= t <= 1 or not 1 <= (1+n*(1-x))*t <= 2:
                    raise ValueError(('Fejer', x, a))
                total += 1
            u,v = v,2*(2*x-1)*v-u
    # WL34、WL36 的时钟权、首项截断与几何级数包络。
    clocks = 0
    for p,n in product((1,2,3,4), (2,3,5,11,37,70)):
        counts = [1]
        for _ in range(2*p):
            new = [0]*(len(counts)+n-1)
            for i,a in enumerate(counts):
                for j in range(n):
                    new[i+j] += a
            counts = new
        if sum(counts) != n**(2*p):
            raise ValueError('clock total')
        if p == 1 and counts != [min(i+1,2*n-1-i) for i in range(2*n-1)]:
            raise ValueError('triangular weight')
        for h in range(1,n):
            if sum(counts[:h]) > h**(2*p):
                raise ValueError('early times')
        clocks += 1
    print('rational_fejer',total,'clock_sums',clocks)


def test_ising_chain():
    # 严格正的 8d 圆。线性函数的每轮作用为一次已知的三对角转移。
    checks = 0
    for d,r in product((4,8,12,20,24),(F(2,5),F(3,4),F(9,10))):
        g = r/(1+r*r)
        def c(j):
            j %= 8*d
            return (r**j+r**(8*d-j))/(1+r**(8*d))
        # 对偶坐标 X_{2i}。P 固定两端的偶层，先条件到奇层再回偶层。
        def action(x):
            out = {}
            for k,a in x.items():
                for b,t in [(-1,1),(0,2),(1,1)]:
                    out[k+b] = out.get(k+b,F(0)) + t*g*g*a
            return out
        m = (d-1)//2
        n = 1+((m+1)**2-1)//4
        x, autoc = {0:F(1)}, []
        for j in range(max(m+1,2*n-1)):
            if j <= m:
                if sum(a*c(d-2*k) for k,a in x.items()) != c(d):
                    raise ValueError(('propagation',d,r,j))
                checks += 1
            autoc.append(sum(a*c(2*k) for k,a in x.items()))
            x = action(x)
        projected = 2*c(d)**2/(1+c(2*d))
        positive = sum(min(j+1, 2*n-1-j)*autoc[j] for j in range(2*n-1))/(n*n)
        if projected > positive:
            raise ValueError(('two wall',d,r,projected,positive))
    for d in (64,128,512,2048,8192,32768):
        a = log(d)/d
        r = exp(-a)
        c = (r**d+r**(7*d))/(1+r**(8*d))
        le(1/d**2, c*c)
        # log cosh 避免在极小 a 处减去近一的数。
        lg = -2*d*d*log(cosh(a))
        if d >= 512:
            le(3*log(d)+lg, -10.)
    print('ising_exact_propagation', checks, 'last_scaled_projection', '%.3g' % (d**3*c*c),
          'last_fixed_lag_upper', '%.3g' % exp(3*log(d)+lg))


def theta(t):
    return fsum(exp(-pi*t*j*j) for j in range(-300,301))


def flux(x,y,z,rho):
    vs = (x,y,z)
    ans = 1.
    for a in vs:
        s = rho*x*a*a/(x*y*z)
        ans *= (theta(1.21*s)*theta(s/1.21))**3
    return ans


def controls():
    for b in (1,3):
        x,y = [1/tanh(pi*t/32) for t in (1,3)]
        le((2*sqrt(x*y)/(x+y))**(2*b), .999)
    for x in (100.,250.,500.):
        z = 1.25
        p = [flux(x,x,z,.6*j) for j in (1,2,3)]
        eq(p[0]/(x/(.6*z))**3,1.)
        eq(p[0]*p[2]/p[1]**2,64/27)
        y = 2.5
        eq(flux(x,y,z,.6),
           (theta(.6*1.21*y/z)*theta(.6*y/z/1.21)*
            theta(.6*1.21*z/y)*theta(.6*z/y/1.21))**3)
        eq(y*(2*pi/x),2*pi*y/x)
    levels = (0., .17, 1.73, 4.1)
    z = [fsum(exp(-t*x) for x in levels) for t in (1,2,3)]
    if z[0]*z[2] <= z[1]*z[1]:
        raise ValueError('strict convexity')
    for s,beta in product((6,7,9),(.05,.24,.53,.98)):
        t = [[exp(beta*i*j) for i in (-1,1)] for j in (-1,1)]
        for j in range(s-1):
            h = beta*((j % 3)-1)
            t = mm(t,[[exp(beta*i*k+h*i) for k in (-1,1)] for i in (-1,1)])
        p = normrow([x for row in t for x in row])
        if p[0]*p[3] <= p[1]*p[2]:
            raise ValueError('ferromagnetic line')
    print('controls', 'compact=2', 'flux_shapes=6', 'conformal=1', 'ising_lines=12')


if __name__ == '__main__':
    test_mirrors()
    test_halves()
    test_sphere()
    test_gaussian_identity()
    test_five_force()
    test_colours()
    test_fejer()
    test_ising_chain()
    controls()

