#!/usr/bin/env python3
"""CL1–26 的确定性有限复算。只用标准库，不能代替四维渐近输入。"""
from itertools import product
from math import comb, cos, exp, fsum, log, pi, prod, sin, sqrt


def near(x, y, tol=3e-11):
    if abs(x - y) > tol * (1 + max(abs(x), abs(y))):
        raise ArithmeticError((x, y, abs(x - y)))


def le(x, y, tol=3e-11):
    if x > y + tol * (1 + abs(y)):
        raise ArithmeticError((x, y))


def entropy(p):
    return -fsum(z * log(z) for z in p if z)


def check_probabilities():
    # 联合律含一个可见位和三个非独立二元块。检验熵扣费及名单转移。
    count = 0
    for n in range(3, 8):
        blocks = list(product(range(2), repeat=n))
        masses = {(u, x): 1 + (u == (sum(x) % 2)) * 13
                  + (x.count(u) ** 2) for u in range(2) for x in blocks}
        total = sum(masses.values())
        law = {k: v / total for k, v in masses.items()}
        pm = [fsum(law[u, x] for x in blocks) for u in range(2)]
        hx = entropy(fsum(law[u, x] for u in range(2)) for x in blocks)
        tc = -hx
        information = 0.0
        for i in range(n):
            joint = [[fsum(law[u, x] for x in blocks if x[i] == b)
                      for b in range(2)] for u in range(2)]
            xm = [joint[0][j] + joint[1][j] for j in range(2)]
            tc += entropy(xm)
            h = entropy(z for row in joint for z in row) - entropy(xm)
            information += entropy(pm) - h
            hit = joint[0][0] + joint[1][1]
            le(h, entropy([hit, 1-hit]))
            # i 的两种尾界。正尾项的积分恰为 KL。
            values = [(joint[u][b], log(joint[u][b]/(pm[u]*xm[b])))
                      for u, b in product(range(2), repeat=2)]
            near(fsum(v * (z - 1 + exp(-z)) for v, z in values),
                 fsum(v * z for v, z in values))
            count += 1
        le(information, entropy(pm) + tc)
    # 完整稀疏条件表，验 CL10 的零次命中代价。
    for r in (2, 7, 43, 891):
        for s in (0.2, 1., 2., 8.):
            p = [(i+1)/70 for i in range(63)]
            q = [(0.9 - i / 90) / 63 for i in range(63)]
            big = fsum(q[i] for i, x in enumerate(p) if r*x > s)
            hits = fsum(y * (1-(1-x)**r) for x, y in zip(p, q))
            le(big, hits + exp(-s))
    tables = 0
    for b, rows, err in product((3, 5, 12, 32), (1, 9, 73, 2001),
                                (0, 1e-6, .001, .01, .2, .7, 1.)):
        z = 1-(1-err)**rows
        mean = b*z
        pmf = [comb(b,j)*z**j*(1-z)**(b-j) for j in range(b+1)]
        near(fsum(pmf), 1.)
        near(fsum(j*w for j,w in enumerate(pmf)), mean)
        le((1-exp(-1))*b*min(1., rows*err), mean)
        le(fsum(p*(j-mean)**2/(1+mean) for j,p in enumerate(pmf)), 1.)
        # 任意偏向少失败的子律，不把各块的独立性传给它。
        sub = [p/(1+j*j) for j,p in enumerate(pmf)]
        le(mean*fsum(sub), 2*fsum(j*w for j,w in enumerate(sub)) + fsum(sub) + 1.)
        for j in range(b+1):
            near(2*j+1+(mean-j)**2/(1+mean)-mean, (j+1)**2/(1+mean))
        tables += 1
    print(f"probability  block_marginals={count}  zero_hit_tables=16  product_blocks={tables}")


def check_rectangular_network():
    # 反序的两个缺口，每处有两只二值侧墙及一只三值中墙。
    # 每个 a,b 各有四个值，正半桥的全密度由原子直接构造。
    binary = range(2)
    V = range(3)
    AB = list(product(range(4), repeat=2))
    slots = list(product(binary, repeat=4))
    middle = list(product(V, repeat=2))
    atoms = tests = strict = high = nonzero = 0
    worst_jensen = 0.0
    for variant in range(5):
        def leg(k, x, z, side):
            return (31 + variant + k if z == x else 1 + (z+side+k+variant) % 2)

        def edge(a, i, j, tag):
            return (1 + (i == a % 2) * (12 + variant + tag)) * (
                1 + (j == a // 2) * (14 - variant + 2*tag))

        nu = [[3/7, 2/7, 2/7], [1/5, 3/5, 1/5]]
        post = {}
        kmat = {}
        for k, i, j in product(binary, repeat=3):
            row = [leg(k, i, z, 0)*leg(k, j, z, 1) for z in V]
            kmat[k, i, j] = sum(row)
            post[k, i, j] = [x / sum(row) for x in row]
        raw = {}
        raw_m = {}
        raw_path = {}
        for a, b in AB:
            for z, t in middle:
                value = 0
                for i, j, k, l in slots:
                    value += (edge(a, i, l, 0)*edge(b, j, k, 1) *
                              leg(0, i, z, 0)*leg(0, j, z, 1) *
                              leg(1, k, t, 0)*leg(1, l, t, 1))
                    atoms += 1
                raw_m[a, b, z, t] = value
            for i, j, k, l in slots:
                raw_path[a, b, i, j, k, l] = (edge(a, i, l, 0)*edge(b, j, k, 1) *
                                                kmat[0, i, j]*kmat[1, k, l])
            raw[a, b] = sum(raw_m[a, b, z, t] for z, t in middle)
            near(raw[a, b], sum(raw_path[a, b, *o] for o in slots))
        for z, t in middle:
            for a, b in AB:
                near(raw_m[a, b, z, t] * raw_m[0, 0, z, t],
                     raw_m[a, 0, z, t] * raw_m[0, b, z, t], 0)
        norm = sqrt(sum(x*x for x in raw.values()))
        v = {o: y/norm for o, y in raw.items()}
        alpha = [fsum(v[a, b]**2 for b in range(4)) for a in range(4)]
        beta = [fsum(v[a, b]**2 for a in range(4)) for b in range(4)]
        phi = {(a, b): sqrt(alpha[a] * beta[b]) for a, b in AB}
        for threshold in (1.05, 1.3, 1.7, 2.0):
            good = [(a, b) for a, b in AB if v[a, b]**2 >= threshold*phi[a, b]**2]
            high += len(good)
            if not good:
                continue
            true, jensen, bound, low = 0., 0., 0., 0.
            cutoff = log(threshold)/4 - .03
            for a, b in good:
                for i, j, k, l in slots:
                    p = raw_path[a, b, i, j, k, l]/raw[a, b]
                    for z, t in middle:
                        x = post[0, i, j][z]
                        y = post[1, k, l][t]
                        d1, d2 = log(x/nu[0][z]), log(y/nu[1][t])
                        prob = v[a, b]**2 * p * x * y
                        true += prob * exp(-(d1+d2)/2)
                        if max(d1, d2) <= cutoff:
                            low += prob
                for z, t in middle:
                    jensen += v[a, b]**1.5 * sqrt(nu[0][z]*nu[1][t]*raw_m[a, b, z, t]/norm)
            for z, t in middle:
                bound += threshold**(-.25) * sqrt(nu[0][z]*nu[1][t] *
                    fsum(raw_m[a, b, z, t]*phi[a, b]/norm for a, b in AB))
            le(true, jensen)
            le(jensen, bound)
            le(bound, threshold**(-.25))
            le(low, exp(cutoff)*true)
            worst_jensen = max(worst_jensen, jensen - true)
            strict += jensen > true + 1e-8

            for signed in (False, True):
                def ratio(k, i, j):
                    sign = -1 if signed and (i + j*k) % 2 else 1
                    return sign*(1+i+k)*(1+j) / kmat[k, i, j]

                replaced, second, direct = {}, 0., 0.
                for a, b in AB:
                    terms = [raw_path[a, b, i, j, k, l]/raw[a, b] *
                             ratio(0, i, j)*ratio(1, k, l) for i, j, k, l in slots]
                    replaced[a, b] = v[a, b] * fsum(terms)
                    second += v[a, b]**2 * fsum(x*y for x in terms for y in terms)
                    if (a, b) in good:
                        direct += v[a, b]**2 * fsum(terms)
                near(second, fsum(a*a for a in replaced.values()))
                near(direct, fsum(v[o]*replaced[o] for o in good))
                le(abs(direct), sqrt(second/threshold))
                for a, b in AB:
                    near(replaced[a, b]*replaced[0, 0], replaced[a, 0]*replaced[0, b])
                # CL24 的截断，故意让补弧有的行大于半核、有的行小于。
                full = {(a, b): (1 + .04*(1-(a+2*b) % 3))*v[a, b] for a, b in AB}
                mask = {(a, b): full[a, b] * (1 if a == b else .2) for a, b in AB}
                capped = {o: min(v[o], mask[o]) for o in AB}
                actual = fsum(mask[o]*replaced[o] for o in good)
                cut = fsum(capped[o]*replaced[o] for o in good)
                le(abs(actual-cut), sqrt(fsum((full[o]-v[o])**2 for o in AB)))
                le(abs(cut), sqrt(second/threshold))
                nonzero += abs(actual-cut) > 1e-12
                tests += 1
    if min(high, strict, nonzero) <= 0:
        raise ArithmeticError("empty high-information, Jensen or cap test")
    print(f"bridge  atoms={atoms}  high_cells={high}  signed_and_positive={tests}"
          f"  strict_jensen={strict}  jensen_gap={worst_jensen:.9g}  moving_cap={nonzero}")



def dot(x, y):
    return fsum(a*b for a, b in zip(x, y))


def unit(i):
    raw = tuple(sin(i*(j+1)*.73) + cos(i+j*.96) for j in range(4))
    return tuple(x/sqrt(dot(raw, raw)) for x in raw)


def conj(q):
    return (q[0], -q[1], -q[2], -q[3])


def mul(q, p):
    a, b, c, d = q
    w, x, y, z = p
    return (a*w-b*x-c*y-d*z, a*x+b*w+c*z-d*y,
            a*y-b*z+c*w+d*x, a*z+b*y-c*x+d*w)


def add(x, y):
    return tuple(a+b for a, b in zip(x, y))


def haar1(func, n=56):
    # S^3 第一坐标的概率测度为 2 sqrt(1-t^2) dt / pi。
    return fsum(2*sin(j*pi/(n+1))**2/(n+1)*func(cos(j*pi/(n+1)))
                for j in range(1, n+1))


def exp_haar(t):
    # S^3 上 exp(t*q_0) 的正矩级数，按偶次递推。
    z = ans = 1.
    for j in range(1, 65):
        z *= t*t/(4*j*(j+1))
        ans += z
    return ans


def check_wilson():
    # 两相邻 tx 面。横向单格周期且 y,z 边固定为单位元，这些面的权为常数。
    # 左右时边、上下四个真 SU(2) 边固定，唯一积分变量是中间时边。
    err = 0.
    orientations = 0
    for j in range(1, 25):
        left, right, a, b, c, d = (unit(6*j+i) for i in range(6))
        # 左面的作用项为 left · (a v b^{-1})，右面为 v · (c right d^{-1})。
        x = mul(mul(conj(a), left), b)
        y = mul(mul(c, right), conj(d))
        g = add(x, y)
        radius = sqrt(dot(g, g))
        for t in range(1, 11):
            v = unit(40*j+t)
            h1 = mul(mul(mul(a, v), conj(b)), conj(left))[0]
            h2 = mul(mul(mul(c, right), conj(d)), conj(v))[0]
            near(dot(v, g), h1+h2)
            orientations += 1
        beta = .4 + j/5
        k = exp_haar(beta*radius)
        integral = haar1(lambda z: exp(beta*radius*z))
        near(integral/k, 1.)
        err = max(err, abs(integral/k-1))
        # 预置另两侧墙，按 CL3 比较两个真后验。用旋转化简积分。
        x0, y0 = unit(j+839), unit(j+922)
        g0 = add(x0, y0)
        k0 = exp_haar(beta*sqrt(dot(g0, g0)))
        mid = add(g, g0)
        affinity = exp_haar(.5*beta*sqrt(dot(mid, mid)))/sqrt(k*k0)
        le(affinity, 1.)
        near(affinity, haar1(lambda z: exp(.5*beta*sqrt(dot(mid, mid))*z))/sqrt(k*k0))
    print(f"SU(2) Haar  orientations={orientations}  conditional_boxes=24  max_rel={err:.3g}")


def check_mirrors():
    # 真实 SU(2) Haar 转移 exp(beta * u.v)，每侧有一个独立时间层。
    # 只需 1、2 q_j 五个正交函数。其他谱只进同一总迹，在两边约去。
    # R_j(u,v)=(1+a.u)(1+b.v)，正因子，时镜像插入产生两层直积。
    pairs = 0
    asymmetric = 0
    peak = 0.
    for beta in (.7, 2.1, 4.7, 8.1):
        lam0 = haar1(lambda z: exp(beta*z))
        lam1 = haar1(lambda z: z*exp(beta*z))
        near(lam0, exp_haar(beta))
        if not 0 < lam1 < lam0:
            raise ArithmeticError("transfer eigenvalues")
        ratio = lam1/lam0
        factors = [(tuple(.17*(j+1)*x for x in unit(j+31)),
                    tuple(.85*x for x in unit(j+92))) for j in range(5)]

        def bag(x, y, width):
            return 1 + ratio**width * dot(x, y)/4

        def mirror(j, t):
            a, b = factors[j]
            return (bag(a, a, 8-t)*bag(b, b, 8+t))**2

        for j, i in product(range(5), repeat=2):
            a, b = factors[j]
            c, d = factors[i]
            for t in range(-4, 5):
                one = bag(b, c, 8+t)*bag(d, a, 8-t)
                actual = one**2
                reflect = sqrt(mirror(j, t)*mirror(i, -t))
                le(actual, reflect)
                le(mirror(j, t), max(mirror(j, 4), mirror(j, -4)))
                le(mirror(i, -t), max(mirror(i, 4), mirror(i, -4)))
                # 用五维矩阵元逐项复核交换端点，避免同一公式自检。
                x, y, z, g = [(1.,) + tuple(v/2 for v in vec) for vec in (a, b, c, d)]
                spec = (1.,) + (ratio,)*4
                via = fsum(x[k]*y[l]*spec[l]**(8+t)*z[l]*g[k]*spec[k]**(8-t)
                           for k, l in product(range(5), repeat=2))
                near(via, one)
                pairs += 1
                peak = max(peak, reflect-actual)
            asymmetric += abs(mirror(j, 4)-mirror(j, -4)) > 1e-10
    if not asymmetric:
        raise ArithmeticError("all mirror tests symmetric")
    print(f"reflections  paired_positions={pairs}  asymmetric_pairs={asymmetric}"
          f"  largest_slack={peak:.9g}")


def check_averages():
    # 乘积表中允许位置分布互异，号外误差特意依赖全部两排读数。
    tables = atoms = 0
    for m in range(2, 6):
        for shift in range(7):
            probs = [(.02 + ((3*j + shift) % 8)*.05) for j in range(m)]
            vals = [[-(.05+.03*j), .45+.07*j] for j in range(m)]
            means = [(1-p)*v[0]+p*v[1] for p, v in zip(probs, vals)]
            seconds = [(1-p)*v[0]**2+p*v[1]**2 for p, v in zip(probs, vals)]
            eps = 1e-4
            a = [x/(y+eps) for x, y in zip(means, seconds)]
            a = [v/sum(map(abs, a)) for v in a]
            mu = dot(a, means)
            cost = dot([z*z for z in a], seconds)
            near(mu**2/(cost + eps * dot(a, a)),
                 fsum(x*x/(y+eps) for x, y in zip(means, seconds)))
            probability = first = second = success = bad = contribution = 0.
            for x in product(range(2), repeat=2*m):
                p = prod(probs[i % m] if v else 1-probs[i % m] for i, v in enumerate(x))
                s1, s2 = [dot(a, [vals[j][x[offset+j]] for j in range(m)]) for offset in (0, m)]
                probability += p
                first += p*s1*s2
                second += p*(s1*s2)**2
                if any(x[:m]) and any(x[m:]):
                    success += p
                if x[0] != x[m] or (sum(x) == 2 and x[-1]):
                    bad += p
                    contribution += p*abs(s1*s2)
                atoms += 1
            near(probability, 1.)
            near(first, mu**2)
            le(sqrt(second), mu**2 + cost)
            le(contribution, sqrt(bad) * (mu**2 + cost))
            near(success, (1-prod(1-p for p in probs))**2)
            le((1-exp(-sum(probs)))**2, success)
            tables += 1
    print(f"conditional_signs  tables={tables}  atoms={atoms}")


def check_controls():
    def theta(y):
        return 1 + 2*fsum(exp(-pi*y*n*n) for n in range(1, 181))

    def flux(t, x, y, z):
        return prod((theta(t*c*l*l/(y*z))*theta(t*l*l/(c*y*z)))**3
                    for l, c in zip((x, y, z), (1.7, 1.7, 1.7)))

    k = [flux(t, 128., 128., 1.) for t in (1, 2, 3)]
    ratio = k[0]*k[2]/k[1]**2
    near(ratio, 64/27)
    near(flux(1., 128., 2., 1.), flux(1., 256., 2., 1.))
    for n in (1, 3):
        # 角热因子乘固定正能模。角近连续时三迹比仍有严格间距。
        tr = [(theta(t/120) * (1+exp(-t)))**n for t in (1, 2, 3)]
        le(1.1, tr[0]*tr[2]/tr[1]**2)
    tr = [1+3*exp(-2*t)+2*exp(-5*t) for t in (1, 2, 3)]
    le(1.01, tr[0]*tr[2]/tr[1]**2)
    # 固定场的一条 Ising 链。只验正关联及 Hellinger 亲和度的乘法。
    checked = 0
    for index in range(12):
        beta = .10 + .023*index
        for bias in (-1, 0, 1):
            end = {(i, j): 0. for i, j in product((-1, 1), repeat=2)}
            for x in product((-1, 1), repeat=7):
                end[x[0], x[-1]] += exp(beta*(sum(i*j for i, j in zip(x, x[1:])) +
                                       bias*sum(x)))
            s = fsum(end.values())
            le(end[1, -1]*end[-1, 1], end[1, 1]*end[-1, -1])
            endpoint = [sum(end[a, b] for a in (-1, 1))/s for b in (-1, 1)]
            independent = {k: endpoint[int(k[0] > 0)]*endpoint[int(k[1] > 0)] for k in end}
            aff = fsum(sqrt(v/s * independent[k]) for k, v in end.items())
            le(aff, 1.)
            near(aff**2, fsum(sqrt(end[x]*end[y]*independent[x]*independent[y])/s
                              for x in end for y in end))
            checked += 1
    for err in (.02, .15, .37):
        # l,r 无条件独立，给 q=l xor r xor n 后信息严格为正。
        probs = {(a,b): (.5*(1-err) if a == b else .5*err) for a,b in product(range(2), repeat=2)}
        kl = fsum(v*log(4*v) for v in probs.values())
        near(kl, log(2)-entropy([err, 1-err]))
        le(.01, kl)
    print(f"controls  Maxwell={ratio:.9f}  Ising_chains={checked}  parity=3")


def check_menu():
    # E 与本地矩形在给号后按积表生成。候选看 E，选择器再读真实中墙。
    # 改用首份状态所选的候选后，不把第二次抽样当作旧状态的固定核。
    raw = checked = moved = 0
    for u, ext in product(range(4), range(3)):
        def bridge(left, right):
            return [(2+u+(z+left) % 5)*(3+((z-right) % 4)**2)
                    for z in range(5)]

        def norm(a):
            return [x/sum(a) for x in a]

        prior = norm([1 + (2*x+u) % 7 for x in range(7)])
        tables = [bridge(j, j+2) for j in range(7)]
        center = [fsum(h*norm(t)[z] for h, t in zip(prior, tables)) for z in range(5)]
        menu = [bridge(ext+i, ext+3*i) for i in range(4)]
        for t in menu:
            near(fsum(p*val/p for p, val in zip(center, norm(t))), 1.)
        for c in (.9, 1.4, 2.5, 6., 12.):
            failures = fsum(p for z, p in enumerate(center)
                            if any(norm(t)[z]/p >= c for t in menu))
            le(failures, len(menu)/c)
        for t in tables:
            true = norm(t)
            for z, mass in enumerate(true):
                first_pass, second_pass = [], []
                for ref in menu:
                    q = norm(ref)
                    p = fsum(q[w]*min(1., true[w]*q[z]/(mass*q[w])) for w in range(5))
                    p2 = fsum(q[w]*min(1., t[w]*ref[z]/(t[z]*ref[w])) for w in range(5))
                    near(p, p2)
                    le(p, q[z]/mass)
                    first_pass.append(p)
                    second_pass.append(q[z]/mass)
                    raw += 5
                chooser = max(range(len(menu)), key=lambda k: first_pass[k])
                moved += chooser != 0
                new = (chooser+2) % len(menu)
                prob = first_pass[chooser] + (1-first_pass[chooser])*first_pass[new]
                le(prob, 2*max(second_pass))
                checked += 1
    if not moved:
        raise ArithmeticError("degenerate selector")
    print(f"menu  swap_terms={raw}  adaptive_first_states={checked}  nondefault={moved}")


if __name__ == "__main__":
    check_probabilities()
    check_rectangular_network()
    check_wilson()
    check_mirrors()
    check_averages()
    check_menu()
    check_controls()

