"""ST1–43 的有限矩阵检验。采用计数测度，等价于把各核同时换到归一 Haar 的正交基。
独立重建首达、受限谱、平移和中心商及单个 Fourier 角色。没有模拟四维场。
"""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"

from itertools import product
from fractions import Fraction
from math import exp, sqrt
import numpy as np

tally = {}
worst = 0.0


def verify(tag, left, right, equality=False):
    global worst
    a = np.asarray(left)
    b = np.asarray(right)
    margin = np.abs(a-b) if equality else np.real(a-b)
    discrepancy = np.max(margin/(1 + np.abs(a) + np.abs(b)), initial=0)
    if discrepancy > 2e-9 or not np.isfinite(discrepancy):
        raise ArithmeticError((tag, discrepancy, a, b))
    worst = max(worst, float(discrepancy))
    tally[tag] = tally.get(tag, 0) + margin.size


def eq(tag, left, right):
    verify(tag, left, right, True)


def norm(mat):
    return np.linalg.norm(mat, 2)


def build_model(side, channels, seed):
    """状态为 Z_side × Z_2 ×通道，群阶改变。正热核来自同一 Metzler 生成元。"""
    rng = np.random.default_rng(seed)
    coord = np.arange(side*2*channels).reshape(channels, 2, side)
    perm = np.array([[np.roll(coord, (z,a), (1,2)).ravel()
                      for a in range(side)] for z in range(2)])
    dim = coord.size
    # 非常数 Perron 向量，邻接矩阵的同时平移平均。
    A = rng.uniform(size=(dim, dim))**4
    A = (A + A.T)/dim
    A = np.mean([A[np.ix_(row,row)] for row in perm.reshape(-1,dim)], axis=0)
    A = A + np.diag(np.repeat(rng.uniform(-1.4, 0.1, channels), 2*side))
    # 在通道间给出各异的平移刚度。
    for j in range(channels):
        sl = coord[j].ravel()
        col = np.roll(coord[j],1,axis=1).ravel()
        rate = (j+1)**2*.13
        A[sl, col] += rate
        A[col, sl] += rate
        A[sl, sl] -= 2*rate
    r, V = np.linalg.eigh(A)
    energies = r[-1]-r

    def heat(t):
        return (V*np.exp(-energies*t))@V.T
    return perm, heat, energies, rng


def masks(perm, H):
    # 数值微差时沿完整群轨道取同一值，下面另验与实际阈值相合。
    return np.diag(np.all(H[perm], axis=(0,1)).astype(float))


def quadratic_tests(side, channels, seed, n):
    perm, F, e, rng = build_model(side, channels, seed)
    dim = len(e)
    I = np.eye(dim)
    J = I[perm[0, side//2]]
    Po = (I-J)/2
    P = I-I[perm[0]].mean(axis=0)
    s = 1.0
    R, v, u = 2*s, s/8, 2*s
    dt = s/n
    T = F(dt)
    verify("pos", 0, T)
    eq("steps", np.linalg.matrix_power(T, 2*n), F(R))
    q = exp(-dt/u)
    A = (1-q)*np.linalg.inv(I-q*T)
    K = lambda t: np.trace(F(t))
    M = lambda t: np.trace(P@F(t))
    odd = lambda t: np.trace(Po@F(t))
    g = np.sqrt(np.diag(F(R))/K(R))
    p = A@g
    d = norm(p-g)
    for j in (1, n, 2*n):
        t = dt*j
        verify("ST1a", np.sqrt(np.diag(F(R+2*t))/K(R)), F(t)@g)
        verify("ST1b", norm(F(t)@g-g)**2, 2*(1-K(R+2*t)/K(R)))
    verify("ST11", d*d, 2*(1+2*u/R)*(1-K(2*R)/K(R)))
    verify("ST13", (1-q*np.exp(-dt*e))/(1-q), 1+u*e)
    N = abs(Po@F(v)) + abs(P@F(v)) + abs(F(v)-F(R))
    verify("ST20", norm(N), 5)
    gv = np.sqrt(np.diag(F(v))/K(v))
    verify("ST33", norm(abs(P@F(v))@gv)**2, 4*(1-((K(2*v)-M(2*v))/K(v))**2))
    B = A@N
    w = B@B.T@p
    score = w/p
    verify("ST8", q*T@B, B)
    verify("ST8p", q*T@p, p)
    eq("orbit", score[perm], score)
    # ST2–4 使用另一平均，不与主结论混用。
    U = sum(F(dt*k) for k in range(2*n))@N/(2*n)
    bstar = norm(N.T@g)+norm(N)*sqrt(2*(1-K(R+2*u)/K(R)))
    cv = 1-q**(1+n//8)
    Ts = F(s)
    D = Po@Ts
    Dall = P@Ts
    sigma = np.maximum(0.0, 1-Ts@J/Ts)**2
    eq("ST26", np.sum(Ts**2*sigma), 2*odd(R))
    allframes = np.take(Ts, perm, axis=1)
    mall = np.mean(allframes**2,axis=(1,2))
    general = np.take(Dall,perm,axis=1)
    sigma0 = np.mean(general**2,axis=(1,2))/mall
    verify("ST34a", sigma0, 1)
    eq("ST34b", np.sum(Ts**2*sigma0), M(R))
    eq("ST34c", np.take(sigma0,perm,axis=1), sigma0[:,None,None,:])
    g0 = np.sqrt(np.diag(P@F(s)))
    gv0 = np.sqrt(np.diag(P@F(s-4*v)))
    verify("ST35", sigma0*Ts, (1+sqrt(2))*np.outer(g0,g0))
    verify("ST36", cv*g0, B@gv0)
    labels = []
    for k in range(1,side):
        char = np.exp(2j*np.pi*np.arange(side)*k/side)
        Pc = np.einsum('j,jab->ab',char,I[perm[0]])/side
        eq("Fourier", Pc@Pc,Pc)
        eq("Fourier", Pc,Pc.conj().T)
        Hs = Pc@Ts
        As = abs(Hs)
        mz = (I-P)@Ts
        eligible = Ts >= mz/2
        Bz = (I-P)@(Ts*eligible)
        sig = (As**2/(4*Bz*Ts))*eligible
        mass = np.trace(Pc@F(R)).real
        heatmass = np.trace(Pc@F(s/2)).real
        verify("ST38a", sig, 1)
        verify("ST38b", sig*Ts, As/2)
        eq("ST38c", np.sum(sig*Ts**2), mass/4)
        eq("ST38d", np.take(sig*Ts**2,perm[0],axis=1).mean(axis=1), As**2/4)
        diag = np.sqrt(np.diag(Hs).real)
        verify("ST36c", cv*diag, B@np.sqrt(np.diag(Pc@F(s-4*v)).real))
        erased = np.take(As**2,perm,axis=1).mean(axis=(1,2))/mall
        eq("ST41a", np.sum(Ts**2*erased), mass)
        verify("ST41b", erased, sigma0)
        test = As**2/(Ts**2+As**2)
        labels.append((sig, heatmass, erased, test))
    eq("Parseval", sum(row[2] for row in labels), sigma0)

    def thresholds(values):
        v0 = sorted(set(round(float(x), 10) for x in values))
        return [v0[0]/2] + [(x+y)/2 for x,y in zip(v0,v0[1:])] + [v0[-1]*2]

    def first_hits(S):
        C = I-S
        # 和直接的删路径差独立。
        seq = []
        pref = I
        for j in range(n+1):
            seq.append(pref@C)
            pref = pref@S@T
        return seq

    for level in thresholds(U@U.T@g/g):
        S = masks(perm,U@U.T@g/g>level)
        C = I-S
        verify("ST3a", g@S@g, bstar**2/level)
        verify("ST3b", norm(C@U), sqrt(level))
        verify("ST4", sum(first_hits(S))@U, sum(F(dt*k) for k in range(3*n))@N/(2*n))

    for level in thresholds(score):
        S = masks(perm,score>level)
        C = I-S
        eq("cut", np.diag(S),score>level)
        verify("ST9", norm(S@g), d+norm(B.T@p)/sqrt(level))
        hits = first_hits(S)
        verify("ST5", sum(q**j * rr@p for j,rr in enumerate(hits)),p)
        verify("ST7", sum(hits)@w, q**(-n)*level*p)
        killed = np.linalg.matrix_power(S@T@S,n)
        jmat = Ts-killed
        eq("partition", jmat,sum(r@F(dt*(n-j)) for j,r in enumerate(hits)))
        verify("ST10a", jmat@B, q**(-n)*B)
        verify("ST10b", jmat@w, q**(-n)*level*p)
        for f in (np.ones_like(T), rng.uniform(-1,1,T.shape), np.sign(D)):
            V = jmat*f
            verify("ST10c", norm(V@B),q**(-n)*sqrt(level))
            verify("ST14", norm(B.T@V@B),q**(-n)*level)
            for Z0 in (P@F(v),Po@F(v),F(v)-F(R)):
                Z = A@Z0
                verify("ST12", norm(V@Z), q**(-n)*sqrt(level))
                verify("ST15", norm(Z.T@V@Z), q**(-n)*level)

        alt = Ts-np.linalg.matrix_power(C@T@C,n)
        verify("ST16a",alt@p,q**(-n)*np.minimum(p,w/level))
        verify("ST16b",p@alt@p,q**(-n)*norm(B.T@p)**2/level)
        verify("ST16c",norm(alt@p)**2,q**(-n)*(p@alt@p))
        gs = np.sqrt(np.diag(Ts)/K(s))
        verify("ST17",gs@alt@gs,q**(-n)*(norm(B.T@p)/sqrt(level)+norm(gs-p))**2)
        verify("ST18",1-np.trace((Ts-alt)@(Ts-alt))/K(R),
               (2*K(s)/K(R))*q**(-n)*(norm(B.T@p)/sqrt(level)+d+sqrt(2*(1-K(R)/K(s))))**2)
        for Q in (Po,P):
            raw = np.linalg.eigvalsh(Q@F(R)@Q)
            short = np.linalg.eigvalsh(Q@killed@killed@Q)
            verify("ST24a",short,raw)
            rates = -np.log(np.maximum(raw,1e-300))/R
            inv = (1+u*rates)**2*np.exp(2*v*rates)
            verify("ST24b",raw-short,q**(-2*n)*level*inv)
        diff = odd(R)-np.trace(Po@killed@killed)
        eq("ST25a",diff,2*np.trace(D@jmat)-np.trace(Po@jmat@jmat))
        verify("ST25b",0,diff)
        cost = np.trace(Po@np.linalg.solve(A,np.linalg.solve(A,F(s-2*v))))
        verify("ST25c",diff,2*q**(-n)*level*cost)

        # 对角乘积，非普通算子平方。
        gone = Ts**2-killed**2
        verify("ST27a",np.sum(gone*sigma),4*np.sum(jmat*abs(D)))
        verify("ST27b",np.sum(jmat*abs(D)),q**(-n)*level*cost)
        verify("ST37",np.sum(gone*sigma0),2*(1+sqrt(2))*q**(-n)*level*M(s-4*v)/cv**2)
        for sig, mass, erased, test in labels:
            verify("ST39",np.sum(gone*sig),q**(-n)*level*mass/cv**2)
            verify("ST41c",np.sum(gone*erased),2*(1+sqrt(2))*q**(-n)*level*M(s-4*v)/cv**2)
            verify("ST43",np.sum(gone*test),q**(-n)*level*mass/cv**2)

def enumerate_loops():
    """两个平移位、一个独立中心位及一个通道。逐场而非矩阵幂核对倒换与条件律。"""
    # 群 Z2 x Z2，后两位是框。仅8个状态，分通道的作用保证非退化。
    def k(x,y):
        prime = 4*(x//4)+4*(y//4)
        return 5+prime+3*(x//4==y//4)+2*(x%4==y%4)+4*(x==y)

    def tr(x,y):
        return sum(k(x,z)*k(z,y) for z in range(8))

    def sm(x,y):
        p, r = tr(x,y), tr(x,y^1)
        return Fraction(max(0,p-r)**2,p*p)

    def sc(x,y):
        p, r = tr(x,y), tr(x,y^1)
        cond = [z for z in [p,r] if 4*z>=p+r]
        return Fraction((p-r)**2,8*p*sum(cond)) if p in cond else Fraction()

    def si(x,y):
        num = sum((tr(x,y^z)-tr(x,y^z^1))**2 for z in range(4))
        den = 4*sum(tr(x,y^z)**2 for z in range(4))
        return Fraction(num,den)

    samples = {}
    totals = [Fraction() for _ in range(3)]
    for path in product(range(8),repeat=4):
        x,u,y,v = path
        key = tuple(z//4 for z in path)
        weight = k(x,u)*k(u,y)*k(y,v)*k(v,x)
        el = samples.setdefault(key,[0,Fraction()])
        el[0] += weight
        el[1] += weight*sc(x,y)
        for j,f in enumerate((sm,sc,si)):
            totals[j] += weight*f(x,y)
    m = sum((tr(x,y)-tr(x,y^1))**2 for x,y in product(range(8),repeat=2))//4
    assert totals == [2*m, Fraction(m,4), m]
    recon = {}
    for orbit, pair in samples.items():
        vals = [0, Fraction()]
        # 三次相对群元自由，第四次必须闭合。全局框贡献4。
        for i,j,k1 in product(range(4),repeat=3):
            frames = (0,i,i^j,i^j^k1)
            x,u,y,v = (a*4+z for a,z in zip(orbit,frames))
            weight = 4*k(x,u)*k(u,y)*k(y,v)*k(v,x)
            vals[0] += weight
            vals[1] += weight*sc(x,y)
        assert pair == vals
        recon[orbit] = vals[1]/vals[0]
    for mask in range(4):
        a = sum(pair[1] for path,pair in samples.items() if any(mask>>j & 1 for j in path))
        b = sum(pair[0]*recon[path] for path,pair in samples.items() if any(mask>>j & 1 for j in path))
        assert a == b
    tally["ST42"] = 8**4 + 4**3*16 + 4


def slow_doublet():
    """连续正半群障碍，η→0，热谱在被交换的两个坐标集中。"""
    for n in (8,16,32,64,128,256):
        eta = n**-2
        c = 0.8
        k = 2*n
        P = np.ones((n,n))/n
        odd = np.zeros((n,n))
        odd[:2,:2] = np.array([[.5,-.5],[-.5,.5]])

        def H(t):
            a, b = exp(-eta*t), exp(-c*t)
            return P*(1-a)+a*(np.eye(n)+(b-1)*odd)

        T = H(1/k)
        eq("ST44a",np.linalg.matrix_power(T,k),H(1))
        verify("ST44b",0,T)
        tail = H(1)
        total = np.trace(tail)
        eq("ST44c",total,1+(n-2)*exp(-eta)+exp(-eta-c))
        gf = np.diag(tail)/total
        verify("ST44d",gf[0]+gf[1],3/n)
        score = np.maximum(0,1-H(.5)[:,[1,0,*range(2,n)]]/H(.5))**2
        eq("ST44e",(score*H(.5)**2).sum(),2*exp(-eta-c))
        killed = np.linalg.matrix_power(T[:2,:2],n)
        m = (score[:2,:2]*killed**2).sum()
        verify("ST44f",1-m/(2*exp(-eta-c)),3*eta)


def main():
    n_models = 0
    for j, (a,c,n) in enumerate(product((2,4,6,8),(2,3,4),(8,16,32))):
        quadratic_tests(a,c,20261216+j,n)
        n_models += 1
    enumerate_loops()
    slow_doublet()
    print(f"ST finite checks OK. {n_models} positive families, {len(tally)} groups, "
          f"{sum(tally.values()):,} entries, max normalized error {worst:.5g}.")
    print(' '.join(f'{key}={val}' for key,val in tally.items()))


if __name__ == '__main__':
    main()
