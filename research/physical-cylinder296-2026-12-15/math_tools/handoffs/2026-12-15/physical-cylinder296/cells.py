"""Cylinder296 finite transfer, Gaussian and grid checks, standard library."""
from itertools import product
from math import atanh, cosh, exp, fsum, log, log2, sqrt, sinh, tanh


def close(x, y, tol=2e-10):
    assert abs(x-y) <= tol*max(1., abs(x), abs(y)), (x, y)


def marginal(table, columns):
    out = {}
    for a, p in table.items():
        b = tuple(a[j] for j in columns)
        out[b] = out.get(b, 0.)+p
    return out


def expectation(p, f):
    return fsum(v*f(k) for k, v in p.items())


def aff(p, q):
    return expectation(p, lambda k: sqrt(q[k]/p[k]))


def kl(p, q):
    return expectation(p, lambda k: log(p[k]/q[k]))


def independent(a, b):
    return {(x,z,y): w*v for (x,y), w in a.items() for (z,), v in b.items()}


def information(p, i, j, h=()):
    ab, a, b, c = [marginal(p, t+h) for t in ((i,j), (i,), (j,), ())]
    def score(k):
        end = tuple(k[l] for l in h)
        return log(ab[(k[i],k[j])+end]*c[end]/(a[(k[i],)+end]*b[(k[j],)+end]))
    return score


def check_circle(weights, slow, fast, T):
    # Common eigenspaces ground, block means minus ground, within-block.
    n = len(weights)
    states = range(n)
    pairs = tuple(product(states, repeat=2))
    triples = tuple(product(states, repeat=3))
    ss = sum(w*w for w in weights)
    sizes = [sum(weights[i]**2 for i in states if i%2 == c) for c in range(2)]
    def base(i,j):
        return weights[i]*weights[j]/ss
    def diagblock(i,j):
        return weights[i]*weights[j]/sizes[i%2] if i%2 == j%2 else 0
    def K(t):
        return 1+slow**t+(n-2)*fast**t
    def U(t,i,j):
        return ((1-slow**t)*base(i,j)+(slow**t-fast**t)*diagblock(i,j)
                 +fast**t*(i==j))
    c = log(K(4)/K(8))/4
    def F(t):
        return exp(c*t)*K(t)
    L = log(F(4))
    def mu(v):
        return {(i,j): U(v,i,j)*U(T-v,i,j)/K(T) for i,j in pairs}
    pi = {(i,): U(T,i,i)/K(T) for i in states}
    ref = {(i,j): pi[i,]*pi[j,] for i,j in pairs}
    def G(v,i,j):
        return log(U(v,i,j)/sqrt(U(T,i,i)*U(T,j,j)))
    gs = [0.]
    As = [0.]
    for v in range(1,T):
        p = mu(v)
        close(sum(p.values()), 1.)
        g = expectation(p, lambda k: G(v,*k))
        assert -1e-10 <= g <= log(K(v)/K(T))+1e-10
        gs.append(g)
        a = {k: K(T)*exp(c*v+G(v,*k)) for k in pairs}
        R = (K(T-v)-K(T+v))/K(T)+exp(c*v)-1
        assert fsum(abs(p[k]-a[k]*ref[k]) for k in pairs) <= R+2e-10
        close(expectation(ref, lambda k: a[k]**2), F(2*v))
        As.append(expectation(ref, lambda k: a[k]*max(0., log(a[k]))))
        for h in (1., 3., 7.):
            assert abs(g+log(K(T))+c*v-As[-1]) <= (1+h*R+
                (1+exp(c*v))*exp(-h)*F(v))+1e-10
    gs.append(0.)
    for i in range(1,T):
        assert gs[i+1] <= gs[i]+1e-10
        if i+2 <= T:
            assert gs[i]+gs[i+2] >= 2*gs[i+1]-1e-10

    excess = []
    ctr = 0
    for t in range(1,T//4+1):
        p = {(i,j,k): U(t,i,j)*U(t,j,k)*U(T-2*t,k,i)/K(T)
             for i,j,k in triples}
        q = {(i,j,k): U(t,i,j)*U(t,j,k)*U(2*t,k,i)/K(4*t)
             for i,j,k in triples}
        pA = marginal(p,(0,2))
        qA = marginal(q,(0,2))
        q0 = independent(qA, pi)
        r = independent(pA, pi)
        for u in (p,q,q0,r):
            close(sum(u.values()),1.)
        close(aff(q,r), aff(p,q0))
        assert aff(p,q0) <= 1/sqrt(K(4*t))+1e-10
        cmi = [information(p,*idx) for idx in ((0,1,(2,)), (2,1,(0,)), (0,2,(1,)))]
        for k in triples:
            x,z,y = k
            a = x,y
            B = log(pA[a]**2/(qA[a]*ref[a]))
            D = log(p[k]/q0[k])
            close(B, log(F(4*t))+2*(G(T-2*t,x,y)-2*c*t))
            close(D, log(p[k]**2/(q[k]*r[k])))
            close(D-B, cmi[0](k)+cmi[1](k)-cmi[2](k))
            close(cmi[2](k), G(T-2*t,x,y)-G(T-t,x,z)-G(T-t,z,y))
            close(D-log(K(4*t)), G(t,x,z)+G(t,z,y)-2*G(2*t,x,y)+G(T-2*t,x,y))
        g = kl(p,q0)
        close(g, kl(p,q)+kl(p,r))
        close(g, kl(pA,qA)+kl(p,r))
        close(g-log(K(4*t)), 2*(gs[t]-gs[2*t])+gs[T-2*t])
        assert g >= log(K(4*t))-1e-10
        if t & (t-1) == 0:
            excess.append(g-log(K(4*t)))
        assert abs(As[t]-As[2*t]) <= ((1+2*exp(c*t))*
            sqrt(max(0.,F(2*t)-2*F(3*t)+F(4*t)))+1e-9)
        if t==1 and F(T)>=F(4):
            assert g >= L-4*c-1e-10
            assert kl(pA,qA)+kl(pA,ref) <= L+1e-10
        for u in [qA, pA, ref, {a: 1/n**2 for a in pairs}]:
            trial = {k: q[k]*u[k[0],k[2]]/qA[k[0],k[2]] for k in triples}
            close(sum(trial.values()), 1.)
            for nu in [pi, marginal(trial,(1,)), {(i,):1/n for i in states}]:
                tmp = independent(qA, nu)
                close(aff(trial,tmp),aff(q,independent(u,nu)))
                assert kl(trial,tmp)+1e-10>=log(K(4*t))
                assert aff(trial,tmp)**2*K(4*t)<=1+1e-10
                ctr += 1
    close(sum(excess), 2*(gs[1]-gs[2**len(excess)])+
          sum(gs[T-2**(i+1)] for i in range(len(excess))))
    assert sum(excess) <= 4*log(K(1)/K(T))+1e-10
    return ctr


def binary_path():
    # Integrated occupation density for drift ±1, starting at 0.
    # ∫_0^∞ exp(-(x∓s)^2/(2s))/sqrt(2πs) ds = exp(±x-|x|).
    # The only approximation below is a deterministic composite Simpson rule.
    grid = (-1.8, -0.4, 0., 0.6, 1.4)
    step = 1/128
    rows = []
    for sign in (-1,1):
        n = 16*128
        for j in range(n+1):
            x = j*sign*step
            w = step/3*(1 if j in (0,n) else 4 if j%2 else 2)
            rows.append((w, [tanh(x+h) for h in grid],
                         [cosh(x+h)/cosh(h)*exp(-abs(x)) for h in grid]))
    def law(i):
        a = (1+tanh(grid[i]))/2
        return {1:a, -1:1-a}
    for i,j,k in product(range(len(grid)),repeat=3):
        p,q,r = map(law,(i,j,k))
        e = kl(p,q)+kl(p,r)
        J, var, lam, resid = [], [], [], []
        for w,m,h in rows:
            a,b,c = m[i],m[j],m[k]
            J.append(w*h[i]*((a-b)**2+(a-c)**2)/2)
            var.append(w*h[i]*(2*a-b-c)**2)
            lam.append(w*h[i]*(b-c)**2/4)
            resid.append(w*h[i]*(a-(b+c)/2)**2)
        close(fsum(J), e, 2e-8)
        close(fsum(lam)+fsum(resid), e, 2e-8)
        close(fsum(var),4*fsum(resid))
        if i==j or i==k:
            close(fsum(var),2*e, 3e-8)
        for x in (-5.,-1.,0.,1.,5.):
            b,c = tanh(x+grid[j]), tanh(x+grid[k])
            # m* is half the sum of two posterior means. For
            # f=cosh(D/2), D=log(f_q/f_r), the generator obeys
            # L f = (m_q-m_r)^2 f/8.
            d = log(cosh(x+grid[j])/cosh(grid[j]))-log(cosh(x+grid[k])/cosh(grid[k]))
            w = cosh(d/2)
            f1 = (b-c)*sinh(d/2)/2
            f2 = (c*c-b*b)*sinh(d/2)/2+(b-c)**2*w/4
            close(.5*f2+.5*(b+c)*f1, (b-c)**2*w/8)
    return len(grid)**3


def coloring():
    # All parity patterns and six coordinate pairs in 4D
    R = [0,2,3,1]
    def col(x,i):
        c = i
        for j in range(4):
            if j!=i and (x>>j)&1:
                c ^= R[i^j]
        return c
    total = 0
    for x,i,j in product(range(16),range(4),range(4)):
        if i<j:
            assert {col(x,i), col(x,j), col(x^(1<<j),i), col(x^(1<<i),j)}==set(range(4))
            total += 1
    return total


def main():
    count = 0
    for w in ((1,1,1,1),(1,3,4),(3,1,2,4,7),(8,6,1,2)):
        for alpha, b in ((.23,.17),(.98,.5),(.976,.951),(.75,.01),(.85,.85)):
            for T in (8,12,24,32):
                count += check_circle(w,alpha,b,T)
    print("CM/CT, including arbitrary proposals",count)
    print("binary CD integrals",binary_path())
    print("CC color squares",coloring())


if __name__ == '__main__':
    main()
