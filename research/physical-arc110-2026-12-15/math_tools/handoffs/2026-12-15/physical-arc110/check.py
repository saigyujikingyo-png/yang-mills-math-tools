"""Offline tests of finite formulas only.  No Wilson infrared estimates are assumed."""
from fractions import Fraction as F
from itertools import product
from math import exp, sin, sqrt, log, isclose, comb, fsum, pi


def near(a, b):
    assert isclose(a, b, rel_tol=3e-10, abs_tol=2e-11), (a, b)


def exterior_projection(m, x):
    """Two-state transfer, length 8m. Conditional means linear on any two endpoints."""
    n = 8*m
    corr = [(x**k+x**(n-k))/(1+x**n) for k in range(n)]

    def predict(index, wall):
        left = min((index-a) % n for a in wall)
        right = min((a-index) % n for a in wall)
        if min(left,right) == 0:
            return {index:F(1)}
        r, s = x**left, x**right
        return {(index-left) % n:r*(1-s*s)/(1-r*r*s*s),
                (index+right) % n:s*(1-r*r)/(1-r*r*s*s)}

    def project(vector, wall):
        out = {}
        for index, weight in vector.items():
            for j, v in predict(index, wall).items():
                out[j] = out.get(j, F(0)) + weight*v
        return out

    outside = [m,5*m]
    O, E = tuple({a+i for a in outside for i in range(p, 2*m+1, 2)}
                 for p in (0,1))
    v = predict(4*m, O)
    left = predict(0, O)
    q = corr[4*m]
    for k in range(2*m+2):
        moment = sum(a*b*corr[(i-j)%n] for i,a in left.items() for j,b in v.items())
        if k <= 2*m:
            assert moment == q, (k,m)
        else:
            assert moment != q
        v = project(v, O if k%2 else E)
    assert 2*x**n/(1+x**n) <= q <= 2*x**m/(1+x**n)
    return 2*m+2


def s_checks():
    count = sum(exterior_projection(m,F(a,b))
                for m in range(1,12) for b in range(2,7) for a in range(1,b))
    for m, vq, b in product((20,100,3000), (1,2,7,59), (2,20,100)):
        L = log(8*vq)
        n = int((m-1)**2/L)
        eta = 1/(8*vq)
        if (2*n+1) >= 16*vq**2:
            assert m*m <= 4*L*(2*n+1)
            assert 4*exp(-(m-1)**2/n) <= .50000001/vq
            alpha = eta**4/(16*b*L)
            assert 2*sqrt(alpha*b*L/eta) <= eta/2
    for n in range(1,71):
        for j in range(1,32):
            u = pi*j/64
            c = sum(comb(2*n,k)*sin((2*k-2*n)*u+pi/2) for k in range(2*n+1))
            near(c/2**(2*n), (1-sin(u)**2)**n)
    return count


def gram_test(n, params):
    """Positive heat kernels with highly unequal invariant weights, using a two-colour chain."""
    a,b,c,delta=params
    # A product of n-position resetting chain, a biased binary variable and an independent spin.
    states = list(product(range(n), range(2), (-1,1)))
    # symmetric coordinates with counting measure, positive semidefinite and normalized.
    def kernel(t, x, y):
        i,j,h = x
        I,J,H = y
        m = exp(-a*t)
        u = exp(-b*t)
        v = exp(-c*t)
        r = (sqrt(delta),sqrt(1-delta))
        return ((1-m)/n+m*(i==I))*((1-u)*r[j]*r[J]+u*(j==J))*((1-v)/2+v*(h==H))
    def K(t):
        return (1+(n-1)*exp(-a*t))*(1+exp(-b*t))*(1+exp(-c*t))
    energies = [i+j+k for i,j,k in product([0]+[a]*(n-1),(0,b),(0,c))]
    kap = K(1)/K(2)
    X = kap*K(1)
    y = [kap*exp(-w) for w in energies]
    Q = fsum(t*(1-t)**2 for t in y)
    near(X,fsum(y))
    near(X,fsum(z*z for z in y))
    p = [kernel(1,i,i)/K(1) for i in states]
    count = len(states)
    near(sum(p),1)
    def mat(t):
        return [[kernel(t,x,z)/sqrt(p[i]*p[j]) for j,z in enumerate(states)]
                for i,x in enumerate(states)]
    k = [[z/sqrt(K(1)) for z in row] for row in mat(.5)]
    L = [[z/K(1) for z in row] for row in mat(1)]
    def dot(f):
        return fsum(p[i]*p[j]*f(i,j) for i,j in product(range(count),repeat=2))
    for i,j in product(range(count),repeat=2):
        near(sum(p[h]*k[i][h]*k[j][h] for h in range(count)), L[i][j])
    near(dot(lambda i,j:k[i][j]**2),1)
    near(dot(lambda i,j:L[i][j]**2),1/X)
    e = dot(lambda i,j:k[i][j]**2*(1-L[i][j]))
    es = X*dot(lambda i,j:L[i][j]**2*(1-L[i][j]))
    assert e <= 2*es+2*Q/X+1e-10
    norm = dot(lambda i,j:(k[i][j]-sqrt(X)*L[i][j])**2)
    assert norm <= Q/X+1e-10
    near(norm,fsum((sqrt(z)-z)**2 for z in y)/X)
    for l in (8,32,128):
        B = mat(1/l)
        E2 = 1-dot(lambda i,j:B[i][j]*L[i][j]**2)
        E1 = 1-dot(lambda i,j:B[i][j]*L[i][j])
        E0 = 1-dot(lambda i,j:B[i][j])
        assert E2 <= 2*E1-E0+1e-10 and E0 > -1e-10
        expected = sum(w*z for w,z in zip(energies,y))/X
        assert expected <= 2*log(K(.5)/K(1))+1e-10
        for M in (1,3,12,30):
            number = sum(w<=M and z<.5 for w,z in zip(energies,y))
            assert es <= sqrt(2*kap*Q/X)+kap*number/X+2*expected/(l*(1-exp(-M/l)))+1e-10
            for s in (.1,.3,.5):
                assert number <= 4*exp(s*M)*sum(z**s*(1-z)**2 for z in y)+1e-10
    # The common lower density in C5: test the whole ordered cycle, not only pair marginals.
    blocks = [s[0] for s in states]
    parts = [sum(p[i] for i in range(count) if blocks[i]==j) for j in range(n)]
    Pi = [[(blocks[i]==blocks[j])/parts[blocks[i]] for j in range(count)] for i in range(count)]
    ts = (.125,.375,.5)
    factors = [[[kap**t*z for z in row] for row in mat(t)] for t in ts]
    bound = sum(dot(lambda i,j:Pi[i][j]*max(0, Pi[i][j]-f[i][j]))/X for f in factors)
    total, err, kept = 0.,0.,0.
    for i,j,h in product(range(count), repeat=3):
        weight = p[i]*p[j]*p[h]
        true = weight*factors[0][i][j]*factors[1][j][h]*factors[2][h][i]/X
        model = weight*Pi[i][j]*Pi[j][h]*Pi[h][i]/X
        lower = weight*min(Pi[i][j],factors[0][i][j])*min(Pi[j][h],factors[1][j][h])*min(Pi[h][i],factors[2][h][i])/X
        assert lower <= min(model,true)+1e-13
        total += true
        kept += lower
        err += abs(true-model*X/n)
    near(total,1)
    assert kept+bound >= n/X-1e-8
    assert err <= 2*bound+2*abs(n/X-1)+1e-8
    return count**3


def sharp(n):
    """Incidence model of SQUARE §3, with n symbolic types, no n²-state allocation."""
    tau=log(n)**(4/3)
    mu=(n-2)/(2*(n-1))
    low=2*tau*(1-mu)/(1+tau+sqrt((1-tau)**2+4*tau*mu))
    high=1+tau-low
    near((1-low)*(tau-low),mu*tau)
    p=(1-low)**2/(mu*tau+(1-low)**2)
    edges=n*(n-1)//2
    def K(t):
        return 1+exp(-(tau+1)*t)+(n-1)*(exp(-low*t)+exp(-high*t))+(edges-n)*exp(-t*tau)
    X=K(1)**2/K(2)
    vertex=((tau+exp(-tau-1))/(tau+1)+(n-1)*((1-p)*exp(-low)+p*exp(-high)))/(K(1)*n)
    cross=p*(1-p)/K(1)*(1-2/n)**2/(n-2)*(exp(-low/2)-exp(-high/2))**2
    assert 2*vertex*X>1.5
    return edges*cross*tau


def main():
    print('S3 exact exterior moments including overstep',s_checks())
    print('C1-C6 and T1-T4 finite cycle entries',
          sum(gram_test(n,q) for n in (2,3,5) for q in product((1e-7,.5),(2.,44.),(7.,32.),(.1,.7))))
    val=[sharp(10**i) for i in (6,9,20,43,90)]
    assert abs(val[-1]-.25)<.001, val
    print('Incidence model, wrong-label cost times tau, lower witness',val)
    print('Finite algebra and illustrative positive semigroups only.')


if __name__ == '__main__':
    main()
