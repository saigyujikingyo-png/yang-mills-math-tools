"""Exact sewn endpoint and folded-prefix checks, using the same four-box input."""
from fractions import Fraction as Q
from itertools import product
import json

def require_close(x, y):
    assert x == y, (x, y)

def model(n, persistence):
    # Reversible positive stochastic matrix, nonuniform law and no zero route.
    pi = [Q(2 * i + 1, n * n) for i in range(n)]
    group = [int(i >= n // 2) for i in range(n)]
    f = [Q((i + 1)**2 - 3 * i, 4) for i in range(n)]
    g = [Q((-1)**i * (2 * i + 1), 6) for i in range(n)]
    for v in (f, g):
        mean = sum(x * p for x, p in zip(v, pi))
        v[:] = [x - mean for x in v]
    # Mixture of independent, same-label and identity heat baths.
    mix = Q(1, 4)
    k = [[1 - mix - persistence + mix * (group[i] == group[j]) /
          sum(pi[b] for b in range(n) if group[b] == group[i]) +
          persistence * (i == j) / pi[i] for j in range(n)] for i in range(n)]
    k2 = [[sum(pi[t] * k[i][t] * k[t][j] for t in range(n))
           for j in range(n)] for i in range(n)]
    F, G = max(map(abs, f)), max(map(abs, g))
    for labels in ([0]*n, group):
        response = direct = clipped = fee = norm = gain = Q(0)
        for label in set(labels):
            ix = [i for i in range(n) if labels[i] == label]
            p = sum(pi[i] for i in ix)
            for y, t in product(ix, repeat=2):
                direct += (pi[y]*pi[t]/(2*p) * (f[y]-f[t]) * (g[y]-g[t])
                           * k2[y][t]**2)
            for x, z in product(range(n), repeat=2):
                law = [pi[i]/p * k[x][i]*k[i][z] for i in ix]
                h = sum(law)
                weight = p*pi[x]*pi[z]*h
                mf = sum(v*f[i] for v, i in zip(law, ix))/h
                mg = sum(v*g[i] for v, i in zip(law, ix))/h
                cov = sum(v*(f[i]-mf)*(g[i]-mg) for v,i in zip(law,ix))/h
                variance_g = sum(v*(g[i]-mg)**2 for v,i in zip(law,ix))/h
                variance_f = sum(v*(f[i]-mf)**2 for v,i in zip(law,ix))/h
                clip = min(2,h)
                response += weight*h*cov
                clipped += weight*clip*cov
                fee += p*pi[x]*pi[z]*(h-1)**2
                norm += weight*clip**2*variance_g
                gain += weight*variance_f
        require_close(response,direct)
        assert abs(response-clipped) <= F*G*fee
        assert norm <= 4*G**2 and clipped**2 <= gain*norm
        if len(set(labels)) == 1:
            t = sum(pi[i]*pi[j]*f[i]*k2[i][j]*g[j]
                    for i,j in product(range(n),repeat=2))
            e = sum(pi[i]*f[i]*g[i] for i in range(n))
            correction = sum(pi[i]*pi[j]/2*(f[i]-f[j])*(g[i]-g[j])*
                             (k2[i][j]-1)**2 for i,j in product(range(n),repeat=2))
            require_close(response, e-2*t+correction)
            assert abs(correction) <= 2*F*G*fee

def heat(t):
    return Q('.420')**(t//8)*Q('.898')**(t%8)

def relative(ell):
    F, G, A = Q(301,16), Q(12), Q('.000005516')
    amplitude = (Q('.000037199') - 2*Q('.804')**(2*ell)*G*Q('.002349')
                 -3*F*G*heat(4*ell))
    gain = max(0, amplitude)**2/(4*G**2*A)
    return gain * Q(2,3)*Q('8.28e-64')

def prefix(ell):
    F, G, A = Q(301,16), Q(12), Q('.000005516')
    margin = Q('.000037199')-16*F*G*heat(2*ell)
    return margin, max(0, margin)**2/(G**2*A)

def orientation():
    # Two old-field representatives, asymmetric posterior once both ends are read.
    # Responses are evaluated at two endpoints; within-sign covariance can be negative.
    p = Q(2,7)
    rows = [[(Q(1,3),1,4),(Q(2,3),3,2)],
            [(Q(4,5),-1,2),(Q(1,5),-3,-1)]]
    def stats(row):
        f = sum(w*x for w,x,y in row)
        g = sum(w*y for w,x,y in row)
        return f,g,sum(w*(x-f)*(y-g) for w,x,y in row)
    f1,g1,c1 = stats(rows[0])
    f2,g2,c2 = stats(rows[1])
    mix = [(p*w,x,y) for w,x,y in rows[0]] + [((1-p)*w,x,y) for w,x,y in rows[1]]
    require_close(stats(mix)[2] - (p*c1+(1-p)*c2), p*(1-p)*(f1-f2)*(g1-g2))

def rank_one_table():
    for b,H,c in product((Q(1),Q(1,4)),(Q(1),Q(1,100)),(Q(1),Q(4))):
        for r,t in product((Q(0),Q(1),Q(2)),(Q(0),Q(1,10),Q(1))):
            a=-b+r*r/c
            h=H+t*t/c
            determinant=a*h-(r*t/c)**2
            assert (a>=0 and determinant>=0)==(r*r>=b*(c+t*t/H))
    require_close(3*Q(101,100)-4,-Q(97,100))


if __name__ == '__main__':
    for size, keep in product(range(3,8), (Q(1,10),Q(1,2),Q(7,10))):
        model(size, keep)
    from mirror import verify
    verify()
    rank_one_table()
    orientation()
    signed, _ = prefix(96)
    cost = Q('.54822')*Q('.000005516')
    assert signed**2/cost > Q('.00038048')
    assert (signed-Q('.000020'))**2/cost > Q('.00006407')
    first = next(i for i in range(2,97) if relative(i)>0)
    print(json.dumps({'first_positive_halfstep':first,
                      'oriented_relative':{i:float(relative(i)) for i in (first,40,48,96)},
                      'folded_96_signed': float(prefix(96)[0]),
                      'folded_96_relative':float(prefix(96)[1])}, indent=2))

