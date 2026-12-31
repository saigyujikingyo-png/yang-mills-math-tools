"""Finite algebra checks for Bills.md. No external dependencies or data."""
from collections import defaultdict
from functools import lru_cache
from itertools import product
from math import exp, fsum, log, prod, sqrt

def close(a, b, tol=3e-11):
    assert abs(a-b) <= tol*max(1., abs(a), abs(b)), (a, b)

# Cyclically permuted 3-bit slices. The three spectral projections are
# constants, nonconstant orbit means and the orthogonal complement.
states = list(product(range(2), repeat=3))
ids = range(len(states))
pairs = list(product(ids, repeat=2))
def shift(i, d):
    v = states[i]
    return states.index(v[d:]+v[:d])
orbit = [{shift(i, d) for d in range(3)} for i in ids]
P = [[(j in orbit[i])/len(orbit[i]) for j in ids] for i in ids]
a, b = .917, .624
t, delta, J, T = 2, 3, 10, 64

@lru_cache(None)
def U(s):
    return [[(1-a**s)/8 + (a**s-b**s)*P[i][j] + b**s*(i==j)
             for j in ids] for i in ids]
def tr(A):
    return fsum(A[i][i] for i in ids)
def mm(A, B):
    cols = list(zip(*B))
    return [[fsum(x*y for x, y in zip(row, col)) for col in cols] for row in A]
def mix(A, B, k=1.):
    return [[A[i][j]+k*B[i][j] for j in ids] for i in ids]
def entrywise(A, B):
    return [[A[i][j]*B[i][j] for j in ids] for i in ids]
def mul(*args):
    z = args[0]
    for y in args[1:]:
        z = mm(z, y)
    return z
def matrix(f):
    return [[f(i, j) for j in ids] for i in ids]
def K(s):
    return tr(U(s))
c = log(K(1)/K(2))
L = log(K(1)**2/K(2))
def F(s):
    return exp(c*s)*K(s)

D = [exp(c*T)*U(T)[i][i] for i in ids]
p = {(i,j): U(t)[i][j]*U(T-t)[j][i]/K(T) for i,j in pairs}
q = {(i,j): U(t)[i][j]**2/K(2*t) for i,j in pairs}
r = {(i,j): D[i]*D[j]/F(T)**2 for i,j in pairs}
for law in [p, q, r]:
    close(sum(law.values()), 1.)
H = fsum(sqrt(q[z]*r[z]) for z in pairs)
A = log(F(2*t))-2*c*t
assert H <= exp(-A/2)
for i, j in pairs:
    z = i, j
    close(log(p[z]**2/(q[z]*r[z])),
          log(F(2*t))+2*log(exp(c*(T-t))*U(T-t)[i][j]/sqrt(D[i]*D[j])))

def conditional_checks(offset, template):
    paths = {(i, j): tuple((states[i][k], states[j][(k+offset)%3])
                             for k in template) for i, j in pairs}
    partial = []
    for law in (p, q, r):
        masses = defaultdict(float)
        for z in pairs:
            for k in range(4):
                masses[paths[z][:k]] += law[z]
        partial.append(masses)
    score, hell, geometric = {}, {}, {}
    for path in sorted(partial[0], key=len):
        if not path:
            geometric[path] = 1.
            continue
        parent = path[:-1]
        x, y, z = (v[path]/v[parent] for v in partial)
        score[path] = log(x*x/(y*z))
        hell[parent] = hell.get(parent, 0.)+sqrt(y*z)
    diff = 0.
    for prefix, h in hell.items():
        children = [prefix+(v,) for v in product(range(2),repeat=2)]
        diff += sqrt(partial[1][prefix]*partial[2][prefix])*(1-h)
        close(h, fsum(partial[0][y]/partial[0][prefix]*exp(-score[y]/2)
                      for y in children))
        u0, v0 = partial[1:]
        root = accept = 0.
        for u, v in product(children, repeat=2):
            prob = u0[u]*v0[v]/(u0[prefix]*v0[prefix])
            swap = u0[v]*v0[u]/(u0[u]*v0[v])
            root += prob*sqrt(swap)
            accept += prob*min(1., swap)
        close(root, h*h)
        assert h**4/2 <= accept+1.e-13 <= h**2+2.e-13
        marker = fsum(sqrt(partial[0][y]/partial[0][prefix] *
                          sqrt(u0[y]*v0[y]/(u0[prefix]*v0[prefix]))) for y in children)
        close(marker, fsum(partial[0][y]/partial[0][prefix]*exp(-score[y]/4)
                           for y in children))
        assert 0 < h <= 1+1e-14
        for y in children:
            geometric[y] = geometric[prefix]*sqrt(prod(
                v[y]/v[prefix] for v in partial[1:]))/h
    close(diff, 1-H)
    end = list(paths.values())
    close(fsum(geometric[w] for w in end), 1.)
    close(fsum(geometric[w]*prod(hell[w[:i]] for i in range(3)) for w in end), H)
    assert fsum(geometric[x]*(1-h) for x, h in hell.items()) >= 1-H-1e-13
    assert fsum(geometric[x]*min(-2*log(h), L) for x,h in hell.items()) >= min(A,L)-2
    for z, path in paths.items():
        close(sum(score[path[:k+1]] for k in range(3)), log(p[z]**2/(q[z]*r[z])))
    return [matrix(lambda i,j: min(1., max(0., score[paths[i,j][:k+1]]/L)))
            for k in range(3)]

order = (0, 2, 1)
f = conditional_checks(1, order)
translated, diffs = [], []
for k in range(3):
    d = (1-order[k])%3
    shifted = conditional_checks(1, tuple((i+d)%3 for i in order))[k]
    for i, j in pairs:
        close(shifted[i][j], f[k][shift(i,d)][shift(j,d)])
    translated.append(shifted)
    diffs.append(mix(shifted, f[k], -1.))
    proj = mul(P, entrywise(U(t),diffs[-1]), P)
    close(max(abs(proj[i][j]) for i,j in pairs), 0.)
close(fsum(p[i,j]*f[s][i][j] for s in range(3) for i,j in pairs),
      fsum(p[i,j]*translated[s][i][j] for s in range(3) for i,j in pairs))
print("3-bit circle: 64 endpoint pairs, 4 templates, affinity", round(H, 8))

def cross(left, right, h):
    if h == 0:
        return sum(p[i,j]*left[i][j]*right[i][j] for i,j in pairs)
    return tr(mul(entrywise(U(t),left), U(h-t), entrywise(U(t),right),
                  U(T-h-t)))/K(T)
for s in range(3):
    values = [cross(f[s], f[s], h) for h in range(delta,T//2+1,delta)]
    assert sum(abs(y-x) for x,y in zip(values, values[1:])) <= 2+1e-12
    for h in range(delta,T//2+1,delta):
        v = cross(diffs[s],diffs[(s+1)%3],h)
        assert abs(v) <= 4*(b**(h-t)+b**(T-h-t))+1e-12
        brute = fsum(U(t)[i][j]*U(h-t)[j][k]*U(t)[k][l]*U(T-h-t)[l][i]
                     *diffs[s][i][j]*diffs[(s+1)%3][k][l]
                     for (i,j),(k,l) in product(pairs,repeat=2))/K(T)
        close(v, brute)

# Compute the exact second moment of the periodic discrepancy twice,
# once by summing two-point functions, once by propagating three matrices.
errors = [matrix(lambda i,j: 3*translated[k%3][i][j]-sum(z[i][j] for z in f))
          for k in range(J)]
v1 = fsum((2 if k!=l else 1)*cross(errors[k],errors[l],(l-k)*delta)
          for k in range(J) for l in range(k,J))/J**2
z0 = U(0)
z1 = z2 = matrix(lambda i,j: 0.)
for err in errors:
    v, v2 = entrywise(U(t),err), entrywise(U(t), entrywise(err,err))
    z2 = mm(mix(mix(mm(z2,U(t)),mm(z1,v),2.),mm(z0,v2)),U(delta-t))
    z1 = mm(mix(mm(z1,U(t)),mm(z0,v)),U(delta-t))
    z0 = mm(z0,U(delta))
close(tr(mm(z0,U(T-J*delta))),K(T))
v2 = tr(mm(z2,U(T-J*delta)))/K(T)/J**2
close(v1,v2)
assert v1 > 0
print("four-endpoint checks:", 3*(T//2//delta)*8**4, "calendar MSE", round(v1, 9))

# M=2 diagonal lines and additive shares. The erasure masks are the only
# sufficient statistics needed to determine when each label first becomes
# visible. Until then, all revealed shares are label-independent.
lines = [(1<<i)|(1<<(7-i)) for i in range(4)]
masks = [v for v in range(256) if any((v&l)==l for l in lines)]
def decode_at(mask, order):
    prefix = 0
    for j, index in enumerate(order):
        prefix |= mask & (1<<index)
        if any((prefix&l)==l for l in lines):
            return j
    raise AssertionError

def erased(m):
    # Moderate sizes test only the finite identities.
    N = 2**(m*2)
    T0 = round(m*log(N))
    beta = log(N)/T0
    Ku = lambda s: 1+(N-1)*exp(-beta*s)
    L0 = log(Ku(1)**2/Ku(2))
    c0 = log(Ku(1)/Ku(2))
    h0 = 1/sqrt(Ku(2))
    close(h0, exp(c0)/sqrt(exp(2*c0)*Ku(2)))
    x = exp(beta)-1
    close(((N+x)+(N-1)*x)/(N*sqrt(N-1+exp(2*beta))), h0)
    order = [0,7,1,6,2,5,3,4]
    weights = {mask: (m-1)**mask.bit_count() for mask in masks}
    times = {mask: decode_at(mask,order) for mask in masks}
    total = sum(weights.values())**2
    by_history = defaultdict(lambda: [0,0])
    for x,y in product(masks,repeat=2):
        end = max(times[x],times[y])
        w = weights[x]*weights[y]
        prefix = 0
        for j in range(end+1):
            counts = by_history[j,x&prefix,y&prefix]
            counts[0] += w
            counts[1] += w*(j==end)
            prefix |= 1<<order[j]
    # Conditional chance v/z of completing both labels at the next box.
    # Hellinger affinity is an average of 1 and h0 on disjoint masks.
    loss = neglog = 0.
    for z, v in by_history.values():
        hij = (z-v+v*h0)/z
        loss += z/total*(1-hij)
        neglog += z/total*(-2*log(hij))
    close(loss,1-h0)
    ratio = neglog/L0
    print("erasures m =", m, "sum E[-2 log h]/L", round(ratio,8),
          "sum E[1-h]", round(loss,8))
    return ratio
ratios = [erased(m) for m in (8,16,32,64,128)]
assert all(y < x for x,y in zip(ratios,ratios[1:]))
print("OK")
