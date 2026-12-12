"""Exact finite checks for electric order six. Python 3 standard library only."""
from fractions import Fraction as F
from itertools import product
from math import factorial, gcd, prod, sqrt


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


class Radical:
    """Rational linear combination of square roots of squarefree integers."""
    def __init__(self, value):
        if isinstance(value, Radical):
            self.data = value.data
        elif isinstance(value, dict):
            self.data = {n: F(x) for n, x in value.items() if x}
        else:
            self.data = {1: F(value)} if value else {}

    def __add__(self, other):
        out = dict(self.data)
        for n, x in Radical(other).data.items():
            out[n] = out.get(n, 0)+x
        return Radical(out)

    __radd__ = __add__

    def __neg__(self):
        return Radical({n: -x for n, x in self.data.items()})

    def __sub__(self, other):
        return self + (-Radical(other))

    def __rsub__(self, other):
        return Radical(other) + (-self)

    def __mul__(self, other):
        if isinstance(other, (int, F)):
            return Radical({n: x*other for n, x in self.data.items()})
        out = {}
        for m, x in self.data.items():
            for n, y in Radical(other).data.items():
                a = gcd(m, n)
                k = m*n//(a*a)
                out[k] = out.get(k, 0)+a*x*y
        return Radical(out)

    __rmul__ = __mul__

    def __truediv__(self, q):
        return self*F(1, q)

    def __eq__(self, other):
        return self.data == Radical(other).data

    def __float__(self):
        return sum((float(x)*sqrt(k) for k, x in self.data.items()), 0.)

    def __repr__(self):
        return str({n: str(self.data[n]) for n in sorted(self.data)})


def root(n):
    c = 1
    t = 2
    while t*t <= n:
        while n % (t*t) == 0:
            n //= t*t
            c *= t
        t += 1
    return Radical({n: c})


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


# Compute the three real quaternion traces from actual basis products.
def quaternion(p, q):
    a, x, y, z = p
    b, r, s, t = q
    return (a*b-x*r-y*s-z*t, a*r+b*x+y*t-z*s,
            a*s+b*y+z*r-x*t, a*t+b*z+x*s-y*r)


def trace_factor(pattern):
    basis = [(0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
    out = 0
    for pair in product(basis, repeat=2):
        g = (1, 0, 0, 0)
        for idx in pattern:
            g = quaternion(g, pair[idx])
        out += g[0]
    return out


pairings = (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2)))
color = tuple(trace_factor(tuple(int(i in pair[1]) for i in range(4)))
              for pair in pairings)
require(color == (9, -3, 9), "quaternion traces")
c = 24
t_rep = 9
c_z = F(sum(color)-c, 24)
require(c_z == F(-3, 8), "single edge coefficient")


def fourth(a, r, s):
    # Ordered product exp(v/2) exp(b_start) exp(v/2) exp(-b_end).
    C = ((a/4, 0, a/4, 0), (0, r, 0, -s),
         (a/4, 0, a/4, 0), (0, -s, 0, r))
    answer = 0
    for powers in product(range(5), repeat=4):
        if sum(powers) != 4:
            continue
        seq = [i for i, n in enumerate(powers) for _ in range(n)]
        weight = F(1, prod(factorial(n) for n in powers))
        for coeff, pairs in zip(color, pairings):
            x, y = (C[seq[i]][seq[j]] for i, j in pairs)
            answer -= weight*coeff*x*y
    formula = (-F(t_rep, 8)*(a+2*(r-s))*(a+2*(r-s))
               + F(c, 2)*(a*a/24-a*s/4+(r-s)*(r-3*s)/12))
    require(answer == formula, "wick expansion of the fourth-order chord")
    return answer


def tables():
    sites = list(product(range(4), repeat=3))
    n = len(sites)
    cos = (1, 0, -1, 0)
    sin = (0, 1, 0, -1)
    # Three edge covariance multipliers. P=transverse, U=fast contraction,
    # Up=Moore-Penrose inverse on the fast transverse space.
    R, P, U, Up, P0 = {}, {}, {}, {}, {}
    modes = []
    for q in sites:
        ell = 2*sum(1-cos[k] for k in q)
        modes.append((q, ell))
    for r in sites:
        R[r] = sum(F(cos[dot(q, r) % 4], n*ell) for q, ell in modes if ell)
        for i, j in product(range(3), repeat=2):
            key = (r, i, j)
            shell = {}
            for q, ell in modes:
                if not ell:
                    continue
                # Re exp(i p.r) (delta_ij - d_i conjugate(d_j) / ell).
                ci, cj = cos[q[i]], cos[q[j]]
                si, sj = sin[q[i]], sin[q[j]]
                real = ell*int(i == j)-(1-ci)*(1-cj)-si*sj
                imag = si*(1-cj)-(1-ci)*sj
                h = dot(q, r) % 4
                val = F(cos[h]*real-sin[h]*imag, n*ell)
                shell[ell] = shell.get(ell, 0)+val
            P0[key] = F(int(i == j), n)
            P[key] = P0[key]+sum(shell.values())
            U[key] = sum(root(ell*(ell+4))*val/(ell+4) for ell, val in shell.items())
            Up[key] = sum(root(ell*(ell+4))*val/ell for ell, val in shell.items())
    return sites, R, P, U, Up, P0


def shift(x, i, sign=1):
    return tuple((a+sign*(k == i)) % 4 for k, a in enumerate(x))


def scalar_torus():
    sites, R, P, U, Up, P0 = tables()
    n = len(sites)
    o = sites[0]
    diag = [(o, i, i) for i in range(3)]
    r = R[o]
    s = [R[shift(o, i)] for i in range(3)]
    ARA, minors = {}, {}
    for key in P:
        t, i, j = key
        x = shift(t, i)
        y = shift(t, j, -1)
        z = shift(x, j, -1)
        ARA[key] = (R[t]+R[x]+R[y]+R[z])/4
        minors[key] = R[y]*R[x]-R[t]*R[z]
        require(P[key] == int(t == o and i == j)-(R[t]-R[x]-R[y]+R[z]),
                "transverse versus vertex formula")
    for S in (P, U, Up):
        for t in sites:
            for j in range(3):
                require(sum(S[t, i, j]-S[shift(t, i, -1), i, j] for i in range(3)) == 0,
                        "divergence-free covariance")
    require(sum(P[e] for e in diag)*n == 2*n+1, "root chart dimension")


    def fourier_trace():
        # For k=p+b, d_i(p)=1-exp(i p_i), Q_i(b)=(1+exp(i b_i))/2.
        # conjugate(d_i(k)) Q_i(b) d_i(p) = 1+cos b_i-cos p_i-cos k_i.
        cos = (1, 0, -1, 0)
        ell = {p: sum(2-2*cos[j] for j in p) for p in sites}
        h = {p: root(t*(4+t))/(4+t) for p, t in ell.items() if t}
        invh = {p: root(t*(4+t))/t for p, t in ell.items() if t}
        raw, weighted = F(0), Radical(0)
        for b in sites[1:]:
            z = [F(1+cos[i], 2) for i in b]
            for p in sites:
                k = tuple((i+j) % 4 for i, j in zip(p, b))
                value = sum(z)
                if ell[p]:
                    value -= sum((2-2*cos[j])*q for j, q in zip(p, z))/ell[p]
                if ell[k]:
                    value -= sum((2-2*cos[j])*q for j, q in zip(k, z))/ell[k]
                if ell[p] and ell[k]:
                    cross = sum(1+cos[a]-cos[j]-cos[t] for a, j, t in zip(b, p, k))
                    value += F(cross*cross, ell[p]*ell[k])
                    weighted += h[k]*invh[p]*value/(n*ell[b])
                raw += value/(n*ell[b])
        require(raw == n*sum(ARA[k]*P[k]*P[k] for k in P),
                "spectral versus physical contraction at P")
        require(weighted == n*sum(ARA[k]*Up[k]*U[k] for k in P),
                "spectral versus physical contraction at U")

    fourier_trace()

    def M(S, T):
        return c*n*(sum(S[e]*T[e] for e in diag)/12
                    +sum(ARA[k]*S[k]*T[k] for k in P))

    def J(S):
        out = (F(c*n, 2)*(sum(s[i]*S[e] for i, e in enumerate(diag))
                            +sum(minors[k]*S[k] for k in P))-M(S, P)/2)
        reduced = M(P, S)/2-c*n*sum((P[e]/12+r/2)*S[e] for e in diag)
        require(out == reduced, "root volume reduction")
        return out

    # Haar factor, evaluated both from the two projected traces and in reduced form.
    trace1 = -c*(n-1)*r
    trace2 = -c*n*sum((int(t == o)-F(1, n))**2*R[t] for t in sites)
    haar = trace1/6-trace2/8
    require(haar == -F(c*(n+2), 24)*r, "mean-zero vertex Haar")

    def C(S):
        return J(S)/4-3*n*c_z+haar-n*sum(fourth(S[e], r, s[i])
                                          for i, e in enumerate(diag))

    markov = C(P)
    require(markov == M(P, P)/8-J(P)/2, "unweighted Markov row")
    require(markov == -M(P, P)/8+c*n*sum(P[e]*P[e]/24+r*P[e]/4 for e in diag),
            "second Markov reduction")
    Sv = {k: P[k]-U[k] for k in P}
    Sbar = {k: (Up[k]-P[k]+P0[k])/4 for k in P}
    c_fast = C(Sv)
    mixed = M(Sbar, U)
    laplacian = n*M(P0, U)
    full = -F(c, 32)+laplacian/8+n*(c_fast-mixed/2)
    correction = n*sum(F(c, 16)*U[e]-F(c, 48)*U[e]*U[e]
                       -F(t_rep, 8)*(2*U[e]-U[e]*U[e]) for e in diag)
    compact = -F(c, 32)+n*(markov-M(Up, U)/8+correction)
    require(full == compact, "full and reduced electric scalars")
    require(c_fast != markov and mixed != 0, "invalid unweighted shortcut")
    print("4^3 R(0), unweighted C(P)", r, markov)
    print("weighted C, mixed, Laplacian", float(c_fast), float(mixed), float(laplacian))
    print("exact scalar c_F", full)
    print("c_F decimal", float(full))

    # Independent covariance differentiation in one slow direction, including
    # every color. C(S) is quadratic in S, so this is an exact derivative.
    directions = []
    for i in range(3):
        Ti = {k: P0[k]*int(k[1] == i) for k in P}
        plus = {k: Sv[k]+Ti[k] for k in P}
        minus = {k: Sv[k]-Ti[k] for k in P}
        direct = F(n, 3)*(C(plus)-C(minus)+M(Sbar, Ti))
        ad = F(c, 3)
        ui = U[diag[i]]
        formula = ad/48+n*(F(t_rep, 6)*(1-ui)-ad/8+ad*ui/12)
        for q in sites[1:]:
            cos = (1, 0, -1, 0)
            ell = sum(2-2*cos[j] for j in q)
            ell_i = 2-2*cos[q[i]]
            factor = (1-F(ell_i, ell))*(F(1, 12)+F(1+cos[q[i]], 2*ell))
            formula += ad*root(ell*(ell+4))*factor/(4*ell)
        require(direct == formula, "exact slow electric second moment")
        directions.append(direct)
    require(directions[0] == directions[1] == directions[2], "three equal periods")
    print("slow second moment per unit direction", directions[0], float(directions[0]))



def cycle():
    # The same scalar in one spatial direction. There is no fast space.
    # The rank-three slice has y_e=v/sqrt(n), Var(v^a)=1.
    for n in (4, 5, 7, 13):
        r = F(n*n-1, 12*n)
        s = r-F(n-1, 2*n)
        j2 = -n
        tr_m = F(2, n)
        haar = -F(c*(n+2), 24)*r
        scalar = F(j2, 4)-n*c_z+haar-n*fourth(F(1, n), r, s)
        require(scalar == tr_m/8-F(j2, 2), "cycle Markov normalization")
        cF = -F(c, 96)+n*scalar
        require(cF == F(n*n, 2), "cycle physical radial shift")
    print("SU(2) cycle c_F=n^2/2 for n=4,5,7,13")


def slow_pair():
    # Product quadrature exact through degree 4 in each variable.
    law = ((-2, F(1, 12)), (-1, F(1, 6)), (0, F(1, 2)),
           (1, F(1, 6)), (2, F(1, 12)))
    for degree, target in enumerate((1, 0, 1, 0, 3)):
        require(sum(p*s**degree for s, p in law) == target, "normal moment")
    x = (F(2), F(-1), F(3))
    grad = (3, 1, 2)
    hess = ((2, 4, -2), (4, 0, 5), (-2, 5, 6))
    value, potential, alpha = 7, 11, F(5, 7)
    result = missed = 0
    for seq in product(law, repeat=3):
        v = tuple(t for t, p in seq)
        weight = prod(p for t, p in seq)

        def hermite(y):
            n2 = dot(y, y)
            return (n2*dot(v, v)-dot(y, v)**2-2*n2)/6-alpha*n2

        shiftp = tuple(t+F(w, 2) for t, w in zip(x, v))
        shiftm = tuple(t-F(w, 2) for t, w in zip(x, v))
        h0 = hermite(x)
        h1 = (hermite(shiftp)-hermite(shiftm))/2
        h2 = (hermite(shiftp)+hermite(shiftm))/2-h0
        dh = F(dot(v, [dot(row, v) for row in hess]), 2)
        missed += weight*h1*dot(grad, v)
        result += weight*(h0*(dh-potential*value)+h1*dot(grad, v)+h2*value)
    lap = sum(hess[i][i] for i in range(3))
    norm = dot(x, x)
    half_div = (norm*lap-dot(x, [dot(row, x) for row in hess])-2*dot(x, grad))/6
    anticom = alpha*(potential*norm*value-norm*lap/2-dot(x, grad)-F(3, 2)*value)
    constant = (-2+6*alpha)/8
    require(result == half_div+anticom+constant*value, "angular drift and anticommutator")
    require(missed != 0, "fifth-order drift cannot be omitted")
    print("slow pair coefficient, fifth-order part", result, missed)


if __name__ == "__main__":
    scalar_torus()
    cycle()
    slow_pair()
