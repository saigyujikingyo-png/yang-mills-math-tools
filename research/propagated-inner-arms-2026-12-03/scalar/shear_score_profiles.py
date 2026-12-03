"""Wilson score profiles. Exact checks use only the Python standard library."""
import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import comb
from pathlib import Path


def full(m, x):
    if m == 1:
        return Q(1)
    a = Q(1)
    for _ in range(m-2):
        a = 1-x*x/(4*a)
    return 1/(1-x*x/(2*a))


def shape(x):
    return 1/(1-1024*x*x/(2932-1558*x))


def bernstein():
    # (8-8x²+x^4)(2932-1558x) - c(8-4x²)(2932-1558x-1024x²)
    c = Q(98138, 100000)
    p = [Q(0)]*6
    for scale, a, b in [(1, [8,0,-8,0,1], [2932,-1558]),
                        (-c, [8,0,-4], [2932,-1558,-1024])]:
        for i, u in enumerate(a):
            for j, v in enumerate(b):
                p[i+j] += scale*u*v
    b = [sum(p[i]*Q(comb(k,i),comb(5,i)) for i in range(k+1)) for k in range(6)]
    def certify(q, depth):
        if min(q) > 0:
            return [(depth,min(q))]
        assert depth < 24
        rows = [q]
        while len(rows[-1]) > 1:
            a = rows[-1]
            rows.append([(i+j)/2 for i,j in zip(a,a[1:])])
        return (certify([r[0] for r in rows],depth+1)
                + certify([r[-1] for r in reversed(rows)],depth+1))
    leaves = certify(b,0)
    upper = min(shape(x)/full(4,x) for x in (Q(i,1000) for i in range(1001)))
    assert c < upper < Q(98139,100000)
    return dict(lower=str(c), upper=str(upper), leaves=len(leaves),
                max_depth=max(d for d,_ in leaves), min_bernstein=str(min(v for _,v in leaves)))


def grid(m):
    if m < 1:
        raise ValueError("positive integer half-width required")
    if m == 1:
        return [Q(0)]
    rho = 1-Q(1,m*m)
    u, factor = Q(1), Q(9,7)
    nodes = []
    while u < 2*m*m-1:
        mid = u*factor
        nodes.append(min(Q(1), (mid-1)/((mid+1)*rho)))
        u *= factor**2
    return nodes


def profile(m, t):
    # Solve the free arm recurrence, central coefficient fixed at 1.
    if m < 1 or not 0 <= t <= 1:
        raise ValueError("need m >= 1 and 0 <= t <= 1")
    if t == 0:
        return [Q(1)] + [Q(0)]*(m-1)
    v = [Q(0), Q(1)]
    for _ in range(m-1):
        v.append(2*v[-1]/t-v[-2])
    return [a/v[-1] for a in v[:0:-1]]


def check_grid():
    counts = {}
    for m in (1,2,4,8,16,32,64,128,256,1024):
        nodes = grid(m)
        counts[str(m)] = min(m,len(nodes))
        rho = 1-Q(1,m*m)
        odds = [(1+rho*t)/(1-rho*t) for t in nodes]
        assert odds[0] <= Q(9,7) and odds[-1]*Q(9,7) >= 2*m*m-1
        assert all(a<=b<=Q(81,49)*a for a,b in zip(odds,odds[1:]))
        if m > 16:
            continue
        for t in nodes:
            v = profile(m,t)+[Q(0)]
            assert all(2*v[i]==t*(v[i-1]+v[i+1]) for i in range(1,m))
        for i in range(81):
            x = Q(i,80)
            u = (1+rho*x)/(1-rho*x)
            t = min(nodes,key=lambda a:max(u*(1-rho*a)/(1+rho*a),(1+rho*a)/((1-rho*a)*u)))
            v = profile(m,t)+[Q(0)]
            cost = 1+2*sum(v[i]**2-x*v[i-1]*v[i] for i in range(1,m))
            assert 1 >= 1/(cost*full(m,x)) >= Q(63,64)
    return counts


def row(u,v,kappa):
    # Input (R[3], upper triangle G[6], upper triangle H[6], W).
    if len(u) != 3 or len(v) != 3 or not 0 <= kappa <= 1:
        raise ValueError("three central, three arm coefficients and 0 <= kappa <= 1 required")
    out = [2*t for t in u]
    for lag in range(2):
        for i in range(3):
            for j in range(i,3):
                cost = (u[i]*u[j]+2932*v[i]*v[j] if not lag else
                        64*(u[i]*v[j]+v[i]*u[j])+3116*v[i]*v[j])
                out.append(-(1 if i==j else 2)*cost)
    return out+[-kappa]


def check_rows():
    for n in range(1,65):
        u,v = [Q(n-7,11),Q(-n,6),Q(3,5)], [Q(-1,n),Q(n-3,20),Q(1,4)]
        w = [Q(((17*k+n)*(k+2))%53-26,31) for k in range(16)]
        def form(a,b,lag):
            k = 3+6*lag
            s = Q(0)
            for i in range(3):
                for j in range(i,3):
                    s += (a[i]*b[j]+(a[j]*b[i] if i!=j else 0))*w[k]
                    k += 1
            return s
        ts = [u if i==0 else [x*(32,19,9)[abs(i)-1] for x in v] for i in range(-3,4)]
        val = 2*sum(a*b for a,b in zip(u,w))-w[-1]/4
        val -= sum(form(a,a,0) for a in ts)+2*sum(form(a,b,1) for a,b in zip(ts,ts[1:]))
        assert val == sum(a*b for a,b in zip(row(u,v,Q(1,4)),w))
    return 64


def pilot(path):
    import numpy as np
    digest = sha256(path.read_bytes()).hexdigest()
    assert digest == "f76e2ce5c6e9190b7c727bb9892cac246dce639f23fb1377c6dd3fe035481119"
    out = {"pilot_sha256":digest, "scope":"descriptive training means only"}
    with np.load(path,allow_pickle=False) as data:
        for side,box in zip((4,6),data["frames"]):
            x = box[:,:,1].mean(axis=(0,1))
            def sym(y):
                a = np.zeros((3,3))
                a[np.triu_indices(3)] = y
                return a + np.triu(a,1).T
            g,h = sym(x[3:9]),sym(x[9:15])
            c = np.linalg.inv(np.linalg.cholesky(g))
            k = c@h@c.T
            lam = np.linalg.eigvalsh(k)
            rhs = np.r_[x[:3],np.zeros(18)]
            shift = np.eye(7,k=1)+np.eye(7,k=-1)
            order = [3,0,1,2,4,5,6]
            mat = np.kron(np.eye(7),g)+np.kron(shift[order][:,order],h)
            basis = np.kron(np.array([[1,0],[0,9],[0,19],[0,32],[0,32],[0,19],[0,9]]),np.eye(3))
            def score(B):
                return float((rhs@B)@np.linalg.solve(B.T@mat@B,B.T@rhs))
            best = score(np.eye(21))
            out[str(side)] = {"neighbor_eigenvalues":lam.tolist(),
                              "two_over_full":score(basis)/best, "central_over_full":score(basis[:,:3])/best}
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--pilot", type=Path)
    ap.add_argument("--row", type=Q, nargs=7)
    args = ap.parse_args()
    if args.row:
        obj = list(map(str,row(args.row[:3],args.row[3:6],args.row[6])))
    else:
        obj = dict(bernstein=bernstein(), grid_counts=check_grid(), exact_rows=check_rows())
        if args.pilot:
            obj["archive"] = pilot(args.pilot)
    print(json.dumps(obj,sort_keys=True,indent=2))
