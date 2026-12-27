"""DOB. Finite cubical and signed-observation checks. No production data."""
import collections
from fractions import Fraction
from itertools import product
import os
from pathlib import Path
import re
import subprocess
import sys

import numpy as np

def lean():
    here = Path(__file__).resolve().parent
    root = Path(os.environ.get("VERIFIED_CORE", here / "../../../../VerifiedCore")).resolve()
    release = (root / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libraries = sorted((root / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    if not libraries:
        raise RuntimeError("Prebuilt Lean libraries required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libraries)))
    path = here / "Audit.lean"
    result = subprocess.run(
        ["elan", "run", release, "lean", "-j2", "-DwarningAsError=true", str(path)],
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=env)
    print(result.stdout, end="")
    result.check_returncode()
    proofs = re.findall(r"'Observable235\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    proofs += [(n, "") for n in re.findall(
        r"'Observable235\.(\w+)' does not depend on any axioms", result.stdout)]
    names = re.findall(r"^theorem (\w+)", path.read_text(), flags=re.MULTILINE)
    assert len(proofs) == len(names) == 32
    assert sorted(names) == sorted(n for n, _ in proofs)
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in proofs)



counts = collections.Counter()
errors = collections.defaultdict(float)
rng = np.random.default_rng(2352712)


def close(k, a, b, tol=3e-9):
    err = float(np.max(np.abs(np.asarray(a) - np.asarray(b))))
    assert err < tol, (k, err)
    counts[k] += 1
    errors[k] = max(errors[k], err)


def le(k, a, b):
    close(k, np.maximum(0., np.asarray(a)-np.asarray(b)), 0.)


def step(x, j, v=1):
    return x[:j] + (x[j]+v,) + x[j+1:]


def cube(r):
    vertices = list(product(range(-r, r+1), repeat=4))
    index = {x: i for i, x in enumerate(vertices)}
    edges = [(x,j) for x in vertices for j in range(4) if x[j] < r]
    idx = {p: i for i, p in enumerate(edges)}
    ends = np.array([(index[x],index[step(x,j)]) for x,j in edges])
    faces = [(idx[x,j],idx[step(x,j),k],idx[step(x,k),j],idx[x,k])
             for x,j in edges for k in range(j+1,4) if x[k] < r]
    return vertices, index, edges, idx, ends, np.array(faces)


def curl(b, faces):
    a, d, g, h = faces.T
    return b[a]+b[d]-b[g]-b[h]


def adj(c, faces, n):
    out = np.zeros(n)
    for k, f in enumerate(faces.T):
        out += (1 if k < 2 else -1)*np.bincount(f, c, minlength=n)
    return out


def dot(a, b):
    return float(np.sum(a*b))


def cg(operator, rhs, mask):
    # Normal equations are consistent. Iteration starts orthogonal to the null space.
    x = np.zeros_like(rhs)
    r = mask*rhs
    d = r.copy()
    s = dot(r,r)
    if s == 0:
        return x
    for i in range(2500):
        g = mask*operator(d)
        t = s/dot(d,g)
        x += t*d
        r -= t*g
        s1 = dot(r,r)
        if s1 < 3e-24:
            return x
        d = r + (s1/s)*d
        s = s1
    raise AssertionError("CG residual")


def energy_boxes(r, kind, geom):
    V, ix, edges, el, ends, faces = geom
    n = len(edges)
    origin = (0,0,0,0)
    e = el[origin,2]
    source = np.zeros(n)
    source[e] = 1.
    extra = np.zeros(n, bool)
    corner = (0,-1,0,0)
    for edge in [(corner,1),(corner,2),(step(corner,2),1)]:
        extra[el[edge]] = True
    # Optional half plane, full plane, or an isolated marked square with a tree link.
    anchor = np.array([x[1]==-1 and j!=1 and
                       (kind==1 or (kind==2 and x[0]>=0)) for x,j in edges])
    fixed = extra | anchor
    if kind == 3:
        root = (1,0,0,0)
        for edge in [(root,2),(root,3),(step(root,2),3),(step(root,3),2)]:
            fixed[el[edge]] = True
    exterior = np.array([max(map(abs,x+step(x,j)))>r-2 for x,j in edges])
    assert not (fixed[e] or exterior[e])

    def op(z):
        return adj(curl(z,faces),faces,n)

    values = []
    for compact in (False, True):
        ban = fixed | (compact & exterior)
        live = ~ban
        live[e] = False
        u = source+cg(op, -op(source), live)
        c = curl(u,faces)
        j = dot(c,c)
        values.append(j)
        # Independent minimum-norm system with specified edge source.
        w = cg(op, source, ~ban)
        p = curl(w,faces)
        f = adj(p,faces,n)
        close("Neumann or compact dual", f[~ban], source[~ban])
        close("Neumann or compact dual", p, c/j)
        close("Neumann or compact dual", dot(p,p)*j, 1.)
        close("free-edge stationarity", op(u)[live], 0.)
        le("unit plaquette range", 1.,j)
        le("unit plaquette range", j,6.)
        z = rng.normal(size=len(V))
        h = rng.normal(size=n)
        close("face pairing", dot(curl(h,faces),p), dot(h,f))
        close("gauge curl",curl(u+z[ends[:,1]]-z[ends[:,0]],faces),c)
        # Add a gauge gradient to annihilate the bridge joining two disjoint rings.
        if compact and kind == 3:
            bridge = el[origin,0]
            g = np.zeros(len(V))
            for i,k in product(range(2),repeat=2):
                g[ix[1,0,i,k]] = u[bridge]
            new = u-(g[ends[:,1]]-g[ends[:,0]])
            close("forest correction",new[fixed],0.)
            close("forest correction",new[bridge],0.)
            close("forest correction",new[e],1.)
            close("forest correction",curl(new,faces),c)
            assert abs(u[bridge])>1e-6
        # The observable predictor uses f exactly, including all fixed edges.
        h = rng.normal(size=n)
        gamma = np.zeros(n)
        gamma[el[corner,1]] = 1
        gamma[el[corner,2]] = -1
        gamma[el[step(corner,2),1]] = -1
        pred = dot(gamma[ban]-f[ban], h[ban])
        close("observable residual",h[e]+dot(gamma,h)-pred,dot(curl(h,faces),p))
    le("Neumann versus compact",values[0],values[1])
    counts["four-dimensional geometries"] += 1
    return values


def coordinate_gauges():
    # First coordinate t is fixed at the anchor, x runs over a half interval.
    V, ix, edges, el, ends, faces = cube(2)
    n = len(edges)
    total = 0.
    fields = rng.normal(size=(n,3))
    for i,(x,j) in enumerate(edges):
        if x[0]==0 and x[1]>=0 and j!=0:
            fields[i] = 0.
    anchors = [i for i,x in enumerate(V) if x[0]==0 and x[1]>=0]
    c = curl(fields,faces)
    for root in anchors:
        g = np.zeros((len(V),3))
        for i, y in enumerate(V):
            u = V[root]
            for j in range(4):
                while u[j]!=y[j]:
                    s = 1 if u[j]<y[j] else -1
                    v = step(u,j,s)
                    g[i] += s*fields[el[u if s==1 else v,j]]
                    u = v
        b = fields-g[ends[:,1]]+g[ends[:,0]]
        close("fixed-plane gauge",g[anchors],0.)
        close("fixed-plane gauge",curl(b,faces),c)
        le("individual strip sum",np.max(np.sum(b*b,axis=1)),12.*dot(c,c))
        total += dot(b,b)
    le("averaged strip sum",total/len(anchors),300.*dot(c,c))
    counts["anchored roots"] += len(anchors)


def norm(a):
    return a/a.sum(axis=-1,keepdims=True)


def signed_checks():
    # Full left, four underlying right symbols compressed to two reports.
    for _ in range(18):
        raw = rng.uniform(.06,1.,(3,4))
        raw /= raw.sum()
        p = raw.reshape((3,2,2)).sum(2)
        x, u, y, v = np.array(list(product(range(3),range(3),range(4),range(4)))).T
        w = raw[x,y]*raw[u,v]
        e = np.sqrt(w)
        I = np.eye(len(w))
        def proj(state):
            f = np.eye(int(state.max())+1)[state]
            return e[:,None]*f/(np.sqrt(w@f)[None,:])

        # Lift the compressed exchange from the report to the original pair.
        left = x*3+u
        right = 2*(y//2)+v//2
        a = left*4+right
        z = proj(a)
        q = np.bincount(a,weights=w)
        pa = np.arange(len(q)).reshape((-1,2,2)).transpose(0,2,1).ravel()
        h = q[pa]
        swap = np.diag(q/(q+h))-np.diag(np.sqrt(q*h)/(q+h))@np.eye(len(q))[pa]
        U = z@swap@z.T
        close("compressed signed orbit",U.T,U)
        close("compressed signed orbit",U@U,U)
        tv = .5*np.abs(q-h).sum()
        info = np.sum(p*np.log(p/np.outer(p.sum(1),p.sum(0))))
        close("signed source",dot(U@e,U@e),.5*np.sum((q-h)**2/(q+h)))
        le("signed source",dot(U@e,U@e),tv)
        le("signed source",tv,2*np.sqrt(info))
        H = ((x==0)|(u==0)).astype(float)
        close("marked contraction",U@(H*e),H*(U@e))
        mark = ((np.arange(len(q))//12==0) | ((np.arange(len(q))//4)%3==0))
        win = .5*np.maximum(q,h)[mark].sum()
        mass_mark = q[mark].sum()
        close("marked Bayes",mass_mark,w@H)
        close("marked Bayes",win,.5*mass_mark+.25*np.abs(q-h)[mark].sum())
        le("marked Bayes",win,.5*mass_mark+np.sqrt(info))
        # Four ordinary projections on the pair, each preserving constants.
        base = [left, 4*y+v, 4*x+y, 4*u+v]
        cols = [proj(j) for j in base]
        T = (U+sum(k@k.T for k in cols))/5
        vals, vecs = np.linalg.eigh(T)
        le("positive spectrum",-vals,0.)
        le("positive spectrum",vals,1.)
        mass = (vecs.T@e)**2
        for gap in (1.e-7,.01,.1):
            le("spectral window",np.sqrt(mass[vals>1-gap].sum()),
               (2*np.sqrt(info))**.5+(5*gap)**.5)
        for n in (1,7,29,289):
            le("signed clock",np.sqrt(max(0.,dot(mass,vals**n))),
               (2*np.sqrt(info))**.5+(5/(n+1))**.5)
        # Two end-point contrasts, checked by conditional projection and direct summation.
        prior = raw.sum(1)
        residual = []
        for m in (raw,p):
            pi = norm(m)
            rho = m.sum(0)[None,:]
            residual.append(np.sum((pi-rho)**2/(pi+rho),axis=1))
        full, report = residual
        le("terminal contrast",report,full)
        le("terminal contrast",prior@report,np.sqrt(2*info))
        le("terminal contrast",full,2.)
        s1 = (norm(raw)-raw.sum(0))/(norm(raw)+raw.sum(0))
        s2 = (norm(p)-p.sum(0))/(norm(p)+p.sum(0))
        close("coarsening loss",full-report,
              np.sum((norm(raw)+raw.sum(0))*(s1-s2.repeat(2,axis=1))**2,axis=1))
        counts["positive signed systems"] += 1



def quat(a,b):
    w,x,y,z = a
    v,h,i,j = b
    return np.array([w*v-x*h-y*i-z*j, w*h+x*v+y*j-z*i,
                     w*i+y*v+z*h-x*j, w*j+z*v+x*i-y*h])


def inv(q):
    return q*np.array([1.,-1.,-1.,-1.])


def exp3(v):
    t=np.linalg.norm(v)
    return np.r_[np.cos(t),v*np.sinc(t/np.pi)]


def spin():
    a=rng.normal(size=4)
    return a/np.linalg.norm(a)


def word(*factors):
    out=np.array([1.,0.,0.,0.])
    for q in factors:
        out=quat(out,q)
    return out


def nonabelian():
    # Label a square by the four positive edge orientations 01, 12, 32, 03.
    ends=[(0,1),(1,2),(3,2),(0,3)]
    face=lambda x: word(x[0],x[1],inv(x[2]),inv(x[3]))
    unit=word()
    for beta in (9.,100.,10000.):
        for _ in range(24):
            g=[unit,spin(),spin(),spin()]
            h=[exp3(rng.normal(size=3)/np.sqrt(beta)) for _ in ends]
            raw=[word(inv(g[i]),v,g[j]) for v,(i,j) in zip(h,ends)]
            close("noncommuting frame",face(raw),face(h))
            other=word(raw[3],raw[2],inv(raw[1]))
            path=[spin() for _ in range(9)]
            before=word(*path,raw[0])
            after=word(*path,other)
            close("common long factor",word(before,inv(after))[0],face(raw)[0])
            b=rng.normal(size=4)
            v=np.r_[0.,rng.normal(size=3)]
            v/=np.linalg.norm(v)
            directions=np.array([word(inv(g[i]),v,g[i])[1:] for i,j in ends])
            shift=lambda t: [quat(exp3(t*x*z/np.sqrt(beta)),a)
                             for x,z,a in zip(b,directions,raw)]
            action=lambda t: beta*.5*np.sum((face(shift(t))-unit)**2)
            # Differential at the starting field. No derivative of a moving frame is used twice.
            d=[quat(np.r_[0.,x*z/np.sqrt(beta)],a) for x,z,a in zip(b,directions,raw)]
            grad=-beta*sum(face(raw[:i]+[d[i]]+raw[i+1:])[0] for i in range(4))
            eps=1.e-4
            diff=(action(-2*eps)-8*action(-eps)+8*action(eps)-action(2*eps))/(12*eps)
            close("true left force",grad,diff,2.e-8)
            G=np.sqrt(beta)*face(h)[1:]
            predicted=(b[0]+b[1]-b[2]-b[3])*dot(v[1:],G)
            le("transport error",abs(grad-predicted),
               2*np.linalg.norm(G)*np.sum(abs(b))*sum(np.linalg.norm(k-unit) for k in h))
            # The Lie derivative of the colour transport when the path uses the moving edge.
            a,z=spin(),spin()
            c=v[1:]
            colour=lambda t: word(inv(word(a,exp3(t*c),z)),v,word(a,exp3(t*c),z))
            d0=word(inv(a),v,a)
            target=word(inv(z),quat(d0,v)-quat(v,d0),z)
            eps=2.e-5
            close("moving frame derivative",(colour(eps)-colour(-eps))/(2*eps),target)

def exact_networks():
    # A common long factor cannot be charged independently on the two paths.
    f = Fraction
    for n in (2,4,8,16,32):
        law = collections.Counter()
        for a in range(n):
            for b in range(n):
                p = f(1,n)*((1-f(1,n))*(b==0)+f(1,n*n))
                law[a,(a+b)%n] += p
        assert all(sum(law[i,j] for i in range(n))==f(1,n) for j in range(n))
        assert all(sum(law[i,j] for j in range(n))==f(1,n) for i in range(n))
        assert sum(law[i,i] for i in range(n)) == 1-f(1,n)+f(1,n*n)
        counts["shared-path controls"] += 1
    # Positive unconstrained transfer is the projection onto constants.
    for k in (2,4,8,16,32,64):
        n = k**4
        strength = (1-f(1,n*n))**(2*k)
        stay = strength+(1-strength)/n
        error = 1-stay + f(1,n)
        assert 1-stay <= f(2*k,n*n)
        assert k*k*error < f(3,k*k)
        assert n*stay>n//2
        counts["positive transfer controls"] += 1
    for j in range(1,11):
        c = f(j,3)
        ratio = c/(1+c)
        x = f(1)
        for _ in range(12):
            z = ratio*x
            assert z==c*(x-z)
            x=z
            counts["geometric shell identities"]+=1


if __name__ == "__main__":
    results = {}
    for radius in (3,4):
        geom = cube(radius)
        for kind in range(4):
            results[radius,kind] = energy_boxes(radius,kind,geom)
    for kind in range(4):
        le("nested lower",results[3,kind][0],results[4,kind][0])
        le("nested upper",results[4,kind][1],results[3,kind][1])
        print("boundary energies",kind,*[round(v,9) for r in (3,4) for v in results[r,kind]])
    coordinate_gauges()
    signed_checks()
    nonabelian()
    exact_networks()
    for name in sorted(counts):
        print(f"{name:32s} {counts[name]:6d} {errors[name]:.3g}")
    if "--lean" in sys.argv:
        lean()
