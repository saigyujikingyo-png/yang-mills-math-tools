"""Weighted commuting tuples and genuine periodic gauge-table checks."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import re
from functools import lru_cache
from itertools import permutations, product
import numpy as np


SOURCE = {
    "YM/Lattice/Scale.lean":
        "d395395835175af3aa44016340d78419345d5c92fcda42a1f6be7c8d11efd6b1",
    "YM/Wilson/Law.lean":
        "8ed074914398a6fe8202cd4bf6ed72e1d8d5263375269c67dc7da1df91bd365c",
    "YM/Gauge/MatrixGroup.lean":
        "6f711c96a30764ead7e4ceced4fd76a18c3ee307879945699b5059f3361a59d8",
}
ROOT = Path(__file__).resolve().parent


def check_text(standalone):
    numbers = []
    targets = set()
    for name in sorted(ROOT.glob("*.md")):
        text = name.read_text()
        numbers += [int(s) for s in re.findall(r"\\tag\{([0-9]+)\}", text)]
        for lhs, rhs in ((r"\(", r"\)"), (r"\[", r"\]"), ("{", "}"),
                         (r"\begin{split}", r"\end{split}")):
            assert text.count(lhs) == text.count(rhs), (name, lhs, rhs)
        for ref in re.findall(r"\[[^\]\n]+\]\(([^()\n]+)\)", text):
            if ref.startswith(("https://", "http://")):
                continue
            if standalone and ref.startswith("../"):
                continue
            target = ROOT / ref.split("#")[0]
            assert target.is_file(), (name, target)
            targets.add(target)
    assert sorted(numbers) == list(range(1432, 1474)), sorted(numbers)
    print("equations", len(numbers), "local links", len(targets))


def adj(a):
    return np.swapaxes(a.conj(), -1,-2)


def hs(a):
    return np.linalg.norm(a, axis=(-2,-1))


def exp_skew(x):
    v, u = np.linalg.eigh(-1j*x)
    return (u*np.exp(1j*v)[...,None,:])@adj(u)


def polar(x):
    u, _, v = np.linalg.svd(x)
    return u@v


def skew(rand, n, shape=()):
    z = (rand.normal(size=shape+(n,n))+1j*rand.normal(size=shape+(n,n)))/np.sqrt(4*n)
    return z-adj(z)


def subgroup_projection():
    t = .01
    u = exp_skew(1j*t*(np.ones((3,3))-np.eye(3)))
    assert np.max(abs(u.diagonal().imag/t**3 + 1./3)) < .0001
    assert hs(polar(u*np.eye(3))-np.eye(3)) > .4*t**3
    rng = np.random.default_rng(1436)
    n = 6
    mask = np.array([0,0,1,1,1,2])
    diag = (mask[:,None]==mask[None,:])
    p, q = skew(rng,n)*(~diag), skew(rng,n)*(~diag)
    p, q = p/hs(p), q/hs(q)
    a, b = exp_skew(skew(rng,n)*diag), exp_skew(skew(rng,n)*diag)
    def project(x):
        # With three blocks the polar projection of diag(x) need not
        # solve the normal exponential condition in (1434).
        h = polar(x*diag)
        for _ in range(15):
            u = x@adj(h)
            assert hs(u-np.eye(n)) < .6
            s, v = np.linalg.eigh((u-adj(u))/(2j))
            log = (v*(1j*np.arcsin(s)))@adj(v)
            delta = log*diag
            if hs(delta) < 1.e-14:
                return h
            h = exp_skew(delta)@h
        raise AssertionError("subgroup logarithm did not converge")
    ratios = []
    for r, s in [(.12,.09),(.15,1.e-4), (1.e-4,.07),(.003,.002)]:
        x, y = exp_skew(r*p)@a, exp_skew(s*q)@b
        assert hs(project(x)-a) < 2.e-13
        assert hs(project(y)-b) < 2.e-13
        err = hs(project(x@y)-a@b)
        ratios.append(err/(r*s))
    assert .001 < min(ratios) < max(ratios) < 1.
    assert abs(max(ratios)/min(ratios)-1) < .1
    # Verify the edge used in (1435) is the unrounded element.
    eps = .005
    d = np.diag(np.exp(1j*np.array([0.,eps,.07,.071,.073,1.])))
    z = exp_skew(skew(rng,n))
    assert eps*hs(z*(~diag)) < hs(d@z-z@d)
    print("mixed subgroup errors",np.round(ratios,6))


def koszul():
    rng = np.random.default_rng(1443)
    # Exact non-toral SO(3) triple of half-turns, Ad is its defining action.
    directions = np.array([np.diag([1.,-1.,-1.]), np.diag([-1.,1.,-1.]),np.eye(3)])
    assert np.allclose(directions[0]@directions[1],directions[1]@directions[0])
    d = np.eye(3)-directions
    assert np.linalg.matrix_rank(d.reshape(-1,3)) == 3
    for trial in range(40):
        a = 10.**rng.uniform(-2,2,3)
        y = rng.normal(size=(3,3))
        if trial%2:
            phi = rng.normal(size=(3,5))
            u = np.exp(1j*(phi[:,:,None]-phi[:,None,:]))
            y = skew(rng,5,(3,))
            dy = lambda i,j: (1-u[j])*y[i]
            div = sum(a[i]**2*(1-u[i].conj())*y[i] for i in range(3))
        else:
            dy = lambda i,j: d[j]@y[i]
            div = sum(a[i]**2*d[i].T@y[i] for i in range(3))
        left = sum((a[i]*a[j]*np.linalg.norm(dy(i,j)-dy(j,i)))**2
                     for i in range(3) for j in range(i+1,3))+np.linalg.norm(div)**2
        right = sum((a[i]*a[j]*np.linalg.norm(dy(i,j)))**2
                     for i in range(3) for j in range(3))
        assert abs(left-right) < 2.e-13*(left+right)
    print("weighted Koszul checks and non-toral SO(3) rank passed")


def torus_orbit():
    rng = np.random.default_rng(1455)
    n=4
    for _ in range(30):
        a = 10.**rng.uniform(-2,2,3)
        point = rng.normal(size=(3,n))
        point[:,1] = point[:,0]  # common matrix multiplicity
        z = np.exp(1j*point)
        t = np.array(list(map(np.diag,z)))
        k = exp_skew(skew(rng,n))
        lengths = sum(a[i]**2*abs(z[i,:,None]-z[i,None,:])**2 for i in range(3))
        lhs = sum((a[i]*hs(t[i]@k-k@t[i]))**2 for i in range(3))
        assert np.isclose(lhs,np.sum(abs(k)**2*lengths))
        gap = np.sqrt(lengths[lengths>0].min())
        scale = min(a.min(),gap)*1.e-3
        dp = rng.normal(size=(3,n))/a[:,None]
        dp *= scale/np.linalg.norm(dp*a[:,None])
        zz = np.exp(1j*(point+dp))
        # U(n) chord version can independently be checked by assignment.
        costs = [np.linalg.norm((z-zz[:,perm])*a[:,None])
                 for perm in permutations(range(n))]
        assert abs(min(costs)/scale-1) < 1.e-6
        assert np.linalg.norm(a[:,None]*(zz-z)) <= min(costs)+1.e-11
        v = skew(rng,n)*.025
        moving = exp_skew(v)
        speed = np.linalg.norm(hs(v@t-t@v)*a)
        chord = np.linalg.norm(hs(moving@t-t@moving)*a)
        assert .99*speed <= chord <= speed+1.e-10
    print("joint multiplicity and weighted orbit tests passed")


def changed(s,i,delta):
    out=list(s)
    out[i]+=delta
    return tuple(out)


def translated(field,s):
    return np.roll(field,tuple(-v for v in s),axis=(0,1,2))


def cell_errors(x):
    ans=[]
    for i in range(3):
        for j in range(i+1,3):
            q = x[i]@translated(x[j],changed((0,0,0),i,1))
            p = x[j]@translated(x[i],changed((0,0,0),j,1))
            ans.append(hs(q-p))
    return np.array(ans)


def tent_trial(scale, mode, shape=(4,5,6)):
    # Every product below has a leading three-dimensional index for the
    # root. All roots, including seam crossings, are tested simultaneously.
    rng=np.random.default_rng(1462)
    L=max(shape)
    eye=np.eye(2, dtype=complex)
    gauge=exp_skew(skew(rng,2,shape))
    t=np.array([[.15,-1.],[-.8,.2],[-1.1,.5]])
    data=[]
    flat=[]
    for i in range(3):
        if mode=="rough":
            c=np.diag(np.exp(1j*t[i]/shape[i]))
            z=c@exp_skew(scale*skew(rng,2,shape))
            hol=np.diag(np.exp(1j*t[i]))
        else:
            gen=[1j*np.array([[0,1],[1,0]]),np.array([[0,1],[-1,0]]),
                 np.zeros((2,2))][i]
            z=exp_skew(scale*gen)
            hol=eye
        data.append(adj(gauge)@z@translated(gauge,changed((0,0,0),i,1)))
        flat.append(adj(gauge)@hol@gauge)
    defects=cell_errors(data)
    q=defects.max()
    b2=(defects**2).sum(axis=0).mean()
    b=np.sqrt(b2)

    @lru_cache(None)
    def walk(s):
        if s==(0,0,0):
            return np.broadcast_to(eye,shape+(2,2))
        i=max(j for j in range(3) if s[j])
        old=changed(s,i,-1 if s[i]>0 else 1)
        link=translated(data[i],old if s[i]>0 else s)
        return walk(old)@(link if s[i]>0 else adj(link))

    @lru_cache(None)
    def section(s):
        py=eye
        for i in range(3):
            assert -shape[i]<=s[i]<=shape[i]
            if s[i]<0:
                py=py@adj(flat[i])
            if s[i]==shape[i]:
                py=py@flat[i]
        return adj(py)@walk(s)

    hol=[walk(changed((0,0,0),i,shape[i])) for i in range(3)]
    r=np.max([hs(hol[i]@hol[j]-hol[j]@hol[i])/(shape[i]*shape[j])
              for i in range(3) for j in range(i+1,3)],axis=0)
    assert r.max() <= q+2.e-12 and (r*r).mean() <= b2+1.e-20
    lifts=list(product([0,1],repeat=3))

    def lifted(x,nu):
        return tuple(p-t*m for p,t,m in zip(x,nu,shape))

    def weight(x,nu):
        return np.prod([s/m if t else 1-s/m for s,t,m in zip(x,nu,shape)])

    @lru_cache(None)
    def averaged(x):
        return sum(weight(x,nu)*section(lifted(x,nu)) for nu in lifts)

    @lru_cache(None)
    def projected(x):
        return polar(averaged(x))

    maximum=0.
    total=np.zeros(shape)
    for x in np.ndindex(shape):
        for i in range(3):
            end=changed(x,i,1)
            y=tuple(s%m for s,m in zip(end,shape))
            ye=flat[i] if end[i]==shape[i] else eye
            xe=translated(data[i],x)
            assert np.max(hs(averaged(y)-averaged(end))) < 1.e-13
            first=0.
            second=0.
            for nu in lifts:
                s=lifted(x,nu)
                a=section(s)@xe-ye@section(changed(s,i,1))
                assert np.max(hs(a)) <= 2*L*q+2.e-12
                assert np.mean(hs(a)**2) <= 4*L*L*b2+1.e-20
                first=first+weight(x,nu)*a
                if nu[i]:
                    continue
                high=lifted(end,nu)
                low=changed(high,i,-shape[i])
                diff=section(high)-section(low)
                error=np.maximum(0,hs(diff)-hs(hol[i]-flat[i]))
                assert error.max() <= 2*shape[i]*L*q+2.e-12
                assert (error**2).mean() <= 4*shape[i]**2*L**2*b2+1.e-20
                factor=weight(changed(x,i,-x[i]),nu)
                second=second+factor*(ye@diff)/shape[i]
            assert np.max(hs(first+second-averaged(x)@xe+ye@averaged(y))) < 2.e-12
            step=hs(projected(x)@xe-ye@projected(y))
            maximum=max(maximum,float(step.max()))
            total+=step**2
    rms=float(np.sqrt(total.mean()/np.prod(shape)))
    assert maximum <= 10*np.sqrt(q)+1.e-11 and rms <= 10*np.sqrt(b)+1.e-11
    if mode=="constant":
        assert .5 < rms/np.sqrt(b) < 3.
    print("periodic gauges",mode,scale,"q",float(q),"max",maximum,"rms",rms)
    walk.cache_clear()
    section.cache_clear()
    averaged.cache_clear()
    projected.cache_clear()


def flux_obstruction():
    for m in [4,7,16]:
        shape=(m,m,m)
        x,y,_=np.indices(shape)
        u=2*np.pi/m**2
        a=np.exp(-1j*(x==m-1)*u*m*y)
        b=np.exp(1j*u*x)
        f=a*np.roll(b,-1,axis=0)*np.conj(np.roll(a,-1,axis=1)*b)
        assert np.max(abs(f-np.exp(1j*u))) < 2.e-14
        assert np.max(abs(np.angle(f).sum(axis=(0,1))-2*np.pi)) < 2.e-13
    print("integer U(1) flux obstruction passed")
def main():
    if not __debug__:
        raise SystemExit("run with assertions enabled")
    parser = ArgumentParser()
    parser.add_argument("--source-root", type=Path)
    parser.add_argument("--standalone", action="store_true")
    args = parser.parse_args()
    check_text(args.standalone)
    if args.source_root:
        for name,expected in SOURCE.items():
            actual = sha256((args.source_root/name).read_bytes()).hexdigest()
            assert actual==expected, (name,actual)
        print("checked OpenAI-YM source files",len(SOURCE))
    subgroup_projection()
    koszul()
    torus_orbit()
    tent_trial(0., "rough")
    tent_trial(1.e-4, "rough")
    tent_trial(1.e-3, "constant")
    flux_obstruction()
    print("small-shape80 checks passed")


if __name__ == "__main__":
    main()
