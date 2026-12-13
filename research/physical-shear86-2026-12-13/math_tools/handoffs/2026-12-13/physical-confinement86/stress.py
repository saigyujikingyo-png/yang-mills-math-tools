"""Finite, noncommutative and combinatorial checks for the confinement notes.

Requires Python 3 and NumPy. No network, data downloads, or output files.
The random examples are exact algebra checks up to floating point rounding,
not simulations of any continuum observable or unbiased Wilson samples.
"""
from functools import lru_cache
from itertools import product, combinations
from math import pi, prod
import random

import numpy as np

rng = np.random.default_rng(20261213)
draw = random.Random(20261213)


def equal(x, y, tol=1e-10):
    err = np.max(np.abs(x-y))
    if not err < tol:
        raise ArithmeticError((err, np.shape(x), np.shape(y)))


def length(x):
    return np.linalg.norm(x, axis=-1, keepdims=True)


def unit(x):
    return x / length(x)


def mul(a, b):
    # SU(2) represented by Hamilton unit quaternions.
    r, x = a[..., :1], a[..., 1:]
    s, y = b[..., :1], b[..., 1:]
    return np.concatenate((r*s-(x*y).sum(axis=-1, keepdims=True),
                           s*x+r*y+np.cross(x, y)), axis=-1)


def invert(a):
    return a*np.array([1., -1., -1., -1.])


def exponential(x):
    r = length(x)
    return np.concatenate((np.cos(r), np.sinc(r/pi)*x), axis=-1)


def transport(q, x):
    s, a = q[..., :1], q[..., 1:]
    return x+2*np.cross(a, np.cross(a, x)+s*x)


def shift(x, axis):
    return np.roll(x, -1, axis=axis)


def face(u, a, b):
    return mul(mul(u[a], shift(u[b], a)),
               invert(mul(u[b], shift(u[a], b))))


def measure(u):
    return sum((1-face(u, a, b)[..., 0]).sum()
               for a, b in combinations(range(4), 2))


def cochains(w):
    # Face axes 0,1. Interior edge flux moves positive mass from one
    # plaquette to the next, indexed by the receiving face tail.
    f = np.zeros((2, w+1, w+1))
    size = 1
    while size < w:
        r = size
        for j in range(r):
            f[0, :r, j+1:j+r+1] += 1/(2*r*r)
        for i in range(r):
            f[1, i+1:i+r+1, :2*r] -= 1/(4*r*r)
        size *= 2
    d = f[0, :-1, :-1]+f[1, 1:, :-1]-f[0, :-1, 1:]-f[1, :-1, :-1]
    d[0, 0] += 1
    equal(d, 1./(w*w))
    assert np.max(abs(f)) < 1.1
    assert (f*f).sum() < 2*np.log2(w)
    assert np.count_nonzero(f[:, -1, :])+np.count_nonzero(f[:, :, -1]) == 0
    return f


def check_past():
    # In flat coordinates the shifted interpolation must reproduce exactly a
    # single translated multilinear interpolant, including old coarse nodes.
    @lru_cache(None)
    def weights(x, r, L):
        if r == L:
            return {x: 1.}
        y = (x[0]-2*r, *x[1:])
        ax = []
        for a in y:
            b = a//(2*r)*(2*r)
            ax.append([(b, 1.)] if a == b else [(b, .5), (b+2*r, .5)])
        ans = {}
        for term in product(*ax):
            a = tuple(j[0] for j in term)
            assert x[0]-3*r <= a[0] <= x[0]-r
            coeff = prod(j[1] for j in term)
            for p, z in weights(a, 2*r, L).items():
                ans[p] = ans.get(p, 0.) + coeff*z
        return ans

    cnt = 0
    for L in (1, 2, 4, 8, 16, 32, 64):
        for _ in range(40):
            x = tuple(draw.randrange(-2*L, 3*L) for _ in range(4))
            y = (x[0]-2*(L-1), *x[1:])
            pts = weights(x, 1, L)
            assert len(pts) <= 16
            assert sum(pts.values()) == 1
            assert sum(z*z for z in pts.values()) >= 1/16
            for p, z in pts.items():
                assert all(abs(a-b)<L and b%L==0 for a,b in zip(y,p))
                assert z == prod(1-abs(a-b)/L for a,b in zip(y,p))
            cnt += 1
    print("PAST", cnt, "flat 4D interpolants, strict time order, row variance")


def pasted(u, coeff, seed):
    # Deliberately use noncommuting, rapidly changing frames. Only the temporal
    # read order is needed to check the triangular Haar inverse, not the
    # additional smoothing hypothesis needed in the energy estimate.
    x = np.empty(u.shape[1:-1]+(3,))
    x[0] = pi*unit(seed[0])
    for t in range(1, x.shape[0]):
        prev = seed[t]+.5*u[1,t-1,...,1:]
        x[t] = pi*unit(transport(invert(u[0,t-1]), prev))
    out = u.copy()
    for a in (0, 1):
        out[a] = mul(exponential(coeff[a,...,None]*x), u[a])
    back = out.copy()
    for t in range(1, x.shape[0]):
        prev = seed[t]+.5*back[1,t-1,...,1:]
        xback = pi*unit(transport(invert(back[0,t-1]), prev))
        for a in (0, 1):
            back[a,t] = mul(exponential(-coeff[a,t,...,None]*xback), out[a,t])
    equal(back, u)
    return out, x


def check_spread():
    energies = []
    for w in (2, 4, 8, 16, 32, 64, 128):
        f = cochains(w)
        energies.append((w, round(np.sum(f*f), 5)))
    count = 0
    for w in (2, 4, 8):
        shape = w+3, w+3, 3, 4
        u = unit(rng.normal(size=(4, *shape, 4)))
        seed = rng.normal(size=(*shape, 3))
        coeff = np.zeros((4,*shape))
        coeff[:2, 1:w+2,:w+1] = cochains(w)[:,:,:,None,None]
        plus, x = pasted(u, coeff, seed)
        minus, y = pasted(u, -coeff, seed)
        equal(x,y)
        r = np.zeros((4,4,*shape), dtype=bool)
        r[0,1,1,0] = True
        for a,b in combinations(range(4),2):
            p = face(u,a,b)
            hp = mul(face(plus,a,b),invert(p))
            hm = mul(face(minus,a,b),invert(p))
            hp[r[a,b]] *= -1
            hm[r[a,b]] *= -1
            z = [x, transport(u[a],shift(x,a)),
                 transport(mul(p,u[b]),shift(x,b)), transport(p,x)]
            a4 = (coeff[a],shift(coeff[b],a),-shift(coeff[a],b),-coeff[b])
            ideal = np.zeros_like(hp)
            ideal[...,0]=1.
            for angle,vec in zip(a4,z):
                ideal=mul(ideal,exponential(angle[...,None]*vec))
            ideal[r[a,b]] *= -1
            equal(ideal,hp)
            drift = sum(a4)+r[a,b]
            base = exponential(drift[...,None]*x)
            bsum = sum(abs(t) for t in a4)
            D = sum(length(t-x)[...,0] for t in z)
            assert np.all(length(hp-base)[...,0] <= bsum*D+1e-10)
            second = length(hp+hm-base-invert(base))[...,0]
            assert np.all(second <= 100*bsum**2*D+1e-9)
            count += int(np.prod(shape))
        # Replacing the explicit twist by the flat center translation on all
        # endpoint layers moves the action insertion to the final seam.
        moved = plus.copy()
        moved[1,2:,0] *= -1
        other = measure(plus)+2*face(plus,0,1)[1,0,...,0].sum()
        other += 2*face(plus,0,1)[-1,0,...,0].sum()
        equal(measure(moved), other, 1e-8)
    print("SPREAD", energies, "energy by width")
    print("SPREAD", count, "SU2 plaquettes, both signs, inverse and center seam")


def check_sweep():
    count = 0
    for ell in (2,3,5,7):
        shape = ell+1, 6, 3, 4
        u = unit(rng.normal(size=(4,*shape,4)))
        target = pi*unit(rng.normal(size=(ell+1,3,4,3)))
        # A simple interior extension depends on already processed spatial
        # edges, hence it tests the same causal dependencies as (86).
        def extension(w, t):
            yy = np.zeros((6,3,4,3))
            yy[-1] = transport(w[1,t,-1], target[t])
            for j in (4,3):
                yy[j] = (j-2)/(j-1)*transport(w[1,t,j], yy[j+1])
            return yy
        for sgn in (1.,-1.):
            v = u.copy()
            g = np.zeros((ell,6,3,4,4))
            g[...,0] = 1
            for t in range(ell):
                p = u[0,t]
                y = extension(u,t)
                for a in (1,2,3):
                    j = u[a,t].copy()
                    if a==1:
                        j[-1]=mul(j[-1],exponential(sgn*t/ell*target[t]))
                    v[a,t]=mul(mul(g[t],j), invert(shift(g[t], a-1)))
                val=mul(mul(g[t],exponential(-sgn/ell*y)),p)
                if t+1<ell:
                    g[t+1]=mul(invert(p),val)
                else:
                    v[0,t]=val
            v[1,ell,-1]*=-1
            equal(v[:,0],u[:,0])
            equal(v[[0,2,3],:,0],u[[0,2,3],:,0])
            # Compare (89) to the action of the transformed plaquette
            # computed directly from all four original edge locations.
            for a in (1,2,3):
                actual = face(v,0,a)
                for t in range(ell):
                    p = u[0,t]
                    y = extension(u,t)
                    aa = u[a,t].copy()
                    bb = mul(mul(p,u[a,t+1]),invert(shift(p,a-1)))
                    if a==1:
                        aa[-1]=mul(exponential(sgn*t/ell*y[-1]),aa[-1])
                        nxt=transport(p[-1],extension(u,t+1)[-1])
                        bb[-1]=mul(exponential(sgn*(t+1)/ell*nxt), bb[-1])
                    bb=mul(mul(exponential(-sgn/ell*y), bb),
                           exponential(sgn/ell*shift(y,a-1)))
                    old=mul(bb,invert(aa))
                    equal(actual[t],mul(mul(g[t],old),invert(g[t])))
                    count+=int(np.prod(old.shape[:-1]))
            # Recover the entire preimage, without reading public g or y.
            back=v.copy()
            back[1,ell,-1]*=-1
            gg=np.zeros_like(g[0])
            gg[...,0]=1
            for t in range(ell):
                for a in (1,2,3):
                    bb=mul(mul(invert(gg),v[a,t]),shift(gg,a-1))
                    if a==1:
                        bb[-1]=mul(bb[-1],exponential(-sgn*t/ell*target[t]))
                    back[a,t]=bb
                step=mul(gg,exponential(-sgn/ell*extension(back,t)))
                if t<ell-1:
                    gg=mul(mul(invert(back[0,t]),step),back[0,t])
                else:
                    back[0,t]=mul(invert(step),v[0,t])
            equal(back,u)
    print("SWEEP", count, "noncommuting electric plaquettes, (89), both Haar inverses")


def cyclebits(u):
    # SO(3) field represented by lifted edges in SU(2). Local correcting sign
    # is min-distance lift on the corresponding face.
    bits, q_min = [], 1.
    for a,b in combinations(range(4),2):
        p = face(u,a,b)[...,0]
        q_min = min(q_min,np.min(abs(p)))
        cut = (p<0).sum(axis=(a,b))%2
        assert np.max(cut)==np.min(cut)
        bits.append(int(cut.flat[0]))
    return tuple(bits), q_min


def check_insert():
    # A full end-to-end Z2 period test. The projection of -1 to SO(3)
    # is the identity. No physical twist is inserted in any plaquette.
    n, w = 16, 2
    shape=(n,)*4
    u=exponential(.002*rng.normal(size=(4,*shape,3)))
    coord=np.indices(shape, dtype=float)
    u0=measure(u)
    expected=[0]*6
    mags=[cyclebits(u)[1]]
    for idx,(a,b) in enumerate(combinations(range(4),2)):
        # Shift centers of nonparallel insertions.
        zero = (2+3*idx)%n+.5
        one = (5+2*idx)%n+.5
        rx=(coord[a]-zero+n/2)%n-n/2
        ry=(coord[b]-one+n/2)%n-n/2
        theta=np.arctan2(ry,rx)/2
        # SU(2) signs differ between the two sides of the branch.
        # Keep the six rotations close to a common Cartan. At this small
        # width a second unconstrained orthogonal axis can create monopoles.
        vec=np.array([[1.,.03,.03],[1.,-.02,.02],[1.,.02,-.03]])[idx%3]
        gx=exponential(theta[...,None]*unit(vec))
        for j in range(4):
            r=np.hypot(rx+.5*(a==j),ry+.5*(b==j))
            phi = np.clip((3*w-r)/(2*w),0,1)
            rot=mul(mul(gx,u[j]),invert(shift(gx,j)))
            du=mul(rot,invert(u[j]))
            du=np.where(du[...,:1]<0,-du,du)
            im=du[...,1:]
            ang=np.arctan2(length(im),du[...,:1])
            part=exponential(phi[...,None]*ang*im/np.maximum(length(im),1e-15))
            u[j]=np.where(phi[...,None]==1,rot,mul(part,u[j]))
        expected[idx] ^= 1
        result, q_min = cyclebits(u)
        assert result==tuple(expected), (idx,result,expected,q_min)
        mags.append(q_min)
    gauge=unit(rng.normal(size=(*shape,4)))
    signs=rng.choice([-1.,1.],size=(4,*shape,1))
    gauged=np.stack([mul(mul(gauge,u[i]),invert(shift(gauge,i)))*signs[i]
                      for i in range(4)])
    result,q_min=cyclebits(gauged)
    assert result==tuple(expected)
    equal(q_min,mags[-1])
    print("INSERT SO3", result,"worst lift scalar",round(float(min(mags)),5),
          "initial lift action",round(float(u0),4))


def winding_path(n,L):
    # Make an integer closed path with nonzero winding, with detours and
    # backtracking excursions through arbitrary non-inherited edges.
    start = [0,0,0]
    steps=[]
    for _ in range(n//L):
        pos=draw.randrange(L)
        for k in range(L):
            if k==pos and draw.random() < .9:
                j=draw.choice([1,2])
                d=draw.randint(1,4)
                steps.extend([(j,1)]*d+[(0,1)]+[(j,-1)]*d)
            else:
                steps.append((0,1))
    for _ in range(draw.randrange(4)):
        i=draw.randrange(len(steps))
        j=draw.randrange(3)
        steps[i:i]=[(j,-1),(j,1)]
    x=start[:]
    ans=[]
    for j,k in steps:
        if k<0:
            x[j]=(x[j]+k)%n
        ans.append((tuple(x),j,k))
        if k>0:
            x[j]=(x[j]+k)%n
    assert x==start
    return ans


def check_thread():
    # Do not delete repeats. Checking every cut also exercises one-sided
    # phase offsets and incomplete inherited segments.
    cases=0
    for L in (2,3,4,5):
        n=L*7
        for _ in range(35):
            w=winding_path(n,L)
            good={(x,j) for x,j,k in w if
                  all(x[i]%L==0 for i in range(3) if i!=j) and draw.random()<.9}
            parents={(tuple(z//L for z in x),j) for x,j in good}
            # Recompute 'good' from inherited parents at full L resolution.
            good={(x,j) for x,j,k in w if
                  all(x[i]%L==0 for i in range(3) if i!=j)
                  and (tuple(z//L for z in x),j) in parents}
            d=len(w)-len(good)
            seen=set()
            normal=[]
            for x,j,k in w:
                normal.append((x,j) in good and (x,j) not in seen)
                seen.add((x,j))
            loss=0
            for cut in product(range(L), repeat=3):
                projected=[]
                skipped=0
                for a,(x,j,k) in enumerate(w):
                    if x[j]%L!=cut[j]:
                        continue
                    z=tuple((p//L+(p%L>cut[i]))%7 for i,p in enumerate(x))
                    projected.append((z,j,k))
                    skipped+=int(not normal[a])
                assert sum(k for z,j,k in projected if j==0)==7
                assert L*len(projected)>=len(w)-d-2*L*d
                nd=len(projected)-len({(z,j) for z,j,k in projected}&parents)
                assert nd<=skipped
                loss+=skipped
                cases+=1
            assert loss==d*L**2
    print("THREAD", cases, "cut choices with repeated steps and incomplete parents")


def check_boxes():
    # Hierarchical weights for an arbitrary path with all possible changes
    # in the active layer. Check the projected coarse gap cost.
    trials=0
    for _ in range(5000):
        a=draw.choice((3,5,7,9))
        start=tuple(draw.randrange(-100,100) for _ in range(3))
        length0=draw.randrange(1,40)
        end=tuple(x+draw.randrange(-length0,length0+1) for x in start)
        d=max(abs(x//a-y//a) for x,y in zip(start,end))
        assert max(0,d-1)*a<=length0
        trials+=1
    # Projection of one coarse dual face into two adjacent levels preserves
    # a nontrivial two-period. Arbitrary exact coboundaries may be inserted.
    for n,L in ((3,3),(4,3),(3,5)):
        shape=(n,)*4
        old=rng.integers(0,5,size=(4,*shape),dtype=int)
        for a,b in combinations(range(4),2):
            c=(old[a]+shift(old[b],a)-shift(old[a],b)-old[b])%5
            key=[slice(None)]*4
            key[a],key[b]=1,1
            c[tuple(key)]+=2
            z=np.repeat(np.repeat(np.repeat(np.repeat(c,L,0),L,1),L,2),L,3)
            grid=np.ogrid[tuple(slice(0,n*L) for _ in range(4))]
            fine=z*((grid[a]%L==L-1)&(grid[b]%L==L-1))
            assert np.all(fine.sum(axis=(a,b))%5==2)
    print("BOXES", trials, "gap projections, Z5 periods in 18 subdivisions")


if __name__=="__main__":
    check_past()
    check_spread()
    check_sweep()
    check_thread()
    check_boxes()
    check_insert()
