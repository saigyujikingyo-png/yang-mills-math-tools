#!/usr/bin/env python3
"""ETD30 root controls. No interacting Wilson Gibbs samples are generated.

Combinatorial incidence and exact Gaussian pairing checks are separate from
continuous quaternion controls and high-precision one-dimensional quadrature.
Run from any working directory; outputs go beside this file.
"""
from __future__ import annotations
from collections import Counter, defaultdict, deque
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path
import json
import math
import platform
import sys
import time
import mpmath as mp
import numpy as np

HERE = Path(__file__).resolve().parent
RNG = np.random.default_rng(2026120830)
REPORT = {"scope": "finite geometry, exact pairing, continuous local controls; no Wilson Gibbs sampling"}


def vertices(shape):
    return list(product(*(range(n) for n in shape)))


def shift(x, j, shape, a=1):
    z = list(x)
    z[j] = (z[j] + a) % shape[j]
    return tuple(z)


def face_edges(p, shape):
    x, j, k = p
    return [((x, j), 1), ((shift(x, j, shape), k), 1),
            ((shift(x, k, shape), j), -1), ((x, k), -1)]


def construct(shape):
    """Return one gauge tree, selected faces, and exact integration pairs."""
    d = len(shape)
    vv = vertices(shape)
    tree = {((x[0],) + x[1:], 0) for x in vv if x[0] < shape[0]-1}
    if d == 1:
        return tree, set(), []
    st, sf, se = construct(shape[1:])
    tree |= {((0,) + x, j+1) for x, j in st}
    faces = {(x, 0, j) for x in vv if x[0] < shape[0]-1 for j in range(1, d)}
    faces |= {((shape[0]-1,) + x, 0, j+1) for x, j in st}
    faces |= {((0,) + x, j+1, k+1) for x, j, k in sf}
    adj = defaultdict(list)
    for e in st:
        x, j = e
        y = shift(x, j, shape[1:])
        adj[x].append((y, e))
        adj[y].append((x, e))
    root = (0,) * (d-1)
    order, parent, seen = [root], {}, {root}
    for x in order:
        for y, e in adj[x]:
            if y not in seen:
                seen.add(y)
                parent[y] = (x, e)
                order.append(y)
    assert len(order) == math.prod(shape[1:])
    elim = []
    for x in reversed(order[1:]):
        _, (y, j) = parent[x]
        elim.append((((shape[0]-1,) + x, 0), ((shape[0]-1,) + y, 0, j+1)))
    for t in range(shape[0]-1, 0, -1):
        for x in vertices(shape[1:]):
            for j in range(1, d):
                elim.append((((t,) + x, j), ((t-1,) + x, 0, j)))
    elim += [(((0,) + x, j+1), ((0,) + y, k+1, l+1))
             for ((x, j), (y, k, l)) in se]
    return tree, faces, elim


def qm(a, b):
    return np.r_[a[0]*b[0]-np.dot(a[1:], b[1:]),
                 a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:], b[1:])]


def qi(a):
    return a * np.array([1., -1., -1., -1.])


def qunit():
    v = RNG.normal(size=4)
    return v / np.linalg.norm(v)


ONE = np.array([1., 0., 0., 0.])


def qprod(vals):
    out = ONE.copy()
    for v in vals:
        out = qm(out, v)
    return out


def eta(p, shape, bits):
    x, j, k = p
    return -1 if bits[(j,k)] and x[j] == shape[j]-1 and x[k] == shape[k]-1 else 1


def geometry():
    rows, total_pairs, worst = [], 0, 0.
    shapes = [(4,), (8,), (4,4), (4,6), (8,4), (4,4,4),
              (4,6,4), (4,4,4,4), (4,4,4,8), (4,6,4,4)]
    for shape in shapes:
        d, V = len(shape), math.prod(shape)
        tree, faces, elim = construct(shape)
        links = {(x,j) for x in vertices(shape) for j in range(d)}
        n, m = (d-1)*V+1, (d-1)*(V-1)
        assert len(tree) == V-1 and len(links-tree) == n
        assert len(faces) == len(elim) == m
        inc = defaultdict(set)
        for p in faces:
            for e, _ in face_edges(p, shape):
                if e not in tree:
                    inc[e].add(p)
        remain = set(faces)
        for e, p in elim:
            assert e not in tree and p in remain and inc[e] == {p}
            es = face_edges(p, shape)
            assert sum(ee == e for ee, _ in es) == 1
            for ee, _ in es:
                inc[ee].discard(p)
            remain.remove(p)
        assert not remain
        free = links-tree-{e for e, _ in elim}
        assert len(free) == d
        # Reverse the actual triangular map, testing all selected face values.
        U = {e: ONE.copy() for e in tree}
        U.update({e: qunit() for e in sorted(free)})
        target = {p: qunit() for p in sorted(faces)}
        bits = {jk: int(RNG.integers(2)) for jk in combinations(range(d),2)}
        for e, p in reversed(elim):
            es = face_edges(p, shape)
            k = next(k for k,(ee,_) in enumerate(es) if ee == e)
            prefix = qprod(U[ee] if sg > 0 else qi(U[ee]) for ee,sg in es[:k])
            suffix = qprod(U[ee] if sg > 0 else qi(U[ee]) for ee,sg in es[k+1:])
            middle = qm(qm(qi(prefix), eta(p,shape,bits)*target[p]), qi(suffix))
            U[e] = middle if es[k][1] > 0 else qi(middle)
        err = 0.
        for p in faces:
            val = qprod(U[e] if sg > 0 else qi(U[e]) for e,sg in face_edges(p,shape))
            err = max(err, float(np.max(np.abs(eta(p,shape,bits)*val-target[p]))))
        assert err < 2e-10
        total_pairs += m
        worst = max(worst, err)
        rows.append({"shape":shape,"tree_links":V-1,"selected_faces":m,
                     "free_holonomies":d,"quaternion_reconstruction_error":err})
    return {"geometries":rows,"triangular_incidence_pairs":total_pairs,
            "max_continuous_reconstruction_error":worst}


def cube_faces(x, axes, shape):
    out = []
    for omitted in axes:
        j,k = [a for a in axes if a != omitted]
        out.extend([(x,j,k),(shift(x,omitted,shape),j,k)])
    return out


def cochains():
    shape, d = (4,4,4,4), 4
    vv, jk = vertices(shape), list(combinations(range(d),2))
    cubes, fluxes, splits, cell_support = 0, 0, 0, 0
    for mask in range(64):
        bits = {pair:(mask>>i)&1 for i,pair in enumerate(jk)}
        signs = {(x,j):int(RNG.choice([-1,1])) for x in vv for j in range(d)}
        sig = {}
        for x in vv:
            for j,k in jk:
                p = (x,j,k)
                sig[p] = eta(p,shape,bits) * math.prod(signs[e] for e,_ in face_edges(p,shape))
        for x in vv:
            for axes in combinations(range(d),3):
                assert math.prod(sig[p] for p in cube_faces(x,axes,shape)) == 1
                cubes += 1
        for j,k in jk:
            trans = [a for a in range(d) if a not in (j,k)]
            for base in product(*(range(shape[a]) for a in trans)):
                pp=[]
                for a,b in product(range(shape[j]),range(shape[k])):
                    x=[0]*d
                    x[j],x[k]=a,b
                    for z,val in zip(trans,base): x[z]=val
                    pp.append((tuple(x),j,k))
                val=math.prod(sig[p] for p in pp)
                assert val == (-1 if bits[(j,k)] else 1)
                fluxes += 1
                for normal in (j,k):
                    halfplus=math.prod(sig[p] for p in pp if p[0][normal] < shape[normal]//2)
                    halfminus=math.prod(sig[p] for p in pp if p[0][normal] >= shape[normal]//2)
                    assert halfplus*halfminus == val
                    if not bits[(j,k)]:
                        assert (1+halfplus*halfminus)//2 == 1
                    splits += 1
    for normal in range(d):
        for degree in (1,2,3):
            for axes in combinations(range(d),degree):
                for x in vv:
                    vals=[]
                    for delta in product((0,1),repeat=degree):
                        y=list(x)
                        for axis,shiftval in zip(axes,delta):
                            y[axis]=(y[axis]+shiftval)%shape[axis]
                        vals.append(y[normal])
                    # No cell occupies both open reflected halves.
                    assert not (1 in vals and 3 in vals)
                    cell_support += 1
    disseminations=[]
    for shape in [(4,4),(8,4),(8,8,4),(4,4,4,4),(8,8,4,4),(8,8,8,4)]:
        d=len(shape)
        for j,k in combinations(range(d),2):
            for base in product((0,1),repeat=d):
                images=Counter({(base,j,k):1})
                for normal,N in enumerate(shape):
                    length=2
                    while length<N:
                        mirror=Counter()
                        for (x,a,b),mul in images.items():
                            y=list(x)
                            y[normal]=(2*length-y[normal]-(normal in (a,b)))%N
                            mirror[(tuple(y),a,b)]+=mul
                        images+=mirror
                        length*=2
                assert sum(images.values()) == math.prod(shape)//2**d
                assert max(images.values()) <= 2**(d-2)
                disseminations.append(max(images.values()))
    return {"all_twist_assignments":64,"cube_closure_cases":cubes,
            "translated_flux_cases":fluxes,"half_flux_cases":splits,
            "cell_half_support_cases":cell_support,
            "dyadic_dissemination_cases":len(disseminations),
            "maximum_face_multiplicity":max(disseminations)}


def scalar_partition():
    mp.mp.dps=60
    c=8/(3*mp.pi**3)
    C=mp.sqrt(2/mp.pi)
    for beta in [mp.mpf(x) for x in ['0.1','0.5','1','2','10','100','1000']]:
        f=mp.exp(-beta)*2*mp.besseli(1,beta)/beta
        assert f <= C*beta**(-mp.mpf('1.5'))
        if beta>=1:
            r=1/mp.sqrt(beta)
            cap=(r-mp.sin(2*r)/2)/mp.pi
            assert cap>=c*r**3
    return {"scalar_parameter_cases":7,"c":str(c),
            "C0_d4":str(96+3*mp.log(16/mp.pi)-6*mp.log(c)),
            "C1_d4":str(-3*mp.log(16/mp.pi)-2*mp.log(c))}


def gamma_moment(k):
    out=F(1)
    for j in range(k): out*=F(3,2)+j
    return out


def star_quadrature():
    er=(gamma_moment(2)-3*gamma_moment(1))/12
    er2=(gamma_moment(4)-6*gamma_moment(3)+9*gamma_moment(2))/144
    assert er == F(-1,16) and er2-er*er == F(3,32)
    mp.mp.dps=55
    rows=[]
    for b in [4,8,16,32,64,128,256,512]:
        beta=mp.mpf(b)
        end=5*beta/3
        logF0L=mp.log(2*mp.besseli(1,6*beta)/(6*beta))
        def err(q):
            h=6*beta*mp.sqrt(1-q/(3*beta))
            return logF0L-mp.log(2*mp.besseli(1,h)/h)-q
        def base(q):
            return mp.sqrt(q)*mp.sqrt(max(mp.mpf(0),1-3*q/(5*beta)))*mp.exp(-q)
        breaks=[mp.mpf(0)]+[mp.mpf(x) for x in [1,4,12,35,90] if x<end]+[end]
        vals=[]
        for t in [mp.mpf(0),mp.mpf('.5'),mp.mpf(1)]:
            vals.append(mp.quad(lambda q:base(q)*mp.exp(-t*err(q)),breaks))
        z0,zh,z1=vals
        rho=zh/mp.sqrt(z0*z1)
        meanerror=mp.quad(lambda q:base(q)*mp.exp(-err(q))*err(q),breaks)/z1
        kl=-meanerror-mp.log(z1/z0)
        assert 0<rho<1 and kl>0
        rows.append({"beta":b,"affinity":str(rho),"KL":str(kl),
                     "beta_squared_affinity_loss":str(beta**2*(1-rho)),
                     "beta_squared_KL":str(beta**2*kl)})
    assert abs(mp.mpf(rows[-1]["beta_squared_affinity_loss"])/(mp.mpf(3)/256)-1)<mp.mpf('.02')
    assert abs(mp.mpf(rows[-1]["beta_squared_KL"])/(mp.mpf(3)/64)-1)<mp.mpf('.02')
    return {"gamma_mean_r":str(er),"gamma_variance_r":str(er2-er*er),
            "continuous_parameter_cases":len(rows),"precision_digits":mp.mp.dps,"rows":rows}


def pmul(a,b):
    out=defaultdict(F)
    for x,c in a.items():
        for y,e in b.items(): out[tuple(sorted(x+y))]+=c*e
    return dict(out)


def polynomial_J(offset):
    out=defaultdict(F)
    for a in range(3):
        for b in range(3):
            out[tuple(sorted((offset+a,offset+a,offset+3+b,offset+3+b)))]+=3
            out[tuple(sorted((offset+a,offset+b,offset+3+a,offset+3+b)))]-=3
    return {k:v for k,v in out.items() if v}


@lru_cache(None)
def wick(indices):
    """Exact polynomial in the cross-site correlation rho, unit variance."""
    if not indices: return ((0,F(1)),)
    if len(indices)%2: return ()
    out=defaultdict(F)
    first=indices[0]
    for k in range(1,len(indices)):
        second=indices[k]
        if first%6 != second%6: continue
        power=int(first//6 != second//6)
        rest=indices[1:k]+indices[k+1:]
        for deg,coef in wick(rest): out[deg+power]+=coef
    return tuple(sorted((k,v) for k,v in out.items() if v))


def expectation(poly):
    out=defaultdict(F)
    for indices,coef in poly.items():
        for degree,value in wick(indices): out[degree]+=coef*value
    return {k:v for k,v in out.items() if v}


def gaussian_checks():
    j0,j1=polynomial_J(0),polynomial_J(6)
    h0,h1=dict(j0),dict(j1)
    for off,h in [(0,h0),(6,h1)]:
        h[()]=F(18)
        for j in range(6): h[(off+j,off+j)]=F(-6)
    assert expectation(j0)=={0:F(18)}
    assert expectation(h0)=={}
    assert expectation(pmul(j0,j1))=={0:F(324),2:F(432),4:F(324)}
    assert expectation(pmul(h0,h1))=={4:F(324)}
    assert expectation(pmul(h0,j1))=={4:F(324)}
    worst_f, worst_dom=0.,0.
    relative={str(b):0. for b in [50,500,5000,50000]}
    for _ in range(300):
        x=RNG.normal(size=(3,3))
        a,b=x[1]-x[0],x[2]-x[0]
        limiting=float(np.dot(np.cross(a,b),np.cross(a,b)))
        bound=float(np.dot(a,a)*np.dot(b,b))
        for beta in [50,500,5000,50000]:
            r=np.linalg.norm(x,axis=1)/math.sqrt(beta)
            v=np.c_[np.cos(r), x/math.sqrt(beta)*np.sinc(r/np.pi)[:,None]]
            mat=np.column_stack([v[0],v[1]-v[0],v[2]-v[0]])
            det=sum(float(np.linalg.det(mat[list(rows),:]))**2 for rows in combinations(range(4),3))
            aa,bb=qm(qi(v[0]),v[1]),qm(qi(v[0]),v[2])
            comm=qprod([aa,bb,qi(aa),qi(bb)])
            worst_f=max(worst_f,abs(1-comm[0]-2*det))
            worst_dom=max(worst_dom,beta**2*det-bound)
            relative[str(beta)]=max(relative[str(beta)],abs(beta**2*det-limiting)/(1+limiting))
    assert worst_f<2e-13 and worst_dom<1e-9
    assert relative['50000']<.002
    return {"exact_pairing_identities":5,"covariance_coefficients":{"rho2":432,"rho4":324},
            "quaternion_cases":1200,"Fricke_max_absolute_error":worst_f,
            "domination_max_positive_residual":max(0.,worst_dom),
            "max_scaled_tangent_errors":relative}


def main():
    start=time.monotonic()
    for name,fun in [('periodic_tree',geometry),('cochain_reflection',cochains),
                     ('partition_scalars',scalar_partition),('gaussian_friche',gaussian_checks),
                     ('continuous_star_hellinger',star_quadrature)]:
        REPORT[name]=fun()
        print(name, 'PASS', flush=True)
    REPORT['runtime']={'python':platform.python_version(),'numpy':np.__version__,
                       'mpmath':mp.__version__,'seconds':time.monotonic()-start}
    REPORT['all_checks_pass']=True
    (HERE/'CHECKS.json').write_text(json.dumps(REPORT,indent=2)+'\n')
    print(json.dumps(REPORT,indent=2))
    print('ALL CHECKS PASS')


if __name__=='__main__': main()
