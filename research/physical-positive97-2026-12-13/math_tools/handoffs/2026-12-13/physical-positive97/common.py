"""Check conditional information splits, adaptive binary reports and the folded circle."""
from itertools import product
from math import exp, log, sqrt
from fractions import Fraction as F
import numpy as np


def rel(p,q):
    positive = p>0
    assert np.all(q[positive]>0)
    return float((p[positive]*np.log(p[positive]/q[positive])).sum())


def joint(p):
    # p has shape (labels, left, right)
    assert p.min()>=0 and abs(p.sum()-1)<1.e-10
    w, x, y, xy = p.sum((1,2)), p.sum((0,2)), p.sum((0,1)), p.sum(0)
    total = rel(p, w[:,None,None]*xy[None])
    left = rel(p.sum(2), w[:,None]*x[None])
    right = rel(p.sum(1), w[:,None]*y[None])
    cond = 0.
    for wi,t in zip(w,p):
        if wi:
            t = t/wi
            cond += wi*rel(t,np.outer(t.sum(1),t.sum(0)))
    info = rel(xy,np.outer(x,y))
    assert abs(left+right-total-info+cond) < 1e-11
    return np.array([total,left,right,cond,info])


def f2(n):
    return np.array(list(product((-1.,1.),repeat=n)))


def overlap():
    trials = kept = 0
    seed = np.random.default_rng(27460313)
    for dim in (1,2,3,4):
        table = f2(dim)
        k = len(table)
        dots = table@table.T
        u = np.ones(k)/k
        for rep in range(60):
            theta = (rep+1)/70
            truth = np.prod(1+theta*table[:,None]*table[None,:],axis=2)/k**2
            for exact in (True,False):
                # Arbitrary approximate law. For exact=True only conditional
                # independence of the components is imposed.
                r = 1+rep%7
                a,b,w = (seed.random((r,k))**3, seed.random((r,k))**2, seed.random(r))
                ref = w[:,None,None]*a[:,:,None]*b[:,None,:]
                if not exact:
                    ref *= np.exp(dots*.41)
                ref /= ref.sum()
                approx = ref.sum(0)
                vals=joint(ref)
                assert not exact or abs(vals[3])<1.e-11
                tv=.5*abs(truth-approx).sum()
                for z in (1.,float(dim)):
                    hit=dots>=z
                    d=(np.minimum(truth,approx)*hit/approx)[None]*ref
                    mass=d.sum()
                    assert mass>=truth[hit].sum()-tv-2.e-14
                    if mass<1.e-18:
                        continue
                    q=d/mass
                    t=joint(q)
                    b0=t[1]+rel(q.sum((0,2)),u)
                    b1=t[2]+rel(q.sum((0,1)),u)
                    c=t[3]
                    h=-mass*log(mass)-(1-mass)*log(1-mass)
                    assert mass*max(b0,b1)<=vals[0]+h-mass*log(mass)+1.e-11
                    assert mass*c <= vals[3]+h+1.e-11
                    assert abs(b0+b1-t[0]-rel(q.sum(0),np.outer(u,u))+c)<1.e-11
                    if exact:
                        assert max(b0,b1)<=log(r/mass)+1.e-11
                        kept+=1
                    score=(q.sum(0)*dots).sum()
                    assert score>=z-1.e-11
                    for lam in (1.125, 1.5, 2., 4., 16., 50.):
                        upper=lam/(lam-1)*(b0+b1)+sqrt(2*lam*dim*max(0.,c))
                        assert score <= upper+1.e-10
                    trials += 1
    return dict(rows=trials,product_rows=kept)


def bits():
    # A true vector after conditioning on a rare alignment can have very
    # different tails. Test the private bit before any coding theorem.
    trials=0
    axes=0
    for n in range(4,65):
        val = np.array([-sqrt(n),sqrt(n)])
        for j in range(1,17):
            mu = np.array([j,17-j])/17.
            for strength in (.05,.1,.25,.5,1.,2.):
                tilt = np.exp(strength*val)
                ll = log(tilt@mu)-strength*(val@mu)
                if ll <= strength**2:
                    continue
                plus=mu*tilt/(mu@tilt)
                cost=rel(plus,mu)
                sq=(val@(plus-mu))**2
                assert sq>4*cost
                for k in range(1,81):
                    p=2.**(-k)
                    if (p*plus/mu).max()>.5:
                        continue
                    minus=(mu-p*plus)/(1-p)
                    info=p*cost+(1-p)*rel(minus,mu)
                    gain=sq*p/(1-p)
                    if gain>4*info:
                        break
                else:
                    raise AssertionError("No admissible bit")
                assert np.allclose(p*plus+(1-p)*minus,mu)
                assert abs(gain-(p*(val@plus)**2+(1-p)*(val@minus)**2-(val@mu)**2))<3e-12
                trials+=1
                axes=max(axes,k)
    return dict(bits=trials,largest_dyadic_exponent=axes)


def folded():
    # Compare the two-band joint density obtained with the two independent
    # bridges from the folded pair to direct propagation. Integer kernels.
    total=0
    contrast=[]
    for n in (2,3,4):
        for seed in range(1,9):
            h=np.array([[1+((i+1)*j+seed*j*j+i*seed)%7 for i in range(n)]
                        for j in range(n)],dtype=object)
            k=h@h.T+seed*np.eye(n,dtype=object)
            t=[np.eye(n,dtype=object)]
            for _ in range(36):
                t.append(t[-1]@k)
            for L,b,w in ((6,1,1),(9,2,2),(12,3,2),(14,4,4),(17,6,3)):
                # ordered cuts 0,b,L-b,L. Two outer tips are at -w,b+w.
                val=0
                alt=0.
                for x,y,s,r in product(range(n),repeat=4):
                    direct=t[b][x,y]*t[w][y,s]*t[2*L-b-2*w][s,r]*t[w][r,x]
                    via=0
                    for left,right in product(range(n),repeat=2):
                        mass=t[b][x,y]*t[L-2*b][y,right]*t[b][right,left]*t[L][left,x]
                        ax=F(t[L-w][left,r]*t[w][r,x],t[L][left,x])
                        by=F(t[w][y,s]*t[L-2*b-w][s,right],t[L-2*b][y,right])
                        via += mass*ax*by
                    assert via==direct
                    mis=F(t[b][x,y]*t[2*L-b][y,x]*t[w][r,x]*t[2*L-w][r,x]
                          *t[w][y,s]*t[2*L-w][y,s],t[2*L][x,x]*t[2*L][y,y])
                    alt+=float(abs(mis-direct))
                    val+=direct
                    total+=1
                assert val==np.trace(t[2*L])
                contrast.append(alt/(2*val))
    return dict(integer_rows=total,layouts=len(contrast),
                maximum_tv_two_singles=round(max(contrast),10))


def run():
    return dict(overlap=overlap(),bits=bits(),folded=folded())


if __name__=="__main__":
    print(run())
