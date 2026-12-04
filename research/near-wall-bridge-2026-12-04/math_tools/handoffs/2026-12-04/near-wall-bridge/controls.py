"""Rational path, conditional Schur, and pooled-covariance tests."""
from itertools import product
import sympy as sp


def finite_chain():
    f = sp.Rational
    signs = sp.Matrix([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])
    eigen = sp.diag(f(1,2),f(1,4),f(1,8))
    p = (sp.ones(4)+signs*eigen*signs.T)/4
    assert p*p.T==p**2 and all(x>0 for x in p)
    mother=signs*sp.Matrix([1,1,1])
    columns=sp.Matrix.hstack(*(p**j*mother for j in (1,2,3)))
    h=sp.Matrix.hstack(sp.ones(4,1),signs[:,:2])
    complete=h.row_join(mother)
    assert columns.rank()==3
    pairs=0
    for s in (1,2,3,4):
        step=p**s
        two=step**2
        outer=p**(20-2*s)
        total=sp.trace(p**20)
        predicted_vac=sp.zeros(3)
        predicted_circle=sp.zeros(3)
        adaptive_gain=sp.zeros(3)
        circle_mass=0
        for i,j in product(range(4), repeat=2):
            weights=sp.diag(*[step[i,k]*step[k,j]/two[i,j] for k in range(4)])
            cond=sp.ones(4,1).T*weights*columns
            n=step*sp.diag(*mother)*step
            assert n[i,j]/two[i,j]==sum(weights[k,k]*mother[k] for k in range(4))
            vac=two[i,j]/4
            # Summing over the remote slice with full exterior paths recovers the long arc.
            remote=sum((p**(10-s))[j,k]*(p**(10-s))[k,i] for k in range(4))
            assert remote==outer[j,i]
            circle=two[i,j]*remote/total
            circle_mass+=circle
            predicted_vac+=vac*cond.T*cond
            predicted_circle+=circle*cond.T*cond
            k=h.T*weights*h
            raw=h.T*weights*mother
            w=mother-h*k.inv()*raw
            c=(w.T*weights*w)[0]
            jrow=w.T*weights*columns
            direct=columns.T*weights*(complete*(complete.T*weights*complete).inv()*complete.T
                    -h*k.inv()*h.T)*weights*columns
            assert c>0 and direct==jrow.T*jrow/c
            adaptive_gain+=vac*direct
            pairs+=1
        assert circle_mass==1 and adaptive_gain.is_positive_semidefinite
        # Same denominator and direct, uncentered conditional mean in each geometry.
        for c in (sp.Matrix([1,-2,1]),sp.Matrix([1,sp.I,-1])):
            wave=columns*c
            b=sp.simplify(sum(abs(x)**2 for x in step*sp.diag(*wave)*step))
            a=max(abs(x)**2 for x in wave)
            t=sp.trace(p**(4*s))-1
            pred=sp.expand_complex((c.H*predicted_vac*c)[0]).expand()
            assert pred<=b or (pred-b)**2<=a*b*t
            heat=sp.expand_complex((c.H*predicted_circle*c)[0]).expand()
            hh=sp.trace(p**(2*(20-2*s)))-1
            assert heat<=pred+sp.sqrt(a*pred*hh)+a*sp.sqrt(t*hh)
    return pairs


def pooled():
    # The endpoint label E and central coordinates are independent fair signs.
    states=list(product((-1,1),repeat=3))
    e,y,x=zip(*states)
    ef=lambda a,b:sum(sp.Rational(i*j,len(a)) for i,j in zip(a,b))
    q=[a*b for a,b in zip(e,y)]
    assert ef(q,y)==0 and ef(q,q)==1
    for t in (-1,1):
        assert all(z==t*v for z,v,s in zip(q,y,e) if s==t)
    assert ef(x,y)==ef(x,q)==0 and ef(y,q)==0
    for t in (-1,1):
        assert ef([v for v,s in zip(y,e) if s==t],
                  [v for v,s in zip(q,e) if s==t])==t
    return {"pooled_only":1,"conditional_only":1}


if __name__=="__main__":
    print(finite_chain(),"endpoint pairs",pooled())
