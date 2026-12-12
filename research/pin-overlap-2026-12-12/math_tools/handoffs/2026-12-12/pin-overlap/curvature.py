"""Integer audit of the full, off-shell link equation on a periodic four-lattice."""
from itertools import combinations,product
from functools import lru_cache
from fractions import Fraction as Q


def mul(u,v):
    a,b,c,d=u
    e,f,g,h=v
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def conj(q):return (q[0],-q[1],-q[2],-q[3])
def lin(t,q):return tuple(t*x for x in q)
def add(*items):return tuple(map(sum,zip(*items)))
def sub(p,q):return tuple(a-b for a,b in zip(p,q))
def ip(p,q):return sum(a*b for a,b in zip(p,q))
def norm2(p):return ip(p,p)
def four(a,b,c,d):return mul(mul(a,b),mul(c,d))[0]


def run(kind):
    den=5
    L=4
    axes=range(4)
    origin=(0,0,0,0)
    sites=list(product(axes,repeat=4))
    basis=((0,1,0,0),(0,0,1,0),(0,0,0,1))
    unit=(den,0,0,0)
    # Use a deterministic set of noncommuting rational rotations.
    def link(x,i):
        if kind=='center':
            return lin(-1,unit) if (x,i)==(origin,0) else unit
        if kind=='flat':return unit
        val=(i+7)*31
        for a in x:
            val=(val*1664525+1013904223+7919*a)%2**32
            val^=val>>13
        j=val%4;k=(j+1+(val//7)%3)%4
        u=[0]*4
        u[j]=(1 if val&4096 else -1)*4
        u[k]=(1 if val&512 else -1)*3
        return tuple(u)
    links={(x,i):link(x,i) for x in sites for i in axes}
    assert all(norm2(v)==25 for v in links.values())
    @lru_cache(None)
    def step(x,i,n=1):
        return x[:i]+((x[i]+n)%L,)+x[i+1:]
    def U(x,i):return links[x,i]
    def F(x,i,j):
        return sub(mul(U(x,i),U(step(x,i),j)),mul(U(x,j),U(step(x,j),i)))
    F=lru_cache(None)(F)
    def DofF(x,k,i,j):
        return sub(mul(U(x,k),F(step(x,k),i,j)),mul(F(x,i,j),U(step(step(x,i),j),k)))
    def star(x,j):
        r=origin
        for i in axes:
            y=step(x,i,-1)
            r=add(r,sub(mul(conj(U(y,i)),F(y,i,j)),mul(F(x,i,j),conj(U(step(x,j),i)))))
        return r
    def mixed(x,k,i,j):
        # [D_k,D_i^*] F_ij. Left and right act at different plaquette roots.
        y=step(x,i,-1)
        end=step(x,j)
        lhs=sub(mul(U(x,k),conj(U(step(y,k),i))),mul(conj(U(y,i)),U(y,k)))
        rhs=sub(mul(conj(U(end,i)),U(end,k)),mul(U(step(end,i),k),conj(U(step(end,k),i))))
        assert norm2(lhs)==norm2(F(y,i,k))
        assert norm2(rhs)==norm2(F(end,i,k))
        return mul(lhs,F(step(y,k),i,j)),mul(F(x,i,j),rhs)
    def lap(x,i,j):
        r=lin(8*den**2,F(x,i,j))
        y=step(step(x,i),j)
        for k in axes:
            fwd=mul(U(x,k),mul(F(step(x,k),i,j),conj(U(y,k))))
            bwd=mul(conj(U(step(x,k,-1),k)),mul(F(step(x,k,-1),i,j),U(step(y,k,-1),k)))
            r=sub(sub(r,fwd),bwd)
        return r
    action=0
    costs={key:0 for key in links}
    deriv={key:[0,0,0] for key in links}
    for x in sites:
        for i,j,k in combinations(axes,3):
            assert add(DofF(x,i,j,k),DofF(x,j,k,i),DofF(x,k,i,j))==origin
        for i,j in combinations(axes,2):
            items=[(x,i),(step(x,i),j),(step(x,j),i),(x,j)]
            args=[links[key] if m<2 else conj(links[key]) for m,key in enumerate(items)]
            s=den**4-four(*args)
            assert 2*s==norm2(F(x,i,j))
            action+=s
            for m,key in enumerate(items):
                costs[key]+=s
                for t,b in enumerate(basis):
                    variation=mul(b,links[key])
                    changed=args.copy()
                    changed[m]=variation if m<2 else conj(variation)
                    deriv[key][t]-=four(*changed)
    tangent={};radial={};moving=0
    for key,u in links.items():
        x,i=key
        tangent[key]=add(*(lin(val,mul(b,u)) for val,b in zip(deriv[key],basis)))
        assert ip(tangent[key],u)==0
        moving+=int(tangent[key]!=origin)
        radial[key]=lin(costs[key],u)
        assert add(tangent[key],radial[key])==lin(den**2,star(x,i))
    def dform(q,x,i,j):
        a=sub(mul(U(x,i),q[step(x,i),j]),mul(q[x,j],U(step(x,j),i)))
        b=sub(mul(U(x,j),q[step(x,j),i]),mul(q[x,i],U(step(x,i),j)))
        return sub(a,b)
    misses=outside=0
    for x in sites:
        for a,b in combinations(axes,2):
            l=r=origin
            for i in axes:
                la,ra=mixed(x,a,i,b)
                lb,rb=mixed(x,b,i,a)
                l=add(l,sub(la,lb))
                r=add(r,sub(ra,rb))
            lhs=lin(den**2,add(lap(x,a,b),l,r))
            db=dform(radial,x,a,b)
            dg=dform(tangent,x,a,b)
            assert lhs==add(db,dg)
            misses+=int(dg!=origin)
            outside+=int(r!=origin)
    if kind=='center':
        assert Q(action,den**4)==12 and moving==misses==0
    if kind=='raw':
        assert moving>1000 and misses>1500 and outside>1500
    if kind=='flat':assert action==moving==misses==0
    return {'action':str(Q(action,den**4)), 'nonstationary_links':moving,
            'omitted_force_failures':misses,'omitted_right_failures':outside,
            'hodge_rows':len(sites)*6,'bianchi_rows':len(sites)*4}


def verify():
    return {kind:run(kind) for kind in ('raw','center','flat')}


if __name__=='__main__':print(verify())
