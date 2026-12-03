"""Exact checks for the two-wall band, time combinations and joint side information."""
from fractions import Fraction as Q
from itertools import product, combinations

def dot(p, x, y):
    return sum(a*b*c for a,b,c in zip(p,x,y))

def sub(x,y):
    return [a-b for a,b in zip(x,y)]

def lin(co, vectors):
    return [sum(a*b for a,b in zip(co,row)) for row in zip(*vectors)]

def cond(paths,p,x,coords):
    t = [tuple(s[j] for j in coords) for s in paths]
    q, v = {}, {}
    for tag,w,z in zip(t,p,x):
        q[tag] = q.get(tag,0)+w
        v[tag] = v.get(tag,0)+w*z
    return [v[z]/q[z] for z in t]

def ring():
    # A positive binary transfer on the ten-slice circle.
    n=10
    seq=list(product((-1,1),repeat=n))
    def pathlaw(a):
        def prob(s):
            w=Q(1)
            for i in range(n):
                w *= (1+a*s[i-1]*s[i])/2
            return w/(1+a**n)
        p=list(map(prob,seq))
        assert sum(p)==1
        return p
    count=0
    # A single spin suffices to check every time direction and wall prefix.
    for a in (Q(1,2), Q(2,3)):
        p=pathlaw(a)
        P=lambda x,c:cond(seq,p,x,c)
        ip=lambda x,y:dot(p,x,y)
        u=[[s[t]-s[t+1] for s in seq] for t in (1,2)]
        wall=[(0,5),(9,6),(8,7)]
        f=[[P(z,c) for c in wall] for z in u]
        d=[[sub(t[i],t[i+1]) for i in range(2)] for t in f]
        for t,v in enumerate(u,1):
            reflected=[s[-t]-s[-t-1] for s in seq]
            assert ip(f[t-1][0],f[t-1][0])==ip(v,reflected)
        shifted=[P(z,(9,4)) for z in u]
        for t in range(2):
            for k in range(2):
                assert ip(d[t][0],d[k][1])==0
                assert ip(f[t][0],d[k][1])==ip(d[t][1],d[k][1])
                assert ip(f[t][0],d[k][0])==ip(d[t][0],d[k][0])
                # Both time-shifted sources fit inside the once-shifted half-circle.
                assert ip(sub(shifted[t],f[t][1]),f[k][1])==0
        for c in ((),(0,),(5,),(0,5)):
            g=[sub(t[0],P(z,c)) for z,t in zip(u,f)]
            for r in range(2):
                assert P(f[r][0],c)==P(u[r],c)
                for k in range(2):
                    assert ip(g[r],g[k])==ip(f[r][0],f[k][0])-ip(P(u[r],c),P(u[k],c))
                # Cache exact Gram entries before the table of signed combinations.
                diag=[ip(y,y) for y in d[0]]
                proj=P(u[r],c)
                fee=ip(proj,proj)
                gpair=[ip(g[r],y) for y in d[0]]
                fpair=[ip(f[r][0],y) for y in d[0]]
                if not c:
                    r0=P(u[r],(0,))
                    r1=sub(g[r],r0)
                    assert ip(r0,r1)==0
                    pieces=[[ip(t,y) for y in d[0]] for t in (r0,r1)]
                for weights in product(range(-2,3),repeat=2):
                    pair=lambda v:sum(a*b for a,b in zip(weights,v))
                    cost=sum(b*b*q for b,q in zip(weights,diag))
                    assert (pair(gpair)-pair(fpair))**2<=fee*cost
                    if not r:
                        assert pair(fpair)==pair(diag)
                    if not c:
                        assert sum(map(pair,pieces))==pair(gpair)
                    count+=1
            z=lin([ip(d[0][1],d[0][1]),-ip(d[0][0],d[0][0])],d[0])
            assert ip(z,z)>0 and ip(f[0][0],z)==0
    return count

def off_diagonal():
    paths=list(product((-1,1), repeat=2))
    p=[Q(1,4)]*4
    z=[x+y for x,y in paths]
    y=cond(paths,p,z,(1,))
    x=sub(z,y)
    reveal=(y,x)
    time=(x,y)
    cross=[[dot(p,u,v) for v in time] for u in reveal]
    assert cross==[[0,1],[1,0]]
    assert sum(dot(p,u,z)**2 for u in reveal)==dot(p,z,z)==2
    return cross

def joint_side():
    # Strictly positive reversible Markov kernel with positive spectrum.
    states=list(product((-1,1), repeat=2))
    a,b=Q(1,3),Q(1,100)
    rows=[]
    for r in range(1,8):
        T=lambda x,y: (1+a**r*(x[0]*y[0]+x[1]*y[1])+b**r*x[0]*x[1]*y[0]*y[1])/4
        paths=list(product(states, repeat=3))
        p=[T(i,j)*T(j,k)/4 for i,j,k in paths]
        assert sum(p)==1 and min(p)>0
        ip=lambda u,v:dot(p,u,v)
        u=[x*y for i,(x,y),k in paths]
        l,m,h=[cond(paths,p,u,c) for c in ((0,),(0,2),(2,))]
        z=[i[0]*k[1] for i,j,k in paths]
        assert ip(l,l)==ip(h,h)==b**(2*r)
        assert ip(z,u)==a**(2*r) and ip(m,m)>=a**(4*r)
        err=sub(sub(m,l),h)
        assert ip(m,m)==ip(l,l)+ip(h,h)-2*ip(l,h)+ip(err,err)
        assert ip(m,m)>ip(l,l)+ip(h,h)
        rows.append((ip(l,l),ip(m,m),ip(err,err)))
    return rows

def matrix():
    # Limiting two-source Hankel test. No assumption of a single spectral atom.
    count=0
    for xs in combinations((Q(1,5),Q(1,3),Q(1,2),Q(4,5)),2):
        for h,r in product((1,2,3),repeat=2):
            m=lambda j:sum(x**j*(1-x**h)**2*(1-x**(2*r)) for x in xs)
            det=m(0)*m(2)-m(1)**2
            x,y=xs
            assert det==(x-y)**2*(1-x**h)**2*(1-y**h)**2*(1-x**(2*r))*(1-y**(2*r))>0
            count+=1
    return count

if __name__=="__main__":
    print("exact ring response checks",ring())
    print("off-diagonal pairing",off_diagonal())
    rows=joint_side()
    print("two-side tests",len(rows),"first (left, joint, residual)",*rows[0])
    print("two-source determinants",matrix())
