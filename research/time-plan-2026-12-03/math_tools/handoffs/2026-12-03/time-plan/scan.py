"""Exact conditional scans and signed cross-terms, independent of Wilson data."""
from fractions import Fraction as Q
from itertools import product
import json


def dot(a,b,p):
    return sum(x*y*z for x,y,z in zip(a,b,p,strict=True))


def diff(a,b):
    return [x-y for x,y in zip(a,b,strict=True)]


def norm(v,p):
    return dot(v,v,p)


def audit():
    states=list(product(range(2),repeat=3))
    records=[]
    count=0
    for j in range(1,13):
        p=[Q(2+j*x+3*y+z+2*j*y*z+x*y) for x,y,z in states]
        p=[t/sum(p) for t in p]
        def proj(f,keep):
            def val(s):
                ids=[i for i,t in enumerate(states) if all(t[r]==s[r] for r in keep)]
                return sum(p[i]*f[i] for i in ids)/sum(p[i] for i in ids)
            return [val(s) for s in states]
        K=lambda v:proj(v,[0])
        A=lambda v:proj(v,[0,1])
        B=lambda v:proj(v,[0,2])
        T=lambda v:A(B(A(v)))
        ell=[Q(x*z-2*y+4*y*z-3*z+1) for x,y,z in states]
        # Subtract the exterior mean up to a small known residual.
        ell=[e-Q(11,12)*k for e,k in zip(ell,K(ell))]
        assert A(B(ell))!=B(A(ell))
        paths=[ell]
        for _ in range(12):
            paths.append(T(paths[-1]))
        U=[dot(ell,v,p) for v in paths]
        truth=norm(K(ell),p)
        assert all(x>=y>=truth for x,y in zip(U,U[1:]))
        assert U[0]>U[4]>truth>0
        for s,t in product(range(7),repeat=2):
            assert dot(paths[s],paths[t],p)==U[s+t]
            count+=1
        mixed=[2*x-y for x,y in zip(paths[2],paths[1])]
        assert norm(mixed,p)==4*U[4]-4*U[3]+U[2]>=truth
        w=[Q(1+2*x-4*y) for x,y,z in states]
        a=dot(ell,w,p)
        V=norm(diff(w,K(w)),p)
        W=norm(w,p)
        assert a*a>U[2]*W
        # Test (sqrt(UW)+sqrt(SV))^2 >= a^2 without rounding.
        gap=a*a-U[2]*W-U[0]*V
        assert gap<=0 or gap**2<=4*U[2]*W*U[0]*V
        # The exact angle inequality compares cosines after clearing square roots.
        r2=a*a/(U[0]*W)
        u=U[2]/U[0]
        l=r2*(1-u)+(1-r2)*u-V/W
        assert l<=0 or l*l<=4*r2*(1-r2)*u*(1-u)
        records.append(dict(lag0=str(U[0]),lag2=str(U[2]),limit=str(truth)))
    return count,records


def arm():
    # Reversible three-state chain on times -1,0,1,2,3, with stationary start.
    T=[[Q(a,8) for a in row] for row in ((5,2,1),(2,4,2),(1,2,5))]
    v=[Q(2),Q(-3),Q(1)]
    tr=lambda h:[sum(t*y for t,y in zip(row,h)) for row in T]
    seq=[v]
    for _ in range(6):
        seq.append(tr(seq[-1]))
    c=[dot(v,y,[Q(1,3)]*3) for y in seq]
    rho=c[5]/c[4]
    w=diff(seq[3],[rho*x for x in seq[2]])
    rows=[]
    for s in product(range(3),repeat=5):
        pm=Q(1,3)
        for a,b in zip(s,s[1:]):
            pm*=T[a][b]
        i,x,y,z,t=s
        Y=seq[1][z]-rho*v[z]
        g=v[x]*v[i]+v[x]
        rows.append((pm,i,z,w[x],Y,v[y],g,v[i],v[t]-rho*v[z]))
    E=lambda fn:sum(r[0]*fn(*r[1:]) for r in rows)
    K={}
    for I,Z in product(range(3),repeat=2):
        r=[q for q in rows if q[1:3]==(I,Z)]
        K[I,Z]=sum(q[0]*(q[6]-q[5]) for q in r)/sum(q[0] for q in r)
    raw=E(lambda i,z,w,Y,u,g,p,r:(g-u)*w)
    L=c[2]-c[4]-rho*(c[1]-c[3])
    assert L<0 and raw==L+E(lambda i,z,w,Y,u,g,p,r:K[i,z]*Y)
    assert raw==E(lambda i,z,w,Y,u,g,p,r:(g-p)*r)
    assert raw!=E(lambda i,z,w,Y,u,g,p,r:(g-u)*r)
    assert E(lambda i,z,w,Y,u,g,p,r:(g-u-K[i,z])*w)==L+E(lambda i,z,w,Y,u,g,p,r:K[i,z]*(Y-w))
    assert E(lambda i,z,w,Y,u,g,p,r:w*w)==c[6]-rho*c[5]!=E(lambda i,z,w,Y,u,g,p,r:r*r)
    assert E(lambda i,z,w,Y,u,g,p,r:(g-u)**2)!=E(lambda i,z,w,Y,u,g,p,r:(g-p)**2)
    return dict(paths=len(rows),raw=str(raw),response=str(L),W=str(c[6]-rho*c[5]))


if __name__ == '__main__':
    pairs,rows=audit()
    print(json.dumps(dict(lag_pairs=pairs,blocks=rows,signed=arm()),indent=2,sort_keys=True))
