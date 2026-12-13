"""Low positive rank, real antipodal anchors, Q8. Fixed 12-bit weight grid."""
from quaternion import Rotor, SCALE, enclose, t as trace
from fractions import Fraction as F
from itertools import product
import json


def study(rotor,d,sign_changes):
    a=rotor.power(d)
    t=rotor.power(2*d)
    z=rotor.trace(rotor.power(4*d))
    diag=[row[i] for i,row in enumerate(rotor.power(4*d))]
    un=[diag[i]*diag[j] for i,j,k in rotor.pairs]
    target=[t[i][j]*t[j][i]*z for i,j,k in rotor.pairs]
    assert sum(v*n for v,(_,_,n) in zip(target,rotor.pairs))==z*z
    weights=4096
    costs=[]
    def alpha(i,j):
        return sum(trace(rotor.reps[u][i])*trace(rotor.reps[v][j])*t[u][v]*t[v][u]
                   for u in rotor.ids for v in rotor.ids)
    corr=alpha(0,0)
    for i,j in product(range(3),repeat=2):
        assert alpha(i,j)==corr*int(i==j)
    for i in range(3):
        assert sum(trace(rotor.reps[k][i])*diag[k] for k in rotor.ids)==0
    # rank r nonnegative or signed, normalized, with zero-mean true marginals
    bound=F(1,50)
    excluded=[r for r in [1,2,3] if (4-r)*corr>3*z*(bound+bound*bound)]
    def tetrahedron():
        # Keep just the three odd single-coordinate responses of true bridges.
        # The four sign triples with product +1 have identity Gram.
        den=8*t[sign_changes[0]][sign_changes[0]]
        assert all(8*t[u][u]==den for u in sign_changes)
        D=[[sum(trace(rotor.reps[u][j])*a[u][k]*a[k][u] for u in sign_changes)
            for k in rotor.ids] for j in range(3)]
        assert all(sum(x)==0 for x in D)
        signs=[(i,j,i*j) for i,j in product([-1,1],repeat=2)]
        def allowed(p):
            return all(diag[x]*den*weights+p*z*sum(si*di[x] for si,di in zip(s,D))>=0
                       for s in signs for x in rotor.ids)
        lo,hi=0,4*weights+1
        while lo+1<hi:
            m=(lo+hi)//2
            if allowed(m):
                lo=m
            else:
                hi=m
        assert allowed(lo)
        rows=[((u-w)*weights**2*den**2,z*z*sum(d[i]*d[j] for d in D),n)
              for u,w,(i,j,n) in zip(un,target,rotor.pairs)]
        def cost(q):
            return sum(n*abs(b+m*q*q) for b,m,n in rows)
        # Convex in q^2, hence unimodal along the nonnegative grid.
        left,right=0,lo
        while left<right:
            m=(left+right)//2
            if cost(m)<=cost(m+1):
                right=m
            else:
                left=m+1
        p=left
        assert allowed(p)
        assert p==0 or cost(p-1)>=cost(p)
        assert p==lo or cost(p+1)>=cost(p)
        # Verify the actual four positive laws against the diagonal Gram form.
        direct=[[diag[k]*den*weights+p*z*sum(si*di[k] for si,di in zip(s,D))
                 for k in rotor.ids] for s in signs]
        assert all(min(r)>=0 and sum(r)==den*weights*z for r in direct)
        test=sum(abs(sum(f[i]*f[j] for f in direct)-4*t[i][j]*t[j][i]*z*weights**2*den**2)
                 for i in rotor.ids for j in rotor.ids)
        assert test==4*cost(p)
        err=F(cost(p),z*z*den*den*weights**2)
        return dict(scale4096=p,maxscale4096=lo,l1=enclose(err.numerator,err.denominator),
                    excludes_three=bool(corr>3*z*(err+err*err)))
    def scan(group):
        # Use actual opposite anchors u = v. Include the product of
        # the one-slice marginal as one additional positive component.
        side=t[group[0]][group[0]]
        denom=len(group)*side**2
        h=[[a[u][x]*a[x][u] for x in rotor.ids] for u in group]
        assert all(sum(e)==side for e in h)
        anchors=[sum(row[i]*row[j] for row in h) for i,j,n in rotor.pairs]
        assert sum(v*n for v,(_,_,n) in zip(anchors,rotor.pairs))==denom
        rows=[((u-tar)*weights*denom,c*z*z-u*denom,n)
              for u,tar,c,(_,_,n) in zip(un,target,anchors,rotor.pairs)]
        med=sorted((F(-b,m),n*abs(m)) for b,m,n in rows if m)
        total=sum(s for p,s in med)
        s=0
        pos=0
        for p,w in med:
            s+=w
            if 2*s>=total:
                pos=p//1
                break
        def cost(q):
            return sum(n*abs(b+m*q) for b,m,n in rows)
        cand={min(weights,max(0,t)) for t in [0,pos,pos+1,weights]}
        q=min(cand,key=lambda t:(cost(t),t))
        assert q==0 or cost(q-1)>=cost(q)
        assert q==weights or cost(q+1)>=cost(q)
        return dict(rank=(int(q!=weights)+len(group)*int(q!=0)),count=len(group),
                    w4096=q,l1=enclose(cost(q),denom*z*z*weights),
                    independent=enclose(cost(0),denom*z*z*weights))
    for j in range(len(rotor.counts)):
        group=[i for i in rotor.ids if rotor.class_of[i]==j]
        costs.append(scan(group))
    best=min(costs,key=lambda x:(x["l1"][1],x["rank"]))
    assert len(sign_changes)==8
    assert set(sign_changes)=={i for i in rotor.ids if rotor.class_of[i]==0}
    return dict(R=4*d,corr=enclose(corr,z),excluded_rank_at_l1_02=excluded,
                center=costs[0],best=best,tetra=tetrahedron(),candidates=costs)


def check():
    x=Rotor()
    center=[i for i,y in enumerate(x.reps) if all(z in (0,4) for z in y)]
    out=[]
    for b in [2,4,8,12]:
        x.initialize(b)
        out.append(dict(fugacity=b,rows=[study(x,d,center) for d in sorted(set([1,b//2,b]))]))
    for item,cap in zip(out,[1,2,3,4]):
        row=item["rows"][-1]
        assert row["R"]==4*item["fugacity"]
        assert row["tetra"]["l1"][1]*1000<cap*SCALE
        assert row["corr"][0]*1000>4*cap*SCALE
        row["sharp_certificate"]=dict(max_l1_milli=cap,rank=4)
    return dict(unit=SCALE,rows=out)


if __name__=="__main__":
    print(json.dumps(check(),indent=2))
