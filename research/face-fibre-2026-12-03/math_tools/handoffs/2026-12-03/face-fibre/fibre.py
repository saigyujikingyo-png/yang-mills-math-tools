"""Exact SU(2) rectangle and elementary-face derivatives on the six-link fibre."""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import ceil,lcm,prod
import json
from pathlib import Path

ONE=(1,0,0,0)
UNIT=[(0,1,0,0),(0,0,1,0),(0,0,0,1)]
def mul(x,y):
    a,b,c,d=x
    e,f,g,h=y
    return (a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e)
def inv(x): return (x[0],-x[1],-x[2],-x[3])
def point(seed,edge):
    code=sha256((str(seed)+repr(edge)).encode('ascii')).digest()
    a,b,c=(int(x)%11-5 for x in code[:3])
    s=a*a+b*b+c*c
    return tuple(F(v,1+s) for v in (1-s,2*a,2*b,2*c))
def loop(site,steps,side=4):
    pos=list(site); out=[]
    for signed in steps:
        i=abs(signed)-1
        if signed<0:pos[i]=(pos[i]-1)%side
        out.append(((tuple(pos),i),signed>0))
        if signed>0:pos[i]=(pos[i]+1)%side
    assert tuple(pos)==site
    return out
def layout(nx,ny,side=4):
    active=[((x,y,0),2) for x in range(nx) for y in range(ny)]
    faces=[]
    for p in product(range(side),repeat=3):
        for i,j in ((1,2),(1,3),(2,3)):
            f=loop(p,[i,j,-i,-j],side)
            if any(k in active for k,_ in f):faces.append(f)
    assert len(faces)==2*nx*ny+nx+ny
    return active,faces
def gradient(path,active,field):
    q=[field[e] if sign else inv(field[e]) for e,sign in path]
    pre=[ONE];post=[ONE]*(len(q)+1)
    for x in q:pre.append(mul(pre[-1],x))
    for i in reversed(range(len(q))):post[i]=mul(q[i],post[i+1])
    row=[F(0)]*(3*len(active))
    for i,(edge,forward) in enumerate(path):
        if edge not in active:continue
        offset=3*active.index(edge)
        for j,t in enumerate(UNIT):
            dq=mul(q[i],t) if forward else tuple(-y for y in mul(t,q[i]))
            row[offset+j]+=mul(mul(pre[i],dq),post[i+1])[0]
    return row
def exact_det(mat):
    scales=[lcm(*(x.denominator for x in row)) for row in mat]
    a=[[int(x*d) for x in row] for row,d in zip(mat,scales)]
    n=len(a); assert all(len(x)==n for x in a)
    prev=sign=1
    for j in range(n-1):
        k=next((i for i in range(j,n) if a[i][j]),None)
        if k is None:return F(0)
        if k!=j:a[k],a[j]=a[j],a[k];sign=-sign
        pivot=a[j][j]
        for i in range(j+1,n):
            for h in range(j+1,n):
                a[i][h],rem=divmod(a[i][h]*pivot-a[i][j]*a[j][h],prev)
                assert rem==0
        prev=pivot
    return F(sign*a[-1][-1],prod(scales))
def modrank(mat,p):
    a=[[int(x.numerator)*pow(int(x.denominator),-1,p)%p for x in row] for row in mat]
    rank=0;det=1
    for j in range(len(a[0])):
        k=next((i for i in range(rank,len(a)) if a[i][j]),None)
        if k is None:continue
        if k!=rank:a[k],a[rank]=a[rank],a[k];det=-det
        v=a[rank][j];det=det*v%p
        for i in range(rank+1,len(a)):
            scale=a[i][j]*pow(v,-1,p)%p
            for l in range(j,len(a[0])):a[i][l]=(a[i][l]-scale*a[rank][l])%p
        rank+=1
        if rank==len(a):break
    return rank,det%p
def check():
    p1,p2=1000003,1000033
    mesh={}
    for nx,ny in ((1,1),(1,2),(1,3),(2,2),(2,3)):
        edges,faces=layout(nx,ny)
        rect=loop((0,0,0),[1,1,3,-1,-1,-3])
        paths=faces+[rect]
        degree=Counter(e for row in paths for e,_ in row)
        field={e:point(1,e) for e in degree}
        rows=[gradient(row,edges,field) for row in paths]
        primes=[modrank(rows[:-1],p)[0] for p in (p1,p2)]
        assert primes==[min(3*nx*ny,len(faces))]*2,(nx,ny,primes)
        mesh[str((nx,ny))]=[len(edges),len(faces),primes[0]]
    det=exact_det(rows)
    mods=[modrank(rows,p) for p in (p1,p2)]
    assert all(rank==18 and residue==det.numerator*pow(det.denominator,-1,p)%p for (rank,residue),p in zip(mods,(p1,p2)))
    def dimension(c):
        return prod(sum((j+1)**2 for j in range(d%2,d+1,2)) for d in c.values())
    large,lf=layout(2,3,6)
    paths=lf+[loop((0,0,0),[1,1,3,-1,-1,-3],6)]
    ld=Counter(e for row in paths for e,_ in row)
    def folded(e):
        k,d=e
        return (tuple((x if x!=5 else -1)%4 for x in k),d)
    newfield={e:point(1,folded(e)) for e in ld}
    newrows=[gradient(row,large,newfield) for row in paths]
    # Traversal can permute the 17 old rows.
    assert abs(exact_det(newrows))==abs(det)
    dim=max(dimension(ld),dimension(degree))
    haar=det*det/dim
    # The unwrapped layout has the most Wilson interactions; identifications only merge them.
    edges8,f8=layout(2,3,8)
    allpaths=f8+[loop((0,0,0),[1,1,3,-1,-1,-3],8)]
    supp=Counter(e for row in allpaths for e,_ in row)
    spatial=sum(any(e in supp for e,_ in loop(site,[i,j,-i,-j],8))
                for site in product(range(8),repeat=3) for i,j in ((1,2),(1,3),(2,3)))
    nplaquettes=spatial+2*len(supp)
    normsq=prod(sum(e in edges8 for e,_ in row) for row in f8)
    energy=sum(supp[e]*(supp[e]+2) for e in edges8)
    assert normsq==128 and energy==155 and len(supp)==len(ld)
    def payable(beta):
        rate=haar*F(4,11)**ceil(2*beta*nplaquettes)/(normsq*energy)
        floor=len(str(rate.numerator))-len(str(rate.denominator))-1
        while rate>F(10)**(floor+1):floor+=1
        assert F(10)**floor<rate<=F(10)**(floor+1)
        return floor
    return dict(face_jacobians=mesh,determinant=str(det),det_mod=mods,
        supporting_links=[len(degree),len(ld)],large_degree_counts=dict(sorted(Counter(ld.values()).items())),
        degree_counts=dict(sorted(Counter(degree.values()).items())),
        haar_bound=str(haar),basis_dimension=str(dim),wilson_terms_bound=nplaquettes,
        haar_cost_relative=normsq*energy,
        variance_strict_gt_power10={str(b):payable(b) for b in [F(2299188,10**6),F(2510363,10**6),F(3)]})
if __name__=='__main__':print(json.dumps(check(),indent=2,sort_keys=True))
