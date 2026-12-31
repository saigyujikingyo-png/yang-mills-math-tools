"""Exact finite checks for ThickArc294. No simulation of the Wilson field."""
from fractions import Fraction as Q
from itertools import product
from random import Random

def transpose(a):
    return [list(row) for row in zip(*a)]

def multiply(a,b):
    cols=transpose(b)
    return [[sum(x*y for x,y in zip(row,col)) for col in cols] for row in a]

def identity(n):
    return [[int(i==j) for j in range(n)] for i in range(n)]

def powers(a,k):
    stack=[identity(len(a))]
    for _ in range(k):
        stack.append(multiply(stack[-1],a))
    return stack

def trace(a):
    return sum(row[i] for i,row in enumerate(a))

def conj(u):
    s,x,y,z=u
    return (s,-x,-y,-z)

def left(u):
    s,x,y,z=u
    return [[s,-x,-y,-z],[x,s,-z,y],[y,z,s,-x],[z,-y,x,s]]

def times(u,v):
    return tuple(sum(x*y for x,y in zip(row,v)) for row in left(u))

def bridge_check():
    # A positive one-step transfer and twice a commuting, nontrivial projection.
    T=[[5,2,1],[2,5,1],[1,1,4]]
    P2=[[1,1,0],[1,1,0],[0,0,2]]
    assert multiply(T,P2)==multiply(P2,T)
    assert multiply(P2,P2)==[[2*x for x in row] for row in P2]
    N=23
    TP=powers(T,N)
    rem=[multiply(P2,t) for t in TP]
    den=trace(rem[N])
    rng=Random(2026123001)
    states=range(3)
    shifts=range(4)
    # Half-step factors are integral quaternions with common denominator five.
    def random_q():
        q=[4,0,0,0]
        q[rng.randrange(1,4)]=rng.choice([-3,3])
        return tuple(q)
    I={(i,j,u):random_q() for i,j,u in product(states,states,shifts)}
    D={k:(random_q() if rng.randrange(3)==0 else v) for k,v in I.items()}
    H={(i,u,j,v):random_q() for i,u,j,v in product(states,shifts,states,shifts)}
    for q in H.values():
        assert left(conj(q))==transpose(left(q))
    basis=list(product(states,shifts,range(4)))
    S=[[T[i][j]*left(H[i,u,j,v])[a][b] for j,v,b in basis] for i,u,a in basis]
    S2=multiply(S,transpose(S))
    assert S2!=multiply(transpose(S),S)
    full=powers(S2,7)
    def cap(A):
        return [[T[i][j]*left(A[i,j,u])[0][b] for j,u,b in basis] for i in states]
    caps=[cap(I),cap(D)]
    def moment(a,b,k):
        num=trace(multiply(multiply(multiply(caps[a],full[k]),transpose(caps[b])),
                           rem[N-2-2*k]))
        # Two caps, 2k half-steps and 2k+1 independent transverse states.
        return Q(num,den*5**(2*k+2)*4**(2*k+1))
    def direct(A,B):
        num=0
        for i,j,l,m,n in product(states,repeat=5):
            wt=T[i][j]*T[j][l]*T[l][m]*T[m][n]*rem[N-4][n][i]
            for u,v,w in product(shifts,repeat=3):
                a=times(A[i,j,u],H[j,u,l,v])
                b=times(B[n,m,w],H[m,w,l,v])
                num+=wt*sum(x*y for x,y in zip(a,b))
        return Q(num,den*5**4*4**3)
    for a,b in product(range(2),repeat=2):
        assert moment(a,b,1)==direct([I,D][a],[I,D][b])
    q=[[[moment(a,b,k) for k in range(8)] for b in range(2)] for a in range(2)]
    assert q[0][1]==q[1][0]
    ii,di,dd=q[0][0],q[1][0],q[1][1]
    diff=[c-2*b+a for a,b,c in zip(ii,di,dd)]
    for row in (ii,dd,diff):
        assert all(x>0 for x in row)
        assert all(b*b<=a*c for a,b,c in zip(row,row[1:],row[2:]))
    for k in range(1,5):
        assert ii[k]>=ii[1]*(ii[2]/ii[1])**(k-1)
        var=ii[2*k-1]-2*ii[k]+ii[1]
        cross=di[k]-ii[k]-(di[1]-ii[1])
        assert 0<=cross**2<=var*diff[1]
        assert dd[k]==dd[1]+ii[k]-ii[1]+2*cross+diff[k]-diff[1]
        assert dd[k]>=dd[1]+ii[k]-ii[1]-var-2*diff[1]
    print("bridge",len(basis),"states, direct",4*3**5*4**3,"terms, K=1..4",
          "delta(1)=%.8f"%float(diff[1]))

# Each segment is a direction and a closed box of positive-key starting sites.
# All other lattice coordinates vanish. Tubes are full four-dimensional sets.
def box(j,v,w):
    if v==w:
        return None
    lo=tuple(min(a,b) for a,b in zip(v,w))
    hi=tuple(max(a,b)-int(i==j) for i,(a,b) in enumerate(zip(v,w)))
    return j,lo,hi

def clip(seg,p,q):
    j,lo,hi=seg
    a=max(p,lo[j])
    b=min(q,hi[j])
    if a>b:
        return None
    return j,lo[:j]+(a,)+lo[j+1:],hi[:j]+(b,)+hi[j+1:]

def tube(seg,r):
    j,lo,hi=seg
    return j,tuple(x-r*int(i!=j) for i,x in enumerate(lo)),tuple(x+r*int(i!=j) for i,x in enumerate(hi))

def intersects(a,b,off=(0,0,0,0)):
    # Test whether p+off lies in b for some p in a.
    return all(x+t<=w and y+t>=z for x,y,z,w,t in zip(a[1],a[2],b[1],b[2],off))

def conflict(a,b):
    j,k=a[0],b[0]
    if j==k:
        if intersects(a,b):
            return True
        return any(intersects(a,b,tuple(s*int(i==l) for i in range(4)))
                   for l in range(4) if l!=j for s in (-1,1))
    return any(intersects(a,b,tuple(t*int(i==j)-s*int(i==k) for i in range(4)))
               for s,t in product((0,1),repeat=2))

def path(spec,H,back=False):
    z,w,Z,W,cut=spec
    if back:
        points=[(0,z,w,0),(cut,z,w,0),(cut,z,W,0),(cut,Z,W,0),(H,Z,W,0)]
        axes=(0,2,1,0)
    else:
        points=[(0,z,w,0),(cut,z,w,0),(cut,Z,w,0),(cut,Z,W,0),(H,Z,W,0)]
        axes=(0,1,2,0)
    return [s for j,a,b in zip(axes,points,points[1:]) if (s:=box(j,a,b))]

def selected(edges,cuts,H,r):
    margin=4*r+8
    chosen=[]
    for index,e in enumerate(edges):
        j,lo,hi=e
        bounds=([(a+margin,b-margin-1) for a,b in zip(cuts,cuts[1:])]
                if j==0 else [(lo[j]+margin,hi[j]-margin)])
        for p,q in bounds:
            inner=clip(e,p,q)
            if inner:
                chosen.append((index,tube(inner,r)))
    return chosen

def valid(edges,chosen):
    for i,(j,a) in enumerate(chosen):
        for k,e in enumerate(edges):
            if j!=k and e[0]==a[0] and intersects(a,e):
                return False
        for _,b in chosen[:i]:
            if conflict(a,b):
                return False
    return True

def near(a,b,r):
    return (abs(a[4]-b[4])<=4*r+10 or
        any(max(abs(a[i]-b[j]),abs(a[i+1]-b[j+1]))<=4*r+10
            for i,j in product((0,2),repeat=2)))

def geometry_check():
    r,H=1,144
    coords=(36,66,96)
    cuts=(48,72,96)
    paths=list(product(coords,coords,coords,coords,cuts))
    good=bad=0
    bydir=[0,0,0,0]
    for back in (False,True):
        table={spec:path(spec,H,back) for spec in paths}
        for a,b in product(paths,repeat=2):
            if near(a,b,r):
                bad+=1
                continue
            good+=1
            edges=table[a]+table[b]
            chosen=selected(edges,sorted([0,H,a[4],b[4]]),H,r)
            assert valid(edges,chosen)
            for _,s in chosen:
                bydir[s[0]]+=1
    assert all(x>0 for x in bydir[:3])
    # A four-sample comparison keeps both directions and a stationary offset.
    wide=[(45+40*i,45,45+40*i,85,100+30*i) for i in range(4)]
    assert all(not near(a,b,r) for i,a in enumerate(wide) for b in wide[:i])
    labels=sorted([0,300]+[s[4] for s in wide])
    edges=[e for s in wide for e in path(s,300)]
    assert valid(edges,selected(edges,labels,300,r))
    # A missed geometric collision would force two reads of the same active key.
    same=table[paths[-1]]*2
    assert not valid(same,selected(same,[0,cuts[-1],H],H,r))
    print("geometry",len(paths),"paths,",good,"good pairs,",bad,"exceptions, segments",bydir)

def scale_check():
    # Successive stages use different widths. Both transverse axes update.
    checks=0
    for r,R,reverse in product((1,2),(3,5),(False,True)):
        H=192
        W=384
        stage1=[(20,20,80,80,70),(60,60,120,120,120)]
        stage2=[(80,80,180,180,130),(120,120,220,220,240)]
        one=[e for p in stage1 for e in path(p,H)]
        two=[e for p in stage2 for e in path(p,W,reverse)]
        active1=selected(one,[0,70,120,H],H,r)
        active2=selected(two,[0,130,240,W],W,R)
        def move(e):
            j,a,b=e
            return j,(a[0]+H,)+a[1:],(b[0]+H,)+b[1:]
        edges=one+[move(e) for e in two]
        choice=active1+[(len(one)+i,move(e)) for i,e in active2]
        assert valid(edges,choice)
        checks+=1
    # M1 has no independence assumption. Check clipping and the loss bound
    # for every ordered four-step configuration on a rational grid.
    z=Q(5,6)
    count=0
    for row in product((Q(i,6) for i in range(7)),repeat=4):
        clipprod=raw=Q(1)
        mass=excess=Q(0)
        for x in row:
            raw*=x
            clipprod*=min(x,z)
            mass+=max(0,1-x/z)
            excess+=max(0,x-z)
        assert 0<=raw-clipprod<=excess
        assert mass<=sum(1-x for x in row)
        assert mass/(1+mass)<=1-clipprod/z**4
        count+=1
    print("adjacent widths",checks,"clipping",count)

if __name__=="__main__":
    bridge_check()
    geometry_check()
    scale_check()
