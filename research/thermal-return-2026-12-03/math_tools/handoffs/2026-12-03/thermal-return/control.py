"""Independent exact finite tests, plus separately labelled archived diagnostics."""
from fractions import Fraction as Q
from pathlib import Path
from itertools import product
from random import Random
import hashlib, json, math
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]

def test_matrix(seed):
    # Repeated characters of (Z/2)^2, complex phases unnecessary in this fixture.
    rnd=Random(seed); d=5+seed%3; n=12+4*(seed%2); m=2+2*(seed%2); r=1+seed%2
    h=n//2-2*r; t=2*m
    idx=range(d); G=range(4); X=[0,1,3]
    q=[Q(1)]+[Q(rnd.randint(1,8),9) for _ in range(d-1)]
    char=[(i+seed*i*i)%4 for i in idx]
    A=[[Q(rnd.randint(-3,3),5) for _ in idx] for j in idx]
    phase=lambda c,x:(-1)**((c&x).bit_count())
    def M(fun):return [[fun(i,j) for j in idx] for i in idx]
    def tr(a):return sum(a[i][i] for i in idx)
    def mm(a,b):return M(lambda i,j:sum(a[i][k]*b[k][j] for k in idx))
    def tp(a):return M(lambda i,j:a[j][i])
    def shifted(a,x):return M(lambda i,j:a[i][j]*phase(char[i]^char[j],x))
    def diag(k,c=None):return M(lambda i,j:q[i]**k if i==j and (c is None or char[i]==c) else 0)
    def avg(ms):return M(lambda i,j:sum(a[i][j] for a in ms)/len(ms))
    Z=lambda k:sum(x**k for x in q)
    z=Z(n); E=lambda i,j:q[i]**(n-2*r)*A[j][i]**2/z
    gram=Q(); bb=Q(); xmass=Q(); bceil=Q()
    mat=[shifted(A,x) for x in X]; C=[]
    for c in G:
        R=avg([mm(mm(a,diag(h,c)),tp(a)) for a in mat])
        gram+=tr(mm(R,R))/z
        lhs=tr(mm(diag(m),R))
        rhs=sum(q[i]**h*q[j]**m*A[j][i]**2 for i in idx if char[i]==c for j in idx)
        assert lhs==rhs
        bb+=lhs**2/(z*Z(t))
        xc=sum((q[i]**n/z)**2/(q[i]**t/Z(t)) for i in idx if char[i]==c)
        assert xc==tr(diag(2*n-t,c))*Z(t)/z**2
        C.append(xc); xmass+=xc
    assert bb<=gram and xmass==Z(t)*Z(2*n-t)/z**2>=1
    exact=Q(); smooth=Q(); four=Q()
    for ax in mat:
        for ay in mat:
            B=mm(tp(ay),ax)
            for i,j in product(idx,repeat=2):
                w=(q[i]*q[j])**h*B[i][j]**2
                if char[i]==char[j]:exact+=w
                smooth+=w*Q(sum(phase(char[i]^char[j],u) for u in X),len(X))**2
            # Explicit four bands and two true arcs. The signed displacements
            # are averaged with their overlap counts, not uniformly.
            for u,v in product(X,repeat=2):
                four+=tr(mm(mm(diag(h),shifted(tp(B),u^v)),mm(diag(h),B)))
    assert exact==gram*len(X)**2*z and exact<=smooth==four/len(X)**2
    D=lambda k:sum(E(i,j)*(q[j]/q[i])**k for i in idx for j in idx)
    B0=mm(tp(A),A)
    F=tr(mm(diag(n-4*r),mm(B0,B0)))/z
    def upper_sqrt(x):
        z=math.isqrt(x.numerator*10**80//x.denominator)
        return Q(z+(Q(z,10**40)**2<x),10**40)
    bceil=sum(upper_sqrt(x) for x in C)**2
    assert D(m//2)**4<=F*gram*bceil
    assert D(1)**2<=D(0)*D(2)
    # Hellinger defects, with all factors rational after squaring.
    b=(n-t)//2
    defect=1-Z(n-b)**2/(z*Z(t))
    phi=[1-Z(n-b)/Z(t)*a**(-b) for a in q]
    assert sum(q[i]**n*phi[i]**2 for i in idx)==defect*z
    assert 0<=defect<=1-1/xmass
    for i,j in product(idx,repeat=2):
        assert phi[i]-(q[j]/q[i])**b*phi[j]==1-(q[j]/q[i])**b
    for ci in ({0,1,2,3},{0},{1,2}):
        band=sum(E(i,j) for i in idx for j in idx if char[i] in ci and Q(1,2)<=q[j]/q[i]<=Q(4,5))
        # a <= sqrt(b)+sqrt(c) iff a²<=b+c or (a²-b-c)²<=4bc for a>=0.
        a=band*(1-Q(4,5)**b); f=F*defect; g=2**t*len(ci)*gram*defect
        assert a*a<=f+g or (a*a-f-g)**2<=4*f*g
    ratios=[Q(1,2),Q(2,3),Q(1),Q(5,4)]
    for x in ratios:
        nu=sum(E(i,j) for i in idx for j in idx if q[j]>=x*q[i])
        assert nu**4*x**t<=F*gram*bceil
    return int(smooth>exact),int(any(q[j]>q[i] and E(i,j)>0 for i in idx for j in idx))

def chord():
    # Positive symmetric translation kernel on Z/3, with no spectral truncation.
    def conv(a,b):return [sum(a[x]*b[(j-x)%3] for x in range(3)) for j in range(3)]
    tests=0
    for u in [Q(1,8),Q(7,15),Q(19,20)]:
        rows=[[Q(1),Q(0),Q(0)]]
        for _ in range(64):rows.append(conv(rows[-1],[(1+2*u)/3,(1-u)/3,(1-u)/3]))
        for n,m in [(6,2),(12,4),(24,2),(32,8)]:
            k=rows[m]; l=rows[n-m]
            w=[x*x/rows[2*m][0] for x in k]
            Y=[a/b for a,b in zip(l,k)]
            avg=lambda y:sum(a*b for a,b in zip(w,y))
            assert avg(Y)==rows[n][0]/rows[2*m][0]
            long=rows[n//2]
            P=[v*v/rows[n][0] for v in long]
            A=sum((p-q)**2/(p+q) for p,q in zip(P,w))/2
            gain=sum(a*b for a,b in zip(long,k))
            assert gain==rows[n//2+m][0]
            defect=1-gain**2/(rows[n][0]*rows[2*m][0])
            assert A<=defect<=2*A-A*A
            for z in range(3):
                ys=[l[(i+z)%3]/k[i] for i in range(3)]
                assert avg(ys)/avg(Y)==rows[n][z]/rows[n][0]
                assert avg([a*b for a,b in zip(Y,ys)])/avg(Y)**2==rows[2*n-2*m][z]*rows[2*m][0]/rows[n][0]**2
                tests+=1
    return tests

def geometry():
    # Exact single-coordinate counts for R. Three independent coordinates.
    out={}
    for M in (2,3,4,8,16,32,64,128):
        counts=[0]*M
        for u,z in product(range(1-M,M),repeat=2):
            counts[min(abs(u),abs(z),abs(u+z))]+=(M-abs(u))*(M-abs(z))
        total=0; y=Q()
        for j,k in enumerate(counts):
            old=total; total+=k
            assert total<=3*(2*j+1)*M**3
            y+=Q(total**3-old**3,M**12*(1+j)**4)
        assert total==M**4 and y*M**3<=1728
        out[M]=float(y*M**3)
    return out

def spectator():
    out=[]
    for P in (8,16,32,64,128):
        m=P.bit_length()-1; t=2*m; M=2**P
        # Dimension W=M times (P^5+P^3). P^5 M fixed letters and M regular orbits.
        W=M*(P**5+P**3); x=1-Q(1,P**2)
        Z=lambda n:1+(W-1)*x**n
        X=Z(t)*Z(2*P-t)/Z(P)**2
        zero=lambda n:1+((P**5+1)*M-1)*x**n
        assert 1<=X<=1/x**(2*P) and 1-zero(P)/Z(P)<Q(1,P**2)
        assert Z(2*t)/Z(t)**2<=Q(4,W)
        out.append([P,float(X),float(1-zero(P)/Z(P)),float(Z(2*t)/Z(t)**2)])
    return out

def archived():
    p=ROOT/'scalar'
    def read(rel):
        src=p/rel
        return json.loads(src.read_text())
    data=read('mixed_deep_circle_calibration_data/n8.json')
    assert (data['beta'],data['N'],data['L'],data['displacement'])==(2.510363,8,6,2)
    u,v=(math.exp(r['log_ratio']) for r in data['paths'])
    assert 1-u*v>2*(1-u)
    old=read('mixed_wilson_measure_data/refine-t6.json')
    ax=old['paths'][0]
    assert (ax['L'],ax['T'],ax['beta'],ax['shift'])==(6,6,2.510363,2)
    delta=-math.expm1(ax['log_ratio'])
    ek=2*(1-u); g=(1,6,12,8)
    def cost(x):return (1+x*ek)*sum(gi/(1+x*k) for k,gi in enumerate(g))
    a=min(range(10001),key=lambda i:cost(i/100))
    res={'N6_delta':delta,'axis':u,'face':u*v,'face_defect_minus_twice_axis':1-u*v-2*(1-u),
         'axis_only_ruler':a/100,'axis_only_factor':cost(a/100),'separate_runs':{}}
    for j in ('combined','extended','extended-repeat'):
        f=read('mixed_center_curvature_data/'+j+'.json')
        assert f['target']=='log(Z4 Z8 / Z6^2)' and float(f['parameters']['beta'])==2.510363 and int(f['parameters']['L'])==6
        X=math.exp(f['c0'])
        res['separate_runs'][j]=dict(X=X,D8=1-1/X,D8_times_shift=(1-1/X)*(1/9+1-u)**1.5,J=X*(1/9+delta)**1.5,axis_proxy=X*cost(a/100),round_trips=f['round_trips_each_ladder'])
    return res

def data():
    rows=[test_matrix(i) for i in range(48)]
    return {'matrix_count':len(rows),'strict_and_reverse':list(map(sum,zip(*rows))),
         'chord_tests':chord(),'geometry':geometry(),'spectator':spectator(),'archive_point_diagnostics':archived()}

if __name__=='__main__':print(json.dumps(data(),indent=2))

