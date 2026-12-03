"""Finite rational audits for the local pullback and time prediction. No Monte Carlo."""
from fractions import Fraction as F
from itertools import product
from math import factorial,isqrt,comb
from pathlib import Path
import hashlib,json,re,subprocess,sys
here=Path(__file__).resolve().parent
root=here.parents[3]
if not __debug__:raise ValueError('assertions required')

def dot(x,y):return sum(a*b for a,b in zip(x,y))
def mv(A,x):return [dot(r,x) for r in A]
def sub(x,y):return [a-b for a,b in zip(x,y)]
def solve(A,y):
    a=[list(map(F,r))+[F(b)] for r,b in zip(A,y)]
    for i in range(len(a)):
        p=a[i][i]
        assert p>0
        a[i]=[x/p for x in a[i]]
        for j,r in enumerate(a):
            if i!=j:a[j]=[x-r[i]*z for x,z in zip(r,a[i])]
    return [r[-1] for r in a]

def precision():
    rows=0
    sharp=[]
    for k,atoms in enumerate([[(F(4,5),F(1))],[(F(0),F(1,2)),(F(4,5),F(1,2))],
            [(F(1,8),F(1,6)),(F(5,11),F(1,2)),(F(9,10),F(1,3))],
            [(F(i,10),F(1,9)) for i in range(9)]]):
        c=[sum(w*x**j for x,w in atoms) for j in range(17)]
        m=sum(w*(1-x)/(1+x) for x,w in atoms)
        M=sum(w*(1+x)/(1-x) for x,w in atoms)
        for n in range(1,17):
            d=c[1:n]
            A=[[c[abs(j-i)] for i in range(n-1)] for j in range(n-1)]
            a=solve(A,d)
            assert all(x>=0 for x in a)
            gamma=c[n]-dot(a,d[::-1])
            assert 0<=gamma<=c[n]
            if k==0 and n>1:assert gamma==0
            if k==1:
                assert m==F(5,9) and M==5 and ((1-F(4,5))/(1+F(4,5)))**2==m/M*F(1,9)
                assert gamma>=m*m*F(3,5)*F(1,2)**n
                if n in (1,2,4,8,16):sharp.append([n,str(gamma),str(gamma*2**n)])
            for u in [a,d,[F((j%5)-2,11) for j in range(n-1)]]:
                l=sub(d,mv(A,u))
                e=[(x+y)/2 for x,y in zip(l,l[::-1])]
                o=[(x-y)/2 for x,y in zip(l,l[::-1])]
                trial=c[n]-2*dot(u,d[::-1])+dot(u[::-1],mv(A,u))
                assert gamma==trial-dot(e,solve(A,e))+dot(o,solve(A,o))
                assert trial-dot(e,e)/m+dot(o,o)/M<=gamma<=trial-dot(e,e)/M+dot(o,o)/m
                rows+=1
    return dict(rows=rows,two_atom_gamma_scaled=sharp)

def discrete():
    # K is a product interaction. Same-slice weight u/(K u) makes the
    # stationary chain rational while keeping the spatial spins coupled.
    states=list(product([-1,1],repeat=2))
    K=[[F(3)**sum(i==j for i,j in zip(x,y)) for x in states] for y in states]
    u=[F(3 if i==j else 2) for i,j in states]
    z=mv(K,u)
    w=[a/b for a,b in zip(u,z)]
    P=[[k*b/a for k,b in zip(row,u)] for a,row in zip(z,K)]
    pi=[a*b/dot(z,u) for a,b in zip(z,u)]
    v=[F(i) for i,j in states]
    assert all(pi[i]*P[i][j]==pi[j]*P[j][i] for i,j in product(range(4),repeat=2))
    powers=[v]
    for _ in range(6):powers.append(mv(P,powers[-1]))
    c=[dot(pi,[a*b for a,b in zip(v,g)]) for g in powers]
    idx=range(4)
    H=[[v[y] for y in idx] for x in idx]
    count=0
    for step in range(1,4):
        G=[]
        for r in idx:
            p=[K[r][x]*w[x] for x in idx]
            a=[sum(p[x]*K[x][y]*H[x][y] for x in idx) for y in idx]
            g=[q/h for q,h in zip(solve(K,a),p)]
            G.append(g)
            for y in idx:
                assert sum(p[x]*K[x][y]*(g[x]-H[x][y]) for x in idx)==0
                count+=1
        H=G
        for i in range(step,6):
            assert sum(pi[r]*P[r][x]*G[r][x]*powers[i][x] for r,x in product(idx,repeat=2))==c[i-step]
    A,B=powers[1:3]
    gram=[]
    for r in idx:
        a,b=dot(P[r],A),dot(P[r],B)
        U,V=[x-a for x in A],[x-b for x in B]
        form=lambda x,y:dot(P[r],[s*t for s,t in zip(x,y)])
        det=form(U,U)*form(V,V)-form(U,V)**2
        assert det>0
        gram.append(str(det))
    # Only two odd dimensions remain. A third time column must be dependent.
    A=[[c[i+j] for j in range(3)] for i in range(3)]
    coef=solve([row[:2] for row in A[:2]],[row[2] for row in A[:2]])
    assert all(dot(coef,row[:2])==row[2] for row in A)
    return dict(conditional_integrals=count,conditional_determinants=gram,
                third_column_coefficients=list(map(str,coef)),moments=list(map(str,c)))

def faces():
    O=(0,0,0,0)
    def add(a,i,s=1):return tuple(x+s*(j==i) for j,x in enumerate(a))
    def sq(x,i,j):return {(x,i),(x,j),(add(x,j),i),(add(x,i),j)}
    def D(x):return {(add(x,2),0),(x,1)}
    def V(x):return sq(x,0,2)|sq(x,1,2)
    def neighbors(S,dim):
        out=set()
        for x,i in S:
            for j in range(dim):
                if i!=j:out|=sq(x,i,j)|sq(add(x,j,-1),i,j)
        return out
    assert len(V(O))==7
    ans=[]
    for dim in (3,4):
        z=neighbors(D(O),dim)-D(O)
        L=[x for x in product(range(-2,3),repeat=4) if D(x)&z]
        assert len(L)==2*dim+6
        for x in L:assert (x[0]-x[1]+x[2]+x[3])%4
        for p in (4,5,6):
            mod=lambda e:(tuple(i%p for i in e[0]),e[1])
            for x in product(range(p),repeat=4):
                use=len({mod(e) for e in V(x)}&D(O))
                assert use==2*(x==O)+(x in [(0,0,1,0),(0,0,p-1,0)])
        ans.append(len(L))
    F0=V(O)
    sizes=[]
    for j in range(9):
        sizes.append(len(F0))
        F0=neighbors(F0,3)
    return dict(alt_conflicts=ans,block_edges=sizes)

def cut():
    n=192
    # e<2.72 by positive series and ratio. No floating constants.
    e=F(68,25)
    assert sum(F(1,factorial(i)) for i in range(12))+F(13,12*factorial(12))<e
    b=F(1,4*(isqrt(n-1)+1))/e**64
    error=n*e**160/4**n
    assert error/b<F(1,4*10**9)
    assert (F(1,2)+F(1,8))/2+F(1,8)<F(1,2)
    # Rodrigues polynomial norm bound and the jump term at small orders.
    for m in range(1,17):
        for u in [F(-1,3),F(0),F(2,5)]:
            P=[comb(m-1,k)*(-u)**(m-1-k) for k in range(m)]
            for j in range(m):
                T=[F(0)]*(len(P)+1)
                for k,a in enumerate(P):
                    if k:T[k-1]+=a*k
                    T[k+1]-=a*(k+2*m+1-2*j)
                P=T
            assert sum(map(abs,P))<=2**(m-1)*(4*m-1)**m
            # For u=0 the integral of t^(2j+1)*sqrt(1-t^2) over [0,1]
            # starts at 1/3 and has ratio 2j/(2j+3).
            if not u:
                integ=F(0)
                moment=F(1,3)
                for k in range(1,len(P),2):
                    integ-=P[k]*moment/factorial(m-1)
                    moment*=F(k+1,k+4)
                assert integ==1
    return dict(order=n,relative_error_upper_num_1e20=(10**20*error//b)+1)

def det(A):
    a=[list(map(F,row)) for row in A]
    out=F(1)
    for i in range(len(a)):
        if not a[i][i]:
            r=next((j for j in range(i+1,len(a)) if a[j][i]),None)
            if r is None:return F(0)
            a[i],a[r]=a[r],a[i]
            out=-out
        out*=a[i][i]
        for j in range(i+1,len(a)):
            t=a[j][i]/a[i][i]
            a[j]=[u-t*v for u,v in zip(a[j],a[i])]
    return out

def half():
    from itertools import combinations
    from math import prod
    nodes=[F(0),F(1,7),F(2,7),F(1,2),F(4,5),F(9,10),F(1)]
    rows=0
    for shift in range(4):
        w=[F(i+1+shift) for i in range(len(nodes))]
        w=[v/sum(w) for v in w]
        c=[sum(a*x**i for x,a in zip(nodes,w)) for i in range(20)]
        for n in range(1,11):
            k=(n+1)//2
            l=n-k+1
            mat=[[c[i-j]-c[i+j] for i in range(l,n+1)] for j in range(1,k+1)]
            ans=F(0)
            for subset in combinations(range(len(nodes)),k):
                X=[nodes[i] for i in subset]
                ans+=prod(w[i] for i in subset)*prod(x**(l-k)*(1-x*x) for x in X)*prod(
                    (x-y)**2*(1-x*y) for x,y in combinations(X,2))
            H=[[sum(a*x**(i+j+2)*(1-x*x)**k for x,a in zip(nodes,w))
                for i in range(k)] for j in range(k)]
            assert abs(det(mat))==ans and ans>=det(H)>0
            rows+=1
    X=[F(1,5),F(7,20),F(11,20),F(7,10)]
    t=F(1,100)
    assert all(0<x+t/x<1 for x in X)
    D=det([[1,1/x,x,x*x] for x in X])
    a,b=[det([[1,x+t/x,x+s/x,(x+t/x)*(x+s/x)] for x in X]) for s in (0,1)]
    assert a==t*D and b==(t-1)*(1-t/prod(X))*D and a*b<0
    return dict(rows=rows,compression_signs=[str(a),str(b)])

def continuous():
    c=lambda j:F(1,comb(j+6,6))
    for n in range(13):
        assert det([[c(i+j)-c(i+j+2) for i in range(n+1)] for j in range(n+1)])>0
    loss=[]
    for n in (1,10,100,1000,10**6):
        a=1-c(2*n+2)/c(2*n)
        assert a==1-F((2*n+1)*(2*n+2),(2*n+7)*(2*n+8))
        loss.append(str(a))
    assert 6*(F(1,5)+F(1,30))==F(7,5)
    return dict(minors=13,relative_losses=loss)

def old_symbol():
    n=100
    l=F(1,1024)
    # The analytic disk uses exp(17/16) <= 3*16/15.
    assert (1+F(1,256))*3*F(16,15)<4
    # sin(theta)*cos(theta)^j has frequency at most j+1.
    a={1:F(1)}
    for j in range(n-1):
        assert max(a)==j+1 and n not in a
        b={}
        for k,v in a.items():
            for t in [k-1,k+1]:
                if t:b[t]=b.get(t,F(0))+v/2
        a=b
    assert n in a
    sign=lambda k:1 if k%4==1 else -1
    main=(F(sign(n+1),n+1)-F(sign(n-1),n-1))/2
    assert main==F(100,9999)
    bias=8*l*3**16*F(1,64)**99/(1-F(1,64))
    mass=l/3**16*(main-F(4,4095))
    assert bias<F('1e-160') and mass>F('1e-13')
    assert F('1e-139')+(F('1e-139')+4*F('1e-160'))/F('1e-13')<F('1e-125')
    eps=F('5e-8')
    assert F('2e-7')*(1-eps)-2*eps>F('9e-8')
    return dict(cut_order=n,vanishing_degrees=n-1,positive_half=str(main),
                symbol_gain_lower='1e-278')

def run():
    result=dict(precision=precision(),discrete=discrete(),faces=faces(),cut=cut(),half=half(),continuous=continuous(),old_symbol=old_symbol())
    if '--write' in sys.argv:(here/'report.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result)
    assert result==json.loads((here/'report.json').read_text())
    if '--full' in sys.argv:
        for line in (here/'inputs.sha256').read_text().splitlines():
            h,p=line.split()
            assert hashlib.sha256((root/p).read_bytes()).hexdigest()==h,p
        for name in ['spectral-cut/check.py','corner-team/seed21-proof.py','corner-team/seed21-explore.py','corner-team/seed21-sources.py']:
            subprocess.run([sys.executable,'-B',str(here.parent/name)]+(['--full'] if name.startswith("spectral") else []),cwd=root,check=True)
    if '--lean' in sys.argv:
        s=(here/'PropagatedCut.lean').read_text()
        names=re.findall(r'^theorem (\w+)',s,re.M)
        assert len(names)>=12
        s+='\n'+''.join('#print axioms PropagatedCut.'+x+'\n' for x in names)
        p=subprocess.run(['lean','-DwarningAsError=true','--stdin'],input=s,text=True,cwd=root/'math_tools/lean',capture_output=True)
        if p.returncode:raise RuntimeError(p.stdout+p.stderr)
        assert 'sorryAx' not in p.stdout and all('PropagatedCut.'+x in p.stdout for x in names)
        print(len(names),'Lean scalar declarations checked without sorryAx.')
if __name__=='__main__':run()
