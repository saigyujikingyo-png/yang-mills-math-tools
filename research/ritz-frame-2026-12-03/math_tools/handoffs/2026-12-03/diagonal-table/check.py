"""Exact finite tests. No network, no simulation. --write updates report.json."""
from fractions import Fraction as Q
from math import factorial as fac
from itertools import product,combinations
from pathlib import Path
import re,sys,json,subprocess,hashlib
here=Path(__file__).resolve().parent
root=here.parents[3]
if not __debug__:raise ValueError("enable assertions")

def solve(A,B):
    n=len(A)
    C=[a[:]+b[:] for a,b in zip(A,B)]
    for i in range(n):
        p=C[i][i]
        assert p>0
        C[i]=[x/p for x in C[i]]
        for j in range(n):
            if j==i:continue
            C[j]=[x-C[j][i]*y for x,y in zip(C[j],C[i])]
    return [row[n:] for row in C]

def pd(M):
    while M:
        a=M[0][0]
        if a<=0:return False
        M=[[M[i][j]-M[i][0]*M[0][j]/a for j in range(1,len(M))] for i in range(1,len(M))]
    return True

def pencil(A,B):
    # outward enclosure with rational endpoints
    a,b=Q(0),Q(1)
    def ok(r):return pd([[r*x-y for x,y in zip(u,v)] for u,v in zip(A,B)])
    assert ok(b) and not ok(a)
    for _ in range(50):
        m=(a+b)/2
        if ok(m):b=m
        else:a=m
    return a,b

def physical():
    rows=0
    for k in range(1,6):
        for times in combinations([Q(1,7),Q(1,2),Q(4,5),Q(999,1000),Q(1),Q(21,20)],k):
            for alpha,t in product([2,4,8],[Q(0),Q(3,7)]):
                def G(a):return [[Q(fac(a-1))/(x+y+t)**a for y in times] for x in times]
                C,D=G(alpha),G(alpha+1)
                M=solve(D,C)
                tr=(2*sum(times)+k*t)/alpha
                assert sum(M[i][i] for i in range(k))==tr
                if k>1:assert pd([[tr*d-c for d,c in zip(u,v)] for u,v in zip(D,C)])
                rows+=1
    tight=[]
    for k,alpha in product(range(1,7),[2,4,8]):
        def G(t):
            return [[Q(fac(alpha+i+j-1),(2+t)**(alpha+i+j)) for i in range(k)] for j in range(k)]
        lo,hi=pencil(G(0),G(1))
        assert lo**k <= Q(2,3)**alpha
        if k>1:assert hi**k<=Q(2,3)**alpha
        assert 1-hi<=Q(alpha*(alpha+1),2*(k+alpha))
        assert Q(k,alpha)**2-Q(k*(k-1),alpha*(alpha+1))==Q(k*(k+alpha),alpha**2*(alpha+1))
        tight.append(dict(k=k,alpha=alpha,loss_min=[str(1-hi),str(1-lo)]))
    assert (1-Q(2368,10000))**3>Q(2,3)**2
    return dict(trace_tables=rows,confluent_L_equals_h=tight)

def local():
    # Disk measures paired with their conjugates, entirely rational.
    def mul(z,w):return (z[0]*w[0]-z[1]*w[1],z[1]*w[0]+z[0]*w[1])
    def power(z,i):
        w=(Q(1),Q(0))
        for _ in range(i):w=mul(w,z)
        return w
    def conj(z):return z[0],-z[1]
    atoms=[(Q(1,2),Q(1,3)),(Q(2,3),-Q(2,3)),(Q(1),Q(0)),(Q(3,5),Q(4,5))]
    def C(i,j):return sum(mul(power(z,i),conj(power(z,j)))[0] for z in atoms)
    indices=tuple(range(1,4))
    M={(i,j):C(i,j)-C(i,j+2) for i,j in product(indices,repeat=2)}
    W={(i,j):2*(C(i+j,0)-C(i+j,2)) for i,j in product(indices,repeat=2)}
    count=0
    for a,b,c in product(range(-3,4),repeat=3):
        p=[0,a,b,c]
        def form(m):return sum(p[i]*p[j]*m[i,j] for i,j in m)
        s=t=w=Q(0)
        for z in atoms:
            x,y=[sum(p[i]*power(z,i)[j] for i in indices) for j in range(2)]
            dx,dy=power(conj(z),2)
            t+=(x*x+y*y)*(1-dx)
            w+=2*mul(mul((x,y),(x,y)),(1-dx,-dy))[0]
            s+=x*x+y*y
        assert form(M)==t and form(W)==w and 8*t*s>=w*w
        assert 2*(a*a+b*b+c*c)-2*a*c>=a*a+b*b+c*c
        count+=1
    # These abstract disk tests concern the identities, not positivity of W.
    return count

def budgets():
    a=Q(5,2)+Q(3,44)
    g=(Q(1,6)-Q(3,44))**2
    rho=(Q(1,36)-Q(9,44**2))/86
    b=g**4*rho**12/(4*a**8)
    lam=2*(1-rho**4)*b/3
    delta=Q(1,2**422)
    assert b>Q(167,10**57) and b/16>Q(1,10**56)
    assert lam>Q(1116,10**58) and delta**2<lam**3/256
    assert lam**3/512>Q(271,10**170)
    gs=(Q(1,6)-Q(6,44))**2
    rs=(Q(1,36)-Q(36,44**2))/105
    r=gs**2*rs**10/(48*a**4)
    assert gs==Q(1,1089) and rs==Q(2,22869)
    assert r>Q(10568,10**54) and (r-delta)**2/2>Q(558,10**103)
    assert delta**2<=b/16 and (Q(94,100)-Q(1,2))**2/(2*Q(5,4)**2)>Q(1,32)
    return dict(relative_time=str(b),local_approximation=str(b/16),raw_response_scale=str(lam),
                simple_capture=str(lam**3/512),short_table_r=str(r),short_table_capture=str((r-delta)**2/2))

def main():
    data=dict(wilson=budgets(),checks_local=local(),physical=physical())
    if '--write' in sys.argv:(here/'report.json').write_text(json.dumps(data,indent=2)+'\n')
    assert data==json.loads((here/'report.json').read_text())
    if '--full' in sys.argv:
        for row in (here/'inputs.sha256').read_text().splitlines():
            h,name=row.split()
            assert hashlib.sha256((root/name).read_bytes()).hexdigest()==h,name
        for path in ['boost-prefix/check.py','corner-team/seed26-proof.py','corner-team/seed26-explore.py','corner-team/seed26-sources.py']:
            subprocess.run([sys.executable,'-B',str(here.parent/path)]+(['--full'] if path.startswith('boost') else []),cwd=root,check=True)
    if '--lean' in sys.argv:
        s=(here/'Table.lean').read_text()
        names=re.findall(r'^theorem (\w+)',s,re.M)
        assert len(names)==14
        s+='\n'+''.join('#print axioms DiagonalTable.'+x+'\n' for x in names)
        p=subprocess.run(['lean','-DwarningAsError=true','--stdin'],input=s,text=True,cwd=root/'math_tools/lean',capture_output=True)
        if p.returncode: raise RuntimeError(p.stdout+p.stderr)
        assert 'sorryAx' not in p.stdout and all('DiagonalTable.'+x in p.stdout for x in names)
        print(len(names),'Lean scalar declarations checked without sorryAx.')
    print(data['checks_local'],data['physical']['trace_tables'],len(data['physical']['confluent_L_equals_h']),'checks passed')
if __name__=='__main__':main()
