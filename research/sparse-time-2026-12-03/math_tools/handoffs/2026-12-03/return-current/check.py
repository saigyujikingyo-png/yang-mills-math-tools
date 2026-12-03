"""Exact finite controls. No sampling, networking, or assertions about unknown Wilson moments."""
from fractions import Fraction as F
from itertools import product,combinations
from math import prod,comb
from pathlib import Path
import subprocess,json,sys,re,hashlib
here=Path(__file__).resolve().parent
root=here.parents[3]
if not __debug__:raise ValueError("assertions required")

def dot(x,y):return sum(a*b for a,b in zip(x,y))
def mv(A,x):return [dot(r,x) for r in A]
def mul(x,y):return [a*b for a,b in zip(x,y)]
def minus(x,y):return [a-b for a,b in zip(x,y)]
def solve(A,c):
    n=len(A)
    W=[[F(x) for x in r]+[F(y)] for r,y in zip(A,c)]
    for j in range(n):
        k=next(i for i in range(j,n) if W[i][j])
        W[j],W[k]=W[k],W[j]
        W[j]=[x/W[j][j] for x in W[j]]
        for i in range(n):
            if i!=j:W[i]=[x-W[i][j]*y for x,y in zip(W[i],W[j])]
    return [r[-1] for r in W]

def discrete():
    # Two coupled binary spins in time. Strictly positive kernel, varying slice potential.
    states=list(product((-1,1),repeat=2))
    I=range(4)
    L=[[prod(1+F(a*b,q) for a,b,q in zip(s,t,(2,3))) for s in states] for t in states]
    K=[[dot(r,l)/4 for r in L] for l in L]
    w=[2,5,3,7]
    z=mv(K,w)
    P=[[K[i][j]*w[j]/z[i] for j in I] for i in I]
    pi=[a/sum(mul(z,w)) for a in mul(z,w)]
    assert all(pi[i]*P[i][j]==pi[j]*P[j][i] for i in I for j in I)
    def ip(x,y):return dot(pi,mul(x,y))
    hs=[[s[0] for s in states],[s[1] for s in states],[s[0]*s[1] for s in states]]
    def trial(h):
        G=[]
        for i in I:
            p=[K[i][j]*w[j]/z[j] for j in I]
            g=solve(K,mul(h,mv(K,p)))
            G.append([g[j]/p[j] for j in I])
            for k in I:
                assert sum(p[j]*K[j][k]*(G[i][j]-h[k]) for j in I)==0
        return [[[G[i][j]-h[k] for k in I] for j in I] for i in I]
    Ds=[trial(h) for h in hs]
    def total(fun):
        return sum(pi[j]*P[j][i]*P[j][k]*fun(i,j,k) for i,j,k in product(I,repeat=3))
    C=lambda f:[dot(mul(w,l),f)/sum(mul(w,l)) for l in L]
    B=[[[L[i][g]*L[j][g]/(4*K[i][j]) for g in I] for j in I] for i in I]
    A=[[solve(B[i],h) for i in I] for h in hs]
    W=[[[[a[i][g]-h[j] for g in I] for j in I] for i in I] for h,a in zip(hs,A)]
    for l,D in enumerate(Ds):
        for m,E in enumerate(Ds):
            lag=sum(pi[i]*P[i][j]*P[j][k]*P[k][r]*D[i][j][k]*E[j][k][r]
                    for i,j,k,r in product(I,repeat=4))
            assert lag==-ip(hs[l],minus(solve(P,hs[m]),mv(P,hs[m])))
            cond=total(lambda i,j,k: D[i][j][k]*E[i][j][k])
            proj=total(lambda i,j,k: sum(P[j][r]*D[i][j][r] for r in I)*E[i][j][k])
            assert cond-proj==ip(hs[l],hs[m])-ip(mv(P,hs[l]),mv(P,hs[m]))
    count=0
    for v in hs:
        f=v
        for n in range(1,11):
            prev=f
            f=mv(P,f)
            cf=C(f)
            for h,D,T in zip(hs,Ds,W):
                assert total(lambda i,j,k:D[i][j][k]*f[j])==ip(h,minus(prev,mv(P,f)))
                assert sum(pi[i]*P[i][j]*dot(B[i][j],mul(T[i][j],cf)) for i,j in product(I,repeat=2))==ip(h,minus(f,mv(P,f)))
                count+=1
    return dict(response_pairs=count,time_cost_pairs=9,conditional_zero=48)

def spectral():
    rows=0
    ex=[]
    for atoms in [[(F(1,2),F(1,3)),(F(3,4),F(2,3))],
                  [(F(1,2),F(1,2)),(F(3,4),F(1,2)),(F(1),F(1,10**50))],
                  [(F(0),F(1)),(F(1,5),F(3)),(F(89,100),F(1)),(F(9,10),F(1,10**35))]]:
        def c(j):return sum(p*x**j for x,p in atoms)
        for n in list(range(2,15))+[30,101]:
            rho=c(2*n+1)/c(2*n)
            w=c(2*n+2)-rho*c(2*n+1)
            assert w*c(2*n)==sum(p*q*(x*y)**(2*n)*(x-y)**2 for (x,p),(y,q) in combinations(atoms,2))
            for m in [1,2]:
                j=n+1-m
                d=rho*(c(j)-c(j+m))-(c(j+1)-c(j+1+m))
                assert d>0 and d*c(2*n)==sum(p*q*(x-y)*(x**(2*n)*y**j*(1-y**m)-y**(2*n)*x**j*(1-x**m))
                                                   for (y,q),(x,p) in combinations(atoms,2))
                rows+=1
    c=lambda n:F(1,comb(n+6,6))
    for n in [2,8,32,128,512]:
        ex.append(str((c(n-1)-c(n+1))**2/(c(2*n)-c(2*n+2))))
    return dict(residual=rows,gapless_squared_response_per_loss=ex)

def cost():
    n=0
    for beta in [F(2299188,10**6),F(2510363,10**6)]+[2+F(j,8) for j in range(801)]:
        lam=(beta-F(3,2))/(beta+2)
        common=16*beta*(1-2*lam*(1-F(3,2)/beta)+lam**2)+32*lam**2
        assert common==80-F(196)/(beta+2)
        for w in (False,True):
            b=92 if w else 104
            q=common+sum(F(comb(4,r)*4**(r-1),r if w else 1)*beta**(2-r) for r in (2,3,4))
            x=beta-2
            assert (b-q)*(beta+2)*beta**2==((524*x*x+1920*x+1648)/3 if w else 132*x*x+336*x+16)
            assert q<=b
            n+=1
    return dict(radial=n,weighted=92,block=104)

def main():
    report=dict(discrete=discrete(),spectral=spectral(),cost=cost())
    if '--write' in sys.argv:(here/'report.json').write_text(json.dumps(report,indent=2)+'\n')
    assert json.loads((here/'report.json').read_text())==report
    if '--full' in sys.argv:
        for line in (here/'inputs.sha256').read_text().splitlines():
            h,p=line.split()
            assert hashlib.sha256((root/p).read_bytes()).hexdigest()==h,p
        for path in ['propagated-cut/check.py','corner-team/seed22-proof.py','corner-team/seed22-explore.py','corner-team/seed22-sources.py']:
            subprocess.run([sys.executable,'-B',str(here.parent/path)]+(['--full'] if path.startswith('propagated') else []),cwd=root,check=True)
    if '--lean' in sys.argv:
        s=(here/'Current.lean').read_text()
        names=re.findall(r'^theorem (\w+)',s,re.M)
        assert len(names)>=10
        s+='\n'+''.join('#print axioms Current.'+x+'\n' for x in names)
        p=subprocess.run(['lean','-DwarningAsError=true','--stdin'],input=s,text=True,cwd=root/'math_tools/lean',capture_output=True)
        if p.returncode:raise RuntimeError(p.stdout+p.stderr)
        assert 'sorryAx' not in p.stdout and all('Current.'+x in p.stdout for x in names)
        print(len(names),'Lean scalar declarations checked without sorryAx.')
    print(report)
if __name__=='__main__':main()
