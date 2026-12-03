"""Finite exact checks for the joint face polynomials, not a formal proof of the bounds."""
from fractions import Fraction as Q
from pathlib import Path
from math import factorial, prod
import sys, json, hashlib, re, subprocess
from itertools import product
here=Path(__file__).resolve().parent
root=here.parents[3]
if not __debug__:
    raise ValueError("Assertions required")

def add(*seqs):
    out={}
    for d in seqs:
        for k,v in d.items():
            out[k]=out.get(k,0)+v
    return {k:v for k,v in out.items() if v}
def shift(d,a,b,v=1):
    return {(i+a,j+b):v*c for (i,j),c in d.items() if c*v}
def diff(d):
    return {(i,j-1):j*c for (i,j),c in d.items() if j}
def dm(d):
    return add(diff(d),shift(d,0,0,-1))
def lam(j):
    return j*(j+2)
def lap(d):
    return add(diff(diff(d)),{k:-lam(k[1])*v for k,v in d.items()})
def tower():
    chi=[{(0,0):1},{(0,1):2}]
    G=[{(0,0):1}]
    for j in range(1,15):
        chi.append(add(shift(chi[-1],0,1,2),shift(chi[-2],0,0,-1)))
        a=dm(G[-1])
        G.append(add(shift(dm(a),0,1,2),shift(dm(a),1,2,-1),
                     shift(a,0,0,3),shift(a,1,1,-3)))
        assert all(i<=j and k<=j+i for i,k in G[-1])
        assert G[-1][0,j]==2**j and G[-1][j,2*j]==(-1)**j
        assert sum(chi[j].values())==j+1
        for r in range(0,j+1):
            p={(0,0):1}
            for _ in range(r):
                p=add(p,shift(p,0,1,-1))
            for l in range(j):
                p=add(lap(p),shift(p,0,0,lam(l)))
            n=prod(lam(j)-lam(l) for l in range(j))
            assert p==(shift(chi[j],0,0,Q(n,2**j)) if r==j else {})
            assert n*(j+1)==factorial(2*j+1)
    assert G[1]=={(0,1):2,(0,0):-3,(1,1):3,(1,2):-1}
    for j in range(1,9):
        rem={(0,j):1}
        for r in range(7):
            for i in range(j+r,-1,-1):
                val=Q(rem.get((r,i),0),2**i)
                rem=add(rem,shift(G[i],r,0,-val))
            assert all(i>r for i,k in rem)
    return {'max_degree':14,'triangular_entries':119,'eliminated_orders':7,'bare_columns':8}

def multipliers():
    # Polynomials in (epsilon, x) for the coefficients of b and b'.
    def L(f):
        return {(i+1,j):-(i+2*j)*c for (i,j),c in f.items() if i+2*j}
    items=[({(0,0):1},{})]
    for n in range(14):
        a,b=items[-1]
        items.append((add(L(a),b,shift(b,0,1)),add(a,L(b),shift(b,1,0,-3))))
    for n in range(13):
        for k in range(2):
            # The other recurrence differentiates p^n exp(beta p) on the sphere.
            f=items[n][k]
            p=add(f,shift(f,0,1),shift(f,2,0,-lam(n)),shift(items[n+1][k],1,0,-(2*n+3)),
                  shift(items[n-1][k],1,0,2*n) if n else {},
                  shift(items[n-2][k],2,0,n*(n-1)) if n>=2 else {})
            assert p==items[n+2][k]
    for N in range(40):
        for n in range(N+1):
            den=prod(abs(lam(n)-lam(m)) for m in range(N+1) if n!=m)
            assert 2**N*den>=factorial(N)**2
    return {'multiplier_degree':14,'lagrange_nodes':820}

def local():
    data=json.loads((here.parent/'casimir-plane/innovation.json').read_text())
    floors={}
    for L,cs,bs,rs,es in [(4,[2,0,-2],[-1225,-1227,-1229],[374,295,241],[0]*3),
          (6,[2,1,-1,-2],[-1219,-1220,-1222,-1223],[402,351,277,248],[0,125,-125,100])]:
        out=[]
        for t,row in enumerate(data[str(L)]['report']):
            assert row['mode']==t
            A,xl,yl,nl=[Q(a,10**13) for a in row['low']]
            xh,yh,U,V=[Q(a,10**13) for a in row['high']]
            c=Q(1,80)+Q(839*cs[t],400000)
            e=Q(es[t],10**6)
            r,b=Q(rs[t],10000),Q(bs[t],1000)
            a=r-c*b+e
            d=A-max(abs(xl),abs(xh))*max(abs(yl),abs(yh))/nl
            assert d==Q(row['response_floor']) and nl>0 and c>0
            loss=min(2*c*A-c*c*U-2*e*c*x-(y-e*n)**2/n
                     for x,y,n in product((xl,xh),(yl,yh),(nl,Q(L))))
            assert loss>0 and V>0
            def orth(c):
                return (2*c*d-c*c*U)/V
            assert orth(c)>=Q(13648447,10**9)
            assert orth(Q(13728,10**6))>=Q(13217,10**6)
            out.append(dict(p=str(a),g=str(c),direct12=int(10**12*loss/V),
                            projected12=int(10**12*orth(c)),constant12=int(10**12*orth(Q(13728,10**6)))))
        for name in ('p','g'):
            vec=[Q(x[name]) for x in out]
            if L==6:assert vec[0]-2*vec[1]+2*vec[2]-vec[3]==0
            if name=='g':assert all(a==Q(1,80)+Q(839*s,400000) for a,s in zip(vec,cs))
        floors[str(L)]=out
    assert min(x['direct12'] for v in floors.values() for x in v)==13606006002
    return floors

def blind():
    # Rational version: u is an independent unit contrast after rescaling by sqrt(2).
    # Use the symmetric conjugation swapping entries 2,3 and an exact blind model.
    def dot(x,y):
        return sum(a*b for a,b in zip(x,y))
    p=[-1,0,0,1]
    q=[Q(1,2),Q(-1,2),Q(-1,2),Q(1,2)]
    for h in ([0,1,-1,0],[0,-1,1,0]):
        T=[[Q(i==j,4)+Q(3,16)+Q(p[i]*h[j]+h[i]*p[j],16)
             for j in range(4)] for i in range(4)]
        assert min(min(row) for row in T)>=Q(1,16)
        assert all(sum(row)==1 for row in T)
        v=p
        for n in range(30):
            assert dot(p,v)==Q(3,8)**n+Q(1,8)**n
            assert dot(q,v)==0
            v=[dot(row,v) for row in T]
    return {'blind_moments':30,'diagonal_slope':str(Q(1,4))}

def run():
    for line in (here/'inputs.sha256').read_text().splitlines():
        sha,name=line.split()
        assert hashlib.sha256((root/name).read_bytes()).hexdigest()==sha,name
    report=dict(tower=tower(),basis=multipliers(),prediction=local(),blind=blind())
    if '--write' in sys.argv:
        (here/'report.json').write_text(json.dumps(report,indent=2)+'\n')
    assert report==json.loads((here/'report.json').read_text())
    print('Exact recurrences, seven modes and counterexample checked.')
    if '--lean' in sys.argv:
        s=(here/'FaceTower.lean').read_text()
        names=re.findall(r'^theorem (\w+)',s,re.M)
        assert len(names)>=5
        s+='\n'+''.join('#print axioms FaceTower.'+x+'\n' for x in names)
        p=subprocess.run(['lean','-DwarningAsError=true','--stdin'],input=s,text=True,
                        cwd=root/'math_tools/lean',capture_output=True)
        if p.returncode:raise RuntimeError(p.stdout+p.stderr)
        assert 'sorryAx' not in p.stdout and all('FaceTower.'+x in p.stdout for x in names)
        print(len(names),'Lean scalar declarations checked without sorryAx.')
if __name__=='__main__':
    run()
