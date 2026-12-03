"""Exact local checks for the momentum-rank card. Run without -O."""
import hashlib, json, re, subprocess, sys
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb
from pathlib import Path
here=Path(__file__).resolve().parent
root=here.parents[3]
if not __debug__:raise ValueError('assertions required')

def geometry():
    cases=0
    for L in range(4,130,2):
        O=(0,0,0)
        def mv(x,a,d=1):
            return tuple((z+(d if i==a else 0))%L for i,z in enumerate(x))
        def pla(x,a,b):
            return frozenset(((x,a),(mv(x,b),a),(x,b),(mv(x,a),b)))
        def outward(a,sign):
            return pla(O if sign>0 else mv(O,a,-1),1,a)
        for r in range(1,L//2+1):
            old=[pla(x,1,2) for x in product((0,r),repeat=3)]
            a,b=outward(0,-1),outward(0,1) if r>1 else outward(2,-1)
            W=a|b
            assert len(W)==7 and a&b=={(O,1)}
            assert [len(p&W) for p in old]==[1]+[0]*7
            assert {pla(x,i,j) for x,_ in W for i,j in combinations(range(3),2) if pla(x,i,j)<=W}=={a,b}
            cases+=1
    return cases
def det(a):
    a=[list(r) for r in a]
    s=Q(1)
    for i in range(len(a)):
        p=next((j for j in range(i,len(a)) if a[j][i]),None)
        if p is None:return Q(0)
        if p!=i:a[i],a[p]=a[p],a[i];s=-s
        t=a[i][i];s*=t
        for j in range(i+1,len(a)):
            f=Q(a[j][i])/t
            for l in range(i+1,len(a)):a[j][l]-=f*a[i][l]
    return s
def pd(a):
    return all(det([r[:i] for r in a[:i]])>0 for i in range(1,len(a)+1))
def inner(a,b):return sum(x*y for x,y in zip(a,b))
def residual(v,B):
    z=v[:]
    for u in B:
        t=inner(z,u)/inner(u,u)
        z=[x-t*y for x,y in zip(z,u)]
    return z
def gram(B):return [[inner(x,y) for y in B] for x in B]
def check_matrix():
    # Test (4) before rotation averaging. The compressed map need not be normal.
    n=11;x=[Q(i+1,n+1) for i in range(n)]
    B=[]
    for v in [[1]*n,[int(j%2==1) for j in range(n)],list(range(n))]:
        B.append(residual([Q(i) for i in v],B))
    g=min(inner(a,a) for a in B)
    assert g and gram(B)[0][1]==0 and gram(B)[1][2]==0
    out=[]
    for D in (1,2,3):
        A=gram([[z**i for z in x] for i in range(3*D+1)])
        assert pd(A)
        # Lower epsilon by determinant over trace^{size-1}.
        eps=det(A)/sum(r[i] for i,r in enumerate(A))**(3*D)
        R=[sum((residual([u*z**j for z,u in zip(x,a)],B) for a in B),[]) for j in range(1,D+1)]
        C=gram(R)
        c=g*eps/(144*D**2*comb(2*D,D)**3*n)
        assert pd([[v-c*(i==j) for j,v in enumerate(r)] for i,r in enumerate(C)])
        out.append([D,str(det(C))])
    # Omitting rotations invalidates a one-component compression argument.
    C=[]
    for v in [[s**j for s in x] for j in range(3)]:C.append(residual(v,C))
    assert all(v==0 for v in residual(x,C)) and pd(gram([[s**j for s in x] for j in range(7)]))
    return out
def masks():
    # A nearly invisible old direction. Use actual Gram lower and signed cross terms.
    count=0
    for t in (Q(1,2),Q(1,8),Q(1,256)):
        F=[[Q(1),0,0,0],[0,t,0,0]]
        W=[[Q(2),1,1,0],[Q(1),1,2,1]]
        for e in [Q(1,10),Q(1,100),Q(1,1000)]:
            for l in (Q(-1),Q(1),Q(1,10000)):
                Y=[[l,2*l,1,0],[l,-l,2,1]]
                T=gram([[inner(y,b) for b in F] for y in Y])
                cost=[[inner(w,y2)+inner(y,w2)-inner(y,y2)-e*inner(w,w2)-T[i][j]/(t*t*e)
                       for j,(w2,y2) in enumerate(zip(W,Y))] for i,(w,y) in enumerate(zip(W,Y))]
                true=gram([residual(w,F) for w in W])
                assert pd([[true[i][j]-cost[i][j] for j in range(2)] for i in range(2)])
                count+=1
    return count
def circle():
    count=0
    for n in range(1,20):
        for m in range(n,2*n+1):
            for a in range(15):
                for b in (1,5,13,14):
                    x,y=Q(a,14),Q(b,14)
                    terms=[x**(n+i)*y**(m+4-i) for i in range(5)]
                    z=sum((-1)**i*comb(4,i)*t for i,t in enumerate(terms))
                    assert z==x**n*y**m*(x-y)**4
                    assert z<=max(x,y)**(m+n+4)*Q(4,n+4)**4
                    count+=1
    return count
def main():
    r={'cubes':geometry(),'compressed':check_matrix(),'box5':masks(),'two_tails':circle()}
    path=here/'report.json'
    if '--write' in sys.argv:path.write_text(json.dumps(r,indent=2)+'\n')
    assert r==json.loads(path.read_text())
    print(r)
    if '--lean' in sys.argv:
        doc=(here/'Rank.lean').read_text()
        th=re.findall(r'^theorem (\w+)',doc,re.M)
        doc+='\n'+''.join('#print axioms MomRank.'+k+'\n' for k in th)
        p=subprocess.run(['lean','-DwarningAsError=true','--stdin'],cwd=root/'math_tools/lean',input=doc,text=True,capture_output=True)
        if p.returncode:raise RuntimeError(p.stdout+p.stderr)
        assert len(th)>=12 and all('MomRank.'+k in p.stdout for k in th) and 'sorryAx' not in p.stdout
        print(len(th),'Lean scalar checks')
    if '--full' in sys.argv:
        subprocess.run([sys.executable,"-B",str(here/"pair.py"),"--test"],cwd=root,check=True)
        for row in (here/'inputs.sha256').read_text().splitlines():
            h,f=row.split()
            assert hashlib.sha256((root/f).read_bytes()).hexdigest()==h,f
        for name in ['seed30-proof','seed30-explore','seed30-sources','seed29-calibrate','seed21-proof']:
            subprocess.run([sys.executable,'-B',str(here.parent/'corner-team'/(name+'.py'))],cwd=root,check=True)
        subprocess.run([sys.executable,'-B',str(here.parent/'sparse-time/check.py'),'--lean'],cwd=root,check=True)
        subprocess.run([sys.executable,'-B',str(here.parent/'sparse-time/order.py')],cwd=root,check=True)
if __name__=='__main__':main()
