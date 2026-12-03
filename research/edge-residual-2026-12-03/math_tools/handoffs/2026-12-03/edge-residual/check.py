"""Edge geometry, calibration and time split. Run with python3 -B, without -O."""
import hashlib,json,re,subprocess,sys
from fractions import Fraction as F
from itertools import combinations,product
from pathlib import Path
from cert import constants
here=Path(__file__).resolve().parent
root=here.parents[3]
if not __debug__:raise ValueError('assertions required')

def geo(L):
    def move(x,i,s=1):
        return tuple((v+s*(k==i))%L for k,v in enumerate(x))
    def color(e):
        x,i=e
        return i,(sum(x)-x[i])%2
    faces=[]
    incident={}
    for x in product(range(L),repeat=3):
        for i,j in combinations(range(3),2):
            face={(x,i),(x,j),(move(x,j),i),(move(x,i),j)}
            assert len(face)==len(set(map(color,face)))==4
            for e in face: incident.setdefault(e,set()).add(len(faces))
            faces.append(face)
    for e,inds in incident.items():
        assert len(inds)==4
        opposite=[]
        for i,j in combinations(inds,2):
            assert faces[i]&faces[j]=={e}
        for i in inds:
            opposite.extend(f for f in faces[i] if f!=e and f[1]==e[1])
        assert len(set(opposite))==4
        assert all(not incident[a]&incident[b] for a,b in combinations(opposite,2))
    return len(incident)

def sweep():
    values=[F(i,100) for i in range(1,901)]+[F(10**i) for i in range(1,11)]
    for b in values:
        obj=constants(b)
        assert obj['compatibility']<=469 and obj['cond']<=44
        assert obj['gram']*obj['L']==4
        if b>=2:
            n=104-196/(b+2)+64/b+64/b**2
            assert n<=104 and obj['gram']*b**2>=F(1,81)
    assert F(5,12)+F(11,20)-F(39,10)*F(7,22)<-F(27,100)
    return len(values)

def split():
    # Two-state spectral coordinates. T^(1/2) old line=(1,0).
    # The old response contraction has first coordinate at least sqrt(1/8424).
    count=0
    for a in range(1,92,3):
        for b in (-90,-30,-1,0,1,30,90):
            x,y=F(a,91),F(b,91)
            if x*x+y*y>1:continue
            for u,v in product((-5,-1,0,1,5),repeat=2):
                cost=v*v+(x*u+y*v)**2
                assert u*u+v*v<=16849*cost<=2*16849*(u*u+v*v)
                count+=1
    return count

def example():
    # Direct beta bounds, no use of any sampled confidence interval.
    return {x:{k:str(v) for k,v in constants(F(x)).items()} for x in ('2','2.299188','2.510363','3','32')}

def run(*rel):
    subprocess.run([sys.executable,'-B',str(here/rel[0]),*rel[1:]],cwd=root,check=True)
def main():
    result=dict(edges={str(L):geo(L) for L in (4,6,8,10,12,16)},beta=sweep(),split=split(),bounds=example())
    path=here/'report.json'
    if '--write' in sys.argv:path.write_text(json.dumps(result,indent=2)+'\n')
    assert result==json.loads(path.read_text())
    print('edges',sum(result['edges'].values()),'beta',result['beta'],'split',result['split'])
    for beta in ('2.299188','2.510363'):
        print(beta,float(F(result['bounds'][beta]['gram'])))
    run('cert.py','--test')
    if '--lean' in sys.argv:
        doc=(here/'Edge.lean').read_text()
        th=re.findall(r'^theorem (\w+)',doc,re.M)
        doc+='\n'+''.join('#print axioms EdgeResidual.'+k+'\n' for k in th)
        p=subprocess.run(['lean','-DwarningAsError=true','--stdin'],cwd=root/'math_tools/lean',input=doc,text=True,capture_output=True)
        if p.returncode:raise RuntimeError(p.stdout+p.stderr)
        assert len(th)==18 and all('EdgeResidual.'+k in p.stdout for k in th) and 'sorryAx' not in p.stdout
        print(len(th),'Lean scalar checks')
    if '--full' in sys.argv:
        for row in (here/'inputs.sha256').read_text().splitlines():
            h,f=row.split()
            assert hashlib.sha256((root/f).read_bytes()).hexdigest()==h,f
        for name in ['proof','explore','sources']:
            run('../corner-team/seed31-'+name+'.py')
        run('../momentum-rank/check.py','--lean','--full')
if __name__=='__main__':main()
