"""A post-hoc diagnostic. No union with the frozen angular-pairs decision."""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np
from scipy.stats import t
import json,hashlib,sys
here=Path(__file__).resolve().parent
def control(x,y):
    def v(j):return x**j+x**(8-j)+y**j+y**(8-j)
    J=(v(1)+3*v(3))*v(3)-(v(2)+v(4))**2
    f=x*y*(x-y)**2
    assert J==f*(1+x*x)*(1+y*y)*(1-x*y)**2
    assert 0<=J<=2*f<=2*(v(1)*v(3)-v(2)**2)
def read(L):
    file=here.parent/'angular-pairs'/('box%d.npz'%L)
    assert hashlib.sha256(file.read_bytes()).hexdigest()==dict((Path(k).name,h) for h,k in
        (line.split() for line in (here.parent/'angular-pairs'/'inputs.sha256').read_text().splitlines()))[file.name]
    u=np.load(file,allow_pickle=False)['x'][:,:,1]
    v=(u[:,:,:,0]-u[:,:,:,1]).mean(axis=1)
    a=np.stack([v[:,1]+3*v[:,3],v[:,2]+v[:,4],v[:,3]],axis=1)
    x=a.mean(axis=0)
    y=a.std(axis=0,ddof=1)/np.sqrt(48)
    g=x+t.isf(.05/6,47)*y*[-1,1,-1]
    A,B,C=[int(q) for q in np.floor(1e14*g*[1,-1,1])]
    assert min(A,-B,C)>0 and A*C>B*B
    delta=Q(A*C-B*B,10**28)
    def det(v):
        _,a,b,c,d=v.mean(axis=0)
        return np.array([a*c-b*b,b*(a-c)])
    jack=np.array([det(np.delete(v,i,axis=0)) for i in range(48)])
    return dict(box=L, guarded=[A,-B,C],J_floor=str(delta),forward_det_floor=str(delta/2),
                forward_float=float(delta/2),means=x.tolist(),SE=y.tolist(),
                near_far=det(v).tolist(),jack_se=(np.sqrt(47)*jack.std(axis=0)).tolist())
def result():
    for i in range(33):
        for j in range(33):control(Q(i,32),Q(j,32))
    return dict(exact_pairs=33**2,outputs=[read(n) for n in (8,12)])
if __name__=='__main__':
    s=result()
    if '--print' in sys.argv:print(json.dumps(s,indent=2))
    else:
        baseline=json.loads((here/'result.json').read_text())
        for a,b in zip(s['outputs'],baseline['outputs']):
            for k in a:
                if isinstance(a[k],list):assert np.allclose(a[k],b[k],rtol=1e-10,atol=0)
                else:assert a[k]==b[k]
        print("Paired-ratio spread and both diagnostics verified", [a['forward_float'] for a in s['outputs']])
