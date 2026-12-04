"""Independent reconstruction from the stored 154 columns and alternating cost checks."""
from pathlib import Path
import json,itertools
from fractions import Fraction as F
import numpy as np
from scipy.linalg import eigvalsh
here=Path(__file__).resolve().parent


def stats(fname, report):
    x=np.load(here/(fname+'.npz'),allow_pickle=False)['x']
    n=len(x); assert x.shape==(n,56,154) and np.isfinite(x).all()
    # Keep all entries until the two physical orientations have been averaged.
    b=x.mean(axis=1)
    a=b[:,:9].reshape(n,3,3)
    G=b[:,82:98].reshape(n,4,4)
    S=(b[:,42:54]-b[:,54:66]).reshape(n,4,3)/2
    zero=np.max(np.abs((x[:,:,42:54:3]-x[:,:,54:66:3])/2))
    assert zero<1.e-14 and np.max(abs(S[:,:,0]))<1.e-14
    def sym(y):return (y+y.transpose(0,2,1))/2
    a=sym(a);G=sym(G)
    u=np.array([[0,0],[1,-13/256],[0,1]])
    v=np.array([[1,-29/64],[0,0],[0,1],[0,-1]])
    A=u.T@a@u
    K=v.T@G@v
    E=v.T@S@u
    col={'C0':a[:,0,0],'C1':a[:,0,1],'product1':S[:,1,1],
         'product2':S[:,1,2],'productK':G[:,1,1]}
    for L,mat in zip('AKE',[A,K,E]):
        for i,j in itertools.product(range(2),repeat=2):
            if L=='E' or i<=j:col[f'{L}{i}{j}']=mat[:,i,j]
    assert len(col)==15
    status={'chains':n,'frames':n*56,'equal_time_abs_below':1e-14,
            'zero_max_in_1e18_ceil':int(np.ceil(zero*1e18))}
    if report is None:
        return status
    book=json.loads((here/report).read_text())
    assert set(col)==set(book['bounds'])
    for k,c in col.items():
        lo,hi,mid,se,pad=np.array(book['bounds'][k])/1e14
        avg=c.mean();err=c.std(ddof=1)/np.sqrt(n)
        assert max(abs(avg-mid),abs(err-se))<2e-14
        assert max(abs(avg-3.4*err-pad-lo),abs(avg+3.4*err+pad-hi))<4e-14
        for j in (0,1):
            assert abs(c[j::2].mean()-book['cold_hot_means_1e14'][j][k]/1e14)<2e-14
    Q=book['certificate']
    # Cross-check all 2^10 endpoints. An indefinite denominator is never inverted.
    keys=['A00','A01','A11','K00','K01','K11','E00','E01','E10','E11']
    nr=0
    def adj(m):return np.array([[m[1,1],-m[0,1]],[-m[1,0],m[0,0]]])
    for vals in itertools.product(*(book['bounds'][k][:2] for k in keys)):
        i,j,k,l,m,o,p,q,r,s=np.array(vals)/1e14
        right=np.array([[i,j],[j,k]])
        cost=np.array([[l,m],[m,o]])
        cross=np.array([[p,q],[r,s]])
        det=p*s-q*r
        assert Q['det_1e18'][0]/1e18-1e-20<=det<=Q['det_1e18'][1]/1e18+1e-20
        assert np.trace(adj(right)@cross.T@adj(cost)@cross)<=Q['trace_upper_1e18']/1e18+1e-23
        if min(np.linalg.eigvalsh(right)[0],np.linalg.eigvalsh(cost)[0])>0:
            nr+=1
            assert eigvalsh(cross.T@np.linalg.solve(cost,cross),right)[0]>Q['space_min']-1e-12
    avg=np.array([col[k] for k in keys]).T
    z=(avg[::2].mean(axis=0)-avg[1::2].mean(axis=0))
    st=np.sqrt((avg[::2].var(axis=0,ddof=1)+avg[1::2].var(axis=0,ddof=1))/(n/2))
    i=int(np.abs(z/st).argmax())
    status.update(positive_corners=nr,all_corners=1024,stats=15,
                  max_start_split=[keys[i],round(float((z/st)[i]),6)])
    return status


def alternating():
    steps=0
    for n in range(1,33):
        for j in range(41):
            x=F(j,40)
            left=1+2*sum((n-i)*(-x)**i for i in range(1,n))/n
            limit=(1-x)/(1+x)
            assert left==limit+2*x*(1-(-x)**n)/(n*(1+x)**2)
            assert 0<=left-limit<=F(1,n)
            steps+=1
    # z-links appearing in a score differentiated at another z-link.
    checks=0
    for side in [4,6,8]:
        for x,y in itertools.product(range(side),repeat=2):
            support={((x+a)%side,(y+b)%side) for a,b in itertools.product([-1,0,1],repeat=2)}
            assert len(support)==9
            assert ((x+2)%side,y) not in support
            assert [(i,j) for i,j in support if (i%2,j%2)==(x%2,y%2)]==[(x,y)]
            checks+=1
    return steps,checks


if __name__=='__main__':
    print(json.dumps(dict(phase=alternating(),selection=stats('circle',None),
                          first=stats('hold','net.json'),repeat=stats('box','second.json')),
                     sort_keys=True,indent=2))
