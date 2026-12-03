"""One new spatial word q after the old time pair p,Pp. Separate outer streams."""
from pathlib import Path
from fractions import Fraction as Q
from itertools import product
import sys, tempfile, json, math, hashlib
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy.stats import t
from readout import build,run,here,rows,reduce
scale=10**14
def data(L,mode):
    name='circle' if mode=='fit' else 'hold'
    a=np.load(here/f'{name}{L}.npz',allow_pickle=False)['x']
    assert a.shape==((24 if mode=='fit' else 40),56,5,5,4)
    g,p,c,d=(a[:,:,1:,:3].mean(1)@np.array(rows[L]).T).transpose(1,0,2,3)
    x=(c+d)/2
    B=np.array([[p,x],[x,g]]).transpose(2,3,4,0,1)
    return np.array([[B[:,i//2+j//2,:,i%2,j%2] for j in range(4)] for i in range(4)]).transpose(2,3,0,1)
def coeff(B):
    # input p,g,Pp,Pg. residualize both q=g+5p/4 and Pq against p,Pp.
    T=np.array([[1,0,0,0],[0,0,1,0],[1.25,1,0,0],[0,0,1.25,1.]])
    G=T@B.mean(0)@T.T
    U=np.eye(4)
    U[1,0]=-G[1,0]/G[0,0]
    U[2:,:2]=-np.linalg.solve(G[:2,:2],G[:2,2:]).T
    return np.rint(100000*U@T).astype(int).tolist()
def report(L,k,B,mat):
    H=np.array(mat)/1e5
    assert np.array_equal(H[:,1],[0,0,1,0]) and np.array_equal(H[:,3],[0,0,0,1])
    X=H@B@H.T
    mean,se=X.mean(0),X.std(0,ddof=1)/np.sqrt(len(B))
    crit=t.isf(.02/(7*15),39)
    s,N,b={4:(Q(43,100),224,8),6:(Q(27,100),132,6)}[L]
    size=[sum(abs(Q(i,100000)) for i in row) for row in mat]
    def lo(i,j,sgn=1):
        pad=2*L*s**((N-2)//b)*size[i]*size[j]
        return int(np.floor(scale*(sgn*mean[i,j]-crit*se[i,j])))-math.ceil(pad*scale)-100
    def mag(i,j):return max(-lo(i,j),-lo(i,j,-1))
    # 2 diagonal lower + off-diagonal 2 tails + 4x2 cross tails + 2 upper + 1 lower
    a,r,c=lo(0,0),lo(1,1),mag(0,1)
    d,e,f,g=mag(0,2),mag(1,2),mag(0,3),mag(1,3)
    u,v,h=-lo(2,2,-1),-lo(3,3,-1),lo(2,3)
    det=a*r-c*c
    loss=math.ceil(Q(r*d*f+c*(d*g+e*f)+a*e*g,det)) if min(a,r,det)>0 else None
    gain=0
    if loss is not None and h>loss:
        assert min(u,v)>0
        gain=(h-loss)**2*10**10//(u*v)
    return dict(mode=k,ends=[a,r,c,d,e,f,g,u,v,h],cost=loss,gain10=gain,
                paired=mean[2,3],se=se[2,3],cold=X[::2,2,3].mean(),hot=X[1::2,2,3].mean())
def main():
    learn='--fit' in sys.argv
    if not learn:
        for line in (here/'gain-lock.sha256').read_text().splitlines():
            h,k=line.split()
            assert hashlib.sha256((here/k).read_bytes()).hexdigest()==h,k
    if '--new' in sys.argv or '--replay' in sys.argv:
        with tempfile.TemporaryDirectory() as tmp,ThreadPoolExecutor(int(sys.argv[-1])) as pool:
            jobs={}
            for L in (6,4):
                exe=Path(tmp)/str(L)
                build(exe,L)
                jobs[L]=[pool.submit(run,exe,42000+i,1) for i in (range(40) if '--new' in sys.argv else [1,22])]
            for L in jobs:
                z=np.array([np.frombuffer(v.result(),dtype='=f8').reshape(56,5,5,4) for v in jobs[L]])
                assert np.all(np.isfinite(z))
                path=here/f'hold{L}.npz'
                if path.exists():
                    a=np.load(path)['x']
                    assert np.array_equal(a if '--new' in sys.argv else a[[1,22]],z)
                else:
                    assert '--new' in sys.argv
                    np.savez_compressed(path,x=z)
                print('Replayed',L,len(z),flush=True)
    path=here/'gain-fit.json'
    C={} if learn else json.loads(path.read_text())
    out={}
    for L in (4,6):
        Z=data(L,'fit' if learn else 'hold')
        if learn:C[str(L)]=[coeff(B) for B in Z.transpose(1,0,2,3)]
        out[str(L)]=[report(L,k,Z[:,k],H) for k,H in enumerate(C[str(L)])]
        print(L,[(x['mode'],x['gain10'],x['ends'][-1],x['cost']) for x in out[str(L)]])
    if learn:
        if path.exists():assert json.loads(path.read_text())==C
        else:path.write_text(json.dumps(C,indent=2)+'\n')
    else:
        dest=here/'gain-results.json'
        if '--save' in sys.argv and not dest.exists():dest.write_text(json.dumps(reduce(out),indent=2)+'\n')
        assert json.loads(dest.read_text())==reduce(out)
if __name__=='__main__':main()
