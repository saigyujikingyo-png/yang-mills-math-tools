"""Read-only replay. With the original files, also verify the portable extract."""
from pathlib import Path
import gzip
import hashlib
import json
import math
import numpy as np
from scipy.stats import t
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[3]
S = BASE / 'scalar'
HIST = HERE.parents[1] / '2026-12-03/prefix-label/circles.csv'
LABELS = HIST.parents[1] / 'face-matching/labels.csv'
ARCH = [S / ('mixed_paired_spatial_resumed_' + s + '.json')
        for s in ('discrimination', 'remainder')]
SHA = ['46da4f1aaebd0d86439ee92a252ad914d4804ff560bc667bc27338f23fdde8d0',
       'a2ea9752c54d26c9f0a9cbe5dc3d5c553ecbce88a7fbe0531831859f23c955b3',
       'e55fa193b6f6032d53232d7882a3afaa17a4e1b5390070e1a970a17aaf547b9e',
       'fcce8a1429e10d4e6bc9d639f23c3fb940da698181db4c4e444a25b8eedb1804']
def extract():
    assert [hashlib.sha256(f.read_bytes()).hexdigest() for f in ARCH+[HIST,LABELS]] == SHA
    a,b = [json.loads(f.read_bytes()) for f in ARCH]
    assert (a['side'], a['time'], a['beta'], a['tree_first_chords']) == (12,6,2.299188,3457)
    banks = a['raw_hash_by_old_extra_coupled_folder']
    assert banks == b['original_input_sha256'] and len(banks)==3
    assert len(a['roots']) == len(b['roots']) == 24
    roots = []
    for i,(r,s) in enumerate(zip(a['roots'], b['roots'])):
        assert r['root']==s['root']==i and r['rank']==s['rank'] and 0<=r['rank']<=3457
        first, rest = [x['fine']['full']['coupled_weight_2'] for x in (r,s)]
        m = np.subtract(first['M2_positive'],first['M2_negative'])
        z = np.subtract(rest['integrated_positive'],rest['integrated_negative'])
        assert np.max(abs(m/2-first['linear'])) < 5e-17
        assert np.max(abs(z-rest['residual_upper'])) < 5e-17
        roots.append([i,r['rank'],*first['M2_upper'],*rest['residual_upper']])
        assert np.max(abs(m-first['M2_upper'])) < 5e-17
    rows = np.loadtxt(HIST,delimiter=',')
    assert rows.shape==(13824,19)
    chains = []
    for n,d in [(4,2),(8,2),(8,4)]:
        h=rows[(rows[:,1]==n)&(rows[:,2]==d)].reshape(16,96,19)
        assert np.all(h[:,:,0] == np.arange(16)[:,None])
        v=h[:,:,3:11].reshape(16,96,4,2).sum(axis=3)
        assert np.all(v.sum(axis=2)==n) and np.all(v>=0) and np.all(v==np.round(v))
        chains.append(v.sum(axis=1).astype(int).tolist())
    lines=LABELS.read_text().splitlines()
    assert len(lines)==3072
    for n,start in ((4,0),(8,1536)):
        x=np.loadtxt(lines[start:start+1536],delimiter=',',usecols=range(n),dtype=int)
        x=x.reshape(16,96,n)%8
        for d,idx in ([(2,0)] if n==4 else [(2,1),(4,2)]):
            flips=D[x,np.roll(x,d,axis=-1)]
            assert np.array_equal(np.stack([(flips==j).sum((1,2)) for j in range(4)],1),chains[idx])
    quarters=x.reshape(16,96,4,2)
    equal=(quarters==quarters[:,:,:1]).all(2).sum((1,2))
    return dict(sha=SHA,banks=banks,roots=roots,chains=chains,equal=equal.tolist())

def roots_265(src):
    r=np.array(src['roots'])
    assert r.shape==(24,6) and np.all(r[:,0]==np.arange(24))
    total=(r[:,2:4]/2+r[:,4:]).mean(axis=1)
    budget=(1-math.sqrt(.94636))/(2*12**3+1)
    se=total.std(ddof=1)/math.sqrt(24)
    top=total.mean()+t.ppf(.95,23)*se
    assert abs(top-.00016447287008502)<1e-16
    print('265 mean, se, one-sided 95%, 97.5%, budget, ratio, whole-face 95%',
          total.mean(),se,top,total.mean()+t.ppf(.975,23)*se,budget,top/budget,3457*top)
    if all((S/f/'root00.csv.gz').exists() for f in src['banks']):
        for folder,digest in src['banks'].items():
            h=hashlib.sha256()
            for i,rank in enumerate(r[:,1]):
                path=S/folder/f'root{i:02}.csv.gz'
                h.update(path.read_bytes())
                with gzip.open(path,'rt') as fp:
                    next(fp)
                    assert list(map(int,next(fp).split(',')[:2])) == [i,rank]
            assert h.hexdigest()==digest
        print('72 compressed files and root/rank pairs OK')
    else:
        print('Optional compressed banks unavailable. Replayed the 24 signed rows only.')

def test():
    # Direct enumeration of the hidden overlap, independent of long-circle histograms.
    T=np.array([[7,1,1,2],[1,6,2,1],[1,2,7,1],[2,1,1,5]],float)
    M=T@T
    M/=np.linalg.norm(M)
    C=np.sqrt((M*M).reshape(2,2,2,2).sum((1,3)))
    w=np.einsum('ij,jk,kl,li->ijkl',C,C,C,C)
    H=np.empty_like(w)
    for z in np.ndindex(w.shape):
        ix=[slice(2*j,2*j+2) for j in z]
        a,b,c,d=[M[ix[i],ix[(i+1)%4]]/C[z[i],z[(i+1)%4]] for i in range(4)]
        p=np.einsum('ij,kl->ijkl',a*a,c*c)
        q=np.einsum('jk,li->ijkl',b*b,d*d)
        H[z]=np.sqrt(p*q).sum()
    L=(w*H).sum((1,3))
    assert np.allclose(L,((M@M)**2).reshape(2,2,2,2).sum((1,3)),atol=1e-14,rtol=0)
    assert np.all((H>0)&(H<=1+1e-14)) and np.ptp(H)>.01
    u=np.trace(np.linalg.matrix_power(M,4))
    assert abs(u-L.sum())<1e-14 and u<w.sum()<1
    F=np.array([[1,-1],[-1,1.]])
    pred=((C@C)**2)/w.sum()
    res=(L/u-pred)
    assert abs((res*F).sum())>1e-6
    assert u<=np.min((C@C)**2/(L/u))+1e-14
    print('finite test u, coarse u, signed residual',u,w.sum(),(res*F).sum())

D=np.array([[(i^j).bit_count() for i in range(8)] for j in range(8)])
W=np.array([[1,1/3,-1/3,-1],[1,-1/3,-1/3,1],[1,-1,1,-1]])
def cycle(p):
    c=np.sqrt((p/np.array([8,24,24,8]))[D])
    u=np.trace(np.linalg.matrix_power(c,4))
    h=lambda x:np.bincount(D.ravel(),weights=x.ravel(),minlength=4)
    return c,u,h(c*(c@c@c))/u,h((c@c)**2)/u

def observed(chain):
    short,adj,opp=chain.mean(axis=1)
    c,u,a,b=cycle(short)
    return np.r_[u, W@short,W@a,W@adj,W@(adj-a),W@b,W@opp,W@(opp-b)]

def evaluate(src):
    chain=np.array(src['chains'])/np.array([384,768,768])[:,None,None]
    assert chain.shape==(3,16,4) and np.allclose(chain.sum(axis=2),1)
    v=observed(chain)
    leaves=np.array([observed(np.delete(chain,i,axis=1)) for i in range(16)])
    err=np.sqrt(15/16*((leaves-leaves.mean(axis=0))**2).sum(axis=0))
    for k,x,e in zip(['u_c','short','adj forecast','adj true','adj diff','opp forecast','opp true','opp diff'],
                     [v[:1],*v[1:].reshape(7,3)],[err[:1],*err[1:].reshape(7,3)]):
        print(k,x,'SE',e)
    short,adj,opp=chain.mean(axis=1)
    c,u,a,b=cycle(short)
    # Optimize nonnegative tests of the entire coarse four-cycle using both histograms.
    z=np.indices((8,8,8)).reshape(3,-1)
    i,j,k=z
    edge=np.eye(4)[[D[0,i],D[i,j],D[j,k],D[k,0]]].mean(axis=0)
    diag=np.eye(4)[[D[0,j],D[i,k]]].mean(axis=0)
    F=np.c_[edge,diag]
    weight=8*c[0,i]*c[i,j]*c[j,k]*c[k,0]
    assert np.allclose(weight@F,u*np.r_[a,b])
    actual=np.r_[adj,opp]
    ans=linprog(weight@F,A_ub=-F,b_ub=np.zeros(512),A_eq=actual[None,:],b_eq=[1],bounds=(None,None))
    assert ans.success and (F@ans.x).min()>-1e-8 and abs(actual@ans.x-1)<1e-8
    print('short/adj/opp hist',short,adj,opp)
    print('projected/adj/opp/joint ceilings (plug-in only)',u,min(u*a/adj),min(u*b/opp),ans.fun,'dual',ans.x)
    p=chain[0,:,0]
    r=np.array(src['equal'])/192
    assert p.sum()*192==1428 and r.sum()*192==578
    cap=lambda x,y:x.mean()**2/(8*y.mean())
    jack=np.array([cap(np.delete(p,i),np.delete(r,i)) for i in range(16)])
    print('all four equal, SE, cold, hot',cap(p,r),np.sqrt(15/16*((jack-jack.mean())**2).sum()),
          cap(p[::2],r[::2]),cap(p[1::2],r[1::2]))

if __name__=='__main__':
    src=json.loads((HERE/'data.json').read_text())
    assert src['sha']==SHA
    if all(f.is_file() for f in ARCH+[HIST,LABELS]):
        assert src==extract()
        print('Portable rows agree with all four source tables')
    else:
        print('Replaying the portable rows without original tables')
    np.set_printoptions(precision=10)
    roots_265(src)
    test()
    evaluate(src)
