"""Single-edge part of the four-arm field and the complete four-edge dual.
Rebuild under the normal Haar convention of frames.py. Freeze by chain, not by frame.
"""
import hashlib
import json
import sys
import numpy as np
import frames as f

DIRECTIONS = {1:(2,3,-2,-3), 2:(1,3,-1,-3), 3:(1,2,-1,-2)}
SIGNS = (1,-1)
FACES = (-2,1)
MODES = (np.ones((4,4))/4, np.outer([1,-1,1,-1],[1,-1,1,-1])/4)
MODES = (*MODES, np.eye(4)-sum(MODES))
RANK = np.array([1,1,2])
LABELS = ['arm_rectangle','arm_skew']+[f'face_{d}_{j}' for d in FACES for j in ('s','a','t')]+['four_rectangle','four_skew']

def shifted(x, a):
    return np.roll(x,-int(np.sign(a)),axis=f.AX[abs(a)])

def dirrows(z, vel):
    diff=-np.einsum('rq,nqc->nrc',f.C,vel)
    plus=np.einsum('rq,nqc->nrc',f.L,vel)
    dz=np.zeros_like(z)
    dz[:,:,1:]=diff*z[:,:,:1]+np.cross(plus,z[:,:,1:])
    return f.rows(dz)

def one_arm(z, vel, d, edge):
    rows=f.rows(z)
    one=np.zeros_like(vel)
    one[:,edge]=vel[:,edge]
    dro=dirrows(z,one)
    sec=[]
    for j in (11,12):
        ids=[*range(11),j]
        sec.append(2*f.detdiff(rows[:,ids],dro[:,ids]))
    div=np.zeros(len(z))
    for k in range(3):
        idx=3*edge+k
        unit=np.zeros_like(vel)
        unit[:,edge,k]=1
        da=np.delete(dirrows(z,unit)[:,:11],idx,axis=2)
        mat=np.delete(rows[:,:11],idx,axis=2)
        for j in np.flatnonzero(f.L[:11,edge]):
            b=mat.copy()
            b[:,j]=da[:,j]
            div+=(-1)**(11+idx)*np.linalg.det(b)
    dv=rows[:,:11,3*edge:3*edge+3]@vel[:,edge,:,None]
    return np.column_stack(sec)+div[:,None]*d, dv[:,:,0]

def face_table(U):
    scores={}
    moments=[]
    for a,ds in DIRECTIONS.items():
        loops=np.stack([f.loop(U,(a,d,-a,-d)) for d in ds],axis=-2)
        grad=-loops[...,1:]
        gram=grad.reshape(-1,4,3)
        K=np.einsum('nix,njx->ij',gram,gram)/len(gram)
        moments.append([np.sum(K*p)/r for p,r in zip(MODES,RANK)])
        base=grad.sum(axis=-2)
        for s in SIGNS:
            tm=-f.loop(U,(a,s*4,-a,-s*4))[...,1:]
            bare=3*loops[...,0]-f.BETA*np.einsum('...ix,...x->...i',grad,base+2*tm)
            scores[s,a]=np.stack([bare@p for p in MODES],axis=-1)
    def entry(s,a,d):
        return scores[s,a][...,DIRECTIONS[a].index(d),:]
    def avg(s,d):
        # face starts along +z, then d. The transverse edges are stored positively.
        b=abs(d)
        par=entry(s,3,d)+shifted(entry(s,3,-d),d)
        transverse=entry(s,b,3)+shifted(entry(s,b,-3),3)
        if d<0:
            transverse=shifted(transverse,d)
        return (par+transverse)/4
    return np.mean(moments,axis=0), {s:np.concatenate([avg(s,d) for d in FACES],axis=-1).reshape(-1,6) for s in SIGNS}

def measure(U):
    n=np.prod(U.shape[:4])
    z=np.stack([f.loop(U,w).reshape(n,4) for w in f.PATHS],axis=1)
    bat=768
    val=[]
    for i in range(0,n,bat):
        q=z[i:i+bat]
        v,d,dd=f.values(q)
        div,edges=one_arm(q,v,d,0)
        if i==0:
            test=q[:13]
            tv,td,tdd=v[:13],d[:13],dd[:13]
            parts=[one_arm(test,tv,td,e) for e in range(4)]
            np.testing.assert_allclose(sum(p[0] for p in parts),tdd,atol=3e-13,rtol=3e-11)
            np.testing.assert_allclose(sum(p[1] for p in parts),0,atol=3e-14)
            eps=1e-5
            zero=np.zeros_like(tv)
            numeric=np.zeros(len(tv))
            for k in range(3):
                zero.fill(0)
                zero[:,0,k]=1
                cp=f.values(f.moved(test,zero,eps))[0][:,0,k]
                cm=f.values(f.moved(test,zero,-eps))[0][:,0,k]
                numeric+=(cp-cm)/(2*eps)
            step=np.zeros_like(tv)
            step[:,0]=tv[:,0]
            nd=(f.values(f.moved(test,step,eps))[1]-f.values(f.moved(test,step,-eps))[1])/(2*eps)
            np.testing.assert_allclose(div[:13],nd+numeric[:,None]*td,atol=1e-10,rtol=1e-5)
        val.append((v,d,dd,div,edges))
    vel,d,dd,div,edges=[np.concatenate(xs) for xs in zip(*val)]
    keep=[f.PAIRS.index((3,q)) for q in FACES]
    dropped=np.delete(edges,keep,axis=1)
    assert np.max(np.abs(dropped))<2e-13
    old=d.T@edges[:,keep]/n
    k,psi=face_table(U)
    arms={}
    for s in SIGNS:
        ts=np.stack([f.loop(U,(a,4*s,-a,-4*s)).reshape(n,4)[:,1:] for a in f.ARMS],axis=1)
        force=-(ts*vel).sum(axis=2)
        single=-div-f.BETA*d*(edges.sum(axis=1)+2*force[:,0])[:,None]
        whole=-dd-2*f.BETA*d*force.sum(axis=1)[:,None]
        arms[s]=np.column_stack((single,psi[s],whole))
    b=f.loop(U,(2,3,-2,-3))[...,0]
    src=b-np.roll(b,2,axis=3)
    v={s:np.column_stack([np.roll(src,-s*j,axis=0).ravel() for j in (1,2)]) for s in SIGNS}
    mid=(arms[1]+arms[-1])/2
    opp=sum(arms[-s].T@v[s] for s in SIGNS)/(2*n)
    same=sum(arms[s].T@v[s] for s in SIGNS)/(2*n)
    cross=(opp-same)/2
    estimates=mid.T@mid/n
    endpoint=(arms[1].T@arms[-1]+arms[-1].T@arms[1])/(2*n)
    return dict(k=k.tolist(), t=old.tolist(), R=cross.tolist(), opposite=opp.tolist(), same=same.tolist(), C=estimates.tolist(), endpoints=endpoint.tolist())

def collect():
    hs=hashlib.sha256()
    out=[]
    for i in range(8):
        for s in (16,48):
            raw=(f.DATA/f'chain{i}_draw{s}.f32').read_bytes()
            hs.update(raw)
            u=np.frombuffer(raw,dtype='<f4').reshape(f.SHAPE).astype(float)
            u/=np.linalg.norm(u,axis=-1,keepdims=True)
            out.append(measure(u))
    return dict(sha256=hs.hexdigest(), labels=LABELS, chain_frames=out)

def summary(data):
    assert data['sha256']=='9186d8b9a221b50823d28de5e673fb8b5655d1f3951141043da0ca6897edaad4'
    ref=json.loads((f.HERE/'frames.json').read_text())
    x={k:np.array([rec[k] for rec in data['chain_frames']]) for k in ('k','t','R','opposite','same','C','endpoints')}
    np.testing.assert_allclose(x['R'][:,8:10].reshape(16,4),np.array(ref['measurements'])[:,12:16],atol=1e-15)
    for j in range(16):
        h=x['C'][j,8:10,8:10]
        np.testing.assert_allclose(f.symmetric(h),ref['measurements'][j][9:12],atol=2e-15)
    k,t=x['k'][:8].mean(axis=0),x['t'][:8].mean(axis=0)
    assert np.all(k>0)
    raw=np.eye(10)[:2]
    old=np.zeros_like(raw)
    old[:,2:8]=(t[:,:,None]/k).reshape(2,6)
    new=raw-old
    work={}
    for label,m in [('old',old),('new',new),('raw',raw)]:
        work[label+'_R']=m@x['R'][8:]
        work[label+'_cost']=m@x['C'][8:]@m.T
    work['old_new_cost']=old@x['C'][8:]@new.T
    np.testing.assert_allclose(work['new_R']+work['old_R'],work['raw_R'],atol=1e-16)
    c=work['old_new_cost']
    np.testing.assert_allclose(work['new_cost']+work['old_cost']+c+c.transpose(0,2,1),work['raw_cost'],atol=1e-16)
    def stat(a):
        chains=a.reshape((4,2)+a.shape[1:]).mean(axis=1)
        return dict(mean=chains.mean(axis=0).tolist(),chain_se=(chains.std(axis=0,ddof=1)/2).tolist())
    return dict(training_chains=[0,1,2,3],test_chains=[4,5,6,7],k=k.tolist(),t=t.tolist(),
                test_k=stat(x['k'][8:]),test_t=stat(x['t'][8:]),data={key:stat(a) for key,a in work.items()})

if __name__=='__main__':
    if not __debug__:raise ValueError('Assertions are required')
    reference=f.HERE/'split.json'
    if '--raw' in sys.argv:
        data=collect()
        res=summary(data)
        if '--compare' in sys.argv:
            known=json.loads(reference.read_text())
            for a,b in zip(data['chain_frames'],known['chain_frames']):
                for key in a:
                    np.testing.assert_allclose(a[key],b[key],rtol=2e-8,atol=5e-13)
            print('16 fields, all one-arm sufficient statistics replayed')
        else:
            data['summary']=res
            print(json.dumps(data,indent=2))
    else:
        data=json.loads(reference.read_text())
        assert summary(data)==data['summary']
        print('two-site geometry, chain split, response and cost identities verified')
