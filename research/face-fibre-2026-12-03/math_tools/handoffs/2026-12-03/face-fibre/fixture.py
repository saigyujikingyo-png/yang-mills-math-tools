"""Independent complex matrices on the original fixture and a site gauge transform."""
from pathlib import Path
import importlib.util,itertools,tempfile,subprocess
import numpy as np
import collect
spec=importlib.util.spec_from_file_location('old_fixture',collect.prior/'fixture.py')
old=importlib.util.module_from_spec(spec);spec.loader.exec_module(old)
dot,path,move,origins=old.dot,old.path,old.move,old.origins
beta=old.beta
axes=(2,3,4)
grid=lambda a:a.reshape(56,4,4,4)
def shift(a,x,k):return np.roll(a,-k,axis=5-x)
def vect(f,k,y,z):
    return (path(f,k,y,z,-y,-z).trace(axis1=-2,axis2=-1).real)/2
def project(a,x):
    g=shift(a,x,1)-shift(a,x,-1)
    for d in set(axes)-{x}:
        g=sum((-1)**j*shift(g,d,j) for j in range(4))/4
    return g
def fft(a):return np.fft.fftn(a,axes=(1,2,3))/8
def score(fields,off):
    f=fields[0];k=origins(off);res=np.zeros(228);materials={}
    for x in axes:
        y,z=sorted(set(axes)-{x});B=grid(vect(f,k,y,z));b0=project(B,x)
        split=np.zeros((len(fields),2,*B.shape));rect=0;fold=0
        for e,d in [(y,z),(z,y)]:
            for s in (1,-1):
                c=k if s==1 else move(k,d,1)
                u=path(f,c,e);st=path(f,c,s*d,e,-s*d)
                opp=path(f,c,-s*d,e,s*d)
                main=st-u*dot(u,st)[:,None,None]
                plus=path(f,c,x,e,-x);minus=path(f,c,-x,e,x);H=st+opp+plus+minus
                rect+=grid(dot(st,opp))/4
                fold+=grid(dot(st,plus)+dot(st,minus))/8
                if s==1:
                    diff=st-opp
                    res[216]+=(dot(diff,diff)-dot(u,diff)**2).mean()/12
                for m,F in enumerate(fields):
                    for r,sign in enumerate((-1,1)):
                        split[m,r]+=.75*B-beta/4*grid(dot(main,H+2*path(F,c,sign,e,-sign)))
        projected=np.array([[project(side,x) for side in pair] for pair in split])
        basis0=[fft(a) for a in (B,B*B,rect,fold)]
        future=np.array([[[grid(vect(F,move(k,1,s*j),y,z)) for j in (1,2)] for s in (-1,1)]
                         for F in fields[1:]])
        V=np.array([[[shift(q,x,1)-shift(q,x,-1) for q in arm] for arm in pair] for pair in future])
        O=projected[0].mean(axis=0);res[223]+=np.mean(O*b0)/3
        for j in range(2):
            for r in range(2):
                res[224+j]+=np.mean(projected[1:,r].mean(axis=0)*V[:,1-r,j].mean(axis=0))/6
                res[226+j]+=np.mean(projected[1:,r]*V[:,r,j])/6
        for e,d in ((z,y),(y,z)):
            u=path(f,k,e);H=sum(path(f,k,s,e,-s) for s in (d,-d,x,-x,1,-1))
            C=[np.zeros_like(u) for _ in range(3)]
            for i,j in itertools.product((-1,1),repeat=2):
                a=i*x;b=j*d
                C[0]+=i*j*path(f,k,a,b,e,-b,-a)/4
                C[1]+=i*j*path(f,k,b,a,e,-a,-b)/4
                C[2]+=i*j*path(f,k,b,e,-b)*vect(f,move(k,d,j),a,e)[:,None,None]/4
            S=[]
            for h in (C[0],C[1]-C[2]-29*C[0]/64):
                hu=dot(u,h);c=grid(3*hu-beta*dot(h-u*hu[:,None,None],H))
                S.append((c-shift(c,x,2))/2)
            a=np.array([O,*S]).reshape(3,-1)
            res[217:223]+=(a@a.T/a.shape[1])[np.tril_indices(3)]/6
        materials[x]=basis0+[fft(future[:,r,j].mean(axis=0)) for r in range(2) for j in range(2)]
    for g,(j,l) in enumerate(((0,0),(0,1),(0,2),(1,1),(1,2),(2,2))):
        block=np.zeros((8,8));count=0
        for x,y,z in itertools.permutations(axes):
            for kx,ky,kz in itertools.product((-1,1),tuple({j%4,-j%4}),tuple({l%4,-l%4})):
                ks={x:kx,y:(ky if ky!=3 else -1),z:(kz if kz!=3 else -1)}
                def pick(d,m):
                    phase=np.exp(-1j*(sum(ks.values())-ks[d])*np.pi/4)
                    return phase*materials[d][m][:,ks[4]%4,ks[3]%4,ks[2]%4]
                fixed=[pick(x,0),pick(y,0),pick(z,0)]+[pick(x,n) for n in (1,2,3)]
                P=np.array(fixed+[pick(x,4),pick(x,5)])
                Q=np.array(fixed+[pick(x,6),pick(x,7)])
                step=(P.conj()@Q.T).real/56
                block+=(step+step.T)/2;count+=1
        res[g*36:(g+1)*36]=(block/count)[np.tril_indices(8)]
    return res

def check():
    with tempfile.TemporaryDirectory() as tmp:
        exe=collect.build(Path(tmp))
        v=np.frombuffer(subprocess.check_output([exe,'7','2']),dtype='=f8')
    expected=v[-332:-104]
    f=old.conv(v[:-332].reshape(4,224,4,4,4,4,4).transpose(0,1,4,3,2,5,6))
    first=score(f,3)
    rng=np.random.default_rng(3104)
    w=rng.normal(size=(224,4,4,4,4));w/=np.linalg.norm(w,axis=-1,keepdims=True);G=old.conv(w)
    for d in range(4):f[...,d,:,:]=G@f[...,d,:,:]@old.adj(np.roll(G,-1,axis=d))
    second=score(f,3)
    for a in (first,second):
        err=np.abs(a-expected)
        assert err.max()<3e-12,(int(err.argmax()),a[err.argmax()],expected[err.argmax()],np.flatnonzero(err>1e-11))
    return 228
if __name__=='__main__':print(check(),'complex rows and gauge transforms')
