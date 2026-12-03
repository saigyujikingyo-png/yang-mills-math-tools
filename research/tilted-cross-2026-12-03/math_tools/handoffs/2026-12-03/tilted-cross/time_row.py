"""The fourth-column Schur cost on training and the untouched evaluation archive.
All outputs here are retrospective diagnostics, with only chain standard errors."""
import json
import numpy as np
from signed import chains

def rows(y,k,a):
    U=np.array([[1.,0.],[1.25,1.]])
    v=y[:,k]
    M=U@(v[:,:3]-a*v[:,1:4]+v[:,2:])@U.T
    return np.array(np.concatenate([np.concatenate([M[:,i+j] for i in (0,1)],axis=2)
                                    for j in (0,1)],axis=1),float)

def report():
    out=[]
    for L,As in [(4,[4,6,8]),(6,[4,5,7,8])]:
        tr=chains(L,sample='circle')
        ev=chains(L)
        for k,a in enumerate(As):
            M=rows(tr,k,a).mean(0)
            assert np.linalg.eigvalsh(M[:3,:3])[0]>0 and M[3,3]>0
            x=np.r_[-np.linalg.solve(M[:3,:3],M[:3,3]),1.]
            z=x@rows(ev,k,a)@x
            schur=float(x@M@x)
            assert (schur<0)==((L,k) in [(4,1),(4,2),(6,3)])
            r=lambda v:round(float(v*1e9),5)
            out.append(dict(L=L,k=k,train_last=r(M[3,3]),train_schur=r(schur),
                            train_vector=[round(float(v),9) for v in x],test_mean=r(z.mean()),
                            test_chain_se=r(z.std(ddof=1)/np.sqrt(len(z)))))
    return dict(unit="1e-9 except vector",retrospective=True,rows=out)

if __name__=='__main__':print(json.dumps(report(),indent=2))
