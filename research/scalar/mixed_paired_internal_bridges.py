"""Four magnetic endpoint readings for two integrated, internally reconnected time bridges."""

import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.special import expit
from scipy.stats import t as student

if __package__:
    from .mixed_paired_internal_bridges_run import DATA, path
    from .mixed_paired_free_arc_boundary_run import path as arc_path
else:
    from mixed_paired_internal_bridges_run import DATA, path
    from mixed_paired_free_arc_boundary_run import path as arc_path


FOLD = np.array([0,1,2,6,7,9])


def read(file, n, chain):
    with gzip.open(file, 'rt') as stream:
        values=np.loadtxt(stream, delimiter=',', skiprows=1)
    assert values.shape[1]==n+3 and np.all(values[:,0]==chain)
    rows=values[values[:,1]==1]
    assert np.array_equal(rows[:,2],4*np.arange(1,len(rows)+1))
    return rows[:,3:]


def geometry(m):
    return tuple(np.stack([read(file(i), n, i) for i in range(12)]) for n,file in
                 [(m,lambda i:path(m,i)),(m,lambda i:arc_path(m,m,i)),
                  (2*m,lambda i:arc_path(m,2*m,i))])


def endpoints(m,h,circle,short,long):
    left=(m-1-h)//2
    ds,ns=[],[]
    for reverse in (False,True):
        c,a,b=[x[...,::-1] for x in (circle,short,long)] if reverse else (circle,short,long)
        for origin in range(m):
            ds.append(np.stack((c[...,origin],c[...,(origin+m-h)%m],a[...,left],a[...,left+h]),axis=-1))
        ns.append(b[...,[left+h,left+m,left,left+m+h]])
    return np.stack(ds,axis=2),np.stack(ns,axis=2)


def check_geometry():
    for m in (6,12):
        for h in range(1,m):
            left=(m-1-h)//2
            # Native circle: retained complement X->Y. The open path then orders U,X,Y,V.
            assert [left+h-left,left+m-(left+h),left+m+h-(left+m)]==[h,m-h,h]
            assert left+m+h < 2*m
            assert 2*m-1-(left+m+h)==m-1-(left+h)


def fit_qda(d,n):
    d,n=d.reshape(-1,4),n.reshape(-1,4)
    center=(d.mean(0)+n.mean(0))/2
    scale=np.sqrt(((d-center)**2).mean(0)/2+((n-center)**2).mean(0)/2)
    def parameters(x):
        x=(x-center)/scale
        mean=x.mean(0)
        cov=(x-mean).T@(x-mean)/len(x)+.10*np.eye(4)
        chol=np.linalg.cholesky(cov)
        return mean,np.linalg.inv(cov),2*np.log(np.diag(chol)).sum()
    pd,pn=parameters(d),parameters(n)
    def classify(x):
        def cost(p):
            mu,precision,logdet=p
            z=(x-center)/scale-mu
            return np.einsum('...i,ij,...j->...',z,precision,z)+logdet
        return expit((cost(pd)-cost(pn))/2)
    return classify


def evaluate(d,n,train,test):
    phi=fit_qda(d[train],n[train])
    a=np.square(phi(d[test])).mean(axis=(1,2))
    b=np.square(1-phi(n[test])).mean(axis=(1,2))
    sums=a+b
    se=sums.std(ddof=1)/np.sqrt(len(test))
    return {'risk':float(sums.mean()),'se':float(se),
            'upper95_working':float(sums.mean()+student.ppf(.95,len(test)-1)*se),
            'd':a.tolist(),'n':b.tolist(),
            'mean_difference':(d[test].mean(axis=(0,1,2))-n[test].mean(axis=(0,1,2))).tolist()}


def main():
    check_geometry()
    result={}
    other=np.array(sorted(set(range(12))-set(FOLD)))
    for m in (6,12):
        circles,arcs,long_arcs=geometry(m)
        target={}
        for h in range(1,m):
            d,n=endpoints(m,h,circles,arcs,long_arcs)
            forward=evaluate(d,n,FOLD,other)
            back=evaluate(d,n,other,FOLD)
            target[h]={'primary':forward,'reverse':back}
            print(m,h,*(f'{r[k]:.7f}' for r in (forward,back) for k in ('risk','se','upper95_working')))
        result[m]=target
    (DATA/'results.json').write_text(json.dumps(result,indent=2)+'\n')
    here=Path(__file__).parent
    files=[DATA/'design.md',DATA/'results.json',Path(__file__),here/'mixed_paired_internal_bridges.cpp',
           here/'mixed_paired_internal_bridges_run.py',here/'mixed_paired_free_arc_boundary.cpp']
    for m in (6,12):
        for i in range(12):files.extend([path(m,i),arc_path(m,m,i),arc_path(m,2*m,i)])
    manifest={str(f.relative_to(here)):hashlib.sha256(f.read_bytes()).hexdigest() for f in files}
    (DATA/'sha256.json').write_text(json.dumps(manifest,indent=2)+'\n')


if __name__=='__main__':main()
