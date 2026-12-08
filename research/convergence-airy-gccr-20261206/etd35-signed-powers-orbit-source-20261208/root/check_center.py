"""Exact binary augmentation / original 4D topology checks; no Gibbs samples."""
import json
import math
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import random
import numpy as np

HERE=Path(__file__).resolve().parent
RNG=random.Random(2026120835)

def parity(x):return x.bit_count()&1

def basis(rows):
    out={}
    for row in rows:
        x=row
        while x:
            p=x.bit_length()-1
            if p in out:x^=out[p]
            else:out[p]=x;break
    return out

def contains(base,x):
    while x:
        p=x.bit_length()-1
        if p not in base:return False
        x^=base[p]
    return True

def witness(rows,face_ids,target):
    bs={}
    for row,face in zip(rows,face_ids):
        x=row;w=1<<face
        while x:
            p=x.bit_length()-1
            if p in bs:x^=bs[p][0];w^=bs[p][1]
            else:bs[p]=(x,w);break
    x=target;w=0
    while x:
        p=x.bit_length()-1
        if p not in bs:return None
        x^=bs[p][0];w^=bs[p][1]
    return w

def det(a):
    n=len(a)
    if n==0:return F(1)
    if n==1:return a[0][0]
    return sum(((-1)**j)*a[0][j]*det([r[:j]+r[j+1:] for r in a[1:]])
               for j in range(n))

def assert_psd(a):
    for k in range(1,len(a)+1):
        for ii in combinations(range(len(a)),k):
            assert det([[a[i][j] for j in ii] for i in ii])>=0

def finite_exact():
    cases=32;assignments=0;augmented=0;minor_checks=0;gap_rows=[]
    maxdb=0.
    for case in range(cases):
        ne=3;nf=5;n=1<<(ne+1)
        d=[RNG.randrange(1,1<<ne) for _ in range(nf)]
        t=[RNG.randrange(2) for _ in range(nf)]
        if not any(t):t[0]=1
        rows=[d[j]|(t[j]<<ne) for j in range(nf)]
        zz=[RNG.randrange(2) for _ in range(nf)]
        tau=[F(RNG.randrange(2,6),RNG.randrange(1,3)) for _ in range(nf)]
        tau=[x if x>1 else F(3,2) for x in tau]
        pp=[1-1/(x*x) for x in tau]
        weights=[]
        for x in range(n):
            w=F(1)
            for j in range(nf):
                w*=tau[j] if parity(rows[j]&x)==zz[j] else 1/tau[j]
            weights.append(w)
        z=sum(weights)/n;num=sum((-1 if (x>>ne) else 1)*weights[x] for x in range(n))/n
        norm=[w/(n*z) for w in weights]
        zaux=F(0);naux=F(0);pfree=F(0)
        bmat=[[F(0) for _ in range(3)] for _ in range(3)]
        amat=[[F(0) for _ in range(3)] for _ in range(3)]
        hmat=[[F(0) for _ in range(3)] for _ in range(3)]
        free=[[F(0) for _ in range(3)] for _ in range(3)]
        kernel=[[F(0) for _ in range(n)] for _ in range(n)] if case<8 else None
        phis=[[F(1),F((-1)**(x&1)),F((-1)**((x>>1)&1))] for x in range(n)]
        for mask in range(1<<nf):
            active=[j for j in range(nf) if mask>>j&1]
            sols=[x for x in range(n) if all(parity(rows[j]&x)==zz[j] for j in active)]
            if not sols:continue
            coef=F(1)
            for j in range(nf):coef*=tau[j]*(pp[j] if j in active else 1-pp[j])
            rr=len(basis([rows[j] for j in active]))
            assert len(sols)==1<<(ne+1-rr)
            aw=coef*F(len(sols),n)
            zaux+=aw
            forcing=contains(basis([rows[j] for j in active]),1<<ne)
            signs={(-1)**(x>>ne) for x in sols}
            assert forcing==(len(signs)==1)
            phi=next(iter(signs)) if forcing else 0
            assert sum((-1)**(x>>ne) for x in sols)==phi*len(sols)
            naux+=aw*phi
            if not forcing:pfree+=aw/z
            for x in sols:
                w=coef/(n*z);sx=(-1)**(x>>ne)
                for i in range(3):
                    for j in range(3):
                        vv=w*phis[x][i]*phis[x][j]
                        bmat[i][j]+=vv;amat[i][j]+=sx*vv;hmat[i][j]+=phi*vv
                        if not forcing:free[i][j]+=vv
                if kernel is not None:
                    pa=coef/weights[x]
                    for y in sols:kernel[x][y]+=pa/len(sols)
                augmented+=1
        assert zaux==z and naux==num
        for sg in [-1,1]:
            a=[[free[i][j]+sg*(amat[i][j]-hmat[i][j]) for j in range(3)]
               for i in range(3)]
            assert_psd(a);minor_checks+=7
        if kernel is not None:
            for x in range(n):
                assert sum(kernel[x])==1
                for y in range(n):
                    assert norm[x]*kernel[x][y]==norm[y]*kernel[y][x]
            flip=sum(norm[x]*kernel[x][y] for x in range(n) for y in range(n)
                     if (x>>ne)!=(y>>ne))
            assert flip==pfree/2
            kval=np.array([[float(v) for v in row] for row in kernel])
            pi=np.array([float(v) for v in norm]);sym=np.sqrt(pi)[:,None]*kval/np.sqrt(pi)[None,:]
            maxdb=max(maxdb,float(np.max(abs(sym-sym.T))))
            eig=np.linalg.eigvalsh((sym+sym.T)/2)
            gap=1-eig[-2];bb=float(num/z);bound=float(pfree)/(1-bb*bb)
            assert gap<=bound+2e-12
            gap_rows.append({"gap":float(gap),"label_rayleigh_bound":bound,"free_probability":float(pfree)})
        assignments+=n
    return {"models":cases,"binary_assignments":assignments,"consistent_augmented_states":augmented,
            "exact_source_principal_minors":minor_checks,"exact_reversible_kernels":8,
            "spectral_controls":gap_rows,"max_float_detailed_balance_error":maxdb}

def cubical(shape):
    verts=list(product(*(range(n) for n in shape)))
    def step(x,j):
        y=list(x);y[j]=(y[j]+1)%shape[j];return tuple(y)
    es=[(x,j) for x in verts for j in range(4)];ei={e:i for i,e in enumerate(es)}
    fs=[(x,a,b) for x in verts for a,b in combinations(range(4),2)]
    fi={f:i for i,f in enumerate(fs)}
    dr=[]
    for x,a,b in fs:
        dr.append(sum(1<<ei[e] for e in [(x,a),(step(x,a),b),(step(x,b),a),(x,b)]))
    cubes=[]
    for x,axes in product(verts,list(combinations(range(4),3))):
        jj=[]
        for a,b in combinations(axes,2):
            c=next(j for j in axes if j not in (a,b))
            jj.extend([fi[(x,a,b)],fi[(step(x,c),a,b)]])
        cubes.append(jj)
    neighbors=[set() for _ in fs]
    for jj in cubes:
        for j in jj:neighbors[j].update(k for k in jj if k!=j)
    t=[int(a==2 and b==3 and x[2]==shape[2]-1 and x[3]==shape[3]-1) for x,a,b in fs]
    return es,fs,dr,cubes,neighbors,t

def topology_checks():
    rows_out=[];witnesses=0;components_checked=0;free_cases=0;faces_total=0
    for shape in [(4,4,4,4),(4,4,4,8),(4,8,4,4)]:
        es,fs,dr,cubes,adj,t=cubical(shape);nf=len(fs);ne=len(es);faces_total+=nf
        assert max(map(len,adj))<=20
        assert all(sum(t[j] for j in c)%2==0 for c in cubes)
        plane=[j for j,(x,a,b) in enumerate(fs) if a==2 and b==3 and x[0]==x[1]==0]
        assert sum(t[j] for j in plane)%2==1
        matrices=[dr[j]|(t[j]<<ne) for j in range(nf)]
        for trial in range(16):
            sigma=0
            for e in RNG.sample(range(ne),min(ne,trial*2)):sigma^=1<<e
            gamma={j for j in range(nf) if t[j]^parity(dr[j]&sigma)}
            assert all(sum(j in gamma for j in c)%2==0 for c in cubes)
            remaining=set(gamma);saw=False
            while remaining:
                r=next(iter(remaining));todo=[r];cc={r};remaining.remove(r)
                while todo:
                    at=todo.pop()
                    new=adj[at]&remaining;remaining-=new;cc|=new;todo.extend(new)
                assert all(sum(j in cc for j in c)%2==0 for c in cubes)
                if sum(j in cc for j in plane)%2:
                    saw=True;assert len(cc)>=shape[0]*shape[1]
                components_checked+=1
            assert saw
            active=[j for j in range(nf) if j not in gamma]
            b0=basis([dr[j] for j in active]);b1=basis([matrices[j] for j in active])
            assert len(b0)==len(b1)
            assert not contains(b1,1<<ne);free_cases+=1
        for fraction in [0.0,.05,.1,.2]:
            active=[j for j in range(nf) if RNG.random()>=fraction]
            rows=[matrices[j] for j in active]
            forced=contains(basis(rows),1<<ne)
            equal_rank=len(basis([dr[j] for j in active]))==len(basis(rows))
            assert forced!=equal_rank
            ww=witness(rows,active,1<<ne)
            assert (ww is not None)==forced
            if ww is not None:
                sel=[j for j in active if ww>>j&1];boundary=0
                for j in sel:boundary^=dr[j]
                assert boundary==0 and sum(t[j] for j in sel)%2==1
                witnesses+=1
        rows_out.append({"shape":shape,"faces":nf,"edges":ne,"cubes":len(cubes),"max_face_degree":max(map(len,adj))})
    return {"geometries":rows_out,"original_faces":faces_total,"free_cocycle_cases":free_cases,
            "closed_components_checked":components_checked,"forced_chain_witnesses":witnesses}

def bound_checks():
    cases=0
    for beta in [.01,.1,1,10,100,100000]:
        c=1/49152
        for w in np.linspace(-1,1,1001):
            assert -2*beta*max(w,0)<=-c*beta*w+1e-12
            cases+=1
    tails=[]
    for logm in [0.,100.,1000.]:
        for beta in [1e5,3e5,1e6]:
            lq=-beta/49152+logm/1536
            q=math.exp(lq)
            if 80*q<1:
                v=4**4;area=16
                eps=6*v*q*(80*q)**(area-1)/(1-80*q)
                tails.append({"beta":beta,"log_M":logm,"q":q,"epsilon_4power4":min(1.,eps)})
    return {"pointwise_inactivity_cases":cases,"conservative_tail_controls":tails,
            "note":"Large constants retained; no practical-beta or Gibbs-frequency claim."}

def main():
    result={"status":"PASS","seed":2026120835,
            "scope":"Fraction/GF2 certificates and ordinary floating diagnostics; no Wilson Gibbs",
            "finite":finite_exact(),"topology":topology_checks(),"bounds":bound_checks()}
    (HERE/"CENTER-CHECKS.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result,indent=2))

if __name__=="__main__":main()
