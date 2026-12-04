"""Recompute the three-time source denominators and registered two-arm tests."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from math import isqrt, sqrt
from pathlib import Path

import numpy as np
from scipy.stats import f as fisher, t as student

HERE=Path(__file__).resolve().parent
DAY=HERE.parent
Q=F(1,20)
S=F(17,16)
BETA=F(2299188,1000000)
UNIT=10**26
PAD=F(1,10**9)
ONE=F(1)
ZERO=F()

def sqroot(q):
    if q < 0:
        raise ValueError("negative square root")
    u=isqrt(q.numerator*UNIT**2//q.denominator)
    return F(u,UNIT),F(u+1,UNIT)

def add(a,b):
    return (a[0]+b[0],a[1]+b[1])

def pm(a,b):
    return (a[0]-b[1],a[1]-b[0])

def prod(a,b):
    x=[s*t for s in a for t in b]
    return min(x),max(x)

def scale(a,z):
    return prod(a,(z,z))

def mag(a):
    return max(abs(a[0]),abs(a[1]))

def dist(a):
    return max(a[0],-a[1],ZERO)

def boundrow(data,weight):
    series=data@weight
    return series, sum(abs(x) for x in weight)*PAD

def crit(n,count,alpha=F(1,20)):
    q=student.ppf(1-float(alpha)/(2*count),n-1)
    return F(int(np.ceil(q*10**9)),10**9)

def band(y,k,pad=PAD):
    n=len(y)
    avg=sum(y,ZERO)/n
    se=sqroot(sum(((v-avg)**2 for v in y),ZERO)/(n*(n-1)))[1]
    half=k*se+pad
    return dict(mean=avg,se=se,interval=(avg-half,avg+half),
                hot_minus_cold=sum(y[1::2],ZERO)/(n//2)-sum(y[::2],ZERO)/(n//2))

def bnd(data,w,k):
    x,p=boundrow(data,w)
    return band(x,k,p)

def tab(x):
    # Round each chain mean onto exact binary rational inputs before statistical arithmetic.
    return np.array([[sum(map(F.from_float,r),ZERO)/len(r) for r in chain.T]
                     for chain in x],dtype=object)

def eye(n):
    return np.eye(n,dtype=int).astype(object)

def get(path,key="frames"):
    with np.load(path,allow_pickle=False) as f:
        return f[key]

def old_tab(frames):
    h=frames[...,45:66].reshape(*frames.shape[:2],7,3)
    return tab(h.reshape(*h.shape[:2],-1))

def new_tab(frames):
    # First two slots of each new triple are already observed M and B.
    # Work in their native units; reproduce old raw coefficients only in the old table.
    return tab(frames[...,:46])

def layout_old():
    e=eye(21)
    M=e[::3]; R=e[1::3]; RR=e[2::3]
    return M,R-S*M,RR[0]-2*S*R[0]+S*S*M[0]

def layout_new():
    e=eye(46)
    M=np.array([e[40],*(e[0:18:3])],dtype=object)
    B=np.array([e[41],*(e[1:18:3])],dtype=object)
    return M,B,e[44]

def inverse_word_costs(wm,wb):
    magnetic=304/BETA**2
    # Six 1x2 orientations, each edge is in twelve rectangles. Sum of
    # squared coefficients in the cyclically projected R' is 4/3.
    rectangle=12*F(4,3)*((1+4/BETA)**6-1)/4
    bcost=(sqroot(rectangle)[1]+S*sqroot(magnetic)[1])**2
    return wm+magnetic,wb+bcost


def calc_targets(x,layout,L,old):
    M,B,Wb=layout
    n=len(x); k=crit(n,26)
    bas=lambda w:bnd(x,w,k)
    base={name:bas(w) for name,w in [('M0_square',M[0]),('B0_square',Wb),
                                       ('M0_B0',B[0])]}
    wm,wb,g=[base[name]['interval'] for name in base]
    results={}
    for name,c in directions(L).items():
        a,b,_=c
        mp=lambda r,j:sum((c[i]*r[j+i] for i in range(3)),0*r[0])
        v={key:bas(w) for key,w in [('pre_M',mp(M,0)),('pre_B',mp(B,0)),
                                      ('shift_M',mp(M,1)),('shift_B',mp(B,1)),
                                      ('inverse_polynomial',a*a*M[1]+2*a*b*M[0]+
                                       (b*b+2*a)*M[1]+2*b*M[2]+M[3])]}
        def projection(m,r):
            corrected=pm(r,prod(g,prod(m,(1/wm[1],1/wm[0]))))
            return dist(m)**2/wm[1]+dist(corrected)**2/wb[1]
        u0=projection(v['pre_M']['interval'],v['pre_B']['interval'])
        direct=projection(v['shift_M']['interval'],v['shift_B']['interval'])
        inv=a*a*304/(BETA**2)+v['inverse_polynomial']['interval'][1]
        if inv<=0: raise ValueError("inverse moment upper must be positive")
        root_low=ZERO
        discr=b*b-4*a
        if a>0 and b<0 and discr>0:
            root_low=max(ZERO,(-b-sqroot(discr)[1])/2)
        signed=root_low**2*max(ZERO,-v['pre_M']['interval'][1])**2/wm[1]
        neg_m,neg_b=inverse_word_costs(wm[1],wb[1])
        e1=max(dist(v['pre_M']['interval'])**2/neg_m,
               dist(v['pre_B']['interval'])**2/neg_b)
        odd=e1*sqroot(e1/inv)[0]
        results[name]=dict(rows=v,early_norm_lower=u0,inverse_upper=inv,
                           jensen_lower=u0**3/inv**2,wall_response_lower=direct,
                           sign_window_lower=signed,half_step_lower=odd,lower=max(direct,signed,odd,u0**3/inv**2))
    return dict(n=n,critical=k,source_costs=base,targets=results,
                simultaneous_edges_per_box=13)

def directions(L):
    return {'u':(ZERO,-Q,ONE),'p':(F(13 if L==4 else 17,4096),
                                      F(-842 if L==4 else -659,4096),ONE)}

def certificate(L,dat,layout,training,k):
    def template(layout):
        M,B,WB=layout
        delta=ZERO if L==4 else F(1,4)
        return np.array([M[:3], B[:3], B[1:4]-delta*M[1:4]],dtype=object)
    train=template(layout_old())
    means=np.array([sum(x,ZERO)/len(training) for x in training.T],dtype=object)
    val=train@means
    A,B=val[0,:2],val[1,:2]
    det=A[0]*B[1]-A[1]*B[0]
    inverse=np.array([[B[1],-A[1]],[-B[0],A[0]]],dtype=object)/det
    freeze=lambda x:np.array([F(round(65536*v),65536) for v in x],dtype=object)
    r=freeze(-inverse@val[:2,2])
    ell=freeze(-val[2,:2]@inverse)
    raw=template(layout)
    prim=raw.copy()
    for j in range(3):
        prim[j,2]=raw[j,2]+sum((r[i]*raw[j,i] for i in range(2)),0*raw[0,0])
    for j in range(3):
        prim[2,j]=prim[2,j]+sum((ell[i]*prim[i,j] for i in range(2)),0*raw[0,0])
    w=[*prim.reshape(9,-1),layout[0][0],layout[2]]
    # The alternate grouped read arrives in the same native eleven scalar coordinates.
    if isinstance(dat,tuple):
        olddata,newdata=dat
        old_w,_=certificate(L,olddata,layout_old(),training,None)
        new_w,_=certificate(L,newdata,layout_new(),training,None)
        yo=(olddata@old_w.T).reshape(16,3,-1).sum(axis=1)/3
        yn=(newdata@new_w.T).reshape(16,2,-1).sum(axis=1)/2
        y=(yo+2*yn)/3
        pads=[F(o+2*n)/3 for o,n in zip(np.abs(old_w).sum(1),np.abs(new_w).sum(1))]
        bands=[band(col,k,p*PAD) for col,p in zip(y.T,pads)]
    elif k is None:
        return np.array(w,dtype=object),(r,ell)
    else:
        bands=[bnd(dat,z,k) for z in w]
    I=[v['interval'] for v in bands]
    D=pm(prod(I[0],I[4]),prod(I[1],I[3]))
    if D[0]<=0: raise ValueError("unresolved early pivot")
    residual=add(prod(I[6],pm(prod(I[4],I[2]),prod(I[1],I[5]))),
                 prod(I[7],pm(prod(I[0],I[5]),prod(I[3],I[2]))))
    schur=pm(I[8],prod(residual,(1/D[1],1/D[0])))
    detlo=D[0]*dist(schur)
    # Bound inverse via the Frobenius norm of adj(prim). All cofactors signed.
    cof=[]
    for i,j in product(range(3),repeat=2):
        rows=[k for k in range(3) if k!=i];cols=[k for k in range(3) if k!=j]
        a,b=rows;c,d=cols
        cof.append(mag(pm(prod(I[3*a+c],I[3*b+d]),prod(I[3*a+d],I[3*b+c]))))
    # prim = L C R; both shears and their inverses have norm <= 1+||offdiag||_2.
    shear=(1+sqroot(sum(t*t for t in ell))[1])*(1+sqroot(sum(t*t for t in r))[1])
    wm,wb=I[9][1],I[10][1]
    delta=ZERO if L==4 else F(1,4)
    read_cost=wm+wb+(sqroot(wb)[1]+delta*sqroot(wm)[1])**2
    early=(detlo/shear)**2/(sum(t*t for t in cof)*read_cost)
    # For ||c||_2=1, G_-1 is PSD; its trace is W_-1+W1+W3.
    # Reflection symmetry and trace Holder imply 0<=Wj<=W0 for j in [0,N].
    inv_trace=304/(BETA**2)+3*wm
    im,ib=inverse_word_costs(wm,wb)
    third0=(sqroot(wb)[1]+delta*sqroot(wm)[1])**2
    third1=(sqroot(third0)[1]+abs(ell[0])*sqroot(im)[1]+abs(ell[1])*sqroot(ib)[1])**2
    positive=(wm,wb,(sqroot(third0)[1]+abs(ell[0])*sqroot(wm)[1]+abs(ell[1])*sqroot(wb)[1])**2)
    inverse_costs=(im,ib,third1)
    def weighted(costs):
        price=sum(costs[i]*sum(x*x for x in cof[3*i:3*i+3]) for i in range(3))
        return detlo**2/(3*(1+sqroot(sum(t*t for t in r))[1])**2*price)
    early=max(early,weighted(positive))
    half=weighted(inverse_costs)
    half_shift=half*sqroot(half/inv_trace)[0]
    scaled=max(early**3/inv_trace**2,half_shift)
    # Each cofactor column also controls its own inverse-time source cost.
    # The third source in the transformed basis is r0+r1*x+x*x.
    wi=I[1][1]
    w2=pm(pm(I[2],scale(I[0],r[0])),scale(I[1],r[1]))[1]
    w3=sqroot(w2*wm)[1]  # W3^2 <= W2 W4, W4 <= W0.
    t0,t1=sqroot(im)[1],sqroot(wi)[1]
    t2=abs(r[0])*t0+abs(r[1])*t1+sqroot(w3)[1]
    transfer=ZERO
    if detlo>0:
        col=[sum(cof[3*i+j]*sqroot(inverse_costs[i])[1] for i in range(3))/detlo
             for j in range(3)]
        relative_inverse=sum(z*t for z,t in zip(col,(t0,t1,t2)))
        # z_j entries satisfy |z_j|<=col_j sqrt(G1). The spectral
        # Cauchy-Hölder bound is G2 >= G1^(3/2)/sqrt(G_-1).
        transfer=half/relative_inverse
        scaled=max(scaled,transfer)
    return dict(critical=k,r=tuple(r),ell=tuple(ell),rows=bands,pivot=D,
                last=schur,det_lower=detlo,adj_frobenius_sq_upper=sum(t*t for t in cof),
                reader_trace_upper=read_cost,early_gram_lower=early,
                half_step_gram_lower=half,reader_inverse_costs=inverse_costs,
                thermal_inverse_trace_upper=inv_trace,trace_transfer_lower=half_shift,
                columnwise_transfer_lower=transfer,three_time_gram_lower=scaled)

def new_direct(x,L):
    e=eye(46)
    n=len(x);k=crit(n,16)
    root=sqroot(F(L))
    v={}
    for idx,(name,c) in enumerate(directions(L).items()):
        rr={}
        for i,key in enumerate(('M','B','P')):
            z=bnd(x,sum((z*e[3*j+i] for j,z in enumerate(c)),0*e[0]),k)
            z['plane_interval']=prod(z['interval'],(1/root[1],1/root[0]))
            rr[key]=z
        # First-class signed two-arm product includes a per-primitive pad for all nine source terms.
        d=band(x[:,18+idx],k,sum(abs(v) for v in c)**2*PAD)
        canonical=sum((a*b*e[3*(i+j+1)] for i,a in enumerate(c) for j,b in enumerate(c)),0*e[0])
        diag=bnd(x,canonical,k)
        single=bnd(x,e[38+idx],k)
        v[name]=dict(readers=rr,direct=d,canonical_diagnostic=diag,
                     single_read_se=single['se'],orders=tuple(c))
    return dict(critical=k,targets=v)

def three_node_control():
    # Three nodes with positive transferred norm; project exactly against both fixed readers.
    x=(F(1,10),F(1,5),F(3,10))
    w=[sum((v**i for v in x),ZERO)/3 for i in range(7)]
    d=w[1]*w[3]-w[2]**2
    a=(w[2]*w[4]-w[3]**2)/d
    b=(w[2]*w[3]-w[1]*w[4])/d
    wave=[z*(a+b*z+z*z) for z in x]
    assert sum(wave,ZERO)==sum((z*v for z,v in zip(x,wave)),ZERO)==0
    q=sum((v*v for v in wave),ZERO)/3
    assert q>0
    return dict(coefficients=[str(a),str(b),"1"],denominator=str(q),third_reader_response="0")


def moment_floor(m,cohort):
    k=crit(len(cohort),4)
    def s(j):
        return bnd(cohort,m[j+2]-2*Q*m[j+1]+Q**2*m[j],k)
    a,b=s(0),s(2)
    if a['interval'][0]<=0:
        raise ValueError("zero lag filtered denominator cannot be inverted")
    return dict(s0=a,s2=b,s4_lower=max(ZERO,b['interval'][0])**2/a['interval'][1])


def plane_costs(direct,L):
    if L==4:
        file=DAY/'physical37-measure/report.json'
        archive=json.loads(file.read_text())
        h,w=archive['h_gram'],archive['w_gram']
    else:
        file=DAY/'physical38-measure/report.json'
        archive=json.loads(file.read_text())
        h,w=archive['H'],archive['W']
    idx=dict(P=0,B=3,M=5)
    args={}
    for name,read in direct['targets'].items():
        d=max(ZERO,read['direct']['interval'][1])
        args[name]={}
        for g,row in read['readers'].items():
            # Prior JSON prints rounded binary64 versions of rational endpoints.
            # Widen each upper by a decimal 10^-15 to cover that conversion.
            hmax=F.from_float(h[idx[g]][1])+F(1,10**15)
            wmax=F.from_float(w[idx[g]][1])+F(1,10**15)
            cs=dist(row['plane_interval'])
            slip=cs**2-d*hmax
            share=max(ZERO,cs/sqroot(d)[1]-sqroot(hmax)[1])**2/wmax
            args[name][g]=dict(cost_upper=hmax,second_upper=wmax,
                               C2_minus_DH_lower=slip,share_lower=share)
    return args


def simple_hash(f):
    return sha256(f.read_bytes()).hexdigest()

def normed(value):
    if isinstance(value,F): return float(value)
    if isinstance(value,dict): return {k:normed(v) for k,v in value.items()}
    if isinstance(value,(tuple,list)): return [normed(v) for v in value]
    return value

def make():
    paths=[DAY/'paired-prefix/source.npz',DAY/'rest-pair/final.npz',
           DAY/'rest-pair/joint.npz',HERE/'frames.npz',HERE/'rank.npz']
    train,verify,earlier,new,extra=[get(p) for p in paths]
    assert new.shape==(2,24,24,60) and extra.shape==(32,48,60)
    with np.load(HERE/'frames.npz') as f:
        old=get(DAY/'innovation36-measure/frames.npz')[:,0,0]
        np.testing.assert_array_equal(f['anchors'][:,58:],old[:,23:25])
        raw_error=np.max(np.abs(f['anchors'][:,46:55]-old[:,14:23]))
        assert raw_error < 3e-13
    fingerprints=np.vstack((new[...,58:].reshape(-1,2),extra[...,58:].reshape(-1,2),
                            train[...,-2:].reshape(-1,2)))
    assert len(np.unique(fingerprints,axis=0))==len(fingerprints)
    ans={}
    for i,L in enumerate((4,6)):
        tr=old_tab(train[i]); v=old_tab(verify[i]); h=old_tab(earlier[i]); nx=new_tab(new[i])
        means=tr.mean(axis=0)
        Ms,Bs,_=layout_old()
        C=np.array([Ms[1:4]@means,Bs[1:4]@means],dtype=object)
        det=C[0,0]*C[1,1]-C[0,1]*C[1,0]
        c=(F(round(4096*(C[0,1]*C[1,2]-C[1,1]*C[0,2])/det),4096),
           F(round(4096*(C[1,0]*C[0,2]-C[0,0]*C[1,2])/det),4096),ONE)
        assert c==directions(L)['p']
        k=crit(48,22)
        d=dict(new_primary=new_direct(nx,L),historic_holdout=calc_targets(v,layout_old(),L,True),
               new_early_support=calc_targets(nx,layout_new(),L,False),
               historical_rank=certificate(L,v,layout_old(),tr,k),
               training_response=(C/sqrt(L)).astype(float).tolist(),
               historic_direct={},filtered_moment_control={},plane_trial={})
        d['plane_trial']=plane_costs(d['new_primary'],L)
        for cohort,table in [('training32',tr),('historic48',v),('older24',h)]:
            m=layout_old()[0]
            d['filtered_moment_control'][cohort]=moment_floor(m,table)
            d['historic_direct'][cohort]={key:bnd(table,sum((a*b*m[2+i+j]
                         for i,a in enumerate(c) for j,b in enumerate(c)),0*m[0]),crit(len(table),4))
                         for key,c in directions(L).items()}
        if L==4:
            # Nine raw fitted ranks span every menu, any real or complex linear combination.
            # Check full rank of the covariance on the sample in the primitive coordinates.
            M,B,WB=layout_old()
            raw=np.array([*M[:4],*B[:4],WB],dtype=object)
            assert np.linalg.matrix_rank(np.cov(np.array(v@raw.T,float).T))==9
            n,dimen=len(v),9
            h=sqrt(dimen*(n-1)/(n-dimen)*fisher.ppf(.975,dimen,n-dimen))
            kh=F(int(np.ceil(h*10**9)),10**9)
            d['full_selection_ellipsoid']=certificate(L,v,layout_old(),tr,kh)
        if L==6:
            ext=new_tab(extra)
            d['extra_readers_retrospective']=new_direct(ext,L)
            d['extra_plane_retrospective']=plane_costs(d['extra_readers_retrospective'],L)
            d['separate_confirm']=certificate(L,ext,layout_new(),tr,crit(len(ext),11))
            d['registered_combined']=certificate(L,(v,ext),layout_new(),tr,crit(16,11))
            d['two_box_confirm']=certificate(L,ext,layout_new(),tr,crit(len(ext),22))
            d['two_box_combined']=certificate(L,(v,ext),layout_new(),tr,crit(16,22))
        ans[str(L)]=d
    return normed(dict(boxes=ans,exact_control=three_node_control(),signed_anchor_error=float(raw_error),
                       unique_fingerprints=len(fingerprints),
                       raw_sha256=[sha256(a.tobytes()).hexdigest() for a in (new,extra)],
                       input_sha256={str(p.relative_to(DAY)):simple_hash(p) for p in
                       [*paths,DAY/'innovation36-measure/frames.npz',
                        DAY/'physical37-measure/report.json',DAY/'physical38-measure/report.json']}))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--record',action='store_true')
    args=parser.parse_args()
    results=make()
    path=HERE/'report.json'
    if args.record:
        path.write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')
    elif results!=json.loads(path.read_text()):
        raise ValueError("source or registered report mismatch")
    for side,rows in results['boxes'].items():
        print(side,'direct',rows['new_primary']['targets']['u']['direct']['interval'],
              'frozen p',rows['historic_holdout']['targets']['p']['lower'])
        for group in ('historical_rank','separate_confirm','registered_combined','two_box_confirm','two_box_combined'):
            if group in rows:
                print(side,group,rows[group]['last'],rows[group]['three_time_gram_lower'])
