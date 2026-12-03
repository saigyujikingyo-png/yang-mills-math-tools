"""Independent re-evaluation of the 78-column archive, always retaining signed cross terms."""
from hashlib import sha256
from pathlib import Path
import json
import numpy as np
from scipy.linalg import eigvalsh
from eliminate import action,cost,modes,norm,psd,schur,split,time,uncertainty,value

HERE=Path(__file__).resolve().parent
P=HERE.parent/"k2-adjacent-product"
OLD=HERE.parent/"k2-rectangle-mask"
LOCK={
    "pilot.npz":"0ddcde593f93e488954fe0f3ce944bf12659bb65eab89de09560c7e487db4ded",
    "validation.npz":"79c52a52f42fd7175578043d81401dc790ba61cfba15bb3e8958de7b3cc52b8c",
    "tangent.npz":"0dadb65df3ccce677705450f606a4ecc8b41ba6bbec4978ba5f90850a2089095",
    "report.json":"164ec622db6376bd76e4682c89f42ba103adfa929285e4124595732f5cde7c7e"}
FROZEN=np.array([-1111629,-138648,1048576])/2**20
LABELS="G H coin split flat edge single pair union delta saved gradient".split()


def frames(name):
    p=P/(name+".npz")
    assert sha256(p.read_bytes()).hexdigest()==LOCK[p.name]
    with np.load(p,allow_pickle=False) as z:
        f=z["frames"]
    assert f.shape=={'pilot':(16,48,78),'validation':(80,72,78),'tangent':(80,72,6)}[name]
    assert np.isfinite(f).all()
    return f


def unpack(x,n=3):
    A=np.zeros((n,n))
    A[np.triu_indices(n)]=x
    return A+np.triu(A,1).T


def parse(row):
    return {k:unpack(row[i:i+6]) for k,i in zip(LABELS,range(6,78,6))}


def hybrid(U,B,singles=(0,)):
    # The correction acts on the orthogonal single-support subspace only.
    ix=list(singles)
    psd(B)
    result=U-B[:,ix]@action(B[np.ix_(ix,ix)],B[ix,:])
    psd(result)
    return result


def reduced(G,H,penalty,j,radius=None):
    s=split(G,H,penalty,j,2,radius)
    return {k:s[k] for k in ('old','side','central','total','half')} | {
        'w':s['orthogonal'][0],'R':s['remainder'][0][0],'j':s['response'][0]}


def readout(avg,tangent=None):
    g=parse(avg)
    j=avg[3:6]
    G,H,h,U,d=g['G'],g['gradient'],g['H'],g['union'],g['delta']
    B=g['saved']-d
    C=hybrid(U,B)
    costs={'raw':np.zeros_like(G),'shared':g['coin'],'joint':U,
           'coin_noise_projected':g['coin']-B,'joint_single':C}
    w=FROZEN
    out={'j':j.tolist(),'G':G.tolist(),'H_gradient':H.tolist(),'H_direct':h.tolist(),
         'shared':g['coin'].tolist(),'union':U.tolist(),'delta':d.tolist(),
         'removed_coin_noise':B.tolist(),'hybrid':C.tolist(),
         'single_control':(B[0]/B[0,0]).tolist(),
         'critical_ratio':float(abs(modes(G,H)[0]).max()),
         'G_minus_single_pair':(G-g['single']-g['pair']).tolist(),
         'cross_edges':(G-g['edge']).tolist(),
         'frozen_central':{k:float(w@(G+g[k])@w) for k in ('coin','split','flat','union')},
         'old_gram_recheck':reduced(G,np.zeros_like(H),0*G,j),
         'direct_H':{k:reduced(G,h,E,j) for k,E in costs.items()}}
    for key,E in costs.items():
        s=split(G,H,E,j,2)
        s.update(frozen_time=float(w@np.asarray(s['cost'])@w),
                 frozen_center=float(w@(G+E)@w),
                 fixed_schur_cost=float(w@np.asarray(s['cost'])@w-s['remainder'][0][0]))
        out[key]=s
    out["fixed_frozen_projection"]=float(w@(G+U-d)@w)
    out["fixed_frozen_hybrid_projection"]=float(w@(G+C-d)@w)
    out['finite_joint']={str(k):reduced(G,H,U,j,k) for k in (0,1,2,4,16)}
    assert abs(out['finite_joint']['0']['total']-value(G+U,j))<1e-19
    assert abs(out['finite_joint']['16']['total']-out['joint']['total'])<1e-19
    # Reprojecting all even scores changes the off-diagonal. Use a proved interval,
    # without identifying the unknown overlapping odd-link covariance with H.
    D=G-d
    r=float(eigvalsh(d,D)[-1])
    assert 0<r<1
    q=r/(1+np.sqrt(1-r*r))
    lo=D-q*d
    out['odd_projected']={'r':r,'factor':float(q),
        'joint':uncertainty(lo+U,D+U,j),'joint_single':uncertainty(lo+C,D+C,j),
        'central_projected_joint':reduced(D,0*G,U,j),
        'central_projected_hybrid':reduced(D,0*G,C,j)}
    if tangent is not None:
        T=np.zeros_like(G)
        T[1:,1:]=unpack(tangent[3:]-tangent[:3],2)
        psd(T)
        psd(U-T)
        psd(C-T)
        A=time(G,H)
        out['pair_penalty_floor']=T.tolist()
        out['ideal_penalty_outer']=uncertainty(A+T,A+C,j)
        out['projected_ideal_outer']=uncertainty(lo+T,D+C,j)
    return out


def report():
    old=OLD/'pilot.npz'
    assert sha256(old.read_bytes()).hexdigest()=="352d1225227df7a342acfc87efd10595acfa374cbb1a1a03667aa64ce77eeca6"
    pilot=frames('pilot')
    cols=[0,1,3,4]+[a+k for a in (6,12,18,24,30,36) for k in (0,1,3)]
    with np.load(old,allow_pickle=False) as z:assert np.array_equal(z["frames"],pilot[:,:,cols])
    g=parse(pilot.mean((0,1)))['G']
    assert np.array_equal(np.rint(np.r_[-action(g[:2,:2],g[:2,2]),1.]*2**20),FROZEN*2**20)
    p=P/'report.json'
    assert sha256(p.read_bytes()).hexdigest()==LOCK[p.name]
    prior=json.loads(p.read_bytes())
    x=frames('validation').mean(axis=1)
    t=frames('tangent').mean(axis=1)
    result={}
    for label,rows in (('pilot',pilot.mean(axis=1)),('independent',x)):
        a=readout(rows.mean(0),t.mean(0) if label=='independent' else None)
        ref=prior[label]
        assert abs(a['raw']['total']-ref['fitted_all_time_three_word_unmasked'])<1e-17
        assert abs(a['raw']['remainder'][0][0]-ref['all_time_schur_gradient'])<1e-10
        assert abs(a['direct_H']['raw']['R']-ref['all_time_schur_raw'])<1e-10
        assert abs(a['old_gram_recheck']['R']-ref['schur_refit_only']['G'])<1e-10
        assert abs(a['fixed_frozen_projection']-ref['frozen_costs']['union_with_unmasked_correction']['mean'])<1e-10
        result[label]=a
    # Train the time-adjusted Schur vector on the pilot. No refitting on this check.
    # Retrospective only. The held-out data were already opened before this extension.
    for key in ('shared','joint','joint_single'):
        w=np.array(result['pilot'][key]['orthogonal'][0])
        j=x[:,3:6]@w
        K=np.asarray(result['independent'][key]['cost'])
        result[key+'_transfer']=dict(w=w.tolist(),mean=float(j.mean()),se=float(j.std(ddof=1)/np.sqrt(len(j))),
             cold_hot=[float(j[i::2].mean()) for i in (0,1)],remaining_old_cross=(K@w)[:2].tolist(),
             cost=float(w@K@w))
    se=x[:,3:6]@FROZEN
    assert abs(se.mean()-prior['working']['response']['mean'])<1e-15
    z=result['independent']
    assert abs(z['joint']['total']-z['joint']['old']-z['joint']['side']-z['joint']['central'])<1e-19
    result['source']={'pilot_overlap_terms':int(pilot.shape[0]*pilot.shape[1]*len(cols)),
                       'expanded_terms':int(pilot.size+frames('validation').size),
                       'frozen_response':float(se.mean()),'frozen_se':float(se.std(ddof=1)/np.sqrt(80)),
                       'same_validation_tangent_terms':int(t.size*72)}
    return result


if __name__=='__main__':
    print(json.dumps(report(),indent=2,allow_nan=False))
