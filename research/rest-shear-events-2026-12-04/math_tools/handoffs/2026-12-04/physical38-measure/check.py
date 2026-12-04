"""Bound the two preregistered six-cube costs and the frozen complex-disk trials."""
import argparse
from decimal import Decimal
from fractions import Fraction as F
from hashlib import sha256
import importlib.util
import json
from pathlib import Path

import numpy as np
from scipy.stats import t as student

HERE=Path(__file__).resolve().parent
FOUR=HERE.parent/'physical37-measure'
OLD=HERE.parent/'innovation36-measure'
spec=importlib.util.spec_from_file_location('r37_bounds',FOUR/'check.py')
base=importlib.util.module_from_spec(spec);spec.loader.exec_module(base)
ONE=F(1);ZERO=F();CENTER=F(1,20)
SLOPE_TRIALS={'P':(ONE,ZERO,ZERO),'B':(ZERO,ONE,ZERO),
              'transferred_B_plus_7P8_minus_M2':(F(7,8),ONE,F(-1,2)),
              'B_minus_3M8':(ZERO,ONE,F(-3,8))}

def signed_slope(path):
    # Average within whole chains before estimating the signed slope. Apply the
    # transverse-plane normalization only after taking the volume-word interval.
    with np.load(path,allow_pickle=False) as d:raw=d['frames'][1,:,:,48:50]
    means=[]
    for chain in raw:
        means.append(sum((F.from_float(r)-F(17,16)*F.from_float(m) for m,r in chain),F())/len(chain))
    n=len(means);avg=sum(means,F())/n
    se=base.root(sum(((v-avg)**2 for v in means),F())/(n*(n-1)))[1]
    inv=(1/base.root(F(6))[1],1/base.root(F(6))[0]);pad=F(33,16)*base.PAD
    interval=base.product((avg-4*se-pad,avg+4*se+pad),inv)
    return dict(n=n,mean_interval=base.product((avg,avg),inv),se_upper=se*inv[1],interval=interval)

def matrix(cols):
    a,b,c,d,e,f=np.moveaxis(cols,-1,0)
    return np.stack((a,b,c,b,d,e,c,e,f),axis=-1).reshape(*a.shape,3,3)

def make():
    paths=[HERE/'frames.npz',OLD/'report.json',OLD/'frames.npz',
           HERE.parent/'paired-prefix/source.npz',HERE.parent/'rest-pair/final.npz',
           FOUR/'report.json',FOUR/'check.py',FOUR/'branch.cpp',FOUR/'magnetic.cpp']
    old=json.loads(paths[1].read_text(),parse_float=Decimal);v=old['boxes']['6']
    row=v['rows'];source=v['intersection_source']
    prev=json.loads(paths[5].read_text(),parse_float=Decimal)
    data=base.load_archive(paths[0],27)
    with np.load(paths[2],allow_pickle=False) as d:old_ids=d['frames'][1,:,:,23:25]
    ids=np.concatenate([data[:,:,-2:].reshape(-1,2),old_ids.reshape(-1,2)])
    if len(np.unique(ids,axis=0))!=len(ids):raise ValueError('field reuse')
    for index in (6,18):
        if np.linalg.eigvalsh(matrix(data[:,:,index:index+6])).min()<-1e-12:
            raise ValueError('same-arm or bare Gram lost positivity')
    names=[base.NAMES[i]+base.NAMES[j] for i,j in base.PAIRS]
    stats=base.totals(data,[label+k for label in ('H','same','diag','W') for k in names])
    h=[stats['H'+k]['interval'] for k in names];w=[stats['W'+k]['interval'] for k in names]
    for index,key in [(0,'new_P_single_W'),(3,'new_B_W'),(5,'new_M_W')]:
        w[index]=base.intersection(w[index],base.endpoints(row[key]['endpoints']))
    bslopes=[signed_slope(p) for p in paths[3:5]]
    slopes=(base.endpoints(row['new_P_time1_6bare']['endpoints']),
            base.intersection(*(x['interval'] for x in bslopes)),base.endpoints(source['m1']))
    first={};anchors={};trials={}
    for key,alpha in [('mirror',F(47070,10**6)),('svd',F(232,4096))]:
        target=v['weak'][key];d_int=base.endpoints(source[key+'D']);du=d_int[1]
        if abs(du-F(target['slab_B']['D_upper']))>F(1,10**14):raise ValueError('frozen denominator changed')
        cp=base.endpoints(target['transverse_P']['C']);cb=base.endpoints(target['slab_B']['C'])
        c=(cp,cb,base.combine((ONE,CENTER-alpha),(base.endpoints(source['mn']),slopes[2])))
        anchors[key]=(alpha,c,du)
        result=base.certify(cb,du,base.endpoints(target['slab_B']['W']),h[3][1]);lower=result['margin_lower']
        upper=max(map(abs,cb))**2-max(F(),d_int[0])*max(F(),h[3][0])
        decision='passed' if lower>0 else 'method_failed' if upper<0 else 'unresolved'
        gate=base.magnitude(cb)**2/du
        if abs(gate-F(target['slab_B']['cost_pass_threshold']))>F(1,10**13):raise ValueError('frozen gate changed')
        first[key]=dict(alpha=alpha,decision=decision,strict_threshold=gate,remaining_cost_room=gate-h[3][1],
                        margin_upper=upper,**result)
        trials[key]={}
        for label,q in SLOPE_TRIALS.items():
            trials[key][label]=base.certify(base.combine(q,c),du,base.weighted_gram(q,w),base.weighted_gram(q,h)[1])
    a11=base.endpoints(source['d11'])[1];b1n=max(map(abs,base.endpoints(source['d1n'])))
    e=base.endpoints(source['dnn'])[1];mn=max(map(abs,base.endpoints(source['mn'])))
    def cover(radius):
        du=a11*radius**2+2*b1n*radius+e
        m_c=max(ZERO,slopes[2][0]*radius-mn)
        exterior=base.share(m_c/base.root(du)[1],w[5],h[5][1]);inside={}
        for label,q in SLOPE_TRIALS.items():
            slope=base.combine(q,slopes);real=[]
            for alpha,c,_ in anchors.values():
                ck=base.combine(q,c);delta=base.product(slope,(alpha-CENTER-radius,alpha-CENTER+radius))
                real.append((ck[0]+delta[0],ck[1]+delta[1]))
            c_disk=base.intersection(real[0],real[1]);wh=base.weighted_gram(q,w)
            hh=base.weighted_gram(q,h)[1]
            share=base.share(base.magnitude(c_disk)/base.root(du)[1],wh,hh)
            inside[label]=dict(coeff=q,slope=slope,real_C_enclosure=c_disk,W=wh,H_upper=hh,share_lower=share)
        chosen=max(inside,key=lambda k:inside[k]['share_lower']);inside_best=inside[chosen]['share_lower']
        return dict(radius=radius,D_disk_upper=du,outside_M_lower=exterior,inside=inside,
                    inside_winner=chosen,inside_lower=inside_best,uniform_lower=min(inside_best,exterior))
    fixed=cover(F(2,125));lo,hi=0,40000
    while lo+1<hi:
        i=(lo+hi)//2;r=cover(F(i,10**6))
        if r['outside_M_lower']<r['inside_lower']:lo=i
        else:hi=i
    grid=max((cover(F(z,10**6)) for z in (lo,hi)),key=lambda r:r['uniform_lower'])
    # Apply the same frozen radius and word to the already published four-cube
    # simultaneous event. This reads its report without refitting any coefficient.
    four_v=old['boxes']['4'];four_slopes=[base.endpoints(x) for x in prev['slopes']]
    four_h=[base.endpoints(x) for x in prev['h_gram']];four_w=[base.endpoints(x) for x in prev['w_gram']]
    old_fixed=prev['complex_mixed_cover'];r_shared=F(2,125)
    if F(old_fixed['radius'])!=r_shared:raise ValueError('the original four-cube radius changed')
    four_d=F(old_fixed['D_disk_upper'])+base.ENCODE_PAD
    four_ex=F(old_fixed['outer_M'])-base.ENCODE_PAD
    common={}
    for k in ('transferred_B_plus_7P8_minus_M2','B_minus_3M8'):
        q=SLOPE_TRIALS[k];slope=base.combine(q,four_slopes);four_c=[]
        for key,alpha in [('mirror',F(53988,10**6)),('svd',F(244,4096))]:
            c=four_v['weak'][key];cm=base.combine((ONE,CENTER-alpha),
                (base.endpoints(four_v['intersection_source']['mn']),four_slopes[2]))
            c0=base.combine(q,(base.endpoints(c['transverse_P']['C']),base.endpoints(c['slab_B']['C']),cm))
            shift=base.product(slope,(alpha-CENTER-r_shared,alpha-CENTER+r_shared))
            four_c.append((c0[0]+shift[0],c0[1]+shift[1]))
        real=base.intersection(*four_c)
        gh=base.weighted_gram(q,four_h)[1];gw=base.weighted_gram(q,four_w)
        four_inner=base.share(base.magnitude(real)/base.root(four_d)[1],gw,gh)
        six_row=fixed['inside'][k]['share_lower'];ex6=fixed['outside_M_lower']
        common[k]=dict(coeff=q,radius=r_shared,four_C=real,four_H_upper=gh,four_W=gw,
                       four_D_disk_upper=four_d,four_inside=four_inner,four_outside=four_ex,
                       six_inside=six_row,six_outside=ex6,uniform=min(four_inner,four_ex,six_row,ex6))
    diag={}
    for i,k in enumerate(names):
        x=data[:,:,i];cx=x.mean(axis=1);loo=(cx.sum()-cx)/31
        diag[k]=dict(cold=float(x[::2].mean()),hot=float(x[1::2].mean()),
                     first_half=float(x[:,:16].mean()),second_half=float(x[:,16:].mean()),
                     leave_one_extrema=[float(loo.min()),float(loo.max())])
    added=float(2*13*student.sf(4,31)+2*student.sf(4,47))
    return base.json_numbers(dict(primary=first,single_direction_trials=trials,fixed_disk=fixed,grid_disk=grid,
                       common_fixed_radius_across_two_cubes=common,
                       frame_rows=stats,H=h,W=w,b_time_slopes=bslopes,slopes=slopes,diagnostics=diag,
                       source_parameters=dict(A1=a11,B1n=b1n,E=e,ell1_lower=slopes[2][0],ell_n_abs_upper=mn),
                       risk=dict(primary_plus_old36=float(old['chain_risk_union'])+float(2*student.sf(4,31)),
                           auxiliary_added=added,all_six_with_old36=float(old['chain_risk_union'])+added,
                           both_cubes_with_round37=float(prev['nominal_union_risk'])+added),
                       frame_raw_sha256=sha256(data.tobytes()).hexdigest(),
                       input_sha256={str(p.relative_to(HERE.parent)):sha256(p.read_bytes()).hexdigest() for p in paths}))

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--record',action='store_true');args=ap.parse_args()
    r=make();path=HERE/'report.json'
    if args.record:path.write_text(json.dumps(r,indent=2,ensure_ascii=False)+'\n')
    elif json.loads(path.read_text())!=r:raise ValueError('frame statistics, frozen input or bounds changed')
    print('B gates',{k:(v['decision'],v['H_upper'],v['share_lower']) for k,v in r['primary'].items()})
    for key in ('fixed_disk','grid_disk'):
        v=r[key];print(key,v['radius'],v['inside_winner'],v['inside_lower'],v['outside_M_lower'],v['uniform_lower'])
    print('nominal union risks',r['risk'])
