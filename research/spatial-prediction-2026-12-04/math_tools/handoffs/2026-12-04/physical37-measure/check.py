"""Cold replay of chain statistics and outward bounds for ordinary Wilson fields."""
import argparse
from decimal import Decimal
from fractions import Fraction as F
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path

import numpy as np
from scipy.stats import t as student

HERE=Path(__file__).resolve().parent
PREV=HERE.parent/'innovation36-measure'
PAD=F(1,10**9)
ENCODE_PAD=F(1,10**16)  # safely encloses binary64 presentation of earlier bounds (all |x|<.4)
UNIT=10**24
ONE=F(1)
NAMES=('P','B','M')
PAIRS=((0,0),(0,1),(0,2),(1,1),(1,2),(2,2))

def root(x):
    if x<0:raise ValueError('negative norm in certificate')
    k=isqrt(x.numerator*UNIT*UNIT//x.denominator)
    return F(k,UNIT),F(k+1,UNIT)

def endpoints(x):
    return (F(x[0])-ENCODE_PAD,F(x[1])+ENCODE_PAD)

def intersection(a,b):
    lo=max(a[0],b[0]);hi=min(a[1],b[1]);
    if lo>hi:raise ValueError('independent intervals have empty intersection')
    return lo,hi

def magnitude(x):
    return max(F(),x[0],-x[1])

def scaled(x,k):
    a=k*x[0];b=k*x[1]
    return min(a,b),max(a,b)

def combine(weights,entries):
    bounds=[scaled(e,k) for k,e in zip(weights,entries)]
    return sum((v[0] for v in bounds),F()),sum((v[1] for v in bounds),F())

def product(a,b):
    values=[u*v for u in a for v in b]
    return min(values),max(values)

def json_numbers(x):
    if isinstance(x,F):return float(x)
    if isinstance(x,dict):return {k:json_numbers(v) for k,v in x.items()}
    if isinstance(x,(tuple,list)):return [json_numbers(v) for v in x]
    return x

def chain_band(data):
    means=[sum((F.from_float(v) for v in row),F())/len(row) for row in data]
    n=len(means);mean=sum(means,F())/n
    se=root(sum(((v-mean)**2 for v in means),F())/(n*(n-1)))[1]
    return dict(mean=mean,se_upper=se,interval=[mean-4*se-PAD,mean+4*se+PAD])

def totals(data,names):
    return {key:chain_band(data[:,:,i]) for i,key in enumerate(names)}

def weighted_gram(coeff,entries):
    return combine([(1 if i==j else 2)*coeff[i]*coeff[j] for i,j in PAIRS],entries)

def share(c_over_sqrtd,w,h):
    if h<0 or w[1]<=0:raise ValueError('inconsistent norm estimate')
    return max(F(),c_over_sqrtd-root(h)[1])**2/w[1]

def certify(c,d,w,h):
    c_lo=magnitude(c);c_over_d=c_lo/root(d)[1]
    simple=share(c_over_d,w,h)
    angle=F()
    if w[0]>0:
        a=min(ONE,c_over_d/root(w[1])[1]);b=min(ONE,root(h/w[0])[1])
        angle=max(F(),a*root(1-b*b)[0]-b*root(1-a*a)[1])**2
    return dict(C=c,D_upper=d,W=w,H_upper=h,margin_lower=c_lo*c_lo-d*h,
                direct_share_lower=simple,angle_share_lower=angle,share_lower=max(simple,angle))

def load_archive(p,columns):
    with np.load(p,allow_pickle=False) as d:x=d['frames']
    if x.shape!=(32,32,columns) or not np.isfinite(x).all():raise ValueError(str(p))
    np.testing.assert_array_equal(x[:,:,-3],16*12*8)
    return x

def source_b_slope(data,tag):
    # Zero-momentum cyclic rotation cancels the alternating sum, for each time lag.
    # The factor sqrt(4)=2 converts the volume word to a single transverse plane.
    x=data[:,:,45:66].reshape(32 if tag=='32' else 48,-1,7,3)
    exact=[]
    for c in x:
        rows=[]
        for f in c:
            rows.append((F.from_float(f[1,1])-F(17,16)*F.from_float(f[1,0]))/2)
        exact.append(sum(rows,F())/len(rows))
    n=len(exact);avg=sum(exact,F())/n
    se=root(sum(((v-avg)**2 for v in exact),F())/(n*(n-1)))[1]
    pad=F(33,32)*PAD
    return dict(mean=avg,se_upper=se,interval=[avg-4*se-pad,avg+4*se+pad])

def make():
    first_path=HERE/'frames.npz';second_path=HERE/'magnetic.npz';prior_path=PREV/'report.json'
    a=load_archive(first_path,22);b=load_archive(second_path,27)
    with np.load(PREV/'frames.npz',allow_pickle=False) as f:old_id=f['frames'][0,:,:,23:25]
    fingerprints=np.concatenate((a[:,:,-2:].reshape(-1,2),b[:,:,-2:].reshape(-1,2),old_id.reshape(-1,2)))
    if len(np.unique(fingerprints,axis=0))!=len(fingerprints):raise ValueError('field reuse')
    previous=json.loads(prior_path.read_text(),parse_float=Decimal)
    v=previous['boxes']['4'];old=v['intersection_source'];rows=v['rows']
    first=totals(a,[prefix+p for prefix in ('H','same','diag','W','Qnorm') for p in ('PP','PB','BB')]+['bareP','bareB','avgP','avgB'])
    pairs=[NAMES[i]+NAMES[j] for i,j in PAIRS]
    second=totals(b,[prefix+p for prefix in ('H','same','diag','W') for p in pairs])
    h=[second['H'+p]['interval'] for p in pairs]
    w=[second['W'+p]['interval'] for p in pairs]
    for j in (0,1,3):h[j]=intersection(h[j],first['H'+pairs[j]]['interval'])
    for j,key in [(0,'new_P_single_W'),(3,'new_B_W'),(5,'new_M_W')]:
        w[j]=intersection(w[j],endpoints(rows[key]['endpoints']))
    paths=[first_path,second_path,prior_path,PREV/'frames.npz',
           HERE.parent/'paired-prefix/source.npz',HERE.parent/'rest-pair/final.npz']
    bs={}
    for n,p in zip(('32','48'),paths[-2:]):
        with np.load(p,allow_pickle=False) as d:bs[n]=source_b_slope(d['frames'][0],n)
    slopes=[endpoints(rows['new_P_time1_6bare']['endpoints']),
            intersection(bs['32']['interval'],bs['48']['interval']),endpoints(old['m1'])]
    times={};targets={}
    for name,alpha in [('mirror',F(53988,10**6)),('svd',F(244,4096))]:
        data=v['weak'][name];d=F(data['transverse_P']['D_upper'])+ENCODE_PAD
        cp=endpoints(data['transverse_P']['C']);cb=endpoints(data['slab_B']['C'])
        c_m=combine((ONE,F(1,20)-alpha),(endpoints(old['mn']),slopes[2]))
        c=(cp,cb,c_m);times[name]=(alpha,c,d)
        standalone={}
        for i,s in enumerate(('transverse_P','slab_B')):
            sym=NAMES[i]*2
            old_w=endpoints(data[s]['W'])
            standalone[s]=certify(c[i],d,old_w,first['H'+sym]['interval'][1])
        # Grid selection is covered by the single joint event for the whole Gram/covariance.
        def mixture(coeff):
            return certify(combine(coeff,c),d,weighted_gram(coeff,w),weighted_gram(coeff,h)[1])
        best=None
        for j in range(-16,25):
            coeff=(F(j,8),ONE,F());trial=mixture(coeff)
            if best is None or trial['share_lower']>best['share_lower']:best=dict(coeff=coeff,**trial)
        targets[name]=dict(alpha=alpha,first_cohort=standalone,combined_event_PB_grid=best)
    a11=endpoints(old['d11'])[1];b1n=max(map(abs,endpoints(old['d1n'])))
    e=endpoints(old['dnn'])[1];a1=slopes[2][0];ell_n=max(map(abs,endpoints(old['mn'])))
    center=F(1,20)
    def cover(r):
        d=a11*r*r+2*b1n*r+e
        out_c=max(F(),a1*r-ell_n)
        outer=share(out_c/root(d)[1],w[5],h[5][1]);inside=[]
        for i in (0,1):
            lower=max(c[i][0]+scaled(slopes[i],alpha-center-r)[0] for alpha,c,_ in times.values())
            idx=(0,3)[i]
            inside.append(share(max(F(),lower)/root(d)[1],w[idx],h[idx][1]))
        return dict(radius=r,D_disk_upper=d,outer_M=outer,inner_P=inside[0],inner_B=inside[1],uniform=min(outer,max(inside)))
    # Outside is increasing; both inside bounds are decreasing (the cost denominator increases).
    lo,hi=0,40000
    while lo+1<hi:
        mid=(lo+hi)//2;vrow=cover(F(mid,10**6))
        if vrow['outer_M']<max(vrow['inner_P'],vrow['inner_B']):lo=mid
        else:hi=mid
    best=max((cover(F(i,10**6)) for i in (lo,hi)),key=lambda y:y['uniform'])
    # A low-denominator rational trial selected on the matrix event. No projection
    # cross term is discarded when computing either its cost or its naked norm.
    coeff=(F(7,8),ONE,F(-1,2))
    gw=weighted_gram(coeff,w);gh=weighted_gram(coeff,h)[1];slope=combine(coeff,slopes)
    for name,(_,c,d) in times.items():
        targets[name]['three_word_trial']=dict(coeff=coeff,**certify(combine(coeff,c),d,gw,gh))
    def mixed_disk(radius):
        d=a11*radius**2+2*b1n*radius+e
        cbounds={name:combine(coeff,c)[0]+product(slope,(alpha-center-radius,alpha-center+radius))[0]
                 for name,(alpha,c,_) in times.items()}
        c=max(cbounds.values());inner=share(max(F(),c)/root(d)[1],gw,gh)
        outer=cover(radius)['outer_M']
        return dict(coeff=coeff,radius=radius,inner_C_lower=c,inner_C_by_anchor=cbounds,
                    D_disk_upper=d,slope=slope,W=gw,H_upper=gh,outer_M=outer,
                    inner_combination=inner,uniform=min(inner,outer))
    mixed=mixed_disk(F(2,125))
    diag={}
    for name,arr,cols in [('first',a,[0,1,2]),('second',b,[0,1,2,3,4,5])]:
        diag[name]={}
        for k in cols:
            raw=arr[:,:,k];c=raw.mean(axis=1);loo=(c.sum()-c)/(len(c)-1)
            diag[name][str(k)]=dict(cold=float(raw[::2].mean()),hot=float(raw[1::2].mean()),
                first_half=float(raw[:,:16].mean()),second_half=float(raw[:,16:].mean()),
                leave_one_chain_extrema=[float(loo.min()),float(loo.max())])
    # Old full two-box event + 3 primary H + 12 secondary H,W + 2 B-slope marginals.
    risk=float(previous['chain_risk_union'])+2*(3+12+1)*student.sf(4,31)+2*student.sf(4,47)
    six=previous['boxes']['6'];six_gate={}
    for key,values in six['weak'].items():
        six_gate[key]={}
        for label in ('transverse_P','slab_B'):
            old_word=values[label];c=endpoints(old_word['C']);du=F(old_word['D_upper'])+ENCODE_PAD
            threshold=magnitude(c)**2/du
            if abs(float(threshold)-float(old_word['cost_pass_threshold']))>1e-13:
                raise ValueError('six-cube gate does not reproduce the source value')
            six_gate[key][label]=dict(C=c,D_upper=du,H_upper=F(old_word['H'][1])+ENCODE_PAD,
                                      strict_sufficient_cost_threshold=threshold)
    return json_numbers(dict(targets=targets,complex_cover=best,complex_mixed_cover=mixed,first=first,second=second,
            h_gram=h,w_gram=w,slopes=slopes,additional_B_slope=bs,
            original_source_parameters=dict(a11=a11,b1n=b1n,e=e,a1=a1,ell_n=ell_n),
            sample_diagnostics=diag,nominal_union_risk=float(risk),six_cube_previous_cost_targets=six_gate,
            input_sha256={str(p.relative_to(HERE.parent)):sha256(p.read_bytes()).hexdigest() for p in paths}))

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--record',action='store_true')
    args=ap.parse_args();r=make();path=HERE/'report.json'
    if args.record:path.write_text(json.dumps(r,indent=2,ensure_ascii=False)+'\n')
    elif r!=json.loads(path.read_text()):raise ValueError('stored statistics or inputs changed')
    for name,target in r['targets'].items():
        print(name,{s:d['share_lower'] for s,d in target['first_cohort'].items()})
    print('complex two-time cover',r['complex_cover']);print('three-word cover',r['complex_mixed_cover'])
    print('union model risk',r['nominal_union_risk'])
