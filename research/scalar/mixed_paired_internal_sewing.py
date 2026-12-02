"""Absolute interior sewing ratios and positive polynomial bounds on Wilson paths."""

import argparse
import gzip
import hashlib
import io
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import expit
from scipy.stats import t as student

if __package__:
    from . import mixed_paired_cold_absolute as ordinary
    from .mixed_paired_internal_sewing_run import DATA, path
else:
    import mixed_paired_cold_absolute as ordinary
    from mixed_paired_internal_sewing_run import DATA, path


TRAIN = [0,3,4,7]
VALID = [1,2,5,6]


def read(segment,chain):
    with gzip.open(path(segment,chain),'rt') as stream:
        lines=stream.read().splitlines()
    assert lines[0]=='record,node,walker,S,plus_even,plus_odd,minus_even,minus_odd'
    rows=np.loadtxt(io.StringIO('\n'.join(lines[1:-1])),delimiter=',').reshape(128,13,8)
    assert np.all(rows[:,:,0]==np.arange(128)[:,None]) and np.all(rows[:,:,1]==np.arange(13))
    assert np.all(np.sort(rows[:,:,2],axis=1)==np.arange(13)) and np.isfinite(rows).all()
    rates=np.array([[int(n) for n in pair.split('/')] for pair in lines[-1].split()[2:]])
    assert rates.shape==(12,2) and np.all(rates[:,1]==256)
    return rows[:,:,3:],rates[:,0]/rates[:,1]


def inputs(which):
    if which=='ordinary':
        data=np.array([[ordinary.read(s,c)[0] for c in range(8)] for s in range(8)])/96
        return {'raw':(data[:,:,:,:-1,None],data[:,:,:,1:,None])},None
    files=[[read(s,c) for c in range(8)] for s in range(8)]
    data=np.array([[item[0] for item in row] for row in files])
    swap=np.array([[item[1] for item in row] for row in files])
    return {'raw':(data[:,:,:,:-1,:1]/96,data[:,:,:,1:,:1]/96),
            'color':(data[:,:,:,:-1,1:3],-data[:,:,:,1:,3:5])},swap


def calibration(left,right):
    # Axes within a segment are independent ladders, time records, links, checker colors.
    pivots=[]
    for i in range(left.shape[2]):
        values=np.r_[left[:,:,i].ravel(),right[:,:,i].ravel()]
        pivots.append(brentq(lambda c:np.tanh((values-c)/2).mean(),values.min(),values.max(),xtol=1e-11))
    return np.array(pivots)


def factor_logs(left,right,c):
    aa=expit(left-c[None,None,:,None]).mean(axis=(0,1,3))
    bb=expit(c[None,None,:,None]-right).mean(axis=(0,1,3))
    assert np.all((0<aa)&(aa<1)&(0<bb)&(bb<1))
    return c+np.log(aa)-np.log(bb),aa,bb


def positive_log_fraction(x,degree):
    assert degree>0 and degree%2==0
    with np.errstate(divide='ignore'):
        return np.log(-np.expm1(degree*np.log(np.abs(1-2*x))))


def segment_stat(pair,train=None,valid=None):
    left,right=pair
    c=calibration(left if train is None else left[train],right if train is None else right[train])
    if valid is not None:
        left,right=left[valid],right[valid]
    z,aa,bb=factor_logs(left,right,c)
    result={'log_ratio':float(z.sum()),'min_overlap':min(aa.min(),bb.min())}
    for n in (2,8,32):
        result[f'lower{n}']=float((z+positive_log_fraction(bb,n)).sum())
        result[f'upper{n}']=float((z-positive_log_fraction(aa,n)).sum())
    return result


def segment_logs(left,right):
    return np.array([calibration(a,b).sum() for a,b in zip(left,right)])


def jack_error(values,axis=0):
    return np.sqrt((values.shape[axis]-1)*np.var(values,axis=axis))


def uncertainty(deletes,blocks,point):
    # Columns correspond to distinct segments, implemented with independent seeds.
    joint=jack_error(deletes.sum(axis=1))
    independent=np.linalg.norm(jack_error(deletes))
    time=np.std(blocks.sum(axis=1),ddof=1)/np.sqrt(len(blocks))
    se=max(joint,independent,time)
    half=student.ppf(.975,len(deletes)-1)*se
    return dict(point=float(point),se=float(se),jack_joint=float(joint),
                jack_independent_segments=float(independent),time_block=float(time),
                working_low=float(point-half),working_high=float(point+half))


def fit(pair):
    l,r=pair
    central=segment_logs(l,r)
    deleted=np.array([segment_logs(np.delete(l,i,axis=1),np.delete(r,i,axis=1)) for i in range(8)])
    blocks=np.array([segment_logs(x,y) for x,y in zip(np.split(l,4,axis=2),np.split(r,4,axis=2))])
    result=uncertainty(deleted,blocks,central.sum())
    result['segment_log_ratios']=central.tolist()
    groups={'cold':[0,2,4,6],'hot':[1,3,5,7],'A':TRAIN,'B':VALID,
            'shorter_internal_warm':[0,1,4,5],'longer_internal_warm':[2,3,6,7]}
    for name,ids in groups.items():result[name]=float(segment_logs(l[:,ids],r[:,ids]).sum())
    result['half']= [float(segment_logs(x,y).sum()) for x,y in zip(np.split(l,2,axis=2),np.split(r,2,axis=2))]
    per=[segment_stat((a,b)) for a,b in zip(l,r)]
    result['min_overlap']=float(min(x['min_overlap'] for x in per))
    return result,deleted,blocks


def held_out(pair,train,valid):
    left,right=pair
    pivots=[calibration(a[train],b[train]) for a,b in zip(left,right)]
    def evaluate(ll,rr):
        values=[]
        for a,b,c in zip(ll,rr,pivots):
            z,left_prob,right_prob=factor_logs(a,b,c)
            row=[z.sum(),min(left_prob.min(),right_prob.min())]
            for n in (2,8,32):
                row.extend([(z+positive_log_fraction(right_prob,n)).sum(),(z-positive_log_fraction(left_prob,n)).sum()])
            values.append(row)
        return np.array(values)
    l=left[:,valid];r=right[:,valid]
    central=evaluate(l,r)
    deleted=np.array([evaluate(np.delete(l,i,axis=1),np.delete(r,i,axis=1)) for i in range(len(valid))])
    blocks=np.array([evaluate(x,y) for x,y in zip(np.split(l,4,axis=2),np.split(r,4,axis=2))])
    out={'min_overlap':float(central[:,1].min())}
    for j,name in enumerate(('log_ratio','overlap','lower2','upper2','lower8','upper8','lower32','upper32')):
        if j!=1:out[name]=uncertainty(deleted[:,:,j],blocks[:,:,j],central[:,j].sum())
    return out


def rational_check():
    from fractions import Fraction as F
    from math import comb
    groups=[(F(3,10),F(7,10)),(F(4,5),F(1,5)),(F(6,13),F(7,13))]
    tilts=[(F(1,3),F(7,4)),(F(2),F(9,8)),(F(17,8),F(3,4))]
    for d,w in zip(groups,tilts):
        z=sum(a*b for a,b in zip(d,w));right=[a*b/z for a,b in zip(d,w)]
        for c in [F(1,4),F(1),F(5,2)]:
            a=sum(p*x/(x+c) for p,x in zip(d,w));b=sum(p*c/(x+c) for p,x in zip(right,w))
            assert c*a/b==z
            for n in (2,8,32):
                g=sum(2*comb(n,k)*b**(k-1)*(1-b)**(n-k) for k in range(1,n,2))
                assert b*g==1-(1-2*b)**n and c*a*g<=z
                assert (1-(1-2*a)**n)/z<=1/z


def main():
    parser=argparse.ArgumentParser();parser.add_argument('which',choices=['ordinary','internal'])
    args=parser.parse_args();rational_check()
    data,swaps=inputs(args.which);result={};extra={}
    for key,pair in data.items():
        value,dev,blocks=fit(pair)
        result[key]={'BAR':value,'A_to_B':held_out(pair,TRAIN,VALID),'B_to_A':held_out(pair,VALID,TRAIN)}
        extra[key]=(dev,blocks)
        print(key,'main log and SE',value['point'],value['se'],'min overlap',value['min_overlap'])
        for direction in ('A_to_B','B_to_A'):
            v=result[key][direction]
            print(direction,'log bounds 2,8,32',[(round(v[f'lower{n}']['point'],7),round(v[f'upper{n}']['point'],7)) for n in (2,8,32)])
    if 'color' in extra:
        dev,bl=extra['color'];old_d,old_b=extra['raw']
        result['color_minus_raw']=uncertainty(dev-old_d,bl-old_b,result['color']['BAR']['point']-result['raw']['BAR']['point'])
        result['min_swap']=float(swaps.mean(axis=1).min())
    output=DATA/f'{args.which}_results.json'
    output.write_text(json.dumps(result,indent=2)+'\n')
    here=Path(__file__).parent
    files=[output,here/'mixed_paired_internal_sewing.cpp',Path(__file__),here/'mixed_paired_internal_sewing_run.py',DATA/'design.md']
    get_file=ordinary.path if args.which=='ordinary' else path
    files.extend(get_file(s,c) for s in range(8) for c in range(8))
    (DATA/f'{args.which}_sha256.json').write_text(json.dumps({str(f.relative_to(here)):hashlib.sha256(f.read_bytes()).hexdigest() for f in files},indent=2)+'\n')


if __name__=='__main__':main()
