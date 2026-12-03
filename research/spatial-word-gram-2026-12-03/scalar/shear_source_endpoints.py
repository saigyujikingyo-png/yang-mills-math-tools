"""Bound the same Wilson midpoint variance from a fully additive-orthogonal endpoint product."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.stats import t as student

from .shear_source_bridge import CARD, RAW, J, LAGS, mul, report, replay_frames


END_DESIGN=CARD/'endpoint-design.json'
END_RAW=CARD/'endpoint-frames.npz'
CPP=Path(__file__).with_suffix('.cpp')
# (1+s)p(s) = 1-T12(2s-1)/T12(-3). Checked at 13 exact rational points.
DEN=768398401
NUM=(768398400,-768398112,768384384,-768128128,765657088,-751599616,
     700907520,-580583424,390070272,-190840832,58720256,-8388608)
EJ=(1,2,3,6,10)


def generate(path,first,workers):
    frames=replay_frames(CPP,35,workers)
    with np.load(first,allow_pickle=False) as archive:
        original=archive['frames']
    for k,j in enumerate(EJ[:2]):
        assert np.max(abs(frames[...,30+k]-original[...,6+2*J.index(j)]))<2e-12
    np.savez_compressed(path,frames=frames,design_sha256=sha256(END_DESIGN.read_bytes()).hexdigest(),
                        source_sha256=sha256(first.read_bytes()).hexdigest())


def abs_lower(interval):
    return max(0.,interval[0],-interval[1])


def unit_overlap(lower,upper_norm):
    if upper_norm<=0:
        return 0.
    value=lower/np.sqrt(upper_norm)
    if value>1.+1e-10:
        raise ValueError('moment rectangle excludes joint feasibility')
    return min(1.,value)


def product_overlap(s,p):
    # f and the residualized product have known absolute overlaps with the same unit word.
    return max(0.,s*p-np.sqrt(max(0.,(1-s*s)*(1-p*p))))


def endpoint_report(path,first):
    previous=report(first)
    with np.load(path,allow_pickle=False) as z:
        assert z['design_sha256'].item()==sha256(END_DESIGN.read_bytes()).hexdigest()
        assert z['source_sha256'].item()==previous['source_file_sha256']
        frames=z['frames']
    assert frames.shape==(2,12,64,35)
    out={}
    coeff=np.array((1.,*[-2*n/DEN for n in NUM]))
    for (side,box),data in zip(previous['boxes'].items(),frames):
        volume=int(side)**3
        rows=np.concatenate((data[...,26:30],(data[...,:13]@coeff)[...,None],
                             (data[...,13:26]@coeff)[...,None],data[...,30:]),axis=-1)
        chain=rows.mean(axis=1)
        mean=chain.mean(axis=0)
        se=chain.std(axis=0,ddof=1)/np.sqrt(len(chain))
        thermal=(2**16)*(.43**32+.43**36)+1e-11
        pad=np.full(11,thermal); pad[4:6]+=4*volume/DEN
        half=student.isf(.02/(2*22),11)*se+pad
        er=np.stack((mean-half,mean+half),axis=1)
        first_rect=np.array(box['joint_rect'])
        w=dict(zip(LAGS,first_rect[16:]))
        den=np.array(box['word_coordinates_w0_w2_w4_denominator'])
        here=dict(zip(EJ,er[6:]))
        results={}
        for name,lower in box['state_results'].items():
            if name=='v':
                additive=here[1]
            else:
                n=int(name[-1]); j=1+4*n
                additive=here[j+1].copy()
                if name.startswith('residual'):
                    if den[0]<=0:
                        additive=None
                    else:
                        scale=mul(w[j]-w[j+2][::-1],1/den[::-1])
                        additive-=mul(scale,here[1]-here[3][::-1])[::-1]
            cap=lower['norm_square_upper']
            add=0.; gain=0.
            if cap is not None and cap>0:
                if additive is not None:
                    add=unit_overlap(abs_lower(additive),cap*max(er[3,1],0.))**2
                for i in (0,1):
                    if not lower['words']: continue
                    mixed=lower['words'][i]['mixed_interval']
                    s=unit_overlap(abs_lower(mixed),cap*max(er[i,1],0.))
                    p=unit_overlap(abs_lower(er[4+i]),max(er[i,1],0.)*max(er[2,1],0.))
                    gain=max(gain,product_overlap(s,p)**2)
            upper=1.-add-gain
            assert lower['working_lower'] <= upper+1e-10
            results[name]={'whole_color_lower':lower['working_lower'],
                           'additive_explained_fraction_lower':add,
                           'extra_fully_nonadditive_fraction_lower':gain,
                           'whole_bridge_upper':upper}
        out[side]={'observable_means':mean.tolist(),'joint_rectangle':er.tolist(),
                   'kM_interval':er[4].tolist(),'kR_interval':er[5].tolist(),
                   'thermal_padding':thermal,'inverse_error':4*volume/DEN,'states':results}
    return {'source_sha256':previous['source_file_sha256'],'endpoint_sha256':sha256(path.read_bytes()).hexdigest(),
            'joint_nominal_working_coverage':.90,'boxes':out}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode',choices=('generate','report'))
    p.add_argument('--data',type=Path,default=END_RAW)
    p.add_argument('--sources',type=Path,default=RAW)
    p.add_argument('--workers',type=int,default=4)
    args=p.parse_args()
    if args.mode=='generate': generate(args.data,args.sources,args.workers)
    else: print(json.dumps(endpoint_report(args.data,args.sources),indent=2))
