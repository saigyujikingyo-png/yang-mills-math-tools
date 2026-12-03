"""One boundary state, two spatial Wilson words, and the fraction invisible at fixed outer links."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.stats import t as student


ROOT=Path(__file__).resolve().parents[1]
CARD=ROOT/'math_tools/handoffs/2026-12-03/source-bridge'
DESIGN=CARD/'design.json'
RAW=CARD/'source-bridge-frames.npz'
CPP=Path(__file__).with_suffix('.cpp')
PREVIOUS=ROOT/'math_tools/handoffs/2026-12-02/color-participation/color-frames.npz'
LAGS=(0,1,2,3,4,5,6,7,8,9,10,11,12,14,18)
J=(0,1,2,5,9)


def replay_frames(cpp,num_columns,workers):
    d=json.loads(DESIGN.read_text())
    jobs=[(i,L,c) for c in range(d['chains']) for i,L in enumerate(d['sides'])]
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'source-bridge'
        subprocess.run(['g++','-std=c++17','-O3','-march=native',cpp,'-o',exe],check=True)
        def sample(job):
            i,L,c=job
            args=(L,d['period'],c,d['frames'],d['warmup'],d['stride'],d['seed'])
            table=np.loadtxt(BytesIO(subprocess.check_output([exe,*map(str,args)])),delimiter=',',ndmin=2)
            assert table.shape==(d['frames'],2+num_columns) and np.isfinite(table).all()
            assert np.all(table[:,0]==c) and np.array_equal(table[:,1],np.arange(d['frames']))
            return table[:,2:]
        with ThreadPoolExecutor(workers) as pool: frames=np.stack(list(pool.map(sample,jobs)))
    return frames.reshape(d['chains'],len(d['sides']),d['frames'],num_columns).swapaxes(0,1)


def generate(path,workers):
    assert sha256(PREVIOUS.read_bytes()).hexdigest()=='a9bd3a9217a68d7b939fba9cef176047dfc0bbdbbe3897307b36962a6ca77073'
    with np.load(PREVIOUS,allow_pickle=False) as z:
        old=z['frames']
    frames=replay_frames(CPP,31,workers)
    for k,j in enumerate((2,10,18)):
        assert np.max(abs(frames[...,16+LAGS.index(j)]-old[...,4*k]))<2e-12
    np.savez_compressed(path,frames=frames,design_sha256=sha256(DESIGN.read_bytes()).hexdigest())


def angular_lower(first,cost,residual):
    # first is |<target,word>| / ||target||. The two costs bound the squared
    # norms of the predictable and conditional-residual parts of the word.
    if first<=np.sqrt(cost): return 0.
    total=cost+residual
    if first**2>total+1e-12: raise ValueError('joint rectangle excludes Hilbert feasibility')
    first=min(first,np.sqrt(total))
    denominator=first*np.sqrt(residual)+np.sqrt(cost*max(0.,total-first**2))
    return float(((first**2-cost)/denominator)**2)


def interval_scale(rect,a):
    return (a*rect if a>=0 else a*rect[::-1])


def combine(weights,rect):
    return sum((interval_scale(r,w) for w,r in zip(weights,rect)),np.zeros(2))


def mul(a,b):
    endpoints=np.outer(a,b)
    return np.array([endpoints.min(),endpoints.max()])


def square(a):
    return np.array([0 if a[0]<=0<=a[1] else min(a*a),max(a*a)])


def ways(rect,directions):
    pair={j:rect[6+2*i:8+2*i] for i,j in enumerate(J)}
    w=dict(zip(LAGS,rect[16:]))
    den=w[0]-2*w[2][::-1]+w[4]
    if den[0]<=0: den_inverse=None
    else: den_inverse=1/den[::-1]
    forms={'v':(w[0][1],pair[0])}
    for j in (1,5,9):
        n=(j-1)//4
        forms[f'ordinary_n{n}']=(w[2*j][1],pair[j])
        if den_inverse is None:
            forms[f'residual_n{n}']=(None,None)
            continue
        q=w[j]-w[j+2][::-1]
        norm=w[2*j]-mul(square(q),den_inverse)[::-1]
        weight=mul(q,den_inverse)
        against=pair[0]-pair[2][:,::-1]
        g=pair[j]-np.stack([mul(weight,b)[::-1] for b in against])
        forms[f'residual_n{n}']=(norm[1],g)
    rows={}
    for name,(norm,pairs) in forms.items():
        results=[]
        if norm is not None and norm>0:
            for a,b in directions:
                coeff=(a*a,2*a*b,b*b)
                cost=max(0.,combine(coeff,rect[:3])[1])
                residual=max(0.,combine(coeff,rect[3:6])[1])
                mixed=combine((a,b),pairs)
                first=max(0.,mixed[0],-mixed[1])/np.sqrt(norm)
                results.append({'direction':[a,b], 'mixed_interval':mixed.tolist(),
                                'predicted_cost_upper':cost, 'residual_cost_upper':residual,
                                'relative_lower':angular_lower(first,cost,residual)})
        rows[name]={'norm_square_upper':norm,'words':results,
                    'word_response_rectangle_contains_origin':bool(np.all((pairs[:,0]<=0)&(pairs[:,1]>=0))) if pairs is not None else None,
                    'working_lower':max((row['relative_lower'] for row in results),default=0.)}
    return den.tolist(),rows


def report(path):
    d=json.loads(DESIGN.read_text())
    with np.load(path,allow_pickle=False) as z:
        assert z['design_sha256'].item()==sha256(DESIGN.read_bytes()).hexdigest()
        raw=z['frames']
    assert raw.shape==(2,12,64,31)
    # Each term is a bounded cylinder insertion with span at most 22 (<24).
    # Force-tail effects in the precomputed Haar means are accounted for separately in exact_controls.
    pad=2**16*(.43**33+.43**36)+1e-11
    results={}
    for L,table in zip(d['sides'],raw):
        means=table.mean(1); center=means.mean(0); se=means.std(0,ddof=1)/np.sqrt(len(means))
        half=student.isf(.05/(2*31*len(d['sides'])),len(means)-1)*se+pad
        rect=np.stack([center-half,center+half],axis=1)
        den,rows=ways(rect,d['witness_directions'])
        results[str(L)]={'means':center.tolist(),'standard_errors':se.tolist(),
                         'word_coordinates_w0_w2_w4_denominator':den,'joint_rect':rect.tolist(),
                         'state_results':rows,'hot_cold_vM':[float(means[i::2,6].mean()) for i in (1,0)]}
    return {'source_file_sha256':sha256(path.read_bytes()).hexdigest(),
            'padding_on_separate_purity_events':pad,'nominal_joint_working_coverage':.92,'boxes':results}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode',choices=('generate','report'))
    p.add_argument('--data',type=Path,default=RAW)
    p.add_argument('--workers',type=int,default=4)
    args=p.parse_args()
    if args.mode=='generate': generate(args.data,args.workers)
    else: print(json.dumps(report(args.data),indent=2))
