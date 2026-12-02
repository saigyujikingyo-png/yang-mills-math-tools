"""Zero-momentum reflected Wilson time differences with exact subgrid alias correction."""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from hashlib import sha256
from math import cosh
from pathlib import Path
import subprocess
from tempfile import NamedTemporaryFile, TemporaryDirectory

import numpy as np
from scipy.linalg import eigvalsh
from scipy.optimize import brentq
from scipy.stats import t as student_t

DATA = Path(__file__).with_name('radial_shell_wilson_profile_data')
REPLAY = Path(__file__).with_name('trace_rest_archive_data')
MARKS = ('smooth1','smooth2','raw1')


def axial_weights(orbits, n):
    axial = np.all(orbits[:,:3]==0,axis=1) & (orbits[:,3]!=0)
    k = 2*np.pi*orbits[:,3]/n
    return -n**3*np.cos(np.outer(np.arange(n),k))*(axial*np.sin(k/2)**2)


def replay_one(binary,length,chain):
    name=f'L{length}_chain{chain:02d}'
    dest=REPLAY/(name+'.npz')
    with np.load(DATA/(name+'.npz')) as original:
        baseline=original['planes'][:,:,2]+.1
    signature=sha256(baseline.tobytes()).hexdigest()
    if dest.exists():
        with np.load(dest) as old:
            if (old['faces'].shape==(len(baseline),4,2,length) and
                    float(old['previous_plane_error'])<1.5e-8 and str(old['original_planes_sha256'])==signature):
                return name,'available'
    job=subprocess.run([binary,str(length),str(chain),DATA/(name+'_warm.csv')],capture_output=True)
    if job.returncode:
        raise RuntimeError(f'{name} {job.stderr.decode()}')
    h=2 if length==24 else 1
    n=length//h
    table=np.frombuffer(job.stdout,dtype=np.float64).reshape(-1,8*length+h*n)
    faces=table[:,:8*length].reshape(-1,4,2,length)
    observed=table[:,8*length:].reshape(-1,h,n)
    assert baseline.shape==observed.shape
    error=float(np.max(np.abs(observed-baseline)))
    if error>=1.5e-8:
        raise ValueError(f'{name} archived planes disagree by {error}')
    with NamedTemporaryFile(dir=REPLAY,prefix=name+'-',suffix='.npz',delete=False) as staged:
        staged_path=Path(staged.name)
    try:
        np.savez_compressed(staged_path,faces=faces,previous_plane_error=error,original_planes_sha256=signature)
        staged_path.replace(dest)
    finally:
        if staged_path.exists():
            staged_path.unlink()
    return name,error


def replay(workers):
    REPLAY.mkdir(exist_ok=True)
    with TemporaryDirectory() as tmp:
        binary=Path(tmp)/'replay'
        subprocess.run(['g++','-O3','-march=native','-std=c++17',
                        str(Path(__file__).with_name('trace_rest_archive_replay.cpp')),'-o',binary],check=True)
        subprocess.run([binary,'--check'],check=True)
        # Start the long trajectories before filling the remaining slots with coarse chains.
        jobs=[(length,c) for length in (24,12,16) for c in range(12)]
        with ThreadPoolExecutor(max_workers=workers) as pool:
            running=[pool.submit(replay_one,binary,length,c) for length,c in jobs]
            for i,future in enumerate(as_completed(running),1):
                print(i,'/',len(running),*future.result(),flush=True)


def lag_table(path):
    with np.load(path) as data:
        planes = data['planes']
        n = planes.shape[-1]
        # Each mark is already a spatial mean. The fine-law target requires two
        # independent spatial offsets at the same global time offset per field.
        y = planes-np.roll(planes,-1,axis=-1)
        left,right = y[:,0],y[:,-1]
        discrepancy = (left-right)/np.sqrt(2.)
        cross, alias = [],[]
        for k in range(n):
            a = np.roll(left,-k,axis=-1)
            b = np.roll(right,-k,axis=-1)
            cross.append(-n**3*(left*b+right*a).mean(axis=-1)/2)
            alias.append(-n**3*(discrepancy*np.roll(discrepancy,-k,axis=-1)).mean(axis=-1))
        cross = np.stack(cross,axis=-1)
        alias = np.stack(alias,axis=-1)
        weights = axial_weights(data['orbits'],n)
        axial = np.einsum('dmk,nk->dmn',data['orbit_power'],weights)
        return np.stack([cross,axial-alias,axial,alias],axis=1)


def mean_se(samples):
    return np.mean(samples,axis=0),np.std(samples,axis=0,ddof=1)/np.sqrt(len(samples))


def moments(length):
    return np.stack([lag_table(DATA/f'L{length}_chain{chain:02d}.npz') for chain in range(12)])


def matrix(seq,start,dimension=2):
    return seq[...,start + np.add.outer(np.arange(dimension),np.arange(dimension))]


def native_moments(length):
    h=2 if length==24 else 1
    n=length//h
    by_chain=[]
    discrepancy=[]
    for chain in range(12):
        key=f'L{length}_chain{chain:02d}'
        with np.load(REPLAY/(key+'.npz')) as fit, np.load(DATA/(key+'.npz')) as original:
            baseline=original['planes'][:,:,2]+.1
            if str(fit['original_planes_sha256'])!=sha256(baseline.tobytes()).hexdigest():
                raise ValueError(f'original {key} does not match its replay')
            surface=fit['faces']
            discrepancy.append(float(fit['previous_plane_error']))
        magnetic,electric=surface[:,:,0],surface[:,:,1]
        same_midpoint=(magnetic+np.roll(magnetic,-h,axis=-1))/2
        scalar=(same_midpoint+electric)/2
        marks=np.stack([magnetic,scalar],axis=2)
        y=marks-np.roll(marks,-h,axis=-1)
        # Common-grid N^3, with all native space/time origins and four time axes.
        corr=np.stack([-n**3*(y*np.roll(y,-h*k,axis=-1)).mean(axis=(1,3))
                       for k in range(n)],axis=-1)
        for k in range(1,n):
            np.testing.assert_allclose(corr[:,:,k],corr[:,:,n-k],rtol=0,atol=1e-14)
        by_chain.append(corr)
    return np.stack(by_chain),max(discrepancy)


def ratio_upper(near,far,critical):
    n,se=mean_se(near)
    if n<=critical*se:
        return None
    def lower_margin(r):
        m,s=mean_se(r*near-far)
        return m-critical*s
    # Its derivative is at least n-critical*se, so the unique endpoint is finite.
    upper=1.
    while lower_margin(upper)<0:
        upper*=2
    low=-1.
    while lower_margin(low)>0:
        low*=2
    return brentq(lower_margin,low,upper)


def native_results(length):
    raw,err=native_moments(length)
    seq=raw.mean(axis=1)
    q=.5
    critical=student_t.ppf(1-.05/9,11)
    base=2
    n=seq.shape[-1]
    data=seq[:,0]
    near,far=matrix(data,base),matrix(data,base+1)
    contrast=q*near-far
    print('original native planes',length,'max historical plane discrepancy',err)
    print('magnetic D(2..5), x1000',np.array(mean_se(data[:,2:6])).T*1e3)
    trials=[('early single step',data[:,2],data[:,3],2),
            ('same center single step',data[:,3],data[:,4],3),
            ('same center double step',near.sum(axis=(1,2)),far.sum(axis=(1,2)),3)]
    for label,near_a,far_a,center in trials:
        gain=q*near_a-far_a
        mu,se=mean_se(gain)
        m=n/2-center
        threshold=brentq(lambda x: cosh((m-1)*x)-q*cosh(m*x),0,3)
        upper=ratio_upper(near_a,far_a,critical)
        print(label,'near, far, direct qG-H (mean, SE), x1000',
              np.array([mean_se(near_a),mean_se(far_a),[mu,se]])*1e3,
              'nine-contrast working lower (x1000)',(mu-critical*se)*1e3,
              'absolute thermal energy cutoff (ell units)',threshold,
              'working upper H/G',upper,'outside weight fraction lower',
              None if upper is None else max(0,1-upper/q),'positive chains',int(sum(gain>0)))
    same=trials[1];twice=trials[2]
    fixed_fraction=.375*twice[1]-twice[2]
    gain_adv=(q*twice[1]-twice[2])-4*(q*same[1]-same[2])
    print('paired double-step 3G/8-H, L2-4L1 (mean, SE), x1000',
          np.array([mean_se(fixed_fraction),mean_se(gain_adv)])*1e3)
    off=mean_se(contrast[:,0,1]);mu,err=mean_se(contrast)
    margin=eigvalsh(mu)[0]
    entry_t=student_t.ppf(1-.05/(2*9),11)
    print('mixing cross term (mean, SE) and smallest matrix margin, x1000',np.array(off)*1e3,
          margin*1e3,'simultaneous entrywise matrix lower, x1000',
          (margin-entry_t*np.linalg.norm(err,'fro'))*1e3)
    print('time directions checked together, hot/cold, half-chain comparisons')
    for states in (raw[::2],raw[1::2],raw[:,:raw.shape[1]//2],raw[:,raw.shape[1]//2:]):
        obs=states[:,:,0].mean(axis=(0,1));frame=q*matrix(obs,base)-matrix(obs,base+1)
        print(np.array([frame[0,0],frame.sum()])*1e3)
    # Field of temporal thickness one ell, independently recover the historical
    # equal-face scalar without spatial parity aliases from the new native sums.
    orig=seq[:,1];g,h0=matrix(orig,3),matrix(orig,4);v=np.array([1,1])
    archival=moments(length).mean(axis=1)[:,:,2]
    print('original cube cross-offset, axial alias-corrected, full plane one/two translate qG-H, x1000')
    for old in (archival[:,0],archival[:,1],orig):
        block=q*matrix(old,3)-matrix(old,4)
        print(np.array([mean_se(block[:,0,0]),mean_se(v@block@v)])*1e3)


def spectral_check():
    # Thermal reverse paths stay in the time-translation matrix, including
    # their polynomial evaluated at z^{-1}. Check directly on two-state traces.
    from fractions import Fraction as f
    n=12; z=f(2,5)
    both=lambda k:z**k+z**(n-k)
    d=lambda k:both(k-1)-2*both(k)+both(k+1)
    for start in range(2,6):
        for a,b in ((1,0),(1,1),(1,-2),(2,3)):
            expanded=a*a*d(start)+2*a*b*d(start+1)+b*b*d(start+2)
            weight=(1/z-2+z)*(z**start*(a+b*z)**2+z**(n-start)*(a+b/z)**2)
            assert expanded==weight
        assert d(n-start)==d(start)
    assert d(5)>d(6) and d(7)==d(5)
    def mixtures(step,s):
        return sum(w*(1/x**step+x**step-2)*(x**s+x**(n-s))
                   for x,w in ((f(2,5),f(7)),(f(3,4),f(1))))
    for s in (3,4):
        assert mixtures(2,s+1)*mixtures(1,s)<mixtures(1,s+1)*mixtures(2,s)
        assert mixtures(2,s)==mixtures(1,s-1)+2*mixtures(1,s)+mixtures(1,s+1)


def archived_wide_source():
    for size in (12,24,16):
        chains=moments(size).mean(axis=1)
        for mode in (0,1):
            vals=chains[:,mode,1]
            g,h=matrix(vals,4),matrix(vals,5)
            print('archived source of width 2, geometry',size,'method',mode,
                  'D(4)/2-D(5) and worst two-translation sign, x1000',
                  np.array(mean_se(g[:,0,0]/2-h[:,0,0]))*1e3,eigvalsh((g/2-h).mean(axis=0))[0]*1e3)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--replay',action='store_true')
    parser.add_argument('--workers',type=int,default=12)
    args=parser.parse_args()
    if args.replay:
        replay(args.workers)
    else:
        spectral_check()
        archived_wide_source()
        for l in (12,24,16):
            native_results(l)
