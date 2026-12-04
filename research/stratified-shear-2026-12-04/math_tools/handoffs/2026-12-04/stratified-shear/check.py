"""Verify the released rows, original field IDs, reaction costs, and rational controls."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
import numpy as np
from confirmation import full as confirm
from far_label import run as remote_check
from measure import run as field_report
from point_window import run as test_window
from replay import validate
from strata_control import run as test_labels
from time_transfer import run as test_time

HERE=Path(__file__).resolve().parent
DAY=HERE.parent
ROOT=HERE.parents[3]
def data(p):
    with np.load(p,allow_pickle=False) as f:
        return f['frames']

def calculate():
    a,b=data(HERE/'frames.npz'),data(HERE/'smooth.npz')
    c=data(HERE/'confirm.npz')
    old=data(DAY/'physical39-measure/frames.npz')[:,:16,:12]
    extra=data(DAY/'physical39-measure/rank.npz')
    rawerr=validate(a,old); smoother=validate(b,old,True)
    np.testing.assert_array_equal(a[...,15:45],b[...,15:45])
    np.testing.assert_array_equal(a[...,51:55],b[...,51:55])
    np.testing.assert_array_equal(c[...,53:55],extra[...,58:60])
    assert np.abs(c[...,55]-extra[...,55]).max()<3e-13
    ids=np.concatenate([a[...,53:55].reshape(-1,2),c[...,53:55].reshape(-1,2)])
    assert len(np.unique(ids,axis=0))==len(ids)==1920
    raw,improved=field_report(),field_report(True)
    late=confirm()
    assert all(improved[L]['primary_interval'][0]<0<improved[L]['primary_interval'][1] for L in (4,6))
    assert not late['sign_confirmed'] and late['mean']>0
    assert all(x['lower']<0 for x in late['branch_gate'].values())
    return dict(original_fingerprints=1920,archived_raw_errors=rawerr,
                archived_four_edge_errors=smoother+[float(np.abs(c[...,55]-extra[...,55]).max())],
                raw=raw,integrated=improved,independent_six_cube=late,
                time_bridge=test_time(),remote=remote_check(),massless=test_window(),strata=test_labels())

def archive_agrees(received,saved):
    if isinstance(received,dict):
        assert set(map(str,received))==set(saved)
        for k,v in received.items():archive_agrees(v,saved[str(k)])
    elif isinstance(received,list):
        assert len(received)==len(saved)
        for a,b in zip(received,saved):archive_agrees(a,b)
    elif isinstance(received,(np.floating,float)):
        assert np.isclose(received,saved,rtol=2e-10,atol=1e-22),(received,saved)
    else: assert received==saved

def lean():
    src=(HERE/'StratifiedShear.lean').read_text()
    names=re.findall(r'^theorem (\w+)',src,flags=re.M)
    job=subprocess.run(['lean','-DwarningAsError=true','--stdin'],
        input=src+''.join('#print axioms StratifiedShear.'+x+'\n' for x in names),
        capture_output=True,text=True,cwd=ROOT/'math_tools/lean')
    if job.returncode: raise RuntimeError(job.stdout+job.stderr)
    assert len(names)==9 and 'sorryAx' not in job.stdout
    print('9 Lean rational statements')

def raw(jobs):
    with TemporaryDirectory() as temp:
        td=Path(temp)
        for name,opts in [('frames',[]),('smooth',['--smooth']),('confirm',['--smooth','--rank',
                                '--source',str(DAY/'physical39-measure/rank.npz')])]:
            fresh=td/(name+'.npz')
            subprocess.run([sys.executable,'-B',str(HERE/'replay.py'),str(td/name),'--jobs',str(jobs),
                            '--out',str(fresh),*opts],check=True,stdout=subprocess.DEVNULL)
            np.testing.assert_array_equal(data(fresh),data(HERE/(name+'.npz')))
        print('all stored rows equal the fresh outputs on 1,920 unique original fields')

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--full',action='store_true',help='verify the complete published numerical report')
    p.add_argument('--lean',action='store_true')
    p.add_argument('--raw',action='store_true',help='regenerate all archived original trajectories in a temporary directory')
    p.add_argument('--jobs',type=int,default=4)
    args=p.parse_args()
    assert __debug__ and args.jobs>=1
    for line in (HERE/'inputs.sha256').read_text().splitlines():
        digest,name=line.split('  ',1)
        assert sha256((ROOT/name).read_bytes()).hexdigest()==digest,name
    report=calculate()
    if args.full:
        archive_agrees(report,json.loads((HERE/'report.json').read_text()))
    print(report['original_fingerprints'],'matching original fields')
    print('time',report['time_bridge'])
    print('confirmed negative',report['independent_six_cube']['sign_confirmed'],
          report['independent_six_cube']['two_sided'])
    print('massless',report['massless'])
    if args.lean: lean()
    if args.raw: raw(args.jobs)
if __name__=='__main__':
    main()
