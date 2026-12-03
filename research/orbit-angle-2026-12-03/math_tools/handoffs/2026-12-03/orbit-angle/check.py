"""Verify hashes, reports and optional full orbits. Builds only inside a temporary directory."""
import argparse, hashlib, os, re, json, sys, subprocess as sp
from pathlib import Path

here=Path(__file__).resolve().parent
root=here.parents[3]
up=here.parent/'axis-orbit'

def main():
    if not __debug__:raise RuntimeError('enable assertions')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--lean',action='store_true')
    parser.add_argument('--old',action='store_true',help='needs the original two holdout feature archives')
    parser.add_argument('--replay',action='store_true',help='reconstruct all 32 fixed seeds, no new seed')
    parser.add_argument('--jobs',type=int,default=2)
    args=parser.parse_args()
    pins=json.loads((here/'inputs.json').read_text())
    for name,digest in pins.items():
        assert hashlib.sha256((root/name).read_bytes()).hexdigest()==digest,name
    for row in (up/'frozen.sha256').read_text().splitlines():
        digest,name=row.split()
        assert pins[name]==digest
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    checked=[]
    for name in ['sectors','angle','bridge','prefix','reading','old','seeds']:
        if (name=='old' and not args.old) or (name=='seeds' and not args.replay):continue
        src='reading' if name in ('old','seeds') else name
        opt={'seeds':['--seeds',str(args.jobs)],'old':['--old']}.get(name,[])
        out=sp.check_output([sys.executable,'-B',str(here/(src+'.py')),*opt],cwd=root,env=env)
        assert out==(here/(name+'.json')).read_bytes(),name
        checked.append(name)
    n=0
    if args.lean:
        src=(here/'OrbitAngle.lean').read_text()
        names=re.findall(r'^theorem (\w+)',src,re.M)
        assert len(set(names))==len(names)==30
        src+='\n'+''.join('#print axioms OrbitAngle.'+i+'\n' for i in names)
        p=sp.run(['lean','-DwarningAsError=true','--stdin'],input=src,text=True,cwd=here,capture_output=True)
        if p.returncode:raise RuntimeError(p.stdout+p.stderr)
        assert 'sorryAx' not in p.stdout and all('OrbitAngle.'+i in p.stdout for i in names)
        n=len(names)
    print(json.dumps(dict(inputs=len(pins),checked=checked,lean=n,archived_frames=12288,
                          reconstructed_frames=12288 if args.replay else 0,
                          new_chains=0,thermal_only=True,combined_event=False)))

if __name__=='__main__':main()
