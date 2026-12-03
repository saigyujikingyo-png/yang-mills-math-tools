"""Reproduce the paired-path reports and verify the frozen protocol and source pins."""
import argparse,hashlib,json,os,re,subprocess as sp,sys
from pathlib import Path
here=Path(__file__).resolve().parent
root=here.parents[3]

def main():
    if not __debug__:raise RuntimeError('enable assertions')
    cli=argparse.ArgumentParser(description=__doc__)
    for k in ('lean','fixture','replay'):cli.add_argument('--'+k,action='store_true')
    cli.add_argument('--jobs',type=int,default=2)
    args=cli.parse_args()
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    pin=json.loads((here/'inputs.json').read_text())
    assert len(pin)==22
    for n,h in pin.items():
        assert hashlib.sha256((root/n).read_bytes()).hexdigest()==h,n
    rows=(here/'frozen.sha256').read_text().splitlines()
    assert len(rows)==6
    for row in rows:
        h,n=row.split('  ',1)
        assert hashlib.sha256((root/n).read_bytes()).hexdigest()==h,n
    checked=[]
    def check(name,*extra):
        return sp.check_output([sys.executable,'-B',str(here/(name+'.py')),*extra],cwd=root,env=env)
    for name in ['paired_test','comparison','moments','labels','sample']+(['fixture'] if args.fixture else []):
        out=check(name)
        assert out==(here/(name+'.json')).read_bytes(),name
        checked.append(name)
    n=0
    if args.lean:
        src=(here/'Paths.lean').read_text()
        names=re.findall(r'^theorem (\w+)',src,re.M)
        assert len(set(names))==len(names)==30
        src+='\n'+''.join('#print axioms PairedPaths.'+s+'\n' for s in names)
        u=sp.run(['lean','-DwarningAsError=true','--stdin'],input=src,capture_output=True,text=True,cwd=here)
        if u.returncode:raise RuntimeError(u.stdout+u.stderr)
        assert 'sorryAx' not in u.stdout and all('PairedPaths.'+v in u.stdout for v in names)
        n=len(names)
    if args.replay:
        for tool,data in [('replay_paths','paths'),('confirm','fresh'),('middle','middle')]:
            assert check(tool,'--jobs',str(args.jobs))==(here/(data+'.csv')).read_bytes(),data
    print(json.dumps(dict(inputs=len(pin),frozen=len(rows),checked=checked,lean=n,
           enumeration=186624,old_paths=288,new_pairs=64,rebuilt=352 if args.replay else 0,
           combined_event=False,physical_bound=False)))
if __name__=='__main__':main()
