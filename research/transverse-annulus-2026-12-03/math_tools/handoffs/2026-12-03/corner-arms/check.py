"""Verify frozen inputs, exact checks, two independent observable implementations and optionally all seeds."""
import argparse,concurrent.futures as cf,hashlib,json,os,re,subprocess as sp,sys,tempfile
from pathlib import Path
from produce import build,run
base=Path(__file__).resolve().parent
root=base.parents[3]
def check():
    if not __debug__:raise RuntimeError('enable assertions')
    p=argparse.ArgumentParser()
    p.add_argument('--lean',action='store_true')
    p.add_argument('--replay',action='store_true')
    p.add_argument('--jobs',type=int,default=4)
    args=p.parse_args()
    for line in (base/'frozen.sha256').read_text().splitlines():
        h,name=line.split()
        assert hashlib.sha256((root/name).read_bytes()).hexdigest()==h,name
    raw=(base/'chains.csv').read_bytes()
    assert hashlib.sha256(raw).hexdigest()=='1f5e9ffb627cb99cb4f17a7281a7d63e97ee943436fea45f67be16c75c4b6e49'
    def verify(label,*argv):
        data=sp.check_output([sys.executable,'-B',base/(label+'.py'),*argv],cwd=root,env=dict(os.environ,OPENBLAS_NUM_THREADS='1'))
        assert json.loads(data)==json.loads((base/(label+'.json')).read_bytes()),label
        print(label,'OK',flush=True)
    verify('bounds')
    verify('report')
    if args.lean:
        src=(base/'Floor.lean').read_text()
        names=re.findall(r'^theorem (\w+)',src,re.M)
        assert len(names)==9
        src+=''.join('\n#print axioms CornerFloor.'+x for x in names)+'\n'
        p=sp.run(['lean','-DwarningAsError=true','--stdin'],input=src,text=True,cwd=root/'math_tools/lean',capture_output=True)
        if p.returncode:raise RuntimeError(p.stdout+p.stderr)
        assert 'sorryAx' not in p.stdout and all('CornerFloor.'+x in p.stdout for x in names)
        print('9 Lean scalar checks OK')
    with tempfile.TemporaryDirectory() as wd:
        exe=Path(wd)/'worker'
        build(exe)
        verify('fixture',exe)
        if args.replay:
            with cf.ThreadPoolExecutor(args.jobs) as pool:
                assert b''.join(pool.map(lambda j:run(exe,j),range(32)))==raw
            print('all 32 chain files regenerated, byte identical')
if __name__=='__main__':check()
