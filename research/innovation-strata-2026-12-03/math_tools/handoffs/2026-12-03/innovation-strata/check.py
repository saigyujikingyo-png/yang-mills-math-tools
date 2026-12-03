"""Run from any cwd. The optional seed replay works in a temporary directory."""
from pathlib import Path
from hashlib import sha256
from io import BytesIO
from zipfile import ZipFile
from urllib.request import urlopen,Request
import os,subprocess,sys,argparse,json
import numpy as np
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
BASE='https://github.com/saigyujikingyo-png/yang-mills-math-tools'
PINS=[
 (BASE+'/releases/download/prefix-force-2026-12-03/prefix-force-2026-12-03.zip',
  '95e4ba5b3dab42045639a6c88999427aaf9ff6b17a6c75794d32f3ef25ccebad',99),
 ('https://raw.githubusercontent.com/saigyujikingyo-png/yang-mills-math-tools/50ab41f504efc107ef05ef11df9b7ed7fd4af856/research/propagated-inner-arms-2026-12-03/wilson-staple-fix-2026-12-03.zip',
  '9165352486584fd9f50a713de244ba4455bdab9fe6475bff6bd1e190ad8cc37f',43)]
def run():
    if not __debug__:raise RuntimeError('assertions required')
    cli=argparse.ArgumentParser()
    cli.add_argument('--lean',action='store_true')
    cli.add_argument('--replay',choices=['sample','full'])
    cli.add_argument('--jobs',type=int,default=4)
    cli.add_argument('--fetch',action='store_true')
    args=cli.parse_args()
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
    def cmd(*a):
        return subprocess.check_output([sys.executable,'-B',*a],cwd=ROOT,env=env)
    pins={}
    for line in (HERE/'inputs.sha256').read_text().splitlines():
        val,path=line.split('  ',1)
        assert val==sha256((ROOT/path).read_bytes()).hexdigest(),path
        pins[path]=val
    if args.fetch:
        for url,h,n in PINS:
            data=urlopen(Request(url,headers={'User-Agent':'Wilson-reading/1.0'}),timeout=90).read()
            assert sha256(data).hexdigest()==h
            z=ZipFile(BytesIO(data))
            assert z.testzip() is None and len(set(z.namelist()))==len(z.namelist())==n
            linked=set(z.namelist())&pins.keys()
            assert linked
            for name in linked:assert sha256(z.read(name)).hexdigest()==pins[name],name
            print('upstream',n,len(linked),h)
    for name,h in [('frames','9eea6397c5188753904439032ff4b37a622d3e3cde7fef5ca2d18e6059aac078'),
                   ('cuts','b0e21ceb267c0240ca14fd83142c2000ab0629775cb2828d5662b09a5a4736b8')]:
        assert sha256((HERE/(name+'.npz')).read_bytes()).hexdigest()==h
    for name,file in [('bounds','bounds'),('verify_formula','formula'),('analyze','analysis')]:
        result=cmd(HERE/(name+'.py'))
        assert result==(HERE/(file+'.json')).read_bytes(),file
    x=json.loads(result)
    pf=HERE.parent/'prefix-force'
    assert cmd(pf/'physical.py')==(pf/'physical.json').read_bytes()
    assert cmd(pf/'threshold.py')==(pf/'threshold.json').read_bytes()
    assert json.loads(cmd(HERE/'rows.py','budget','6','2.299188','1','1/50000000'))['whole']['degree']==1744
    for L in (4,6):
        for i in (0,3):
            v=json.loads(cmd(HERE/'rows.py','row',str(L),str(i)))
            assert all(t['lo']<0<t['hi'] for t in v['bernstein_chain_statistics'])
    print('8192-frame input, threshold control, scaled error and 4 homogeneous rows checked')
    for box in x['boxes']:
        assert box['pooled']['includes_zero'] and box['grouped']['includes_zero']
        assert box['held']['M']['group']['hold'][0]['gain']['lo']>0
        for arm in box['held']['Pz2']['group']['hold']:assert arm['gain']['lo']<0<arm['gain']['hi']
        for row in box['electric']:
            for v in row['gain']['Pz2_bernstein']:assert v['lo']<0<v['hi']
    if args.lean:
        text=(HERE/'Strata.lean').read_text()
        names=[s.split()[1] for s in text.splitlines() if s.startswith('theorem ')]
        assert len(names)==12
        code=text+'\n'+'\n'.join('#print axioms Strata.'+x for x in names)+'\n'
        audit=subprocess.check_output(['lean','-DwarningAsError=true','--stdin'],input=code,text=True,cwd=ROOT)
        assert 'sorryAx' not in audit and all('Strata.'+n in audit for n in names)
        print('12 Lean scalar identities')
    if args.replay:
        print(cmd(HERE/'replay.py',args.replay,'--jobs',str(args.jobs)).decode().splitlines()[-1])
    print('OK',len(pins),'upstream inputs, 6144 frames, 1044480 new observations, 3 reports')
if __name__=='__main__':run()
