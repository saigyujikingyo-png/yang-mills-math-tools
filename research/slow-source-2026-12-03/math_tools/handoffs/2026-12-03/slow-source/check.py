"""Recheck the two immutable Wilson cards and the source calculations. Optional seed replay in scratch."""
from pathlib import Path
from io import BytesIO
from zipfile import ZipFile
from hashlib import sha256
import argparse, subprocess, sys, os, json, re, tempfile

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['PYTHONDONTWRITEBYTECODE']='1'


def verify(fetch):
    rows=(HERE/'inputs.sha256').read_text().splitlines()
    assert len(rows)==74
    for row in rows:
        d,key=row.split("  ",1)
        assert sha256((ROOT/key).read_bytes()).hexdigest()==d,key
    if fetch:
        from urllib.request import urlopen
        for name,(ref,d,count,*select) in json.loads((HERE/'upstream.json').read_text()).items():
            target=('arm-plaquette-2026-12-03/arm-plaquette-2026-12-03.zip' if name=='arm-plaquette'
                    else f'propagated-inner-arms-2026-12-03/wilson-{name}-2026-12-03.zip')
            url=f'https://raw.githubusercontent.com/saigyujikingyo-png/yang-mills-math-tools/{ref}/research/{target}'
            with urlopen(url,timeout=120) as res:data=res.read()
            assert sha256(data).hexdigest()==d
            with ZipFile(BytesIO(data)) as z:
                assert len(z.namelist())==count
                members=select[0] if select else z.namelist()
                for key in members:assert z.read(key)==(ROOT/key).read_bytes(),key
                print('public',name,len(members),d,flush=True)


def lean():
    src=(HERE/'Slow.lean').read_text()
    names=re.findall(r'^theorem (\w+)',src,re.M)
    assert len(names)==20
    src+=''.join('\n#print axioms SlowSource.'+x for x in names)+'\n'
    a=subprocess.run(['lean','-DwarningAsError=true','--stdin'],input=src,text=True,capture_output=True,
                     cwd=ROOT/'math_tools/lean')
    if a.returncode:raise RuntimeError(a.stdout+a.stderr)
    assert 'sorryAx' not in a.stdout and all('SlowSource.'+n in a.stdout for n in names)
    print('20 scalar checks, no sorryAx',flush=True)


def run():
    if not __debug__:raise RuntimeError('Enable assertions')
    par=argparse.ArgumentParser()
    par.add_argument('--lean',action='store_true')
    par.add_argument('--fetch',action='store_true')
    par.add_argument('--replay',choices=['sample','full'])
    par.add_argument('--jobs',type=int,default=2)
    a=par.parse_args()
    assert a.jobs>0
    verify(a.fetch)
    for name in ['collective-cut','charged-inverse']:
        subprocess.run([sys.executable,'-B',HERE.parent/name/'check.py',*(['--lean'] if a.lean else [])],
                       cwd=ROOT,check=True)
    for name in ['audit','circles','magnetic']:
        raw=subprocess.check_output([sys.executable,'-B',HERE/(name+'.py')],cwd=ROOT)
        assert raw==(HERE/(name+'.json')).read_bytes(),name
        print(name,'OK',flush=True)
    if a.lean:lean()
    if a.replay:
        import circles,magnetic
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)
            circles.engine.run(path,a.replay,a.jobs)
            circles.observe(path,a.replay)
            magnetic.read(path,mode=a.replay)

if __name__=='__main__':run()
