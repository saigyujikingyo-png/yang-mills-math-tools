"""Verify fixed upstream inputs, recompute original observables and compare all reports."""
import argparse
from fractions import Fraction
from hashlib import sha256
from io import BytesIO
import json
import os
from pathlib import Path
import re
import subprocess as sp
import sys
from zipfile import ZipFile

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['PYTHONDONTWRITEBYTECODE']='1'


def verify(fetch):
    rows=(HERE/'inputs.sha256').read_text().splitlines()
    pinned={s.split('  ',1)[1]:s.split('  ',1)[0] for s in rows}
    assert len(rows)==len(pinned)==100
    for key,digest in pinned.items():
        assert not Path(key).is_absolute() and '..' not in Path(key).parts
        assert sha256((ROOT/key).read_bytes()).hexdigest()==digest,key
    print('100 fixed inputs OK',flush=True)
    if not fetch:return
    from urllib.request import urlopen,Request
    from time import sleep
    covered=set()
    for name,(ref,digest,count,url) in json.loads((HERE/'upstream.json').read_text()).items():
        assert len(ref)==40 and (ref in url or name=='bent-pair')
        for i in range(4):
            try:
                with urlopen(Request(url,headers={'User-Agent':'YM-open-checks/1.0'}),timeout=120) as res:
                    data=res.read()
                break
            except OSError:
                if i==3:raise
                sleep(i+1)
        assert sha256(data).hexdigest()==digest,name
        with ZipFile(BytesIO(data)) as z:
            keys=set(z.namelist())
            assert len(keys)==len(z.namelist())==count and z.testzip() is None
            extras={'README.md','SHA256SUMS'} if name=='bent-pair' else set()
            assert keys-set(pinned)==extras
            for key in keys-extras:
                assert z.read(key)==(ROOT/key).read_bytes(),key
            covered.update(keys-extras)
            print(name,'upstream',count,digest,flush=True)
    assert covered==set(pinned)


def lean():
    src=(HERE/'OddSeam.lean').read_text()
    names=re.findall(r'^theorem (\w+)',src,re.M)
    assert len(names)==len(set(names))==24
    src+=''.join('\n#print axioms OddSeam.'+x for x in names)+'\n'
    a=sp.run(['lean','-DwarningAsError=true','--stdin'],input=src,text=True,capture_output=True,
             cwd=ROOT/'math_tools/lean')
    if a.returncode:raise RuntimeError(a.stdout+a.stderr)
    assert 'sorryAx' not in a.stdout and all('OddSeam.'+n in a.stdout for n in names)
    print('24 new scalar checks, no sorryAx',flush=True)


def run():
    if not __debug__:raise RuntimeError('Enable assertions')
    p=argparse.ArgumentParser()
    p.add_argument('--lean',action='store_true')
    p.add_argument('--fetch',action='store_true',help='Compare the three public archives with the 100 fixed inputs')
    a=p.parse_args()
    verify(a.fetch)
    for name in ['loop-score','odd-curl','bent-pair']:
        sp.run([sys.executable,'-B',HERE.parent/name/'check.py',*(['--lean'] if a.lean else [])],
               cwd=ROOT,check=True)
    for name in ['spin','bounds','opposite','seam','fields','window']:
        raw=sp.check_output([sys.executable,'-B',HERE/(name+'.py')],cwd=ROOT)
        assert json.loads(raw)==json.loads((HERE/(name+'.json')).read_bytes()),name
        print(name,'OK',flush=True)
    obj=json.loads(sp.check_output([sys.executable,'-B',HERE/'window.py','2'],cwd=ROOT))
    assert Fraction(obj['A_l1'])==Fraction(4513,1153)
    assert Fraction(obj['error_per_K'])==Fraction(1682,19601)
    if a.lean:lean()


if __name__=='__main__':run()
