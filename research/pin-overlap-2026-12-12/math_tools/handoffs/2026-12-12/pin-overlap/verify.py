"""Read-only replay. Python -B, NumPy, SciPy, SymPy, with optional Lean 4."""
import json
import os
from pathlib import Path
import subprocess
import sys
import re

BASE=Path(__file__).resolve().parent
if not __debug__:
    raise SystemExit('normal Python with assertions is required')
sys.dont_write_bytecode=True
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'

import angular
import bridge
import channel
import checks
import curvature
import gram
import wilson_chain


def run():
    return {mod.__name__:mod.verify()
            for mod in (angular,bridge,channel,checks,curvature,gram,wilson_chain)}


def compare(a,b,path=''):
    if type(a)!=type(b):
        raise AssertionError((path,type(a),type(b)))
    if isinstance(a,dict):
        assert a.keys()==b.keys(),path
        for k in a:
            compare(a[k],b[k],path+'/'+k)
    elif isinstance(a,list):
        assert len(a)==len(b),path
        for i,(x,y) in enumerate(zip(a,b)):
            compare(x,y,path+'/'+str(i))
    elif isinstance(a,float):
        assert abs(a-b)<=1.1e-7,(path,a,b)
    else:
        assert a==b,(path,a,b)


def main(args):
    if any(x not in ('--json','--lean') for x in args):
        raise SystemExit('use --lean or --json')
    out=run()
    if '--json' in args:
        print(json.dumps(out,sort_keys=True,ensure_ascii=False,indent=2,allow_nan=False))
        return
    compare(out,json.loads((BASE/'report.json').read_text()))
    lean=(BASE/'PinOverlap.lean').read_text()
    assert not re.search(r'\b(sorry|admit|axiom)\b',lean)
    count=len(re.findall(r'^theorem ',lean,re.M))
    assert count==30
    print('PASS',', '.join(out))
    if '--lean' in args:
        subprocess.run(['lean','PinOverlap.lean'],cwd=BASE,check=True)
        print('PASS',count,'Lean scalar checks')
    print('No continuum gap is inferred.')


if __name__=='__main__':
    main(sys.argv[1:])
