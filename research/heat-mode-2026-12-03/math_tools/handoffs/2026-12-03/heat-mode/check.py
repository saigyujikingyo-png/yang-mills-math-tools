"""Read-only check of the published inputs. Temporary compilation for --first."""
from hashlib import sha256
from pathlib import Path
import argparse
import subprocess as sp
import sys
import os
import re
import json

here=Path(__file__).resolve().parent
root=here.parents[3]


def check():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--first',action='store_true')
    cli.add_argument('--lean',action='store_true')
    cli.add_argument('--jobs',type=int,default=2)
    args=cli.parse_args()
    assert __debug__
    if not __debug__:
        raise RuntimeError('enable assertions')
    pins=json.loads((here/'inputs.json').read_text())
    for n,h in pins.items():
        assert sha256((root/n).read_bytes()).hexdigest()==h,n
    upstream=here.parent/'corner-arms'
    for line in (upstream/'frozen.sha256').read_text().splitlines():
        h,n=line.split()
        assert pins[n]==h
    tests=['modes','frozen','walk']+(['first'] if args.first else [])
    for test in tests:
        env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
        extra=['--jobs',str(args.jobs)] if test=='first' else []
        out=sp.check_output([sys.executable,'-B',str(here/(test+'.py')),*extra],env=env,cwd=root)
        assert out==(here/(test+'.json')).read_bytes(),test
    lean=0
    if args.lean:
        src=(here/'HeatMode.lean').read_text()
        thms=re.findall(r'^theorem (\w+)',src,re.M)
        assert len(set(thms))==len(thms)==22
        src+='\n'+''.join('#print axioms HeatMode.'+x+'\n' for x in thms)
        out=sp.run(['lean','-DwarningAsError=true','--stdin'],cwd=here,
                            input=src,text=True,capture_output=True)
        if out.returncode:
            raise RuntimeError(out.stdout+out.stderr)
        assert 'sorryAx' not in out.stdout and all('HeatMode.'+x in out.stdout for x in thms)
        lean=len(thms)
    print(json.dumps(dict(inputs=len(pins),checked=tests,lean=lean,frames=6144,
                          binary_first=32 if args.first else 0,production_chains=0,
                          ratio_at_lag_four=False)))


if __name__=='__main__':
    check()
