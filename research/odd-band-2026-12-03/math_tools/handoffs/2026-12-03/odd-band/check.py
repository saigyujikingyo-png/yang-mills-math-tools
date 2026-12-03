"""Run from the project or the root of the standalone archive."""
from pathlib import Path
from hashlib import sha256
from fractions import Fraction as F
import json
import os
import re
import subprocess
import sys

here=Path(__file__).resolve().parent
base=here.parents[3]


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    def read(n):
        return json.loads((here/(n+'.json')).read_text())
    pins=read('inputs')
    for n,h in pins.items():
        assert sha256((base/n).read_bytes()).hexdigest()==h,n
    scripts=["wrap","row","free","purity","mirror","radial","slab","circles","cube","cubefields"]
    for script in scripts:
        data=subprocess.check_output([sys.executable,'-B',str(here/(script+'.py'))],
              cwd=base,env=dict(os.environ,OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1'))
        assert data==(here/(script+'.json')).read_bytes(),script
    assert read('cubefields')['old_entries']==64
    assert read('circles')['sha256']==read('cubefields')['sha256']
    assert all(abs(u[2])<s[2] for u,s in zip(read('cubefields')['direct']['mean'],
                                               read('cubefields')['direct']['se'],strict=True))
    assert all(abs(r['last4_mean'][7])<r['last4_se'][7] for r in read('circles')['rows'])
    assert read('wrap')['ratio_m4_M5']=='647881/397186'
    assert read('radial')['points'][0]['hi_e14']==3831971311612
    assert read('radial')['points'][1]['hi_e14']==3593024949319
    assert read('slab')['threshold']['alpha_cap_up_e9']<600000000
    assert all(p['with_wrap_e12']<4*10**11 for p in read('cube'))
    assert F(read('purity')['doubling']['ratio'])<F(75,2)
    assert [u['latest'] for u in read('free')['violations']]==[31,34]
    count=0
    if '--lean' in sys.argv:
        src=(here/'OddBand.lean').read_text()
        thms=re.findall(r'^theorem (\w+)',src,re.M)
        assert len(set(thms))==len(thms)==24
        src+='\n'+''.join('#print axioms OddBand.'+x+'\n' for x in thms)
        out=subprocess.run(['lean','-DwarningAsError=true','--stdin'],cwd=here,
                            input=src,text=True,capture_output=True)
        if out.returncode:
            raise RuntimeError(out.stdout+out.stderr)
        assert 'sorryAx' not in out.stdout and all('OddBand.'+x in out.stdout for x in thms)
        count=len(thms)
    print(json.dumps(dict(inputs=len(pins),checked=scripts,lean=count,archive_fields=16,
                         production_chains=0,original_cube_chain_values=64,raw_cutoff=31)))


if __name__=='__main__':
    main()
