"""Read-only verification in the workspace or an extracted release."""
from pathlib import Path
from hashlib import sha256
from fractions import Fraction as F
import json, os, re, subprocess, sys
here=Path(__file__).resolve().parent
base=here.parents[3]

def main():
    if not __debug__:raise RuntimeError("Enable assertions")
    read=lambda n:json.loads((here/(n+'.json')).read_text())
    pinned=read('inputs')
    assert len(pinned)==18
    for p,h in pinned.items():
        assert sha256((base/p).read_bytes()).hexdigest()==h,p
    names=['spin','corner','cost','fields']
    for name in names:
        output=subprocess.check_output([sys.executable,'-B',str(here/(name+'.py'))],
                    cwd=base,env=dict(os.environ,OPENBLAS_NUM_THREADS='1'))
        assert output==(here/(name+'.json')).read_bytes(),name
    gold=json.loads((here.parent/'loop-score'/'bounds.json').read_text())
    old=read('cost')['upstream']
    new=read('cost')['strengthened']
    for i,(a,b) in enumerate(zip(old['points'],new['points'],strict=True)):
        for j in range(8):
            x=F(a['upper'][j])
            prev=F(int(gold['trials'][j//4]['beta_2_coarse_fine_e9'][i][j%4]),10**9)
            assert 0<=prev-x<F(1,10**9)
            assert F(b['upper'][j])<x
        if i:assert F(b['heat'])>F(a['heat'])>F(gold['six_layer_e16'][i-1],10**16)
    assert new['intervals']==old['intervals']==2960
    assert read('spin')['integer_roots']==18496 and sum(read('corner')['boxes'].values())==576
    assert read('fields')['centers']==96
    count=0
    if '--lean' in sys.argv:
        src=(here/'BentPair.lean').read_text()
        thms=re.findall(r'^theorem (\w+)',src,re.M)
        assert len(set(thms))==len(thms)==28
        src+='\n'+''.join('#print axioms BentPair.'+x+'\n' for x in thms)
        out=subprocess.run(['lean','-DwarningAsError=true','--stdin'],cwd=here,input=src,text=True,capture_output=True)
        if out.returncode:raise RuntimeError(out.stdout+out.stderr)
        assert 'sorryAx' not in out.stdout and all('BentPair.'+x in out.stdout for x in thms)
        count=len(thms)
    print(json.dumps(dict(inputs=len(pinned),checked=names,lean=count,archive_fields=16,
                         production_chains=0,denominators=[289,289,250],
                         heat=[p['heat'] for p in new['points'][1:]])))
if __name__=='__main__':main()
