"""Read-only replay. --archive also redoes 6144 frame summaries, --lean audits scalars."""
from pathlib import Path
import json, os, subprocess as sp, sys, re
from fractions import Fraction as F
base=Path(__file__).resolve().parent
root=base.parents[3]
def output(args):
    return sp.check_output([sys.executable,'-B',*args],cwd=root,env=dict(os.environ,OPENBLAS_NUM_THREADS='1'))
def archive():
    old=base.parent/'z2-color-paths'
    report=json.loads(output([str(old/'confirm.py')]))
    assert report['confirm_sha256']=='8e742267693728248afff24fed86afd823ff981e5a0cfa44578570654a278476'
    saved=json.loads((old/'confirmation.json').read_bytes())
    c=F(json.loads((base/'gini.json').read_bytes())['certificates']['2.299188']['two_lower_1e9'],10**9)
    for n in ['4','6']:
        d=report['boxes'][n]
        lower={}
        for w in ['PM','PR','sum','diff']:
            x=d['words'][w]['true_color'][0]
            assert abs(x-saved['boxes'][n]['words'][w]['true_color'][0])<1e-15
            lower[w]=int(c*F(str(x))*10**12)
        assert d['true_source']['true_color'][0]==0
        assert lower['PM']>={'4':2972100,'6':3922900}[n]
        assert lower['PR']>={'4':5470600,'6':4428500}[n]
        assert lower['sum']>={'4':16846000,'6':17522000}[n]
        print(n,'times 1e12',lower,'Pz2 lower 0')
if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Checks must run without -O")
    for name,file in [('refresh','report.json'),('gini','gini.json')]:
        result=output(['-m','scalar.shear_wall_'+name])
        assert result==(base/file).read_bytes()
        print(name,'OK')
    if '--archive' in sys.argv:
        archive()
    if '--lean' in sys.argv:
        src=(base/'Refresh.lean').read_text()
        names=re.findall(r'^theorem (\w+)',src,re.M)
        assert len(names)==11
        src+=''.join('\n#print axioms WallRefresh.'+x for x in names)+'\n'
        audit=sp.check_output(['lean','--stdin'],input=src,text=True,cwd=root/'math_tools/lean')
        assert 'sorryAx' not in audit and all('WallRefresh.'+x in audit for x in names)
        print('11 Lean scalar checks OK')
