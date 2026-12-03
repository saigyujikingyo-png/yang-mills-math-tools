"""Read-only replay, optionally including the confirmed colour archive and Lean scalar identities."""
from fractions import Fraction as Q
from pathlib import Path
import json,os,subprocess as sp,sys,re
base=Path(__file__).resolve().parent
root=base.parents[3]
def run(*args):
    return sp.check_output([sys.executable,'-B',*args],cwd=root,env=dict(os.environ,OPENBLAS_NUM_THREADS='1'))
def archive():
    old=base.parent/'z2-color-paths'
    data=json.loads(run(str(old/'confirm.py')))
    assert data['confirm_sha256']=='8e742267693728248afff24fed86afd823ff981e5a0cfa44578570654a278476'
    olddata=json.loads((old/'confirmation.json').read_bytes())
    beta=Q('2.299188')
    c=3/((4+6*beta)*(3+12*beta))
    factor=2*beta*c/(1+beta*c)
    out={}
    for side in ['4','6']:
        d=data['boxes'][side]
        assert d['true_source']['true_color'][0]==0
        out[side]={}
        for word in ['PM','PR','sum','diff']:
            val=d['words'][word]['true_color'][0]
            assert abs(val-olddata['boxes'][side]['words'][word]['true_color'][0])<1e-15
            out[side][word]=int(factor*Q(str(val))*10**12)
    return json.dumps(dict(common_factor=str(factor),linear_lower_in_units_1e_minus_12=out,Pz2_lower=0),indent=2)+'\n'
if __name__=='__main__':
    if not __debug__:raise RuntimeError("Run without -O")
    for name,file in [('gaussian_innovation','report.json'),('rotation_pair','seams.json')]:
        assert run('-m','scalar.shear_'+name)==(base/file).read_bytes()
        print(name,'OK')
    if '--archive' in sys.argv:
        assert archive()==(base/'archive.json').read_text()
        print('confirmed two-box responses OK')
    if '--lean' in sys.argv:
        src=(base/'Innovation.lean').read_text()
        names=re.findall(r'^theorem (\w+)',src,re.M)
        assert len(names)==10
        src+=''.join('\n#print axioms Innovation.'+x for x in names)+'\n'
        audit=sp.check_output(['lean','--stdin'],input=src,text=True,cwd=root/'math_tools/lean')
        assert 'sorryAx' not in audit and all('Innovation.'+x in audit for x in names)
        print('10 Lean scalar checks OK')
