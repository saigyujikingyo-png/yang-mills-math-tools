"""Run exact checks, separately reported controls, and optionally all upstream audits."""
from pathlib import Path
from decimal import Decimal
from fractions import Fraction as Q
import json, re, sys, subprocess as sp
import envelope,control
from envelope import base,root

def verify():
    t=envelope.data()
    assert t['cuts']['max_log_weight']==704
    for d,cap in zip(t['bands'],['.00072365','0','0','0','.0007913866','.0008639020']):
        assert Decimal(d['raw_plaquette_floor'])>Decimal(cap)
    assert Decimal(t['bands'][4]['derivative_floor'])>Decimal('.0759731')
    def b(k):return Q(1,k**8)-Q(2,(k+1)**8)+Q(1,(k+2)**8)
    def y(k):return b(k)-8*b(k+1)+16*b(k+2)
    assert y(9)>0 and y(10)>Q(5053,10000)*y(9)
    t['trace_ratio']=str(y(10)/y(9))
    t['two_dimensions']=control.area_test()
    t['chains']=control.products()
    return t

def compare(t,ref):
    if isinstance(t,dict):
        assert set(t)==set(ref)
        for k,v in t.items():compare(v,ref[k])
    elif isinstance(t,list):
        assert len(t)==len(ref)
        for v,w in zip(t,ref):compare(v,w)
    elif isinstance(t,float):assert abs(t-ref)<2.e-7
    else:assert t==ref,(t,ref)

def lean():
    src=(base/'Envelope.lean').read_text()
    ns=re.findall(r'^theorem (\w+)',src,re.M)
    src+=''.join('\n#print axioms SeedEnvelope.'+n for n in ns)+'\n'
    p=sp.run(['lean','-DwarningAsError=true','--stdin'],input=src,text=True,cwd=root/'math_tools/lean',capture_output=True)
    if p.returncode:raise RuntimeError(p.stdout+p.stderr)
    assert len(ns)==12 and 'sorryAx' not in p.stdout and all('SeedEnvelope.'+n in p.stdout for n in ns)
    print(len(ns),'Lean scalar statements OK')
if __name__=='__main__':
    if not __debug__:raise RuntimeError
    t=verify()
    p=base/'report.json'
    if '--write' in sys.argv:p.write_text(json.dumps(t,indent=2)+'\n')
    compare(t,json.loads(p.read_text()))
    print('210 exact polynomial tests, physical trace ratio, six bands and floating controls OK',flush=True)
    if '--lean' in sys.argv:lean()
    if '--full' in sys.argv:
        sp.run([sys.executable,'-B',base.parent/'adaptive-seed/check.py'],cwd=root,check=True)
        for n in ('proof','sources','explore','audit'):
            s=(base.parent/'corner-team'/f'seed2-{n}.md').read_text()
            file=base/f'{n}_control.py'
            assert file.read_text().rstrip() in s
            sp.run([sys.executable,'-B','-'],input=file.read_text(),cwd=root,text=True,check=True)
        print('All upstream and side computations passed.')
