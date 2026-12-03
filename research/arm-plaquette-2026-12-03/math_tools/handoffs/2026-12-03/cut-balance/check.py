"""Read-only recomputation. --fixture reruns 2 streams, --replay all 64."""
from pathlib import Path
import argparse,subprocess as sp,sys,os,re,json
from math import sqrt
from statistics import mean,stdev
from scipy.stats import t
base=Path(__file__).resolve().parent
root=base.parents[3]
def affinity():
    a,b=(json.loads((root/('scalar/mixed_paired_spatial_resumed_'+k+'.json')).read_text())
         for k in ('discrimination','remainder'))
    assert a['budget']==b['budget'] and len(a['roots'])==len(b['roots'])==24
    x=[]
    for i,(r,s) in enumerate(zip(a['roots'],b['roots'])):
        assert r['root']==s['root']==i and r['rank']==s['rank']
        def value(row,k):
            v=row['fine']['full']['coupled_weight_2'][k]
            assert len(v)==2
            return mean(v)
        x.append(value(r,'linear')+value(s,'residual_upper'))
    upper=mean(x)+stdev(x)/sqrt(24)*t.ppf(.95,23)
    assert abs(upper-0.0001644728700850)<1e-15
    print('Stage 265, 24 paired roots, retrospective working upper / budget = %.5f'%(upper/a['budget']))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    ap=argparse.ArgumentParser()
    for flag in ['lean','fixture','replay']:ap.add_argument('--'+flag,action='store_true')
    ap.add_argument('--jobs',type=int,default=6)
    args=ap.parse_args()
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1')
    affinity()
    for name,cmd in [('bounds',['-m','scalar.shear_cut_balance']),('control',[base/'control.py']),
                     ('rows',['-m','scalar.shear_cut_read']),('star',[base/'star_read.py'])]:
        result=sp.check_output([sys.executable,'-B',*cmd],cwd=root,env=env)
        assert result==(base/(name+'.json')).read_bytes(),name
        print(name,'OK',flush=True)
    if args.lean:
        src=(base/'Balance.lean').read_text()
        names=re.findall(r'^theorem (\w+)',src,re.M)
        assert len(names)==10
        src+=''.join('\n#print axioms CutBalance.'+x for x in names)+'\n'
        p=sp.run(['lean','-DwarningAsError=true','--stdin'],input=src,text=True,cwd=root/'math_tools/lean',capture_output=True)
        if p.returncode:raise RuntimeError(p.stdout+p.stderr)
        assert 'sorryAx' not in p.stdout and all('CutBalance.'+x in p.stdout for x in names)
        print('10 Lean scalar identities OK')
    if args.fixture or args.replay:
        sp.run([sys.executable,'-B',base/'replay.py','full' if args.replay else 'sample','--jobs',str(args.jobs)],cwd=root,env=env,check=True)
