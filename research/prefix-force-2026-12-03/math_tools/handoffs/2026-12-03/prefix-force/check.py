"""Read-only checks for the prefix estimate, the moment envelope and the independent 224 test."""
import argparse,os,subprocess,sys,json
from hashlib import sha256
from pathlib import Path

BASE=Path(__file__).resolve().parent
ROOT=BASE.parents[3]
def run(full,lean,replay,jobs):
    assert __debug__
    env={**os.environ,'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1'}
    def execute(*args):
        return subprocess.check_output([sys.executable,'-B',*map(str,args)],cwd=ROOT,env=env)
    pre={'scalar/shear_wall_martingale.md':'edd40bd939cede912db2bfc85513a7909900663930a26b97d3f29bfdf1d0e9ca',
         'scalar/shear_cyclic_heat.md':'e50182e355007d11e343f6c3791870f6d6ebda774172905a33a0084852f8150f',
         'math_tools/handoffs/2026-12-03/z2-color-paths/confirm.npz':'8e742267693728248afff24fed86afd823ff981e5a0cfa44578570654a278476'}
    for name,h in pre.items():assert sha256((ROOT/name).read_bytes()).hexdigest()==h,name
    items=[]
    for label,option in [('wall-martingale',[]),('wall-refresh',['--archive']),('gaussian-innovation',['--archive'])]:
        result=execute(BASE.parent/label/'check.py',*option,*(['--lean'] if lean else []))
        assert b'OK' in result
        items.append(label)
    assert execute('-m','scalar.shear_cyclic_heat')==(BASE.parent/'cyclic-heat/shear_cyclic_heat.json').read_bytes()
    items.append('cyclic-heat')
    execute('-c','from scalar.shear_wall_chord import proof; p=proof();assert sum(x["leaves_and_depth"][0] for x in p.values())==29')
    items.append('wall-chord-polynomial')
    reports={}
    for label in ['controls','measure','row','cyclic','envelope','audit','physical','signed','buffer','threshold']+(['fixture'] if full else []):
        data=execute(BASE/(label+'.py'),*(['report'] if label=='cyclic' else []))
        assert data==(BASE/(label+'.json')).read_bytes(),label
        items.append(label);reports[label]=json.loads(data)
    assert reports['physical']['reference_rows']==8192 and len(reports['signed'])==4
    assert reports['buffer']['seam']['first']==7
    assert json.loads((BASE/'seed-force.json').read_text())['sha256']==sha256((BASE/'extra.npz').read_bytes()).hexdigest()
    assert json.loads((BASE/'seed-cyclic.json').read_text())['lock']==sha256((BASE/'fit224.json').read_bytes()).hexdigest()
    assert reports['row']['cells']==491520
    assert reports['controls']['posterior']['b']=='16/25'
    assert reports['envelope']['interior']==39
    for b in reports['measure']['boxes']:
        assert b['fixed_J1_minus_1ppm']['lo']>0 and b['fixed_direct_minus_200ppm']['lo']>0
        assert b['rows'][4]['relative']['ordered_J1']>1.9e-6
        assert b['projected']['bounds']['ordered_J1']==0
        assert all(r['bounds']['ordered_J1']==0 for r in b['rows'][5:])
    for k in ('four','five'):assert reports['cyclic'][k]['lo']<0<reports['cyclic'][k]['hi']
    if lean:
        src=(BASE/'Prefix.lean').read_text()
        names=[s.split()[1] for s in src.splitlines() if s.startswith('theorem ')]
        assert len(names)==34
        src+='\n'+'\n'.join('#print axioms PrefixForce.'+s for s in names)+'\n'
        audit=subprocess.check_output(['lean','-DwarningAsError=true','--stdin'],input=src,text=True,cwd=ROOT)
        assert 'sorryAx' not in audit and all('PrefixForce.'+n in audit for n in names)
    receipts=[]
    if replay:
        for f in ('cyclic','replay'):
            receipts.append(json.loads(execute(BASE/(f+'.py'),replay,'--jobs',jobs)))
    return dict(checked=items,verified_inputs=len(pre),lean=34 if lean else 0,prior_lean=29 if lean else 0,
        raw_rows=reports['measure']['frames'],new_chains=reports['cyclic']['checks']+reports['cyclic']['trains'],
        replay=receipts)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Please run without -O')
    c=argparse.ArgumentParser(description=__doc__)
    c.add_argument('--full',action='store_true');c.add_argument('--lean',action='store_true')
    c.add_argument('--replay',choices=['sample','full']);c.add_argument('--jobs',type=int,default=4)
    a=c.parse_args()
    print(json.dumps(run(a.full,a.lean,a.replay,a.jobs)))
