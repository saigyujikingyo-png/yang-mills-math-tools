"""Run from any directory. No downloads and no data writes."""
import hashlib,json,math,re,subprocess as sp,sys
from pathlib import Path
from control import HERE as base,ROOT as root,data

def compare(fresh,ref):
    if isinstance(fresh,dict):
        assert fresh.keys()==ref.keys()
        for k,x in fresh.items():compare(x,ref[k])
    elif isinstance(fresh,list):
        assert len(fresh)==len(ref)
        for x,y in zip(fresh,ref):compare(x,y)
    elif isinstance(fresh,float):
        assert math.isclose(fresh,ref,rel_tol=1e-10,abs_tol=1e-70),(fresh,ref)
    else:assert fresh==ref,(fresh,ref)

def run():
    if not __debug__:raise ValueError('Do not disable assertions')
    for row in (base/'inputs.sha256').read_text().splitlines():
        h,name=row.split()
        assert hashlib.sha256((root/name).read_bytes()).hexdigest()==h,name
    report=json.loads(json.dumps(data()))
    compare(report,json.loads((base/'report.json').read_text()))
    assert report['strict_and_reverse']==[48,48]
    assert report['chord_tests']==36
    print('48 finite matrices, 144 restricted bands, 36 shifted chords, 8 geometry counts and 5 spectator models OK.')
    print('Five archived data summaries read. No Monte Carlo replay.')
    if '--full' in sys.argv:
        for file in ['seed3-proof-check.py','seed3-sources-check.py','seed3-explore.py']:
            sp.run([sys.executable,'-B',base.parent/'corner-team'/file],cwd=root,check=True)
        print('Three independent notes and calculations replayed.')
    if '--lean' in sys.argv:
        s=(base/'Return.lean').read_text()
        names=re.findall(r'^theorem (\w+)',s,re.M)
        assert len(names)==14
        s+='\n'+''.join('#print axioms ThermalReturn.'+x+'\n' for x in names)
        p=sp.run(['lean','-DwarningAsError=true','--stdin'],input=s,text=True,cwd=root/'math_tools/lean',capture_output=True)
        if p.returncode:raise RuntimeError(p.stdout+p.stderr)
        assert 'sorryAx' not in p.stdout and all('ThermalReturn.'+x in p.stdout for x in names)
        print('14 Lean scalar declarations checked without sorryAx.')
if __name__=='__main__':run()
