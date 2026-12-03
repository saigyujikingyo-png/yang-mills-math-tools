"""Verify six independent reports and the supplied endpoints in an offline extraction."""
from pathlib import Path
import os,sys,json,re,hashlib,subprocess
root=Path(__file__).resolve().parent
up=root.parent/'star-deletion'
manifest={'cut-stability/FLUX.md':'cc5b63cd531eb3bf3cbc10294b787b7a1618d2711bd08e9bd424e9ab3f08b6d5',
          'cut-stability/flux.json':'bfc6b09fd5097229a191e09f180aa227cf5424535845ec7b29e02927483a5068',
          '../../../scalar/shear_cut_stability.md':'3a75d1bad505b7e6bef517c1e48b89bd7d8b0a9f915c2a0e7ba3599046101f1c',
          'star-deletion/thermal.json':'90113b0cba2dc8ebdb7f032b9357bc75b496c841c89461e13f551932bdf4b2f9',
          'star-deletion/read.json':'954390bf377adb86c433aff0d9e299e3ed6d15f1d814ee08648e8344824d8182',
          'star-deletion/THERMAL.md':'cf1b32a597f83e308864bb9599e56151ec0278b9e3f8a74fda6f96620d9c6a4f',
          'star-deletion/SOURCE.md':'c3cc82530b582f8d7cf5005722991ddc6975648e247f3def3506f3da0b9d56ac',
          'cut-arm-average/RADIAL.md':'96ace22fc583c13b7175b752128c1ca36ec122f22d78806bf47b92ab90ee55e1',
          '../../../scalar/shear_star_deletion.md':'09264fa51e189fbccfe9bcb4375f197c3f287035adc9b9f35074c500d6cd40c1'}
if __name__=='__main__':
    if not __debug__:raise SystemExit('assertions required')
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
    for name,h in manifest.items():assert hashlib.sha256((root.parent/name).read_bytes()).hexdigest()==h,name
    names=['budget','electric','geometry','frames','source_pair','walk']
    for name in names:
        out=subprocess.check_output([sys.executable,'-B',str(root/(name+'.py'))],env=env)
        assert out==(root/(name+'.json')).read_bytes(),name
    z=json.loads((root/'budget.json').read_text())
    for a,b in zip(z,json.loads((up/'thermal.json').read_text())['data']):
        w=a['old']
        assert [float(q) for q in w['M']]==[r['ratio_lower'] for r in b['M']]
        assert float(w['W1'])==b['thermal_W1_floor'] and float(w['degree_ceiling'])==b['all_states_ceiling']
        assert float(w['degree_zero'])==b['full_deletion']['zero_order_ratio_lower']
        assert float(w['deletion'])==b['full_deletion']['normalized_deletion_ratio_lower']
    lean=0
    if '--lean' in sys.argv:
        src=(root/'FaceCost.lean').read_text()
        thms=re.findall(r'^theorem (\w+)',src,re.M)
        assert len(thms)==52
        src+='\n'+'\n'.join('#print axioms CutFaceCost.'+n for n in thms)+'\n'
        v=subprocess.run(['lean','-DwarningAsError=true','--stdin'],input=src,text=True,capture_output=True)
        if v.returncode:raise RuntimeError(v.stdout+v.stderr)
        assert 'sorryAx' not in v.stdout and all('CutFaceCost.'+k in v.stdout for k in thms)
        lean=len(thms)
    print(json.dumps(dict(checked=names,lean=lean,inputs=len(manifest)+1,upstream_endpoints=12,
                         archived_frames=6144,production_chains=0)))
