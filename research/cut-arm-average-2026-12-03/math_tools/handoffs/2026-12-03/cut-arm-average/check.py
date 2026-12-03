"""Verify the analytic arithmetic, the support restrictions, and the complete archived frame comparison."""
import argparse,hashlib,json,os,re,subprocess,sys
from pathlib import Path
root=Path(__file__).resolve().parent
api=root.parents[3]
frozen={
 'scalar/shear_cut_balance.md':'2825827be49b1d497da5efe1a2dac88e23da8fbe24531f25a43723b675e32176',
 'scalar/shear_radial_cap.md':'660f9e15abc5357111f991d1cfdaf7336f4415c4fc22d29474d1a9edc8c5f8f0',
 'scalar/mixed_paired_free_arc_boundary.cpp':'b87406f16e901e7202102de9a3d218458dec152c30fc329bc688fdcaf32cdd78',
 'slabs/heatbath.cpp':'15437179b5587d753cb1ce443591df84257c486abf50d03f0a4cc2343b512fe6',
 'math_tools/handoffs/2026-12-03/cut-balance/star.hpp':'7542747f6e53e939f3ab0d69f87d4c1f3ca5ecbcb8cb97401cee5f58a98b5018',
 'math_tools/handoffs/2026-12-03/z2-color-paths/observe.cpp':'330443030199b98f18b442ba232c813dc5c49ff298db9a6b1c2d99da351bd87d',
 'math_tools/handoffs/2026-12-03/z2-color-paths/confirm.cpp':'1f32abbaca3daa2727603c4e5c5257bbdc7ba7c7e6eb11fe69ef26c67ecf84b3'
}
if __name__=='__main__':
    if not __debug__:raise SystemExit('assertions required')
    p=argparse.ArgumentParser()
    p.add_argument('--lean',action='store_true')
    g=p.add_mutually_exclusive_group()
    g.add_argument('--fixture',action='store_true')
    g.add_argument('--replay',action='store_true')
    p.add_argument('--jobs',type=int,default=2)
    args=p.parse_args()
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    names=['radial','geometry','cones','analysis']
    for path,h in frozen.items():assert hashlib.sha256((api/path).read_bytes()).hexdigest()==h,path
    for name in names:
        out=subprocess.check_output([sys.executable,'-B',str(root/(name+'.py'))],env=env)
        assert out==(root/(name+'.json')).read_bytes(),name
    stats=json.loads(out)
    lean=0
    if args.lean:
        src=(root/'CutArm.lean').read_text()
        thms=re.findall(r'^theorem (\w+)',src,re.M)
        assert len(thms)==26
        src+='\n'+'\n'.join('#print axioms CutArmAverage.'+n for n in thms)+'\n'
        v=subprocess.run(['lean','-DwarningAsError=true','--stdin'],input=src,text=True,capture_output=True)
        if v.returncode:raise RuntimeError(v.stdout+v.stderr)
        assert 'sorryAx' not in v.stdout and all('CutArmAverage.'+k in v.stdout for k in thms)
        lean=len(thms)
    seeds=0
    if args.fixture or args.replay:
        count,frames=(32,96) if args.replay else (1,2)
        seeds=count*frames*2
        subprocess.run([sys.executable,'-B',str(root/'replay.py'),'--jobs',str(args.jobs),'--count',str(count),'--frames',str(frames)],
                        env=env,stdout=sys.stderr,check=True)
    print(json.dumps(dict(checked=names,lean=lean,inputs=len(frozen)+3,raw_count=stats['raw_count'],max_diff=stats['raw_delta'],
                          archived_frames=6144,from_seeds=seeds,production_chains=0)))
