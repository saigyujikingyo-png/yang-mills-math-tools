"""Offline verification. Python 3 and NumPy. Lean optional."""
from pathlib import Path
import hashlib,sys,json,subprocess,re
here=Path(__file__).resolve().parent
root=here.parents[3]
sha={
  "math_tools/handoffs/2026-12-03/collective-cut/BUDGET.md": "444ca886b9045ce2edc1de17965f49f2f9d5ae4a2c020e9aff659a08d151610c",
  "math_tools/handoffs/2026-12-03/collective-cut/DYNAMICS.md": "21d877dd2a7820a472cc3f6718e948c8acdea9aeff3c9675a291433de33d8546",
  "math_tools/handoffs/2026-12-03/collective-cut/README.md": "6fa358bf52c16c767953e904eda82573798a96c956a760d7e70c63a73e898fd4",
  "math_tools/handoffs/2026-12-03/collective-cut/audit.json": "c7f5d8ed493295080c25b47b2400ca8d4e305147b54702ece0eb2873ac027186",
  "scalar/shear_collective_cut.md": "48ceb106996cd7c1e3640aabf407fc7aa8441e8755f7b0dc590755fa330345e9",
  "scalar/shear_cut_stability.md": "3a75d1bad505b7e6bef517c1e48b89bd7d8b0a9f915c2a0e7ba3599046101f1c",
  "math_tools/handoffs/2026-12-03/star-deletion/SOURCE.md": "c3cc82530b582f8d7cf5005722991ddc6975648e247f3def3506f3da0b9d56ac",
  "math_tools/handoffs/2026-12-03/cut-face-cost/DENSE.md": "487329ba9842f5b76b7638ed9710c762516562ea594c62a6809377acb5abdd2d",
  "math_tools/handoffs/2026-12-03/cut-face-cost/SOURCE-PAIR.md": "15851baaafbf4f5c50dc62681a9401bc3d4b6b61cbd837d21b6c299badd01435",
  "math_tools/handoffs/2026-12-03/charged-inverse/CHARGES.md": "1a57da6d4ab7bb12fac9e6551eed946f4e6adf1381918ad7ab2b424d8863cd9a",
  "math_tools/handoffs/2026-12-03/charged-inverse/CIRCLE.md": "2d4b45cb0fb462ac2dc5896939d06f310d81bfa2f22d1005344ee366c3bbab7c",
  "math_tools/handoffs/2026-12-03/charged-inverse/README.md": "707fc7a706e7470967edc830e75bbd461ebf4fc795916614077e57995739f16b",
  "math_tools/handoffs/2026-12-03/charged-inverse/bounds.json": "c0bc27d1bb6445a8ecd6fa9660335ab54f010df0dcaab05bff6fd923d3e187e7",
  "math_tools/handoffs/2026-12-03/charged-inverse/frames.json": "a499306876e230033664c4c0298ca8b55096e6c28c6ccb2ef1cefe37fa797a49",
  "math_tools/handoffs/2026-12-03/charged-inverse/audit.json": "c9661fa9caf25945413c77fad420510d5c53fee39f362036348b5529266b1697",
  "scalar/shear_charged_inverse.md": "81c9b3ce4a6247c7713f65a936cd92f212c735e6f747e6e2c729d17d396b2fef",
  "scalar/shear_radial_cap.md": "660f9e15abc5357111f991d1cfdaf7336f4415c4fc22d29474d1a9edc8c5f8f0",
  "math_tools/handoffs/2026-12-03/hard-window/pinned/0b51eb5f/scalar/shear_face_budget.md": "ec93e6283c7c432f02bfd364736cbfd5bf53eba68f534de321c19b12fd94cf99",
  "math_tools/handoffs/2026-12-03/inverse-colour/ERRATUM.md": "4595cd3d807dcdaf6c82e2b36e6d2260f262ccdc881d89279b6919012cfdf5e1",
  "math_tools/handoffs/2026-12-03/cut-face-cost/THERMAL.md": "f0dbd2176b3031ef89f330d54eba0ca351085a342df308dbba600da463bd3679",
  "math_tools/handoffs/2026-12-03/cut-arm-average/RADIAL.md": "96ace22fc583c13b7175b752128c1ca36ec122f22d78806bf47b92ab90ee55e1",
  "scalar/mixed_paired_cover_probe_data/chain0_draw16.f32": "217a5b1b906f187fb358db621efe0dd77a9016d28ad7d2ab9ec04ed99a7eba3e",
  "scalar/mixed_paired_cover_probe_data/chain0_draw48.f32": "78ba0fc355e08dc90925533db905671d2a846ce138992a91a5efeacf53294ee8",
  "scalar/mixed_paired_cover_probe_data/chain1_draw16.f32": "8e7a5a2156bdbdaab9e0f7ff509618e30d5f6bbf8eebcd9994ad53b4250c6106",
  "scalar/mixed_paired_cover_probe_data/chain1_draw48.f32": "1eb375f43e101d028bf17f6a07301ae9a02f3ebfd15b23660def254e3b171220",
  "scalar/mixed_paired_cover_probe_data/chain2_draw16.f32": "eb3b17def4b7a51d03f6f3bcd5fc5c8d50cb34d8be784725c8b9beff6a327633",
  "scalar/mixed_paired_cover_probe_data/chain2_draw48.f32": "a586b7371c0e3fab2009cb9fc4e0edfec76903a7ada4c9a6dc27991b4a1446ac",
  "scalar/mixed_paired_cover_probe_data/chain3_draw16.f32": "d79d7ec9f614a559d9ef8f76177faf3ae827a5dbb333eb4fc45d17690b554eec",
  "scalar/mixed_paired_cover_probe_data/chain3_draw48.f32": "34148bf7d0de393dca1867311be78372ad480358342041e83ae14ff6ea3b1752",
  "scalar/mixed_paired_cover_probe_data/chain4_draw16.f32": "28eac0c6ce692327f2ea9135cf819cf96df091a6918835804599ba26e450b309",
  "scalar/mixed_paired_cover_probe_data/chain4_draw48.f32": "7519b7f063719d7b938b853d598349d3c07c090c80d2f12dec4a7f5158d31f25",
  "scalar/mixed_paired_cover_probe_data/chain5_draw16.f32": "9701e9c9b3adec65a01d4fc415a7976a7a844f9777e69ad7eb15084fc0f41c8a",
  "scalar/mixed_paired_cover_probe_data/chain5_draw48.f32": "e20af692437ad1a921ce2713c2b06fbce65b69ba0c454b1204dbeb1e55f02b55",
  "scalar/mixed_paired_cover_probe_data/chain6_draw16.f32": "2170cb3bd9e5df571b5be3ebde1fde4cef1bbe3180bd5c756c2cdde493ea47fc",
  "scalar/mixed_paired_cover_probe_data/chain6_draw48.f32": "5cf0e0e6a30fea2c1dd8dabc5215bcf61df26f1cdc69f638d10f14053e1062f4",
  "scalar/mixed_paired_cover_probe_data/chain7_draw16.f32": "47e4996e808a8f28f4114b486c775da79bd12a420f49b11405ab212fc63f0317",
  "scalar/mixed_paired_cover_probe_data/chain7_draw48.f32": "1ae363f90390aa56b3dd057be4c9dec89fab8d28bbb2b1e1aa026605b780375f"
}
def run():
    if not __debug__:raise RuntimeError('Enable assertions')
    for n,digest in sha.items():assert hashlib.sha256((root/n).read_bytes()).hexdigest()==digest,n
    names=['bessel','hard','bands','row','charged','inverse','block','frames']
    for n in names:
        out=subprocess.check_output([sys.executable,'-B',str(here/(n+'.py'))],cwd=here)
        assert out==(here/(n+'.json')).read_bytes(),n
    read=lambda name:json.loads((here/(name+'.json')).read_text())
    old=json.loads((here.parent/'collective-cut/audit.json').read_text())
    assert old['bessel_grid']==read('bessel')['input_grid']==1960
    a=read('bands')
    assert sum(z['transfer'] for z in a['fixtures'])==36
    assert sum(z['diagonal_leaks'] for z in a['fixtures'])==36
    assert sum(z['filters'] for z in a['fixtures'])==162
    assert read('hard')['projected']['wrong_ratio']==48
    assert read('row')['answer']['open_third_to_two_thirds_mass_lower']=='152/153'
    assert read('frames')['fields']==16 and read('frames')['centers']==96
    assert read('inverse')['block']['block_negative']=='-3/8'
    assert sum(q[0] for q in read('charged')['uniform']['intervals'])==4090
    assert read('block')['6']['unshifted'][1][1]=={'J':1,'D1':1}
    count=0
    if '--lean' in sys.argv:
        src=(here/'HardWindow.lean').read_text()
        nameslean=re.findall(r'^theorem (\w+)',src,re.M)
        assert len(set(nameslean))==len(nameslean)==54
        src+='\n'+''.join('#print axioms HardWindow.'+n+'\n' for n in nameslean)
        p=subprocess.run(['lean','-DwarningAsError=true','--stdin'],input=src,text=True,cwd=here,capture_output=True)
        if p.returncode:raise RuntimeError(p.stdout+p.stderr)
        assert 'sorryAx' not in p.stdout and all('HardWindow.'+n in p.stdout for n in nameslean)
        count=len(nameslean)
    return dict(checked=names,lean=count,inputs=len(sha),ratio_boxes=read('bessel')['ratio_boxes'],
                pairings=read('hard')['projected']['pairings'],filters=162,archived_fields=16,production_chains=0)
if __name__=='__main__':print(json.dumps(run()))
