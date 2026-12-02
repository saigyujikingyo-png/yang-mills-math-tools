"""Test open-path reflection Gram minors on the stored thermal two-level loop witnesses."""

from fractions import Fraction as F
from collections import defaultdict
from pathlib import Path
import gzip
import json

from scalar.energy_range_loop_bound import bessel_upper, heatbath_edges
from scalar.ward_overlap_attack.indirect import BETA, PERIODS, echelon, reduced
from scalar.ward_overlap_attack.indirect_thermal import combination, dual_run, transfer_certificate


def inv(path):
    return tuple(-d for d in path[::-1])


def refl(path,axis):
    return tuple(-d if abs(d)==axis else d for d in path)


def in_half(path,axis,sign):
    extent = PERIODS[axis-1]
    pos = 0
    for d in path:
        if abs(d)==axis:
            pos += sign*(1 if d>0 else -1)
            if pos%extent>extent//2:
                return False
    return pos%extent in (0,extent//2)


def minors(word):
    seen = set()
    for offset in range(len(word)):
        rot = word[offset:]+word[:offset]
        for axis in range(1,5):
            for split in range(1,len(rot)):
                left = rot[:split]
                right = refl(inv(rot[split:]),axis)
                if not any(in_half(left,axis,s) and in_half(right,axis,s) for s in (1,-1)):
                    continue
                a = reduced(left+inv(refl(left,axis)))
                b = reduced(right+inv(refl(right,axis)))
                key = tuple(sorted((a,b)))
                if key not in seen:
                    seen.add(key)
                    yield axis,left,right,a,b


def audit(base,thermal):
    words = base['word_table']+thermal['additional_word_table']
    point = thermal['positive_two_level_witness']
    scaled = F(point['thermal_pair_weight_exact'])
    nonzero = {i:F(v)*scaled for i,v in point['word_values_before_single_scale']}
    needed = {}
    for i in nonzero:
        for axis,left,right,a,b in minors(tuple(words[i])):
            needed.setdefault(a,None)
            needed.setdefault(b,None)
    for j,w in enumerate(words):
        key = tuple(w)
        if key in needed:
            needed[key] = nonzero.get(j,F(0))
    needed[()] = F(1)
    failing = {}
    for i,value in nonzero.items():
        for axis,left,right,a,b in minors(tuple(words[i])):
            va,vb = needed[a],needed[b]
            # For a diagonal outside the stored dictionary use the universal upper 1.
            ua,ub = (F(1) if va is None else va),(F(1) if vb is None else vb)
            if min(ua,ub)<0 or ua*ub<value**2:
                failing[i] = (axis,left,right,a,b,value,va,vb)
                break
    print(thermal['channel'],len(failing),'of',len(nonzero),'nonzero words excluded by a path Gram minor')
    if failing:
        i = min(failing,key=lambda j:(len(words[j]),j))
        axis,left,right,_,_,v,va,vb = failing[i]
        print('shortest certificate',i,'axis',axis,'path lengths',len(left),len(right),
              'off-diagonal',float(v),'diagonals',va,vb,flush=True)
    return failing


def strengthen(base,thermal,failures):
    words = base['word_table']+thermal['additional_word_table']
    wanted = {w for _,_,_,a,b,_,_,_ in failures.values() for w in (a,b) if w}
    ids = {tuple(w):i for i,w in enumerate(words) if tuple(w) in wanted}
    channel = thermal['channel']
    W = {k:{i:F(v) for i,v in row} for k,row in thermal['W_rows']}
    target = {i:F(v) for i,v in base['target']}
    cuts = [(f'W{k}',r,F(0)) for k,r in W.items()]
    cuts += [(f'd2{k}',combination([(1,W[k]),(-2,W[k+1]),(1,W[k+2])]),F(0)) for k in range(2,9)]
    cuts += [('heat',{i:-v for i,v in W[2].items()},-transfer_certificate(channel)),
             ('midcircle',combination([(F(1,4),W[2]),(-F(1,4),W[6]),(-1,target)]),F(0))]
    seen = set()
    def add(label,row,h):
        row = {i:c for i,c in row.items() if c}
        key = (tuple(sorted(row.items())),h)
        if row and key not in seen:
            cuts.append((label,row,h))
            seen.add(key)
    for i,(_axis,_left,_right,a,b,value,va,vb) in failures.items():
        for diagonal in (a,b):
            if diagonal in ids:
                add('positive diagonal '+str(ids[diagonal]),{ids[diagonal]:F(1)},F(0))
        av = F(1) if va is None else va
        bv = F(1) if vb is None else vb
        if av<bv:
            a,b,av,bv = b,a,bv,av
        tangent = value/av if av>0 else F(1 if value>0 else -1)
        for t in {tangent,F(1),F(-1),F(1,2),F(-1,2),F(2),F(-2)}:
            row = defaultdict(F,{i:-2*t})
            constant = F(0)
            for diagonal,co in ((a,t*t),(b,F(1))):
                if diagonal in ids:
                    row[ids[diagonal]] += co
                else:
                    constant -= co
            add(f'path {i} ruler {t}',row,constant)
    aug = set(target)|set(thermal['extra_8_ring_patch'])
    for _,row,_ in cuts:
        aug.update(row)
    mirrors = [(f'mirror{k}',combination([(1,W[k]),(-1,W[12-k])])) for k in range(2,6)]
    mirrors = [(label,r) for label,r in mirrors if r]
    raw = [dict(r['entries']) for r in base['raw_rows']]
    direct = {j for j,row in enumerate(raw) if row.keys()<=aug}
    _,_,projected,_ = echelon(raw,aug,direct)
    a = bessel_upper(6*BETA)
    radii = {i:a**len(heatbath_edges(tuple(words[i]),PERIODS)) for i in aug}
    old = F(thermal['with_W2_heat_and_paired_transfer_barrier']['upper_exact'])
    result = dual_run(target,radii,raw,projected,mirrors,cuts)
    new = F(result['upper_exact'])
    point = thermal['positive_two_level_witness']
    scale = F(point['thermal_pair_weight_exact'])/4
    shrunk = {w:F(v)*scale for w,v in point['word_values_before_single_scale']}
    assert all(sum(c*shrunk.get(w,0) for w,c in r.items())>=h for _,r,h in cuts)
    assert sum(c*shrunk.get(w,0) for w,c in target.items())==F(point['target_positive_exact'])/4>0
    examples = []
    for i,(axis,left,right,da,db,value,va,vb) in failures.items():
        examples.append({'off_diagonal_word_id':i,'axis':axis,'left_path':list(left),'right_path':list(right),
                         'left_diagonal_id':ids.get(da),'right_diagonal_id':ids.get(db),
                         'off_diagonal_value':str(value),'left_value':None if va is None else str(va),
                         'right_value':None if vb is None else str(vb)})
    i = min(failures,key=lambda j:(len(words[j]),j))
    axis,left,right,da,db,val,va,vb = failures[i]
    assert va is None and vb==0
    t = F(-1,8) if channel=='mixed' else F(1,4)
    assert t*t-2*t*val < 0
    print('short example, right diagonal ID',ids[db],'ruler',t,'linear upper',float(t*t-2*t*val))
    print(channel,'new cuts',len(seen),'new upper',result['upper_round_up'],
          'exact change',float(new-old),flush=True)
    return {'channel':channel,'witness_entries_excluded':len(failures),'path_cuts':len(seen),
            'inner_rank':len(projected),'improves_old_exact':new<old,'dual':result,'failing_paths':examples,
            'cuts_after_original_18':[[label,[[i,str(c)] for i,c in r.items()],str(h)] for label,r,h in cuts[18:]]}


if __name__=='__main__':
    folder = Path(__file__).with_name('ward_overlap_attack')
    with gzip.open(folder/'indirect_certificate.json.gz','rt') as f:
        originals = json.load(f)
    with gzip.open(folder/'indirect_thermal_certificate.json.gz','rt') as f:
        thermal = json.load(f)
    verified = [strengthen(a,b,audit(a,b)) for a,b in zip(originals,thermal)]
    encoded = json.dumps(verified,separators=(',',':')).encode()
    (folder/'path_gram_certificate.json.gz').write_bytes(gzip.compress(encoded,mtime=0))
