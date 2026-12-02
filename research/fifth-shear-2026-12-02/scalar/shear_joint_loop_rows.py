"""Exact joint loop rows and finite rooted Schwinger–Dyson feasibility witnesses."""
import argparse
from collections import Counter,defaultdict
from fractions import Fraction as F
from functools import lru_cache
import gzip
from itertools import product
import json

from .energy_range_loop_bound import bessel_upper,links,root_once,sd_row
from .shear_crossed_midpoint import EVEN,OPPOSITE,TARGET,pairing
from .shear_displaced_loop_row import compile_terms
from .shear_joint_block_budget import BOX,ROOT
from .ward_overlap_attack.indirect import reduced


BETA=F("2.299188")
PERIODS=(4,4,4,12)
NAMES=("g1","g2","G11","G12","G22")


def decode(terms):
    return {tuple(w):F(v) for w,v in terms}


def basis():
    pairs=((TARGET,EVEN),(TARGET,OPPOSITE),(EVEN,EVEN),(EVEN,OPPOSITE),(OPPOSITE,OPPOSITE))
    rows=[decode(compile_terms(pairing(a,b))["loop_terms"]) for a,b in pairs]
    words=sorted(set().union(*rows))
    assert list(map(len,rows))==[166,126,284,166,140] and len(words)==515 and words[0]==()
    old=BOX.parent/"spatial57-return/crossed-circle-loops.json.gz"
    new=ROOT/"scalar/shear_opposite_confirm_loops.json.gz"
    confirm=json.loads(gzip.decompress(new.read_bytes()))
    tests=[(F(5209,10**7),F(6449,10**7),json.loads(gzip.decompress(old.read_bytes()))),
           *((F(a["rulers"][0]),F(a["rulers"][1]),a) for a in confirm)]
    for lam,mu,archive in tests:
        coeff=(lam,mu,-lam**2/2,-lam*mu,-mu**2/2)
        vals={w:sum(c*r.get(w,0) for c,r in zip(coeff,rows)) for w in words}
        assert {w:c for w,c in vals.items() if c}==decode(archive["loop_terms"])
    return words,rows


def rooted_system(words):
    equations=[]
    for w in words:
        root=root_once(w,PERIODS)
        if root is None: continue
        line=defaultdict(F)
        for path,c in sd_row(root,BETA,PERIODS).items(): line[reduced(path)]+=c
        eq={p:c for p,c in line.items() if c}
        if eq: equations.append(eq)
    return equations


def exact_interpolant(columns, target):
    """Solve the 5 by 5 normal system over rationals and lift to the loop words."""
    n=len(target)
    system=[[sum(c[i]*c[j] for c in columns) for j in range(n)]+[target[i]] for i in range(n)]
    for i in range(n):
        assert system[i][i]>0
        row=[x/system[i][i] for x in system[i]]
        for j in range(n):
            if j!=i:
                m=system[j][i]
                system[j]=[a-m*b for a,b in zip(system[j],row)]
        system[i]=row
    weights=[row[-1] for row in system]
    return [sum(a*b for a,b in zip(c,weights)) for c in columns]


def prove():
    words,rows=basis()
    # Both an electric and a magnetic plaquette are pinned. The original five
    # rows have no plaquette among their 515 words.
    anchors={reduced((1,2,-1,-2)):F(3,5),reduced((1,4,-1,-4)):F(3,5)}
    assert len(anchors)==2 and not set(anchors).intersection(words)
    equations=rooted_system([*words,*anchors])
    occurrence=Counter(w for eq in equations for w in eq)
    frozen=set(words)|set(anchors)
    private=[[w for w in eq if w and w not in frozen and occurrence[w]==1] for eq in equations]
    columns=[tuple(r.get(w,F(0)) for r in rows) for w in words[1:]]
    a=bessel_upper(6*BETA)
    @lru_cache(None)
    def radius(w):
        # Every simultaneous set of private once-occurring edges contains at
        # most the total number of single occurrences. This conservative cap
        # dominates every such heat-bath test, including both published rules.
        return a**sum(v==1 for v in Counter(links(w,PERIODS)).values())
    result=[]
    for signs in product((-1,1),repeat=2):
        observable=[*(F(i,10**5) for i in signs),F(93,1000),F(36,1000),F(185,1000)]
        target=[v-r.get((),0) for v,r in zip(observable,rows)]
        interpolant=exact_interpolant(columns,target)
        values={w:t for w,t in zip(words[1:],interpolant) if t}
        values.update(anchors)
        values[()]=F(1)
        for eq,free in zip(equations,private):
            need=-sum(c*values.get(w,0) for w,c in eq.items())
            capacity=sum((abs(eq[w])*F(3,4) for w in free),F())
            if abs(need)>capacity:
                raise ValueError(f"private capacity {float(capacity)}, required {float(need)}, free {len(free)}")
            if capacity and need:
                for w in free:
                    values[w]=need*F(3,4)*(1 if eq[w]>0 else -1)/capacity
        assert all(sum(c*values.get(w,0) for w,c in eq.items())==0 for eq in equations)
        for w,t in values.items():
            if w and abs(t)>radius(w):
                raise ValueError(f"cap failure {w}: {float(t)} vs {float(radius(w))}")
        assert [sum(c*values.get(w,0) for w,c in r.items()) for r in rows]==observable
        result.append({"linear_signs":signs,"observables":list(map(str,observable)),
                       "largest_absolute_nonconstant_value":str(max(abs(t) for w,t in values.items() if w)),
                       "assignment":[[list(w),str(t)] for w,t in sorted(values.items()) if t]})
    return {"periods":PERIODS,"beta":str(BETA),"row_names":NAMES,"target_words":len(words),
            "plaquette_anchors":[[list(k),str(v)] for k,v in sorted(anchors.items())],
            "rooted_identities":len(equations),"words_with_auxiliary":len(set(words)|set(occurrence)),
            "coefficients":[[list(w),*[str(r.get(w,0)) for r in rows]] for w in words],
            "witnesses":result}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write",action="store_true")
    a=p.parse_args()
    data=prove()
    raw=json.dumps(data,sort_keys=True,separators=(",",":")).encode()
    path=BOX/"joint-rows.json.gz"
    if a.write: path.write_bytes(gzip.compress(raw,mtime=0))
    else: assert gzip.decompress(path.read_bytes())==raw
    print(data["target_words"],data["rooted_identities"],data["words_with_auxiliary"],
          [len(e["assignment"]) for e in data["witnesses"]])
