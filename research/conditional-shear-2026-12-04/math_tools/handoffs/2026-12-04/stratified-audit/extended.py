"""Test one common invisible source against both previous signed-band families."""
import argparse
import hashlib
import importlib.util
import json
import sys
from fractions import Fraction as F

from scipy.optimize import linprog

import joint


HERE = joint.HERE
ADDITIONAL = HERE.parent / "stratified-measure/joint.py"
TARGET = HERE / "extended.json"
WAVE = (F(1,256),-F(11,64),F(1))
NAMES = (*joint.NAMES, "P")


def upstream():
    spec = importlib.util.spec_from_file_location("historical_signed_bands", ADDITIONAL)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def build(side, history, archives, current):
    frozen, primary = joint.constraints(side, *(r[str(side)] for r in current), wave=WAVE)
    p, additional = history.bands(side, archives)
    assert tuple(frozen) == tuple(p) and list(history.BASE) == ["B","M","T","low_B","low_M","P"]
    # The first five readers are the shared plane B, M, centered T, two-wall low B and M.
    # The sixth historical base reader is the independent rectangle P.
    mapping = [0,1,2,3,4,8]
    forms = [(row+[F(0),F(0)], lo, hi) for row,lo,hi in primary]
    for band in additional:
        partial = history.coefficients(band, WAVE)
        row = [F(0)]*(2*len(NAMES))
        for j,k in enumerate(mapping):
            row[2*k:2*k+2] = partial[2*j:2*j+2]
        forms.append((row,band.lo,band.hi))
    assert len(primary)==65 and len(additional)==(55 if side==4 else 61)
    # Source order in both generators is fixed. The first 32 quantities are the same,
    # with the second generator taking a strictly inward decimal interval.
    for first,second in zip(forms[:32], forms[65:97]):
        assert first[0] == second[0] and first[1] <= second[1] < second[2] <= first[2]
    return forms


def search(forms):
    a, b = [], []
    for row,lo,hi in forms:
        span=hi-lo
        v=[float(x/span) for x in row]
        a.extend((v+[1],[-x for x in v]+[1]))
        b.extend((float(hi/span),float(-lo/span)))
    n=2*len(NAMES)
    sol=linprog([0]*n+[-1],A_ub=a,b_ub=b,bounds=[(None,None)]*n+[(None,.5)],method="highs")
    if not sol.success or sol.x[-1]<=0:
        raise ValueError(sol.message)
    return [F(round(x*10**17),10**17) for x in sol.x[:n]]


def verify(forms,point):
    slacks=[]
    for row,lo,hi in forms:
        value=sum(a*b for a,b in zip(row,point))
        assert lo<value<hi
        slacks.append((min(value-lo,hi-value),hi-lo))
    b1,b2,m1,m2=point[:4]
    assert b1*m2-b2*m1<0
    return min(s for s,width in slacks),min(s/width for s,width in slacks)


def run(write=False):
    history=upstream()
    archives=history.sources()
    current=[json.loads(f.read_bytes())["boxes"] for f in joint.FILES]
    original_files=set(joint.FILES)|set(history.FILES)
    hashes={str(p.relative_to(HERE.parent)):hashlib.sha256(p.read_bytes()).hexdigest()
            for p in sorted(original_files)}
    doc=({"inputs_sha256":hashes, "basis":list(NAMES), "invisible_wave":list(map(str,WAVE)), "volumes":{}}
         if write else json.loads(TARGET.read_bytes()))
    assert doc["inputs_sha256"]==hashes and doc["basis"]==list(NAMES)
    assert tuple(map(F,doc["invisible_wave"]))==WAVE
    for side in (4,6):
        forms=build(side,history,archives,current)
        if write:
            point=search(forms)
        else:
            point=list(map(F,doc["volumes"][str(side)]["first_two_columns"]))
        absolute,relative=verify(forms,point)
        result={"first_two_columns":list(map(str,point)), "bands_with_overlap":len(forms),
                "distinct_signed_margins":len(forms)-32, "absolute_slack":str(absolute),
                "fractional_slack":str(relative)}
        if write:
            doc["volumes"][str(side)]=result
        else:
            assert result==doc["volumes"][str(side)]
        print(side, len(forms)-32, "distinct signed responses; common blind wave",
              [str(x) for x in WAVE], "min absolute / fractional slack",float(absolute),float(relative))
    if write:
        TARGET.write_text(json.dumps(doc,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--record",action="store_true")
    run(p.parse_args().record)
