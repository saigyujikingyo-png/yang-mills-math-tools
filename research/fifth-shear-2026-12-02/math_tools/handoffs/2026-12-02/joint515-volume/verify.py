"""Recompute all new exact rows, chain summaries and raw sewing estimates offline."""
import gzip
import json
import math
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
sys.path.insert(0,str(ROOT))

from scalar.shear_block_replicas import analyze as blocks
from scalar.shear_joint_block_budget import analyze as faces
from scalar.shear_joint_loop_rows import prove
from scalar.shear_matched_six import recheck_seams,statistics
from scalar.shear_opposite_confirm import verify_loops
from scalar.shear_signed_midpoint import analyze as signed


def check(actual,expected):
    if isinstance(expected,float):
        assert math.isclose(actual,expected,rel_tol=4e-10,abs_tol=1e-15),(actual,expected)
    elif isinstance(expected,dict):
        assert actual.keys()==expected.keys()
        for k,v in expected.items(): check(actual[k],v)
    elif isinstance(expected,list):
        assert len(actual)==len(expected)
        for a,b in zip(actual,expected): check(a,b)
    else: assert actual==expected,(actual,expected)


def main():
    assert verify_loops()==[450,515]
    result=prove()
    raw=json.dumps(result,sort_keys=True,separators=(",",":")).encode()
    assert raw==gzip.decompress((HERE/"joint-rows.json.gz").read_bytes())
    for filename,actual in (("block-budget",faces()),("replica-budget",blocks(HERE/"replicas.npz")),
                            ("signed-budget",signed(HERE/"signed-midpoint.npz")),
                            ("volume",statistics(HERE/"large-shear.npz"))):
        check(json.loads(json.dumps(actual)),json.loads((HERE/(filename+".json")).read_text()))
    print("Exact loop words, rooted identities and signed witnesses:",result["target_words"],
          result["rooted_identities"],len(result["witnesses"]))
    print("Three-block brackets, signed spatial sums and both same-source return tests verified")
    print(recheck_seams())


if __name__=="__main__": main()
