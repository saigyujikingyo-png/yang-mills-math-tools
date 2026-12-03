"""Read-only neutral ladder audit. --raw DIR points to the transfer release root."""
from hashlib import sha256
from pathlib import Path
from fractions import Fraction as Q
import argparse, gzip, json, math
from capacity import protected,preflight,serial
from wilson import constants,upper,dyadic_exponent

HERE=Path(__file__).resolve().parent
HEADER="# sweep scores endpoint_plaquettes endpoint_walkers direct_center_1 direct_center_2 crossed_net_center"
DATA="scalar/mixed_paired_center_sewn_data"


def ledger():
    neutral=json.loads((HERE.parent/"slow-bridge-transfer/neutral.json").read_text())
    result={}
    for n,beta,key in ((3,"2.299188",663819475),(6,"2.510363",625738540)):
        row=neutral[str(n)]
        assert row["neutral_lower_billionths"]==key
        p=Q(key,10**9)
        assert p>Q(57,169) and preflight(0)[0]==Q(57,169)
        z=constants(beta,n)
        eps=z["sign"]["one_step_lower"]**n
        gate=protected(1,1,"4/5",other=[eps])
        delta=Q(57,169)-gate
        assert 0<delta<eps
        result[n]=dict(beta=beta,p0=p,ladders=row["ladders"],rows=row["saved_rows"],
                       hot_minus_cold_milli_se=round(1000*row["hot_minus_cold"]/row["hot_minus_cold_se"]),
                       sign_floor_exponent=dyadic_exponent(eps),
                       strict_threshold_gain_lower_exponent=dyadic_exponent(delta),
                       empty_short_upper=upper(p,2),empty_suffices=True)
    return dict(neutral=result,header=HEADER,measured_vacuum_matrices=[],
                uniform_gram="G0=I for the new local rank and sign observables",
                unmeasured=["nonzero lags of local words","cyclic permutation seam"],
                status="No extra coverage and no multiplication of independent event levels.")


def raw(root):
    nrows=0
    for side in (3,6):
        d=root/DATA
        orig=json.loads((d/f"l{side}.json").read_text())
        for j in range(16):
            p=d/f"l{side}"/f"ladder{j:02}.txt.gz"
            assert sha256(p.read_bytes()).hexdigest()==orig['raw_sha256'][p.name]
            with gzip.open(p,"rt") as f:
                line=next(f).strip().split()[1:]
                meta=dict(zip(line[::2],line[1::2]))
                windows=17 if side==3 else 49
                assert meta["center_sewn"]=="1" and int(meta["K"])==windows
                assert int(meta["L"])==int(meta["T"])==side
                assert Q(meta["beta"])==Q("2.299188" if side==3 else "2.510363")
                assert next(f).strip()==HEADER
                rows=0
                for line in f:
                    if not line.strip() or line.startswith("#"):
                        continue
                    vals=line.split()
                    assert len(vals)==windows+8
                    assert int(vals[0])==4*(rows+1)
                    assert all(0<=int(v)<8 for v in vals[-3:])
                    assert all(math.isfinite(float(v)) for v in vals[1:windows+3])
                    rows+=1
                assert rows==3072
                nrows+=rows
    assert nrows==98304
    return nrows


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--raw",type=Path)
    args=ap.parse_args()
    if args.raw:
        raw(args.raw)
    print(json.dumps(ledger(),indent=2,default=serial))
