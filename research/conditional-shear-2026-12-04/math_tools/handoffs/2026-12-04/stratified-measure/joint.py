"""Intersect the archived round 39 and 40 signed response bands, with rational witnesses."""
import argparse
from dataclasses import dataclass
from fractions import Fraction as F
from hashlib import sha256
import json
from math import atan, cos, isqrt, pi, sin, sqrt
from pathlib import Path

HERE=Path(__file__).resolve().parent
FILES={
    HERE/"report.json":"6e6b3b090fdba882b9648af0915224227425e568d36a49dae2c983aa6d053adf",
    HERE.parent/"physical39-measure/report.json":"a9d52c163f8e618571c66c4e57f89c57e57bbc9d5b0d21d761bd6d4741720421",
    HERE.parent/"third-shear-gate/report.json":"6143260a2869bf5cb815c9acc216b78c566d341c091b0a77803333b73d5dcf54",
}
BASE=("B","M","T","low_B","low_M","P")
PRINT_PAD=F(1,10**16)
SCALE=10**26
DEN=10**15
PRICE_TICK=10**14
NEW_CRIT={23:F(4363958,10**6),31:F(4169962,10**6)}


@dataclass
class Band:
    label:str
    word:tuple
    time:tuple
    lo:F
    hi:F
    repriced:tuple|None


def sources():
    result=[]
    for path,digest in FILES.items():
        if sha256(path.read_bytes()).hexdigest()!=digest:
            raise ValueError(f"input hash mismatch: {path}")
        result.append(json.loads(path.read_text(),parse_float=F))
    return result


def time_basis(i):
    return tuple(F(int(i==j)) for j in range(3))


def linform(table,terms):
    return tuple(sum(coef*table[g][j] for g,coef in terms) for j in range(6))


def bands(side,archives):
    current,physical,gate=archives
    k=str(side)
    hist=physical["boxes"][k]
    words={g:tuple(F(i==j) for j in range(6)) for i,g in enumerate(BASE)}
    words["SM"]=linform(words,[("T",1),("M",F(3,5))])
    for g in ("B","M"):
        words["high_"+g]=linform(words,[(g,1),("low_"+g,-1)])
    h,u,v=gate["training"][k]["reader_numerators"]
    words["g"]=linform(words,[("P",F(h,1024)),("B",F(u,1024)),("M",F(v,1024))])
    p=tuple(F(x,4096) for x in current["boxes"][k]["c_numerators"])
    times={"1":time_basis(0),"2":time_basis(1),"3":time_basis(2),"p":p,"u":(0,-F(1,20),1)}
    root_floor=isqrt(side*SCALE*SCALE)
    root=(F(root_floor,SCALE),F(root_floor+1,SCALE))
    assert root[0]**2<=side<=root[1]**2
    out=[]

    def add(source,g,j,ends,volume=False,price=None):
        lo,hi=map(F,ends)
        assert -1<lo<hi<1
        outer=None
        if price:
            se,crit,df,vol_se=price
            assert NEW_CRIT[df]>crit and se>=0
            extra=(NEW_CRIT[df]-crit+PRINT_PAD)*(se+PRINT_PAD)
            if vol_se:
                extra/=root[0]
            outer=(lo-PRINT_PAD-extra,hi+PRINT_PAD+extra)
        lo,hi=lo+PRINT_PAD,hi-PRINT_PAD
        if volume:
            lo=max(lo/r for r in root)
            hi=min(hi/r for r in root)
        assert lo<hi
        out.append(Band(f"{source}.{g}.{j}",words[g],times[j],lo,hi,outer))

    for g in ("B","M","T","SM","low_B","low_M","high_B","high_M"):
        for j in ("1","2","3","p"):
            row=current["boxes"][k]["statistics"][f"C_{g}_{j}"]
            add("40_family130",g,j,[row["lo"],row["hi"]])
    for j in ("p","u"):
        held=hist["historic_holdout"]["targets"][j]["rows"]
        for g in ("M","B"):
            add("39_historical48",g,j,held["shift_"+g]["interval"],volume=True)
        for source,group in (("39_primary24","new_primary"),("39_extra32","extra_readers_retrospective")):
            if group in hist:
                for g in ("P","B","M"):
                    z=hist[group]["targets"][j]["readers"][g]
                    df=23 if group=="new_primary" else 31
                    add(source,g,j,z["plane_interval"],price=(z["se"],hist[group]["critical"],df,True))
    old=gate["confirmation"][k]["rows"]
    for g in ("P","B","M"):
        for j in ("1","2","3","p"):
            name="C"+g+("c" if j=="p" else j)
            add("39_gate66",g,j,[old[name]["lo"],old[name]["hi"]],
                price=(old[name]["se"],gate["t23_upper"],23,False))
    add("39_gate66","g","p",[old["Cgc"]["lo"],old["Cgc"]["hi"]],
        price=(old["Cgc"]["se"],gate["t23_upper"],23,False))
    return p,out


def coefficients(b,wave):
    a,beta,_=wave
    t1,t2,t3=b.time
    return tuple(w*t for w in b.word for t in (t1-t3*a,t2-t3*beta))


def exact(bands,wave,coordinates):
    assert wave[2]==1
    slacks={}
    for band in bands:
        row=coefficients(band,wave)
        value=sum(x*y for x,y in zip(row,coordinates))
        slacks[band.label]=min(value-band.lo,band.hi-value)
    slack=min(slacks.values())
    assert slack>0
    b1,b2,m1,m2=coordinates[:4]
    minor=b1*m2-b2*m1
    assert minor<0
    return {"first_two_columns_num":[int(x*DEN) for x in coordinates],
            "coordinate_denominator":DEN,"wave_num":[int(x*4096) for x in wave],
            "minor_BM_columns12":str(minor),"minimum_strict_slack":str(slack),
            "smallest_slack_band":min(slacks,key=slacks.get),"bands_checked":len(slacks)}


def search(bands,wave):
    from scipy.optimize import linprog
    aa,bb=[],[]
    for band in bands:
        rad=(band.hi-band.lo)/2
        row=[float(x/rad) for x in coefficients(band,wave)]
        aa.extend([row+[1],[-x for x in row]+[1]])
        bb.extend([float(band.hi/rad),float(-band.lo/rad)])
    sol=linprog([0]*12+[-1],A_ub=aa,b_ub=bb,bounds=[(None,None)]*13,method="highs")
    if sol.success and sol.x[-1]>1e-6:
        coords=[F(round(x*DEN),DEN) for x in sol.x[:12]]
        return exact(bands,wave,coords)
    return None


def at_grid(p,da,db):
    return p[0]+F(da,4096),p[1]+F(db,4096),F(1)


def ledger():
    original=64*F(1,2600)+8*F(1,520)+18*F(1,320)+26*F(1,1320)
    combined=64*F(1,2600)+8*F(1,520)+44*F(1,4400)
    assert combined==F(1,20)
    # For odd degrees, t=sqrt(df)*tan(theta) leaves cos(theta)^(df-1).
    # Upward-rounded critical values are checked against their two-sided tails.
    for df,q in NEW_CRIT.items():
        theta=atan(float(q)/sqrt(df))
        tail,total=pi/2-theta,pi/2
        for m in range(2,df,2):
            tail=((m-1)*tail-sin(theta)*cos(theta)**(m-1))/m
            total*= (m-1)/m
        assert 0 < tail/total < 1/4400
    return {"two_box_fixed_list_failure_upper_for_unmodified_bands":str(original),
            "two_box_repriced_failure_upper":str(combined),
            "terms":["64 / 2600","8 / 520","44 / 4400"],
            "repriced_df23_student_upper":"4.363958","repriced_df31_student_upper":"4.169962"}


def repriced_rows(bb):
    out={}
    for band in bb:
        if band.repriced is not None:
            a,b=band.repriced
            low=a*PRICE_TICK//1
            high=-((-b*PRICE_TICK)//1)
            assert F(low,PRICE_TICK)<=a<band.lo<band.hi<b<=F(high,PRICE_TICK)
            out[band.label]=[low,high]
    return out


def discover():
    archives=sources()
    out={"source_sha256":{str(p.relative_to(HERE.parent)):v for p,v in FILES.items()},
         "basis":list(BASE),"wave_denominator":4096,"print_pad_inward":str(PRINT_PAD),
         "working_coverage":ledger(),"repriced_plane_unit":str(F(1,PRICE_TICK)),"boxes":{}}
    for side in (4,6):
        p,bb=bands(side,archives)
        zero_at_p=search(bb,p)
        moved=None
        for r in range(1,9):
            grid=sorted([(a,b) for a in range(-r,r+1) for b in range(-r,r+1) if abs(a)+abs(b)==r],
                        key=lambda z:(z!=(1,0),abs(z[1]),-z[0],-z[1]))
            for a,b in grid:
                moved=search(bb,at_grid(p,a,b))
                if moved:
                    break
            if moved:
                break
        if not moved:
            raise ValueError("local search has not decided the bands")
        raw=archives[1]["boxes"][str(side)]["historic_holdout"]["targets"]["p"]["rows"]["shift_M"]["interval"]
        status="compatible" if zero_at_p else "excluded by original historical48 M(p)"
        if zero_at_p is None:
            assert F(raw[1])+PRINT_PAD<0
        shared=search(bb,(F(1,256),-F(11,64),F(1)))
        assert shared is not None
        out["boxes"][str(side)]={"p_status":status,"unchanged":zero_at_p,"moved":moved,"shared":shared,
                                 "repriced_intervals_ticks":repriced_rows(bb),
                                 "historical48_volume_Mp":[str(x) for x in raw]}
    return out


def check(record):
    archives=sources()
    assert record["working_coverage"]==ledger()
    assert record["basis"]==list(BASE) and record["wave_denominator"]==4096
    assert record["repriced_plane_unit"]==str(F(1,PRICE_TICK))
    assert record["print_pad_inward"]==str(PRINT_PAD)
    assert record["source_sha256"]=={str(p.relative_to(HERE.parent)):v for p,v in FILES.items()}
    for side in (4,6):
        p,bb=bands(side,archives)
        info=record["boxes"][str(side)]
        wide=repriced_rows(bb)
        assert len(wide)==(19 if side==4 else 25)
        assert info["repriced_intervals_ticks"]==wide
        for name in ("unchanged","moved","shared"):
            item=info[name]
            if item is None:
                raw=archives[1]["boxes"][str(side)]["historic_holdout"]["targets"]["p"]["rows"]["shift_M"]["interval"]
                assert name=="unchanged" and F(raw[1])+PRINT_PAD<0
                continue
            v=tuple(F(x,4096) for x in item["wave_num"])
            coord=[F(x,item["coordinate_denominator"]) for x in item["first_two_columns_num"]]
            assert (name=="unchanged")== (v==p)
            if name=="shared":
                assert v==(F(1,256),-F(11,64),F(1))
            assert exact(bb,v,coord)==item
        print(side,info["p_status"],"nearby wave",info["moved"]["wave_num"],
              "strictly checked bands",len(bb))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",type=Path,help="search and write new joint witnesses")
    a=parser.parse_args()
    if a.write:
        doc=discover()
        with a.write.open("w") as f:
            json.dump(doc,f,indent=2)
            f.write("\n")
    else:
        doc=json.loads((HERE/"joint.json").read_text())
    check(doc)
