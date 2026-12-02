"""Test the three-time signed shape on the full two-source Wilson relaxation."""

from fractions import Fraction as F
import argparse
import gzip
import json

from scalar.ir_two_link_window import thermal_window
from .indirect_thermal import combination, dual_run
from .shared_dictionary import HERE, pairs, read_gzip, unpack
from .shared_joint import check_duals, conditions, load_native, remap
from .shared_anchored import blocks


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify",action="store_true")
    args=parser.parse_args()
    sources,maps,_,raw,_,_=load_native()
    cuts,mirrors,outs,radii,_,_=conditions(sources,maps)
    joint=read_gzip("shared_joint_certificate.json.gz")
    anchor=read_gzip("shared_anchored_certificate.json.gz")
    pair=read_gzip("shared_two_link_certificate.json.gz")
    assert blocks(sources,maps,outs)[0]==anchor["native_matrices"]
    for stored in (anchor["additional_rows"],pair["five_new_positive_rows"]):
        cuts.extend((k,unpack(r),F(h)) for k,r,h in stored)
    caps=json.loads((HERE/"two_link_transverse_bounds.json").read_text())["caps"]
    combos={"mixed":(1,0),"shear":(0,1),"mixed-shear":(1,-1),
            "mixed+shear":(1,1),"shear+scalar/4":(F(1,4),F(3,4))}
    for name,(m,e) in combos.items():
        cuts.append(("sharp/"+name,combination([(-m,outs["MW1"]),(-e,outs["EW1"])]),
                     -F(caps[name]["W1_upper"])))
    window=thermal_window()
    center=F(window["midpoint"])
    allowance=F(window["direct_residual_allowance"])
    multiplier=F(window["signed_multiplier"])
    # The paired polynomial is divided by 1+x^10, which is at most two.
    margin=F(window["direct_polynomial_margin"])/2
    assert (center,allowance,multiplier)==(F(13,40),F(53,2000),F(13,6)) and margin>0
    for ch in ("M","E"):
        W={k:remap(unpack(r),maps[ch]) for k,r in sources[ch][1]["W_rows"]}
        outs[ch+"J"]=combination([(1,W[3]),(-2*center,W[2]),(center**2-allowance,outs[ch+"W1"])])
    for name,m,e in (("mixed",1,0),("shear",0,1),("scalar",1,-1)):
        kernel=combination([(weight*co,outs[ch+readout]) for ch,weight in (("M",m),("E",e))
                            for readout,co in (("J",1),("L",-multiplier),("W1",-margin))])
        cuts.append(("signed/window/"+name,kernel,F(0)))
    spec={"J_M":{"MJ":1},"J_E":{"EJ":1},"J_M+J_E":{"MJ":1,"EJ":1}}
    path=HERE/"signed_window_support.json.gz"
    if args.verify:
        with gzip.open(path,"rt") as source:
            result=json.load(source)
        assert result["spec"]==spec and F(result["margin"])==margin
        check_duals(result["duals"],spec,outs,radii,raw,mirrors,cuts)
        print("verified signed three-time Wilson supports",len(spec))
        return
    projected=[(unpack(p["row"]),unpack(p["from_raw"]),p["direct"]) for p in joint["joint_projection"]]
    duals={}
    for name,terms in spec.items():
        target=combination([(F(c),outs[k]) for k,c in terms.items()])
        duals[name]=dual_run(target,radii,raw,projected,mirrors,cuts,2**29)
        print(name,duals[name]["upper_round_up"],flush=True)
    check_duals(duals,spec,outs,radii,raw,mirrors,cuts)
    data={"spec":spec,"margin":str(margin),"duals":duals,"readouts":{ch:pairs(outs[ch+"J"]) for ch in ("M","E")}}
    path.write_bytes(gzip.compress(json.dumps(data,separators=(",",":")).encode(),mtime=0))


if __name__=="__main__":
    main()
