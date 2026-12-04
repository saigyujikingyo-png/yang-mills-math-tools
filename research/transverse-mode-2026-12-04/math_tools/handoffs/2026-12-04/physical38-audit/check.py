"""Verify physical38 result tables or write the reference report to a new file."""
from hashlib import sha256
from pathlib import Path
import argparse
import json
import math
import analysis
import exact

HERE=Path(__file__).resolve().parent
PINS={
    "archive.npz":"5e47de6227231929e368b1a485a2ed9314a47f1cdee7fa6baabbca3f0cce0eaa",
    "frames.npz":"d373046e5b0bea92c0bf2117ae3f05938f3eef076a2eda29351f9f400232c5ca",
    "DESIGN.md":"06bb8260de2fd196fe81504b8c92c4e469f33298be09341a44dac71560e2b592",
}


def equivalent(actual, expected):
    if isinstance(expected,dict):
        assert set(actual)==set(expected)
        for key in expected:
            equivalent(actual[key],expected[key])
    elif isinstance(expected,(list,tuple)):
        assert len(actual)==len(expected)
        for a,b in zip(actual,expected,strict=True):
            equivalent(a,b)
    elif isinstance(expected,float):
        assert math.isclose(actual,expected,rel_tol=2e-12,abs_tol=3e-16), (actual,expected)
    else:
        assert actual==expected


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write-new",type=Path)
    output=parser.parse_args().write_new
    for name,digest in PINS.items():
        assert sha256((HERE/name).read_bytes()).hexdigest()==digest, name
    stats=analysis.report()
    algebra=exact.report()
    for old in stats["historical"].values():
        assert old["rows"]["Q"]["low"]>0 and not old["passed"]
    fresh=stats["independent_four"]
    assert fresh["rows"]["A"]["low"]>0 and not fresh["passed"]
    assert fresh["rows"]["L10"]["low"]<0<fresh["rows"]["L10"]["high"]
    data=dict(inputs=PINS,exact=algebra,measurements=stats)
    if output is None:
        equivalent(data,json.loads((HERE/"report.json").read_text()))
        print("Both full-circle Wilson bounds, matched spectra, frozen rows and anchor verified.")
    else:
        with output.open("x") as stream:
            stream.write(json.dumps(data,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
