"""Run all independent checks from this folder. Python 3.10+ stdlib only."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import re
import axis
import electric
import rotor


def pairings(items):
    if not items:
        yield ()
    else:
        for i in range(1,len(items)):
            for r in pairings(items[1:i]+items[i+1:]):
                yield ((items[0],items[i]),)+r


def insertion():
    # Local labelled pairings. For one internal end the other end either
    # closes the two new labels or unthreads one uniquely identifiable pair.
    registry={}
    for d in range(0,11,2):
        old=list(pairings(tuple(range(d))))
        counts={q:[0,0] for q in old}
        for ext in pairings(tuple(range(d+2))):
            links=dict(ext)
            links.update((v,u) for u,v in ext)
            if links[d]==d+1:
                key=tuple(e for e in ext if e[1]<d)
                counts[key][0]+=1
            else:
                x,y=sorted((links[d],links[d+1]))
                key=tuple(sorted([(u,v) for u,v in ext if v<d]+[(x,y)]))
                counts[key][1]+=1
        assert set(map(tuple,counts.values()))=={(1,d)}
        registry[d]=len(old)
    for a,b in product(range(0,102,2),repeat=2):
        k=F(4*(4+a+b),(4+a)*(4+b))
        assert k==1-F(a*b,(4+a)*(4+b))
        assert k>=1-F(a+b,32)
    print("pair insertion: all old pairings through degree 10",registry)


def intervals():
    # Known rational bounds for transcendental constants. Verify consistency
    # under inverse composition over both signs and several dyadic reductions.
    I=axis.I
    for i in (-41,-15,-6,-4,-1,0,1,4,12,22):
        y=I(i).exp().log()
        assert y.low()<=i<=y.high()
    assert I(1).exp().low()>F("2.71828182845904523536")
    assert I(1).exp().high()<F("2.71828182845904523537")
    assert I(2).log().low()>F(".69314718055994530941")
    assert I(2).log().high()<F(".69314718055994530942")
    assert (1+F(".17185")**2)**-2>F(".94345")


def files():
    p=Path(__file__).resolve().parent
    for x in p.glob("*.md"):
        s=x.read_text()
        for a,b in ((r"\(",r"\)"),(r"\[",r"\]"),(r"\begin{aligned}",r"\end{aligned}")):
            assert s.count(a)==s.count(b),(x.name,a)
        for href in re.findall(r"\]\(([^() ]+)\)",s):
            if not href.startswith("../") or (p/href).parent.is_dir():
                assert (p/href).is_file(),(x.name,href)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    files()
    intervals()
    insertion()
    electric.verify()
    rotor.verify()
    axis.verify()
    print("record-review64 checks passed")


if __name__=="__main__":
    main()
