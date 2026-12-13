"""Offline verification for the two-slice and transfer handoff."""
from pathlib import Path
import sys
import json
import backtrack
import circle
import curl
import path
import arms


def checks():
    r = [curl.periodic(x) for x in ((0,1,1),(1,2,3))]
    assert r == [18,36]
    det = str(curl.coupling())
    rank,monomials = curl.span()
    return dict(
        symbol=dict(rank=rank,monomials=monomials,exceptional=det,periodic=r),
        comparison=circle.square(),
        projection=circle.full(),
        transfer=dict(rows=backtrack.run(),rates=backtrack.symmetric_circle(),
                      splice=backtrack.splice()),
        probability=path.run(),cut=arms.run())


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions for this replay')
    data=json.dumps(checks(),default=str,sort_keys=True,indent=2)+'\n'
    fname=Path(__file__).with_name('results.json')
    if sys.argv[1:]==['--write']:
        fname.write_text(data)
    elif sys.argv[1:]:
        raise SystemExit('python3 -B check.py [--write]')
    if data != fname.read_text():
        raise AssertionError('Unexpected results. Inspect versions and separate individual scripts.')
    print('two-slice / 95',json.loads(data)['cut'],json.loads(data)['probability'])
