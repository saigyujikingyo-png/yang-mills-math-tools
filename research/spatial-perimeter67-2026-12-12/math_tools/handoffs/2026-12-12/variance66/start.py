"""Independent four-axis replay and a second original-coupling endpoint."""
from fractions import Fraction as F
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'record-review64'))
from axis import run


def growth(p,N,gap,count):
    result,used=run(4,N,p,None)
    assert result>4*F(gap) and used==count


def strong(replay):
    replay(b=F('.8238'),U=F('.162425'),target=F('.94925314'))
    growth('.94925314',100,'.1865',279)


if __name__=='__main__':
    from check import verify
    strong(verify)
    print('variance66 strong starting point passed')

