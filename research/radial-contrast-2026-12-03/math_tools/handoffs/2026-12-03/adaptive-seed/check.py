"""Repeat numerical certificates, verify archived inputs and run discrete controls."""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json,subprocess,sys
base=Path(__file__).resolve().parent
root=base.parents[3]
if not __debug__:raise RuntimeError('enable assertions')
for line in (base/'inputs.sha256').read_text().splitlines():
    h,name=line.split()
    assert hashlib.sha256((root/name).read_bytes()).hexdigest()==h,name
raw=subprocess.check_output([sys.executable,'-B',str(base/'seed.py')],cwd=root)
assert json.loads(raw)==json.loads((base/'verify.json').read_bytes())
# Marking and local geometry on the ordinary periodic 4-cube.
from itertools import product
p=list(product(range(4),repeat=3))
def step(x,j,k=1):
    y=list(x)
    y[j]=(y[j]+k)%4
    return tuple(y)
faces=[{(x,i),(step(x,j),i),(x,j),(step(x,i),j)} for x in p for i in range(3) for j in range(i)]
for x,i in product(p,range(3)):
    e=(x,i)
    stars=[f for f in faces if e in f]
    parallel={(step(x,j,k),i) for j in range(3) if i!=j for k in (-1,1)}
    assert len(stars)==4 and len(set.union(*stars))==13
    assert len(parallel)==4 and all(len(f&parallel)<=1 for f in faces)
    assert all(len(f&parallel)==1 for f in stars)
u=F(25,24)
assert all(u**(j-25)>=F(j,25) for j in range(201))
for i in range(1,17):
    for j in range(i,17):
        o,q=F(i,16),F(j,16)
        assert o*q<=(o*o+q*q)/2
print('Archived inputs, rational bounds, 3756 axis tests, both infinite tails and 192 edge geometries passed.')
