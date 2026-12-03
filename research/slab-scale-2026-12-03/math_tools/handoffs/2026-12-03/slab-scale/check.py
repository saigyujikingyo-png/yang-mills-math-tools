"""Run in the research root or offline archive root. Network is opt-in."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import argparse, io, json, os, re, subprocess as sp, sys, time, zipfile

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['PYTHONDONTWRITEBYTECODE']='1'


def manifest(name,n):
    rows=(HERE/name).read_text().splitlines()
    data={r.split('  ',1)[1]:r.split('  ',1)[0] for r in rows}
    assert len(data)==len(rows)==n
    for k,d in data.items():
        assert not Path(k).is_absolute() and '..' not in Path(k).parts and len(d)==64
    return data


def fetch(url):
    from urllib.request import urlopen, Request
    for i in range(4):
        try:
            with urlopen(Request(url,headers={'User-Agent':'YM-open-checks/1.0'}),timeout=90) as r:
                return r.read()
        except OSError:
            if i==3:raise
            time.sleep(i+1)


def verify(online):
    inputs=manifest('inputs.sha256',97)
    ref=manifest('october.sha256',12)
    for key,d in inputs.items():assert sha256((ROOT/key).read_bytes()).hexdigest()==d,key
    print('97 fixed inputs OK',flush=True)
    if not online:return
    base='https://raw.githubusercontent.com/saigyujikingyo-png/yang-mills-math-tools/'
    covered=set()
    for label,commit,digest,n in [
        ('odd-curl','26d4ff55756347b0347bb65c7844e2a34440cc1f',
         'd05389ad6e02d50b4d41427d33d56caa4d479691c3f6c5e62c6930dbf0b52942',51),
        ('shear-corners','242b63e4cf48f5092814e7b49cf2b66e291738f2',
         '7fc5852c9a203d160813f8105450f228f41921217c764d153ec06facd85f385c',66),
        ('parabolic-slab','809c9b9d53efc668b299413a2a0c50aabaf233ba',
         '68c32cb55a7391e1ca9d51c33d9ec719e80e9f3a239bc7a3987f9e91bfeea890',55)]:
        raw=fetch(base+commit+'/research/propagated-inner-arms-2026-12-03/wilson-'+label+'-2026-12-03.zip')
        assert sha256(raw).hexdigest()==digest
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            assert len(set(z.namelist()))==len(z.namelist())==n
            for k in z.namelist():
                assert sha256(z.read(k)).hexdigest()==inputs[k]
                covered.add(k)
        print('public',label,n,flush=True)
    for k in set(inputs)-covered:
        assert '/odd-seam/' in k
        raw=fetch(base+'ad30a73ccd43d4bfb52797596b95b7b1e5092a83/research/odd-seam-2026-12-03/'+k)
        assert sha256(raw).hexdigest()==inputs[k]
    raw='https://raw.githubusercontent.com/yang-mills-group/OpenAI-YM-20261028/3456e5e75cf8d4cd558955a5c7638fba2d68f464/'
    from concurrent.futures import ThreadPoolExecutor
    def original(k):assert sha256(fetch(raw+k)).hexdigest()==ref[k],k
    with ThreadPoolExecutor(max_workers=3) as ex:list(ex.map(original,ref))
    print('12 October source files verified, no full rebuild',flush=True)


def lean():
    s=(HERE/'SlabScale.lean').read_text()
    names=re.findall(r'^theorem (\w+)',s,re.M)
    assert len(set(names))==len(names)==13
    s+=''.join('\n#print axioms SlabScale.'+k for k in names)+'\n'
    v=sp.run(['lean','-DwarningAsError=true','--stdin'],input=s,text=True,capture_output=True,
             cwd=ROOT/'math_tools/lean')
    if v.returncode:raise RuntimeError(v.stdout+v.stderr)
    assert 'sorryAx' not in v.stdout and all('SlabScale.'+k in v.stdout for k in names)
    print('13 new Lean scalar checks OK',flush=True)


def main():
    if not __debug__:raise RuntimeError('Enable assertions')
    p=argparse.ArgumentParser()
    p.add_argument('--lean',action='store_true')
    p.add_argument('--fetch',action='store_true')
    a=p.parse_args()
    verify(a.fetch)
    for name in ['parabolic-slab','odd-curl','shear-aperture','shear-corners']:
        sp.run([sys.executable,'-B',HERE.parent/name/'check.py',*(['--lean'] if a.lean else [])],
               cwd=ROOT,check=True)
    for name in ['massive','relative','row','cube','hybrid']:
        actual=sp.check_output([sys.executable,'-B',HERE/(name+'.py')],cwd=ROOT)
        assert json.loads(actual)==json.loads((HERE/(name+'.json')).read_text()),name
        print(name,'OK',flush=True)
    v=json.loads((HERE/'row.json').read_text())
    assert Q(v['periodic']['allowance_K'])==Q(2,27)
    if a.lean:lean()


if __name__=='__main__':main()
