"""Reproduce the arithmetic, support geometry and finite controls."""
import json,re,sys,subprocess as sp
from pathlib import Path
from fractions import Fraction as Q
from math import factorial
import tower,cone
base=Path(__file__).resolve().parent
root=base.parents[3]

def one_face():
    # Open one-plaquette SU(2) polynomial algebra, χ_1 χ_l = χ_{l+1}+χ_{l-1}.
    # Rational approximants for I at beta=2. This tests cancellation, not interval bounds.
    def mul_p(a):
        v=[Q(0)]*(len(a)+1)
        for i,x in enumerate(a):
            v[i+1]+=x/2
            if i:v[i-1]+=x/2
        return v
    def bessel(n):
        return sum(Q(1,factorial(k)*factorial(n+k)) for k in range(12))
    def gain(l):return (bessel(l+1)/bessel(1))**4
    top=[Q(-1,4),Q(1,2)]
    f=[v/gain(i) for i,v in enumerate(top)]
    order=24
    a=f.copy()
    for j in range(order-1,0,-1):
        p=mul_p(a)
        a=[2*(x-y)/j for x,y in zip(a+[Q(0)],p)]
        for i,v in enumerate(f):a[i]+=v
    b=[x/gain(i) for i,x in enumerate(a)]
    assert [x*gain(i) for i,x in enumerate(b)]==a
    for i in range(-16,17):
        p=Q(i,16)
        ch=[1,2*p]
        for _ in range(2,len(a)):ch.append(2*p*ch[-1]-ch[-2])
        assert sum(x*y for x,y in zip(ch,a))==(p/gain(1)-Q(1,4))*sum((2*(1-p))**k/factorial(k) for k in range(order))
    assert (1/gain(1)+1)*Q(12,order)**order < Q(1,16)
    return {'degree':len(a)-1,'angles':33}
def checks():
    rows=cone.main()
    for r in rows:
        b=7
        for j,n,edges,k,degree,out in r['rows']:
            a=cone.ceil(2*Q(r['beta'])*n)
            assert k>=6*a and k*((k//(3*a)).bit_length()-1)>=b+cone.lg(8*r['h'])
            if r['h']<=3:assert 2**b*(8*r['h'])*(3*a)**k<=k**k
            b=out
        assert b+2*r['A0']==r['log2_budget']
    return dict(tower=tower.main(),cone=rows,one_face=one_face())
def lean():
    src=(base/'Width.lean').read_text()
    ns=re.findall(r'^theorem (\w+)',src,re.M)
    src+=''.join('\n#print axioms BridgeWidth.'+n for n in ns)+'\n'
    p=sp.run(['lean','-DwarningAsError=true','--stdin'],input=src,text=True,cwd=root/'math_tools/lean',capture_output=True)
    if p.returncode:raise RuntimeError(p.stdout+p.stderr)
    assert len(ns)==10 and 'sorryAx' not in p.stdout and all('BridgeWidth.'+n in p.stdout for n in ns)
    print(len(ns),'Lean scalar statements OK')
if __name__=='__main__':
    if not __debug__:raise RuntimeError
    out=checks()
    path=base/'report.json'
    if '--write' in sys.argv:path.write_text(json.dumps(out,indent=2)+'\n')
    assert out==json.loads(path.read_text())
    print('Tower, cone, character checks OK')
    if '--full' in sys.argv:
        for n in ('proof','verify','explore','sources'):
            s=(base.parent/'corner-team'/f'bridge-{n}.md').read_text()
            file=base/f'{n}_control.py'
            assert file.read_text().rstrip() in s
            sp.run([sys.executable,'-B',file],cwd=root,check=True)
    if '--lean' in sys.argv:lean()
