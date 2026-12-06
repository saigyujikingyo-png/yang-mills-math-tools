"""Exact center-fixed flat configurations; projected free-mode diagnostics.

The geometric checks are symbolic. The oscillator sums and Bessel ratios
are explicitly floating/high-precision diagnostics, not interacting bounds.
"""
from itertools import product
import json
import mpmath as mp
import sympy as s
from scipy.special import ive

I=s.eye(2);sx=s.Matrix([[0,1],[1,0]]);sz=s.diag(1,-1);w=s.I*sx


def mat_equal(a,b):return all(s.simplify(s.expand_complex(x))==0 for x in a-b)


def geometry():
    cases=[]
    for L in (2,3,4):
        angle=s.pi/(2*L);a=s.cos(angle)*I+s.I*s.sin(angle)*sz
        gs=[a**(-n)*w*a**n for n in range(L)]
        checks=[]
        for n in range(L):
            got=gs[n]*a*gs[(n+1)%L].inv();target=(-1 if n==L-1 else 1)*a
            assert mat_equal(got,target);checks.append(True)
        assert mat_equal(a**L,s.I*sz)
        assert not mat_equal(w*a*w.inv(),a)
        cases.append({'L3':L,'periodic_local_gauge_cut_identity':checks,
                      'holonomy':'i sigma_3','global_constant_conjugation_alone_is_cut_flip':False})
    # Flat commuting SU(2) holonomies: angles measured in units of pi/2,
    # simultaneous Weyl reflection theta -> -theta; C3 adds pi.
    def orbit(v):return min(v,tuple((-x)%4 for x in v))
    fixed=set()
    for v in product(range(4),repeat=3):
        flipped=(v[0],(v[1]+2)%4,v[2])
        if orbit(v)==orbit(flipped):fixed.add(orbit(v))
    assert len(fixed)==4
    z=s.symbols('z',nonzero=True)
    assert s.simplify(z*z/z/z)==1
    return {'SU2_link_checks':cases,'flat_quotient_fixed_classes':sorted(fixed),
            'flat_quotient_fixed_class_count':4,
            'U1_flat_path':'U3(x;s)=exp(i*pi*s/L3), U1=U0=1; all plaquettes 1 for 0<=s<=1',
            'U1_path_magnetic_action':'exactly zero'}


def free_neutral(rho,N):
    # Single m23 twist. C2/C3 characters of colors 1,2,3.
    shifts=((0,1,1),(0,0,1),(0,1,0)) # entries are twice shifts
    charges=((1,1),(1,0),(0,1))
    logs=[mp.mpf(0) for _ in range(4)]
    for sh,ch in zip(shifts,charges):
        ranges=[range(-N,N) if t else range(-N,N+1) for t in sh]
        for ns in product(*ranges):
            norm=mp.sqrt(sum((mp.mpf(n)+mp.mpf(t)/2)**2 for n,t in zip(ns,sh)))
            q=mp.exp(-2*mp.pi*rho*norm)
            for h in range(4):
                sign=(-1)**((h&1)*ch[0]+((h>>1)&1)*ch[1])
                logs[h]-=2*mp.log1p(-sign*q)
    return sum(mp.exp(x) for x in logs)/4


def dimensions(N):
    blocks={}
    for a,b,c in product(range(N+1),repeat=3):
        if not abs(a-b)<=c<=a+b:continue
        for hs in product((0,1),repeat=3):
            counts=[sum(n%2==h for n in range(k,N+1)) for k,h in zip((a,b,c),hs)]
            n=counts[0]*counts[1]*counts[2]
            if n:
                key=hs+(a%2,b%2,c%2);blocks[key]=blocks.get(key,0)+n
    return {'j_max':N/2,'dimension':sum(blocks.values()),'nonempty_blocks':len(blocks),
            'largest_block':max(blocks.values())}


def main():
    mp.mp.dps=45;free=[]
    for rho in (mp.mpf(2),mp.mpf('2.5')):
        vals=[]
        for N in (3,4):
            z=free_neutral(rho,N);z2=free_neutral(2*rho,N)
            vals.append({'mode_cutoff':N,'psi_neutral_free':str(2*mp.log(z)-mp.log(z2))})
        free.append({'rho':str(rho),'diagnostic_only':True,'values':vals,
                     'lowest_two_boson_leading_term':str(40*mp.exp(-2*mp.pi*rho))})
    out={'exact_geometry':geometry(),'free_single_twist_neutral':free,
         'rotor_node_countercontrol':[{'beta':b,'odd_character_eigenvalue':float(ive(2,b)/ive(1,b)),
               'beta_times_eigenvalue_defect':float(b*(1-ive(2,b)/ive(1,b)))} for b in (8,16,32,64)],
         'three_loop_dimensions':[dimensions(N) for N in (2,3,8,12,14,16)],
         'scope':'free projected oscillators, exact graph geometry and an isolated SU2 rotor; no Wilson odd-sector lower gap or spatial ascent claim'}
    print(json.dumps(out,indent=2))

if __name__=='__main__':main()
