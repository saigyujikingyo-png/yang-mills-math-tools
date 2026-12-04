"""Area minorants and the same finite-volume vacuum; exact numbers throughout."""
from fractions import Fraction as F
from importlib.util import spec_from_file_location, module_from_spec
from math import isqrt
from pathlib import Path

HERE=Path(__file__).resolve().parent
def wilson():
    spec=spec_from_file_location('plane_tree',HERE.parent/'stratified-proof/check.py')
    lib=module_from_spec(spec);spec.loader.exec_module(lib)
    return lib

def run():
    l=4; k=144
    f=wilson()
    i,j,h=f.tree_masks(l);p=F(j,h)
    one=f.haar_mgf(4*f.BETA)[0]**i/f.haar_mgf(4*f.BETA/p)[1]**j
    two=f.area_minorant(l)
    assert one**2==two and two>F('6.8703e-127')
    # One short-circle purity event, the whole ordinary thermal sector.
    def tail(n):return F('.420')**(n//8)*F('.898')**(n%8)
    l1=F(301,256)
    maxq=F(64,25)*l
    maxm=2*isqrt(l**3)
    loss=sum(a*maxq*maxm*(tail(2*k-j)+tail(2*k)) for j,a in enumerate([F(1,256),F(11,64),F(1)],1))
    assert loss< F('1e-9')
    margin=F(1819,10**10)
    dom=maxm**2*l1**2
    full_relative=margin**2/(maxq**2*dom)
    net_circle=2*two*full_relative/3
    true_margin=margin-loss
    net_vac=2*one*true_margin**2/(3*maxq**2*dom)
    assert net_circle>F('4.08e-145') and net_vac>F('4.91e-82')
    return dict(one_wall_area=float(one),two_wall_area=float(two),
                thermal_absolute_error=float(loss),vacuum_response_size=float(true_margin),
                net_circle_relative=float(net_circle),net_vacuum_relative=float(net_vac))
if __name__=='__main__':print(run())
