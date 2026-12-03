"""Common multipliers and one completely frozen correction, with exact costs."""
from fractions import Fraction as Q
from math import ceil,isqrt
import json
from wall import src,read,get
def integral(L,k):
    ends,T=read(L,k)
    a,r,c,d,e,f,g,U,V,H=map(Q,ends)
    det=a*r-c*c
    assert min(a,r,det)>0
    fee=(r*d*f+c*(d*g+e*f)+a*e*g)/det
    old=(r*f*f+2*c*f*g+a*g*g)/det
    uold=(r*d*d+2*c*d*e+a*e*e)/det
    assert fee*fee<=old*uold
    m=H-ceil(fee)
    rec=json.loads((src/'gain-results.json').read_text())[str(L)][k]
    assert m>0 and ceil(fee)==rec['cost'] and get(m*m/(U*V),10**10)==rec['gain10']
    # Multiplying U,V by their separate upper limits loses the effect of the same old columns.
    Troot=Q(isqrt(int(U*V)*10**20)+1,10**10)
    assert Troot**2>U*V and H*H<=U*V
    tight=((H-fee)/(Troot-fee))**2
    # Recheck the raw scalar map, even for the original q without the fitted row.
    assert T[2][1]==1 and T[3][3]==1 and T[2][3]==T[3][1]==0
    return dict(L=L,k=k,m=m,H=H,U=U,V=V,old=old,tight=tight,fee=fee)
def common(t,subset):
    return min((2*t*z['m']-t*t*z['U'])/z['V'] for z in subset)
def fixed(t,z):
    lo=2*t*z['H']-t*t*z['U']-z['old']
    if lo<=0:return None
    assert z['V']>z['old']
    return lo/(z['V']-z['old'])
def report():
    raw=json.loads((src/'gain-direct.json').read_text())
    allz=[integral(L,k) for L in (4,6) for k in range(L//2+1)]
    for name,T in [('full',allz),('without_pi',[z for z in allz if 2*z['k']!=z['L']])]:
        t=Q(get(min(z['m']/z['U'] for z in T),10**8),10**8)
        d=raw[name]
        assert str(t)==d['alpha'] and get(common(t,T))==d['uniform12']
        v=min((2*t*z['H']-t*t*z['U']-z['old'])/z['V'] for z in T)
        assert get(v)==d['frozen12']<0
    C=(Q('2.299188')+2+1/Q('2.299188'))/8
    for n in ('site_filtered','site'):
        site=[]
        for L in (4,6):
            def avg(key):
                return sum((1 if z['k'] in (0,L//2) else 2)*z[key] for z in allz if z['L']==L)/L
            site.append(dict(m=avg('m'),V=avg('V'),U=(avg('U') if n=='site_filtered' else C**2*10**14)))
        v=10**8 if n=='site_filtered' else 10**10
        t=Q(get(min(z['m']/z['U'] for z in site),v),v)
        assert str(t)==raw[n]['alpha'] and get(common(t,site))==raw[n]['floor12']
    T=[z for z in allz if z['L']==6 and z['k']<3]
    t=T[0]['H']/T[0]['U']
    values=[fixed(t,z) for z in T]
    assert None not in values and min(values)==values[0]
    assert all(z['H']**2<=z['U']*z['old'] for z in allz if z not in T)
    # A common full predictor on the three retained modes can be implemented with radius two.
    filt=[]
    for k in range(3):
        ends,X=read(6,k)
        # w - t z = Pq - [A p + B Pp + t q].
        filt.append([t*(X[2][0]-Q(5,4))-X[3][0], t*X[2][2]+Q(5,4)-X[3][2]])
    out=[]
    for v0,v1,v2 in zip(*filt):
        # c0 + 2 c1 cos(k) + 2 c2 cos(2k), k=0,pi/3,2pi/3.
        c1=(v1-v2)/2
        c2=(v0-2*c1-(v1+v2)/2)/3
        c0=(v1+v2)/2+c2
        assert [c0+2*c1+2*c2,c0+c1-c2,c0-c1-c2]==[v0,v1,v2]
        out.append(list(map(str,(c0,c1,c2))))
    trial=Q(3,4000)
    return dict(original=raw,common_fixed=str(t),modes_e12=[get(x) for x in values],
        round_fixed=str(trial),round_floor_e12=get(min(fixed(trial,z) for z in T)),
        old_spatial_radius_two=out,per_mode_orthogonal_e12=[get(z['tight']) for z in allz],
        pi4_fee=str(allz[2]['fee']),pi4_drop_e10=get(allz[2]['fee']/allz[2]['H'],10**10))
if __name__=='__main__':print(json.dumps(report(),indent=2))
