"""Fixed target sewing: exact SU(2) moments, finite dynamics, real archived seam scores."""

from decimal import Decimal
from functools import lru_cache
from itertools import product
from math import acosh, comb, exp, log, log1p, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.special import ive

if __package__:
    from .mixed_paired_fractional_scale import Interval as I
    from .mixed_paired_kernel_midpoint import bessel
else:
    from mixed_paired_fractional_scale import Interval as I
    from mixed_paired_kernel_midpoint import bessel


def add_kernel(matrix, diagonal):
    """Multiply two radial endpoint kernels pointwise using SU(2) fusion; integer arithmetic."""
    size = matrix.shape[0]+len(diagonal)-1
    result = np.zeros((size,size),dtype=object)
    for t,value in enumerate(diagonal):
        if not value:
            continue
        fusion = np.zeros((size,len(matrix)),dtype=object)
        for j in range(len(matrix)):
            for k in range(abs(j-t),j+t+1,2):
                fusion[k,j] = 1
        result += value*((fusion@matrix)@fusion.T)
    return result


def group_certificate(m,beta,step,cut=8):
    """Certified E B(60-37s+10s²-s³)/18. All coefficient and fusion tails are bounded."""
    last = max(cut+2,beta//2+8)
    c = [bessel(i,beta) for i in range(1,last+2)]
    rat = [I(1)]+[x/c[0] for x in c[1:]]
    base = I(beta)/(2*(last+2))
    @lru_cache(None)
    def character(time):
        power = 2*m*time
        coeff = [r.power(power) for r in rat]
        tail = coeff[last]*(last+1)**2/(1-base.power(power)*(1+I(1)/(last+1)).power(2))
        tail += sum((j+1)**2*coeff[j] for j in range(cut+1,last))
        total = sum((j+1)**2*coeff[j] for j in range(cut+1))+I(0,tail.high)
        return coeff[:cut+1],I(0,tail.high),total
    def partition(time):
        coeff,tail,_ = character(time)
        return sum(coeff)+I(0,tail.high)
    z = partition(m)
    clock,tail_c,max_c = character(step)
    complement,tail_d,max_d = character(m-step)
    scale = 10**16
    def integers(items, upper):
        result = []
        for item in items:
            num,den = (item.high if upper else item.low).as_integer_ratio()
            result.append(-((-num*scale)//den) if upper else (num*scale)//den)
        return tuple(result)
    @lru_cache(None)
    def tensor(n, other, upper):
        if n:
            return add_kernel(tensor(n-1,other,upper),integers(clock,upper))
        if other:
            return np.diag(integers(complement,upper)).astype(object)
        return np.array([[1]],dtype=object)
    @lru_cache(None)
    def moment(a,b):
        count_c = 2*(a+b+1)
        vals = []
        for upper in (False,True):
            u,v = tensor(a+1,True,upper),tensor(b,False,upper)
            n = min(len(u),len(v))
            mul = u[:n,:n]@v[:n,:n]
            vals.append(int(np.sum(mul*mul.T)))
        tail = (count_c*max_c.power(count_c-1)*max_d*max_d*tail_c
                +2*max_c.power(count_c)*max_d*tail_d)
        return (I(vals[0],vals[1])/scale**(count_c+2)+I(0,tail.high))/(z*z)
    result = I(0)
    for t,w in enumerate((60,-37,10,-1)):
        result += w*sum(comb(t,a)*moment(a,t-a+1) for a in range(t+1))/18
    return result,partition(2*m)/(z*z)


def quadrature(m,beta,points):
    theta = np.pi*np.arange(1,points+1)/(points+1)
    weight = 2*np.sin(theta)**2/(points+1)
    dims = np.arange(1,50)
    chars = np.sin(theta[:,None]*dims)/np.sin(theta[:,None])
    eigen = (ive(dims,beta)/ive(1,beta))**(2*m)
    def kernel(j):
        return (chars*eigen**j)@chars.T
    z = np.sum(eigen**m)
    exact = np.sum(eigen**(2*m))/z**2
    lower = []
    for j in range(1,m//2+1):
        k = kernel(j)
        assert np.min(k)>0
        law = weight[:,None]*weight[None,:]*k*kernel(m-j)/z
        straight = k[:,:,None,None]*k[None,None,:,:]
        cross = k[:,None,None,:]*k.T[None,:,:,None]
        w = law[:,:,None,None]*law[None,None,:,:]
        lower.append(np.sum(w*2*cross/(straight+cross)))
        if j==m//2:
            jeffreys = np.sum(w*(np.log(straight)-np.log(cross)))
            assert jeffreys+1e-11>=sqrt(1-exact**2)*acosh(1/exact)
    assert np.min(np.diff(lower))>-1e-12 and abs(lower[-1]-exact)<4e-12
    return np.array(lower),jeffreys


def frozen_temperature_integral(m,beta,points=18,thermal_points=40):
    """Integrate both inner responses while holding a single target endpoint law fixed."""
    theta = np.pi*np.arange(1,points+1)/(points+1)
    weight = 2*np.sin(theta)**2/(points+1)
    dims = np.arange(1,32)
    chars = np.sin(theta[:,None]*dims)/np.sin(theta[:,None])
    exponent = 2*m*(m//2)
    def transfer(v):
        c = ive(dims,v)
        powers = (c/c[0])**exponent
        slope = exponent*((dims-1)/v+ive(dims+1,v)/c-c[1]/c[0])
        kernel = (chars*powers)@chars.T
        derivative = (chars*(powers*slope))@chars.T
        return kernel,derivative/kernel,powers
    target,_,powers = transfer(beta)
    short = np.sum(powers**2)
    exact = np.sum(powers**4)/short**2
    law = weight[:,None]*weight[None,:]*target**2/short
    pair_law = law[:,:,None,None]*law[None,None,:,:]
    assert abs(np.sum(pair_law)-1)<2e-12
    expected = np.sum(pair_law*(np.log(target)[:,:,None,None]+np.log(target)[None,None,:,:]
                       -np.log(target)[:,None,None,:]-np.log(target).T[None,:,:,None]))
    nodes,weights = np.polynomial.legendre.leggauss(thermal_points)
    integral = np.zeros(2)
    for node,quadr in zip(nodes,weights):
        k,s,_ = transfer(beta*(node+1)/2)
        direct = k[:,:,None,None]*k[None,None,:,:]
        cross = k[:,None,None,:]*k.T[None,:,:,None]
        log_response = s[:,:,None,None]+s[None,None,:,:]-s[:,None,None,:]-s.T[None,:,:,None]
        weighted = pair_law*log_response
        integral += quadr*np.array([np.sum(weighted*(2*direct*cross/(direct+cross)**2)),np.sum(weighted)])
    integral *= beta/2
    assert abs(integral[0]-(1-exact))<4e-12 and abs(integral[1]-expected)<4e-12
    print('fixed terminal average, integrated loss and Jeffreys',integral,
          'absolute errors',abs(integral-np.array([1-exact,expected])))


def label_kernel_test():
    """Full reversible random-scan conditional updates, before assuming any mixing."""
    t = np.array([[2.2,.47],[.47,1.5]])
    k = t@t
    z = np.sum(k*k)
    purity = np.trace(np.linalg.matrix_power(t,8))/z**2
    states = list(product(range(2),repeat=3))
    sig = np.array([1-2*s[0] for s in states])
    depth = [1,2,4,8,16,32,64]
    out = np.zeros(len(depth))
    for x,y,xx,yy in product(range(2),repeat=4):
        measure = (k[x,y]*k[xx,yy]/z)**2
        w = np.array([t[x,u]*t[u,(y,yy)[d]]*t[xx,v]*t[v,(yy,y)[d]] for d,u,v in states])
        w /= np.sum(w)
        q = np.zeros((8,8))
        for i,(d,u,v) in enumerate(states):
            for compatible in ([j for j,(_,a,b) in enumerate(states) if (u,v)==(a,b)],
                               [j for j,(c,_,_) in enumerate(states) if c==d]):
                q[i,compatible] += .5*w[compatible]/w[compatible].sum()
        assert np.max(abs(w[:,None]*q-w[None,:]*q.T))<1e-15
        start = w*(sig==1)
        start /= start.sum()
        for i,n in enumerate(depth):
            out[i] += measure*(1-start@np.linalg.matrix_power(q,n)@sig)
    assert np.min(np.diff(out))>=-2e-14 and out[-1]<=purity+2e-14
    print('finite conditional tag depths',depth,'lower',out,'purity',purity)


def strong_points():
    for beta,m in ((".03",40),(".04",90),(".05",320),(".054",1600),(".055",5000)):
        # tanh(beta)<beta, pi²<10. The whole finite Wilson bound is outward rounded.
        v = I(beta)
        q = 18*v
        exponent = 540*v*v*(2*m)**3*q.power(m-2)/(1-q).power(4)
        print('4D certified beta,m',beta,m,'log-p cost <=',exponent.high, 'p >=',(-exponent).exp().low)
        assert exponent.high<Decimal('.04')
    for beta,m,j in ((".03",256,22),(".04",320,50),(".05",1024,180),(".054",4000,818)):
        v = I(beta)
        q = 18*v
        var = 270*v*v*(2*m)**3*q.power(2*j-2)/(1-q).power(4)
        edge = var*(1+q.power(m-2*j))/2
        print('4D partial terminal beta,m,j',beta,m,j,'B_j >=',(1-edge).low)
        assert edge.high<Decimal('.01')


def moving_pressure():
    """Positive local Potts transfer with one moving bare-temperature crossover."""
    b = 11/(3*pi*pi)
    q,J = 2,4
    def evaluate(m,beta):
        t = exp(-J*beta)
        lr = log1p(-t)-log1p((q-1)*t)
        x = exp(m*lr)
        dx = m*x*J*t*(1/(1-t)+(q-1)/(1+(q-1)*t))
        s = 2*log1p((q-1)*x)-log1p((q-1)*x*x)
        derivative = 2*(q-1)*dx*(1-x)/((1+(q-1)*x)*(1+(q-1)*x*x))
        return exp(-s),derivative
    for m in (100,10**4,10**6,10**8):
        p,score = evaluate(m,b*log(m))
        _,middle = evaluate(m,log(m)/J)
        fixed = evaluate(m,1)[1]
        print(f'moving Potts n={m}: endpoint purity={p:.12g}, short derivative={score:.6g}, '
              f'moving derivative={middle:.6g}, derivative at beta=1 is {fixed:.5g}')



def qmul(a,b):
    scalar = a[...,0]*b[...,0]-np.sum(a[...,1:]*b[...,1:],axis=-1)
    vector = a[...,0,None]*b[...,1:]+b[...,0,None]*a[...,1:]+np.cross(a[...,1:],b[...,1:])
    return np.concatenate((scalar[...,None],vector),axis=-1)


def archived_seam():
    folder = Path(__file__).with_name('mixed_paired_cover_probe_data')
    def field(chain,draw):
        a = np.fromfile(folder/f'chain{chain}_draw{draw}.f32',dtype='<f4').reshape(6,12,12,12,4,4).astype(float)
        norm = np.linalg.norm(a,axis=-1,keepdims=True)
        assert np.max(abs(norm-1))<2e-7
        return a/norm
    def electric(low,upper):
        total = np.zeros(6)
        for i in range(1,4):
            left = qmul(low[...,0,:],np.roll(upper[...,i,:],-1,axis=0))
            right = qmul(low[...,i,:],np.roll(low[...,0,:],-1,axis=4-i))
            total += np.sum(left*right,axis=(1,2,3,4))
        return total
    for i in range(0,8,2):
        values = []
        signal = []
        for draw in (16,48):
            a,b = field(i,draw),field(i+1,draw)
            native = electric(a,a)+electric(b,b)
            cross = electric(a,b)+electric(b,a)
            values.extend(2.299188*(native-cross))
            signal.extend(native/(6*12**3))
        scores = np.array(values)
        print(f'snapshots {i},{i+1}: mean native electric={np.mean(signal):.6f}, '
              f'bare seam log-odds min/mean/max={scores.min():.3f}/{scores.mean():.3f}/{scores.max():.3f}, '
              f'largest log10 raw Barker probability={-np.logaddexp(0,scores.min())/log(10):.2f}')


if __name__=='__main__':
    label_kernel_test()
    for m,beta in ((6,22),(12,88)):
        lower,exact = group_certificate(m,beta,m//3)
        print('2D certified m,beta,step',m,beta,m//3,'polynomial interval',lower.low,lower.high)
        print('absolute purity interval',exact.low,exact.high)
        assert lower.low > (Decimal('.94636') if m==6 else Decimal('.94418'))
        a,j = quadrature(m,beta,24)
        b,_ = quadrature(m,beta,32)
        assert np.max(abs(a-b))<1e-9
        print('all terminal lengths',a,'Jeffreys',j)
        frozen_temperature_integral(m,beta)
    strong_points()
    moving_pressure()
    archived_seam()
