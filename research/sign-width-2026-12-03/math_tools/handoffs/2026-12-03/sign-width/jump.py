"""The diagonal jump of a two-frequency polynomial and the RP inverse cost."""
from bounds import Q, ex, z, rows, betas, factorial, report, down, pi

def verify():
    e,ep=ex(1)
    assert (ep+1/e)/2<Q('1.55') and (ep-1/ep)/2<Q('1.2')
    assert pi()[1]<Q(16,5)
    assert 13*Q('.55')<8 and 13*Q('1.2')<16
    assert Q(8,5)*128+8<213 and Q(6,5)*16<20
    assert 213+4*20+Q('1.2')*15==311
    assert ex(13)[1]/z(13)[0]<100 and z(13)[1]<10000
    k=45
    vertical=(1-1/ex(k)[0])/k-Q(622,(k-8)**3)-Q('6.4')/(k-8)**2
    assert vertical>Q(1,200)
    top=2*(2*k+1)*Q(8,5)*ex(8)[1]*100/ex(k)[0]
    alpha=Q(5,4)*vertical/(4*10**8)-top
    leak=2*Q(13,2)**(2*k-1)/(factorial(k-1)*factorial(k))
    assert alpha>Q('1e-11') and leak<Q('1e-37')
    res=[]
    for beta,power in zip(betas,(1701,1658)):
        assert 5*beta<=13
        _,r,c=rows(beta)
        a=Q('4e-9')
        assert c>a and leak<a*Q('1e-12')
        def cost(j):
            return z(beta)[1]*factorial(j+1)*(2/beta)**j
        assert all(cost(j)<=max(cost(0),cost(k-1)) for j in range(k))
        assert all(cost(j)<=cost(2*k-1) for j in range(2*k))
        charge=2*cost(k)**3*cost(k-1)**3*cost(2*k-1)
        D=a**3*r**7*Q('9e-12')**2/charge
        assert D*2**power>1
        res.append(dict(beta=str(beta),cost_bits=int(charge).bit_length(),
                        D1_lower_power=power,ratio_to_floor=down(D*2**power,5)))
    # Uniform S = 5 beta >= 10, k = ceil(5S).
    assert rows(2)[0]>Q(2,5)
    assert pi()[0]**2*Q(2,5)**4*ex(6)[0]/32>1
    assert Q(121,100)>=Q(8,5)*Q('1.2')**2/2+Q('.55')/10
    assert Q('1.21')+Q('1.44')*Q('.34')+Q('1.2')*Q('.115') < Q('1.9')
    assert Q('.34')**2>=Q('1.15')/10 and Q('1.6')*Q('.34')<Q('.55')
    assert (1-1/ex(50)[0])/Q('5.1')-Q('3.8')/4**3-Q('.55')/16>Q('.1')
    assert Q('3.2')*Q('10.3')<34 and 34*1000/ex(Q('14.5'))[0]<Q('.02')
    assert 3*ep/2<Q('4.9')
    assert 6*40*100<ex(40)[0] and ep<3
    assert Q('1.5')+Q('30.6')*Q('3.3')+Q('10.2')*4<144
    assert ex(Q('3.3'))[0]>27 and ex(4)[0]>53
    assert 40*100<ex(10)[0] and 2<e
    assert 4+Q('1.4')+12+2+144<164
    report(dict(order=k,vertical=down(vertical),jump=down(alpha,16),
                leak_upper='1e-37',finite=res,uniform='exp(-820 beta)'))

if __name__=='__main__':
    verify()
