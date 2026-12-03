"""Integer exponent budgets for real time-block joins. No physical sampling."""
from bounds import ex, Q, report

def verify():
    assert ex(Q('.69'))[1]<2 and Q(820)/Q('.69')<1701*Q('.7')
    assert Q(1)/(Q('.7')+Q(1,2))>Q('.83')
    assert 6*7*Q('2.6')<112 and 5*7*Q('2.6')==91
    assert 7*(1+4*3)==91 and 5*91*Q('2.6')==1183
    assert 2*108*16*4*7**3*5<2**32
    # L=2048m.  m=2^l s. All exponent comparisons use affine bounds in l.
    assert 3*112*4<2048
    assert 1+4*112-2*2048 <= -3500
    assert 14*Q(21,2)<150
    assert 3*91*4<2048 and 150+4*91+1-2*2048 < -3500
    d=8192+4*2048
    assert d==16384 and 2*(d+1)/Q('.83')<2**16
    assert (d+11)*16+150+4*91<263000
    assert 3*91*2**7<40000 and 263000+4*91+1-7*40000 < -3500
    assert d+160000==176384 and 263000+2*91<264000
    assert 3*1183*16<70000 and 264000+4*1183+1-4*70000 < -3500
    e=176384+4*70000
    assert e==456384 and 2*(e+1)/Q('.83')<2**21
    assert (e+137)*21+264000+6*1183 < 9900000
    assert 17+9900000+3500+1 < 20000000//2
    assert 17+264000+3500<540000//2 and (d+11)+1000 < 36000//2
    assert (d+11)<40000-1000
    assert 330*3500>=2*(540000+36000) and 330*1000>=2*36000
    assert 14*10000<2**(3500-3402)
    # Sensitivity of the optional polynomial smoothing on at most 3R^3 links.
    assert 36*3*3<512 and 2**8*10000<2**(3500-3402)
    # Additional checks for any phase of a dyadic cost row.
    for l in range(201):
        assert 330*(3500+1000*l)>=2*(540000+36000*(l+1))
        assert (d+11)*(16+l)+150+4*91+2*91 < 264000+(d+11)*l
        assert (264000+(d+11)*l)+17+3500+1000*l<(540000+36000*l)//2
    report(dict(production_log2W=20000001,baseline_log2W=3023656976385,
                initial=[7,91],forward_degrees=[2048,70000],backward_degrees=[40000,0],
                per_column_square_bits=3500,first_radius_exponent=540000,first_power='1/330',
                first_inversion_total_degree=d,second_inversion_total_degree=e,dyadic_tests=201,
                old_over_new_log_width=3023656976385//20000001))
if __name__=='__main__':
    verify()
