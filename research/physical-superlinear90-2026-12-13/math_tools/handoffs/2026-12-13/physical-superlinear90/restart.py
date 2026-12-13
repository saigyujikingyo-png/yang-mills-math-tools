"""Exact finite exponent ledger of MODULAR, CONTOUR and RAISE."""
from fractions import Fraction as Q
from math import factorial


def verify():
    d = Q("0.0625")
    p = Q("1.06251")
    s = Q(".0626")
    a = Q(".000001")
    assert 1 + 2*(1+d) + 288*a < Q("3.126")
    assert 2 + (1+d) + 256*a < Q("3.0628")
    assert Q("3.0628")/2 < Q("1.532")
    assert 32*a + d < s and 3*s < Q(".188")
    assert Q("3.0628") - 2*Q("1.032") == Q(".9988")
    assert Q(".9999")-2*s > Q(".8746")
    assert Q("1.032")-Q(".8746") < Q(".159")
    assert (1 + d + a + Q("3.0628"))/2 - 1 < Q("1.063")
    assert 1 - Q(".37")*2 + 1 - Q("1.063") == Q(".197")
    assert Q(".62")-Q(".371")-d > Q(".181")
    assert Q(".37")-Q(".188") > Q(".181")
    assert 32*10**12 < 2**55
    # log 2 in (.69,.70), log(4e)<2.4, e<3.
    assert 2*sum(Q(1,(2*k+1)*3**(2*k+1)) for k in range(2)) > Q(".69")
    assert sum(Q(".70")**k/factorial(k) for k in range(5)) > 2
    assert 11*Q(".69")*Q(".04")-d > Q(".238")
    assert Q(".4")-3*Q(".70")*Q(".04")-d > Q(".238")
    assert Q(".12")-d > Q(".055")
    assert Q(".18")-Q(".004")*Q("2.4") > Q(".16")
    assert 8*4*3*Q(1,2**200)/Q(".0039") < Q(1,2**180)
    assert Q(".0039")*180*Q(".69")-d > Q(".16")
    assert Q(".16")-2*Q(".07") == Q(".02")
    assert Q(".07")-s == Q(".0074")
    assert Q(".055") > Q(".019") > Q(".000032")
    # Spectral test and analytic budget.
    assert Q(".00015")/2/Q("1.0629") > Q(".00006")
    assert Q(".00006")-2*a > Q(".00005")
    assert Q("1.9374")*(Q("1.26")-1)+1 < 3-p and Q("1.26")**3 > 2
    assert Q("1.9374")*Q("1.071") > 2 and Q("1.9374")*Q("1.072") < 3
    # First contact, coefficients uniform for every admitted a, gamma.
    c = Q(".99998")
    b2,b3 = Q(".9374"),Q("1.9374")
    assert 2*c-p > b2 and 3*c-p > b3
    assert 1-3*a > c
    assert 1+3*Q(".3333")-2*Q(".99") == Q(".0199")
    assert b3*Q(".3333") > Q(".6") and b2*Q(".99") > Q(".6")
    assert Q(".97")**100 < Q(".1")
    assert 8*b2>Q("7.4") and 4*Q(".97")*b2*Q("24.999") > (Q("7.4")+b2)**2
    assert Q("24.999")-p > Q("7.4") > Q("4.5")*Q(11,7)+Q(".00025")+Q(".004")
    for z in [Q(".5"),p]:
        assert Q("4.5")**2*2*z/25 > (z+Q(".005"))**2
    # k=epsilon(1-3 gamma), theta=k/10. Difference between new
    # exponent times the aspect-ratio gain and old exponent is
    # k*(1/5 + delta/2 - k/20). Only positive k is used.
    kmax=a*(1-3*Q(".3333"))
    assert kmax==Q("1e-10") and 1+d+kmax/5<p
    assert Q(1,5)-kmax/20 > Q(".19")
    for k in [kmax, Q("1e-16"), Q("1e-90")]:
        theta=k/10
        for delta in [Q(0), theta, Q(1,16)]:
            assert (1+k/2)*(1+delta-theta) - (1+delta+2*theta) == k*(Q(1,5)+delta/2-k/20)
    print("modular, test-function and restart exponents passed")


if __name__ == "__main__":
    verify()
