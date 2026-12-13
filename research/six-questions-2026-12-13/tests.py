"""Smoke and boundary regressions for the six questions package, standard library."""
from fractions import Fraction as F
import json
from copy import deepcopy

import cover
import cycore
import flywheel
import meeting
import recheck
import rank
import spectrum

def need(t, note):
    if not t:
        raise ArithmeticError(note)

def main():
    stats = {}
    # Direct cross multiplication proves a^16 <= value^j <= b^16.
    # Independent references use neither a floating point nor a root routine.
    n = 0
    for unit, f in [(cycore.Q, cycore.power), (recheck.U, recheck.bracket)]:
        for k in [0,1,2,3,unit//37,unit//3,unit//2,unit-2,unit-1,unit,
                  unit+1,unit+unit//7,2*unit-1,2*unit]:
            for j in range(49):
                a,b = f(k,j)
                value = k**j * unit**16
                need(a>=0 and a**16 * unit**j <= value <= b**16 * unit**j,
                     ('rational power',unit,k,j))
                n+=1
    stats["root_brackets"]=n
    n=0
    for s in (1, F(3,2), F(7,4), F(41,3)):
        for m in range(2,115):
            R=s*m
            v=cover.grid(s,R)
            need(v['min_factor_J_over_sum']<=3 and v['min_factor_sum_over_J']<=2,("hinge",s,R))
            n+=1
        for j in range(1,16):
            v=cover.grid(s,s*2**j,dyadic=True)
            need(v["count"]==j+1,"dyadic endpoint")
            n+=1
    stats['time_grids']=n
    need(meeting.cost_test('1/2','1/5',2,'41/50'),"sharp")
    need(not meeting.cost_test('1/2','1/5',2,'819999/1000000'),"reverse")
    need(not meeting.cost_test('1/2','200001/1000000',2,'41/50'),"loss")
    need(meeting.cost_test(1,0,7,1,2) and not meeting.cost_test(1,0,2,'99/100'),"endpoint")
    need(meeting.cost_test('1/2','1/2',9,1,3),"exact")
    need(meeting.predict('4/5','41/50',2,aspect_lower=9)['sufficient'],"joint")
    need(not meeting.predict('4/5','41/50',2,aspect_lower='899/100')['sufficient'],"aspect")
    stats['meeting_tests']=8
    for i in range(1,6):
        a=F(i,7)
        b=1-a
        p=[[a,0],[0,b]]
        s=rank.moment_upper(p,4)
        need(a**4+b**4 <= s <= a**4+b**4+F(1,10**29),"diagonal moment")
    stats["upper_moments"]=5
    cards = flywheel.read("cards.json")
    order=flywheel.validate(cards)
    n=0
    for k in order:
        sub=flywheel.trace(cards,k)
        need(list(sub)[-1]==k and all(y in sub for x in sub.values() for y in x['uses']),k)
        n+=1
    stats['card_closures']=n
    copy=deepcopy(cards)
    copy[order[0]]['uses']=[order[0]]
    malformed = [
        (spectrum.rat, (0.3,)), (spectrum.prob,('-1/4',)), (spectrum.prob,(2,)),
        (cover.grid,(0,2)), (cover.grid,(2,3)), (cover.align,(2,5)),
        (cover.compare,(1,4,[1])), (cover.compare,(1,2,[1,1])),
        (cycore.power,(-1,7)),(recheck.bracket,(1,49)),
        (meeting.cost_test,('1/3',0,1,1,2)),(meeting.predict,('4/5','1/3',0)),
        (rank.moment_upper,([['1/4']],4)),
        (flywheel.validate,(copy,)), (flywheel.new,('../../file',)),
    ]
    for test,args in malformed:
        try:test(*args)
        except (ArithmeticError,ValueError):pass
        else:raise ValueError(f"invalid inputs accepted for {test.__name__}")
    stats['rejections']=len(malformed)
    print(json.dumps(stats,sort_keys=True))

if __name__=="__main__":
    main()
