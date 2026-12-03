import Std
namespace WilsonThird
open Std Lean.Grind

theorem multiplier (j : Rat) :
    3*(j+2)+j*(j-1)=6+j*(j+2) := by grind

theorem electric (p b : Rat) :
    3*b*p-b^2*(1-p^2) = (b*p+3/2)^2-b^2-9/4 := by grind

theorem pair_variance (a b x y : Rat) :
    (a+b)*(a*x^2+b*y^2)-(a*x+b*y)^2=a*b*(x-y)^2 := by grind

theorem high_low (a b t : Rat) (ha : a ≥ t) (hb : b ≤ t/4) :
    a-b ≥ 3*t/4 ∧ a-b ≥ 6/5*((a+b)/2) := by grind

theorem mixing (x : Rat) : (3/16:Rat)*(6/5)*x=9/40*x := by grind
theorem strict_mix : (9/40:Rat)>1/5 := by decide +kernel

theorem harmonic_degree (x : Rat) :
    (4*x)^8/16=4^6*x^8 := by grind

theorem tangent (u q : Rat) :
    (1-q)*(1+q)^2*(1+u)*u^2 + q*(1+q)*(1+u)*(q^2-u^2)
      -u^2*(1-u)*(1+q)^3 - (u^2-q^2)^2*(1+u)
      =(u-q)^2*(1-u)*(u^2+2*(1+q)*u+q) := by grind

theorem exact_line (m : Rat) :
    m/13+42/169*(36/49-m)-4283/55601*m =
    (42/169:Rat)*(36/49)*(1-m*64/47) := by grind

theorem normalization :
    (1+6/7:Rat)^3*(343/2197)=1 ∧
    (6/7:Rat)/(1+6/7)^2=42/169 := by decide +kernel

theorem grid_margin :
    (78981/1000000:Rat)+4/4096<2/25 := by decide +kernel

theorem boundary :
    (3/4:Rat)-47/64=1/64 ∧ (3/4:Rat)^2+3/16=3/4 := by decide +kernel

theorem two_colors :
    (1-(4/5:Rat)^2)/(1+(4/5)^2)/2 = 9/82 ∧
    (9/82:Rat)>2/25 ∧ (2/25:Rat)>4283/55601 := by decide +kernel

theorem purity_collapse :
    (1+(4/5:Rat)^6)/(1+(4/5)^3)^2 = 19721/35721 ∧
    4*(4+2)*(19721/35721:Rat)^12 < 1 := by decide +kernel

theorem leakage (m k s : Rat) (h : m*s=m^2+k) :
    m*(s-m)=k := by grind

theorem slower : (19/20:Rat)^4>3/4 ∧ (1469/2000:Rat)>47/64 := by decide +kernel

theorem gini_charge :
    (4/3:Rat)*(4283/55601)=17132/166803 ∧
    (3/4:Rat)*(9/41)^2<4283/55601 ∧
    (9/41:Rat)^2/(2*(9/82))/2=9/82 := by decide +kernel

theorem conditional_score (t v c : Rat) :
    t^2-2*v*(c*t-c^2*v/2)=(t-c*v)^2 := by grind

theorem order_tail (j r : Rat) :
    j*(j-1)-2*(2*r-1)*(j-r)=(j-2*r)*(j-2*r+1) := by grind

theorem order_mass (j r : Rat) :
    r*(r+1)-2*r*j+j*(j-1)=(j-r)*(j-r-1) := by grind

theorem angle_cost (s c : Rat) :
    s*(1+c)-c-s^2=(1-s)*(s-c) := by grind

theorem angle_worst (s c : Rat) :
    (1-c)^2*s^2-4*c*(1-s)*(s-c)=((1+c)*s-2*c)^2 := by grind

theorem path_derivative :
    (137/50:Rat)-(1+100/63+463/3600)=607/25200 ∧
    2*(137/600:Rat)-(137/600)^2>(63/100)^2 := by decide +kernel

theorem radial (r t x : Rat) :
    (t-r-x)*(t+r+x)=t^2-r^2-2*r*x-x^2 := by grind

theorem barrier (x : Rat) :
    7/16-x/2+x^2/16=(1-x)*(7-x)/16 := by grind

theorem extra_cost :
    (137/100:Rat)+1/200=11/8 ∧ (1/2:Rat)+2*(7/16)=11/8 := by decide +kernel

theorem prefix_density (t f g : Rat) :
    let p := t*f+(1-t)*g
    f*g=p^2+(1-2*t)*p*(f-g)-t*(1-t)*(f-g)^2 := by
  dsimp
  grind

theorem difference_filter (t : Rat) :
    4/27-t*(1-t)^2=(4/3-t)*(t-1/3)^2 := by grind

theorem tuned_filter (t : Rat) :
    1/16-t*(t-3/4)^2=(1-t)*(t-1/4)^2 := by grind

theorem dyadic_momentum :
    (88/9:Rat)<(314/100)^2 ∧ (4/128:Rat)=1/32 := by decide +kernel

theorem gini_concavity (p a b : Rat) :
    let z := p*a+(1-p)*b
    z*(1-z)-p*a*(1-a)-(1-p)*b*(1-b)=p*(1-p)*(a-b)^2 := by
  dsimp
  grind

theorem inverse_fold (p x : Rat) :
    1-(1+x)*(1-p)=(1+x)*p-x := by grind

theorem circle_shift (q j l : Rat) :
    q*q-2*l*q+j*l-(j-l)*q=(q-j)*(q-l) := by grind

theorem tag_switch (a b : Rat) :
    a*(1-b)+b*(1-a) - a*(1-a)-b*(1-b)=(a-b)^2 := by grind

theorem cap_density :
    (2/3:Rat)*(22/7)^2<7 ∧ (7:Rat)*32=224 := by decide +kernel

theorem double_label :
    (106/175:Rat)=2*(7-(4/5)^2)/21 ∧
    (207/1849:Rat)=(7+2*(4/5)^2)/(7+2*(4/5))^2 := by decide +kernel

end WilsonThird
