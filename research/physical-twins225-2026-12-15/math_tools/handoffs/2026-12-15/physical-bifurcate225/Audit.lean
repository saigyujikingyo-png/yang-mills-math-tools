import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- DBC 的有限求和、判向与概率门槛。 -/
noncomputable section
namespace Bifurcate225
open Finset
variable {ι κ : Type*}

theorem squareAverage (s : Finset ι) (w f : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hu : ∑ i ∈ s, w i = 1) :
    (∑ i ∈ s, w i * f i)^2 ≤ ∑ i ∈ s, w i * (f i)^2 := by
  let a := ∑ i ∈ s, w i * f i
  have hv : 0 ≤ ∑ i ∈ s, w i * (f i - a)^2 :=
    sum_nonneg fun i hi => mul_nonneg (hw i hi) (sq_nonneg _)
  have he (i : ι) : w i * (f i - a)^2 = w i * (f i)^2 - 2*a*(w i*f i) + a^2*w i := by
    ring
  simp_rw [he] at hv
  rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← mul_sum, hu] at hv
  change 0 ≤ _ - 2*a*a + a^2*1 at hv
  change a^2 ≤ _
  linarith

theorem fourthAverage (s : Finset ι) (w f : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hu : ∑ i ∈ s, w i = 1) :
    (∑ i ∈ s, w i * f i)^4 ≤ ∑ i ∈ s, w i * (f i)^4 := by
  have h := squareAverage s w (fun i => (f i)^2) hw hu
  simp_rw [← pow_mul] at h
  rw [show (∑ i ∈ s, w i * f i)^4 = ((∑ i ∈ s, w i * f i)^2)^2 by ring]
  exact (pow_le_pow_left₀ (sq_nonneg _) (squareAverage s w f hw hu) 2).trans h

theorem threeTerms (a b c e : ℝ) (ha : |a| ≤ e) (hb : |b| ≤ e)
    (hc : |c| ≤ e) : |a-b-c| ≤ 3*e := by
  rw [abs_le] at *
  constructor <;> linarith

theorem fixedCut (d b x l r : ℝ) (hd : d < 0) (hb : b ≠ 0)
    (hx : x ≠ 0) (hl : 0 < l) (hr : 0 < r) :
    d*l*x < 0 ∨ b*r*x < 0 ∨ b < 0 := by
  rcases lt_or_gt_of_ne hb with h|h
  · exact Or.inr (Or.inr h)
  rcases lt_or_gt_of_ne hx with t|t
  · exact Or.inr (Or.inl (mul_neg_of_pos_of_neg (mul_pos h hr) t))
  · exact Or.inl (mul_neg_of_neg_of_pos (mul_neg_of_neg_of_pos hd hl) t)

theorem mixedChoice (a b c p : ℝ) (h : p ≤ a+b+c) :
    p/3 ≤ (a+b+c)/3 := by linarith

theorem oddCoin (x y z : ℝ) (h : x*y*z < 0) : 1/2 < (1-x*y*z)/2 := by linarith

theorem oddProbability (x y z : ℝ) :
    (1-(1-2*x)*(1-2*y)*(1-2*z))/2 =
      x*(1-y)*(1-z)+(1-x)*y*(1-z)+(1-x)*(1-y)*z+x*y*z := by ring

theorem clipCoin (q p : ℝ) (h : p/3 ≤ q) : p/6 ≤ q/2 := by linarith

theorem capPair (L z : ℝ) (m : ℕ) :
    L^(4*m)*z^(2*m)*z^(2*m)=(L*z)^(4*m) := by
  rw [mul_pow, mul_assoc, ← pow_add, show 2*m+2*m=4*m by omega]

theorem normalizedWall (s : Finset ι) (w f : ι → ℝ) (z d : ℝ)
    (hz : z ≠ 0) (h : ∑ i ∈ s, w i * (f i)^2 = z^2) :
    (∑ i ∈ s, w i * (f i*(d/z))^2) = d^2 := by
  simp_rw [mul_pow, ← mul_assoc, ← sum_mul]
  rw [h]
  field_simp

theorem exchangeOuter (a b c d : ℝ) : (a*b)*(c*d)=(c*b)*(a*d) := by ring

theorem mirrorTail (x y C t : ℝ) (h : x^4 ≤ C*y) (h' : y^2 ≤ t) :
    x^8 ≤ C^2*t := by
  rw [show x^8 = (x^4)^2 by ring]
  exact (pow_le_pow_left₀ (by positivity) h 2).trans
    (by rw [mul_pow]; exact mul_le_mul_of_nonneg_left h' (sq_nonneg _))

theorem prefixBudget (m b c C : ℝ) (h : C*m ≤ c*b/2) :
    C*m-c*b ≤ -(c*b)/2 := by linarith

theorem leafCost (H g c : ℝ) (h : H+g ≤ c/2) : H+g-c ≤ -c/2 := by linarith

theorem countRows (a h : ℕ) (hh : 1 ≤ h) :
    2 * a * (2 * (h - 1)) + 4*a = 4*a*h := by
  have hh' : h-1+1 = h := by omega
  conv => rhs; rw [← hh']
  ring

theorem signedFace (a b c d : ℝ) (ha : |a| ≤ 1) (hb : |b| ≤ 1)
    (hc : |c| ≤ 1) (hd : |d| ≤ 1) : |(a-b)-(c-d)| ≤ 4 := by
  rw [abs_le] at *
  constructor <;> linarith

theorem localDerivative (a b ap bp : ℝ) (ha : a ≠ 0) (hb : b ≠ 0) :
    (ap*b-a*bp)/(a*b)=ap/a-bp/b := by field_simp

theorem rowScale (a b c d p q : ℝ) (hp : p ≠ 0) (hq : q ≠ 0) :
    ((p*a)*(q*b))/((p*c)*(q*d)) = a*b/(c*d) := by
  rw [show p*a*(q*b) = p*q*(a*b) by ring,
      show p*c*(q*d) = p*q*(c*d) by ring]
  exact mul_div_mul_left _ _ (mul_ne_zero hp hq)

theorem twoRows (m n a b c d p q : ℝ) :
    ((a-m)-(b-n))+((c-p)-(d-q)) = (a+c-b-d)-(m+p-n-q) := by ring

theorem bothOrders (a b c d : ℝ) :
    (b-a+d-c)/2+(c-a+d-b)/2=d-a := by ring

theorem signedGate (a b u v x y t : ℝ)
    (hs : u+v+(x+y)=b-a) (hb : 0 < b)
    (hu : u ≤ t) (hv : v ≤ t) (hx : x ≤ t) (hy : y ≤ t) :
    -4*t < a := by linarith

theorem remainingMass (a b c d : ℝ) (h : a ≤ b+c+d) (hc : 0 ≤ c) :
    max 0 (a-b-d) ≤ c := max_le hc (by linarith)

theorem unmaskedLower (a w q f e : ℝ) (hw : 0 ≤ w)
    (ha : 0 ≤ a) (h : a ≤ q) (h' : w*q^4 ≤ f+e) : w*a^4-e ≤ f := by
  have hh := mul_le_mul_of_nonneg_left (pow_le_pow_left₀ ha h 4) hw
  linarith

theorem lowOpponents (x y b t : ℝ) (hx : 0 < x) (hb : 0 < b)
    (hy : x/2 ≤ y) (h : b*y^4 ≤ 2*t*x) : b*x^3 ≤ 32*t := by
  have hu := mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (by linarith : 0 ≤ x/2) hy 4) hb.le
  apply le_of_mul_le_mul_right _ hx
  linarith

theorem endpointChain (ab aB Ab AB a b A B c : ℝ) :
    ab+c-a-b = (AB+c-A-B)+(ab+A-a-Ab)+(ab+B-b-aB)-(ab+AB-aB-Ab) := by ring

theorem oneEndChain (ab aB Ab AB b A B c : ℝ) :
    Ab+c-A-b = (AB+c-A-B) + (ab+B-b-aB) - (ab+AB-aB-Ab) := by ring

theorem splitPosterior (beta dot norm : ℝ) :
    beta * dot - beta/4*(4+4*dot+norm) = -beta - beta/4*norm := by ring

theorem innovation (a b : ℝ) : (a-b)*a-(a^2-b^2)/2=(a-b)^2/2 := by ring

theorem observationTail (i j n T w : ℝ) (hj : j=i+n) (ht : j-T ≤ w)
    (hn : -n ≤ w) : i ≤ T+2*w := by linarith

theorem twoTail (i a l r w x y t : ℝ) (h : i=a+l+r-w)
    (hl : l ≤ x+2*t) (hr : r ≤ y+2*t) (hw : -w ≤ t) :
    i ≤ a+x+y+5*t := by linarith

theorem oneTail (i a y w x t : ℝ) (h : i=a+y-w) (hy : y ≤ x+2*t)
    (hw : -w ≤ t) : i ≤ a+x+3*t := by linarith

theorem sumTruncate (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) (h : 1 < a+b) :
    1 ≤ min 1 a + min 1 b := by
  rcases le_total 1 a with u|u <;> rcases le_total 1 b with v|v <;>
    simp only [min_eq_left, min_eq_right, u, v] <;> linarith

theorem bothSmall (a l r i : ℝ) (h : l+r ≤ a+i) (hl : r=l) :
    2*l-a ≤ i := by linarith

theorem halfMass (p q t a : ℝ) (h : p ≤ q+2*t+a) :
    (p-q-a)/2 ≤ t := by linarith

theorem meanSquareDiff (a b c d : ℝ) : (a-b)*(c-d)=a*c-a*d-b*c+b*d := by ring

theorem directedAlphabet (N : ℝ) (h : N ≠ 0) :
    ((1-1/N)/N+1/N^3)*N^2 = N-1+1/N := by field_simp

theorem negativeExponent (j m t : ℝ) (h : j=m+t/2) :
    -j/2+t/8=(-1/2)*m-(-1/2)^2*t/2 := by linarith

theorem upperTail (j t r a d : ℝ) (h : j ≤ a+d) (ht : r < t) :
    r/16 < a ∨ r/16 < d ∨ r/16 < -j/2+t/8 := by
  by_cases ha : r/16 < a
  · exact Or.inl ha
  by_cases hd : r/16 < d
  · exact Or.inr (Or.inl hd)
  exact Or.inr (Or.inr (by linarith))

theorem residualCost (a b c : ℝ) :
    (a-b+c)^2 ≤ 3*(a^2+b^2+c^2) := by
  nlinarith [sq_nonneg (a+b), sq_nonneg (b+c), sq_nonneg (a-c)]

end Bifurcate225
#print axioms Bifurcate225.squareAverage
#print axioms Bifurcate225.fourthAverage
#print axioms Bifurcate225.threeTerms
#print axioms Bifurcate225.fixedCut
#print axioms Bifurcate225.mixedChoice
#print axioms Bifurcate225.oddCoin
#print axioms Bifurcate225.oddProbability
#print axioms Bifurcate225.clipCoin
#print axioms Bifurcate225.capPair
#print axioms Bifurcate225.normalizedWall
#print axioms Bifurcate225.exchangeOuter
#print axioms Bifurcate225.mirrorTail
#print axioms Bifurcate225.prefixBudget
#print axioms Bifurcate225.leafCost
#print axioms Bifurcate225.countRows
#print axioms Bifurcate225.signedFace
#print axioms Bifurcate225.localDerivative
#print axioms Bifurcate225.rowScale
#print axioms Bifurcate225.twoRows
#print axioms Bifurcate225.bothOrders
#print axioms Bifurcate225.signedGate
#print axioms Bifurcate225.remainingMass
#print axioms Bifurcate225.unmaskedLower
#print axioms Bifurcate225.lowOpponents
#print axioms Bifurcate225.endpointChain
#print axioms Bifurcate225.oneEndChain
#print axioms Bifurcate225.splitPosterior
#print axioms Bifurcate225.innovation
#print axioms Bifurcate225.observationTail
#print axioms Bifurcate225.twoTail
#print axioms Bifurcate225.oneTail
#print axioms Bifurcate225.sumTruncate
#print axioms Bifurcate225.bothSmall
#print axioms Bifurcate225.halfMass
#print axioms Bifurcate225.meanSquareDiff
#print axioms Bifurcate225.directedAlphabet
#print axioms Bifurcate225.negativeExponent
#print axioms Bifurcate225.upperTail
#print axioms Bifurcate225.residualCost
