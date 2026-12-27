import Mathlib.Analysis.MeanInequalities
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- EXC 230. Algebra, finite sums and finite-order constraints. -/
noncomputable section
namespace Continuum230
open Finset
variable {ι κ : Type*}

/- A genuine two-stage cut. Lower-case letters represent log densities. -/
theorem splitCut (z lz rz lrz l0z l0rz l0r0z lr0z : ℝ) :
    (lrz + z - lz - rz) =
    (l0rz + z - l0z - rz) + (lr0z + l0z - lz - l0r0z) +
    (lrz + l0r0z - lr0z - l0rz) := by ring

theorem lowerWhole (u d a b v : ℝ) (h : u = a + b + d)
    (ha : -v ≤ a) (hb : -v ≤ b) : d ≤ u + 2*v := by linarith

theorem upperCut (u j a b l r v : ℝ) (h : u = a + b + j)
    (ha : a ≤ l + 3*v) (hb : b ≤ r + 3*v) :
    u ≤ j + l + r + 6*v := by linarith

theorem removeSeam (x y a b f xa xb xab : ℝ) :
    (xab + x - xa - xb) - (f + y - a - b) =
    (xab + b - xb - f) - (xa + y - x - a) := by ring

theorem fourSectors (z l r lr lx ry lxr lry lxry : ℝ) :
    lxry + z - lx - ry = (lr + z - l - r) +
      (lxr + l - lx - lr) + (lry + r - lr - ry) +
      (lxry + lr - lxr - lry) := by ring

theorem rectangle (q₀ q₁ p₀ p₁ c₀ c₁ : ℝ) :
    (p₁ + q₁ + c₀) + (p₀ + q₀ + c₁) =
    (p₀ + q₁ + c₀) + (p₁ + q₀ + c₁) := by ring

theorem noJointSwitch (a b c d t : ℝ)
    (h : a + d = b + c) (hd : -t ≤ d) (hb : b ≤ t) (hc : c ≤ t) :
    a ≤ 3*t := by linarith

theorem threeByThree (u v w x y z a b c : ℝ) :
    ((u+v+w) + (x+y+z) + (a+b+c)) - (x+y+z) - (v+y+b) + y =
    u + w + a + c := by ring

theorem fourCharge (u v w x t : ℝ) (hu : -t ≤ u) (hv : -t ≤ v)
    (hw : -t ≤ w) (hx : -t ≤ x) : -(4*t) ≤ u+v+w+x := by linarith


/- The Hellinger power potential, followed by a tangent continuation. -/
def psi (a x : ℝ) := 1 - x ^ a + a*(x-1)
def tanLine (a c z : ℝ) := 1 - c ^ a + a*(c-1) + a*(1-c^a/c)*(z-c)
def cap (a c z : ℝ) := if z ≤ c then psi a z else tanLine a c z
def slope (a z : ℝ) := a*(1-z^a/z)

theorem psiOne (a : ℝ) : psi a 1 = 0 := by simp [psi]

theorem psiNonneg (a r : ℝ) (ha : 0 ≤ a) (hb : a ≤ 1) (hr : 0 ≤ r) :
    0 ≤ psi a r := by
  have h := Real.geom_mean_le_arith_mean2_weighted ha (sub_nonneg.mpr hb) hr
    (show (0 : ℝ) ≤ 1 by norm_num) (by ring)
  rw [Real.one_rpow, mul_one] at h
  unfold psi
  linarith

theorem capOne (a c : ℝ) (hc : 1 ≤ c) : cap a c 1 = 0 := by
  rw [cap, if_pos hc, psiOne]

theorem tangentAt (a c : ℝ) : tanLine a c c = psi a c := by
  simp [tanLine, psi]

theorem powerIncrement (a z r : ℝ) (hz : 0 < z) (hr : 0 ≤ r) :
    psi a (z*r) - psi a z - slope a z * (z*r-z) = z^a * psi a r := by
  unfold psi slope
  rw [Real.mul_rpow hz.le hr]
  field_simp
  ring

theorem tangentDefect (a c z : ℝ) (hc : 0 < c) (hz : 0 ≤ z) :
    psi a z - tanLine a c z = c^a * psi a (z/c) := by
  have h := powerIncrement a c (z/c) hc (div_nonneg hz hc.le)
  rw [mul_div_cancel₀ _ hc.ne'] at h
  unfold tanLine
  unfold slope psi at *
  linarith

theorem capLe (a c z : ℝ) (hc : 0 < c) (hz : 0 ≤ z)
    (hp : 0 ≤ psi a (z/c)) : cap a c z ≤ psi a z := by
  unfold cap
  split
  · exact le_rfl
  · have h := tangentDefect a c z hc hz
    have h₁ := mul_nonneg (Real.rpow_nonneg hc.le a) hp
    linarith

theorem lowerIdentity (a c z : ℝ) (hc : 0 < c) :
    tanLine a c z - (1-c^a/c)*psi a z =
    c^a/c * psi a c + (1-c^a/c)*(z^a-c^a) := by
  unfold tanLine psi
  field_simp
  ring

theorem capGe (a c z : ℝ) (hc : 0 < c) (ha : 0 ≤ a)
    (hb : c^a/c ≤ 1) (hp : 0 ≤ psi a c) (hz : 0 ≤ psi a z) :
    (1-c^a/c)*psi a z ≤ cap a c z := by
  have ht := div_nonneg (Real.rpow_nonneg hc.le a) hc.le
  unfold cap
  split
  · nlinarith
  · rename_i h
    have hz₁ : c^a ≤ z^a := Real.rpow_le_rpow hc.le (le_of_not_ge h) ha
    rw [← sub_nonneg, lowerIdentity a c z hc]
    exact add_nonneg (mul_nonneg ht hp) (mul_nonneg (sub_nonneg.mpr hb) (sub_nonneg.mpr hz₁))

theorem belowCap (a c z r : ℝ) (hz : 0 < z) (hr : 0 ≤ r) (ha : 0 ≤ a)
    (hzc : z ≤ c) (hp : 0 ≤ psi a r) (hu : cap a c (z*r) ≤ psi a (z*r)) :
    cap a c (z*r) - cap a c z - slope a z * (z*r-z) ≤ c^a * psi a r := by
  have he : cap a c z = psi a z := if_pos hzc
  have ht := mul_le_mul_of_nonneg_right (Real.rpow_le_rpow hz.le hzc ha) hp
  rw [he]
  linarith [powerIncrement a z r hz hr]

theorem aboveCap (a c z r : ℝ) (hc : 0 < c) (hr : 0 ≤ r)
    (hzc : c < z) (hp : 0 ≤ psi a r)
    (hmono : ∀ s, r ≤ s → s ≤ 1 → psi a s ≤ psi a r) :
    cap a c (z*r) - cap a c z - slope a c * (z*r-z) ≤ c^a * psi a r := by
  have he : cap a c z = tanLine a c z := if_neg hzc.not_ge
  have hs : tanLine a c z + slope a c * (z*r-z) = tanLine a c (z*r) := by
    unfold tanLine slope
    ring
  rw [he, sub_sub, hs]
  unfold cap
  split
  · rename_i h
    have hzr := mul_nonneg (hc.trans hzc).le hr
    rw [tangentDefect a c (z*r) hc hzr]
    apply mul_le_mul_of_nonneg_left _ (Real.rpow_nonneg hc.le a)
    apply hmono
    · rw [le_div_iff₀ hc]
      nlinarith
    · simpa using (div_le_iff₀ hc).mpr (by simpa using h : z*r ≤ 1*c)
  · simpa using mul_nonneg (Real.rpow_nonneg hc.le a) hp

theorem psiAntitone (a r s : ℝ) (ha : 0 ≤ a) (hb : a ≤ 1) (hr : 0 < r)
    (hrs : r ≤ s) (hs : s ≤ 1) : psi a s ≤ psi a r := by
  have hp := hr.trans_le hrs
  have ht := tangentDefect a s r hp hr.le
  have h₁ := mul_nonneg (Real.rpow_nonneg hp.le a) (psiNonneg a (r/s) ha hb (div_nonneg hr.le hp.le))
  have h₂ : 1 ≤ s^a/s := (one_le_div hp).mpr (Real.self_le_rpow_of_le_one hp.le hs hb)
  have h₃ := mul_nonneg ha (mul_nonneg_of_nonpos_of_nonpos (sub_nonpos.mpr h₂) (sub_nonpos.mpr hrs))
  unfold tanLine at ht
  unfold psi at *
  linarith

theorem capStep (a c z r : ℝ) (ha : 0 ≤ a) (hb : a ≤ 1)
    (hc : 1 ≤ c) (hz : 0 < z) (hr : 0 < r) :
    cap a c (z*r) - cap a c z - slope a (min z c) * (z*r-z) ≤ c^a * psi a r := by
  have hc₀ : 0 < c := lt_of_lt_of_le zero_lt_one hc
  have hp := psiNonneg a r ha hb hr.le
  rcases le_or_gt z c with h|h
  · rw [min_eq_left h]
    have hzr := (mul_pos hz hr).le
    exact belowCap a c z r hz hr.le ha h hp (capLe a c (z*r) hc₀ hzr
      (psiNonneg a (z*r/c) ha hb (div_nonneg hzr hc₀.le)))
  · rw [min_eq_right h.le]
    exact aboveCap a c z r hc₀ hr.le h hp (fun s hrs hs => psiAntitone a r s ha hb hr hrs hs)

theorem chargeOne (s : Finset ι) (p d f g : ι → ℝ) (l m k : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hm : ∑ i ∈ s, p i = 1)
    (hd : ∑ i ∈ s, p i*d i = 0)
    (h : ∀ i ∈ s, f i - l - m*d i ≤ k*g i) :
    (∑ i ∈ s, p i * f i) - l ≤ k * ∑ i ∈ s, p i * g i := by
  have hh := sum_le_sum (s := s) (fun i hi => mul_le_mul_of_nonneg_left (h i hi) (hp i hi))
  simp_rw [mul_sub, mul_left_comm (p _) m, mul_left_comm (p _) k,
    sum_sub_distrib, ← mul_sum, ← sum_mul, hm, hd, one_mul, mul_zero, sub_zero] at hh
  exact hh

theorem finiteStep (s : Finset ι) (p r : ι → ℝ) (a c z : ℝ)
    (ha : 0 ≤ a) (hb : a ≤ 1) (hc : 1 ≤ c) (hz : 0 < z)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hr : ∀ i ∈ s, 0 < r i)
    (hm : ∑ i ∈ s, p i = 1) (he : ∑ i ∈ s, p i*r i = 1) :
    (∑ i ∈ s, p i * cap a c (z*r i)) - cap a c z ≤ c^a * ∑ i ∈ s, p i*psi a (r i) := by
  apply chargeOne s p (fun i => z*r i-z) _ _ _ (slope a (min z c)) _ hp hm
  · simp_rw [mul_sub, mul_left_comm (p _) z, sum_sub_distrib, ← mul_sum, ← sum_mul, hm, he]
    ring
  · exact fun i hi => capStep a c z (r i) ha hb hc hz (hr i hi)

theorem telescope (n : ℕ) (f g : ℕ → ℝ) (k : ℝ)
    (hf : f 0 = 0) (h : ∀ i < n, f (i+1) - f i ≤ k*g i) :
    f n ≤ k * ∑ i ∈ range n, g i := by
  have hh := sum_le_sum (s := range n) (fun i hi => h i (mem_range.mp hi))
  rwa [sum_range_sub, hf, sub_zero, ← mul_sum] at hh

theorem chargeChain (a c d m t : ℝ)
    (h : 0 < 1 - c^a/c) (h₁ : (1-c^a/c)*d ≤ m) (h₂ : m ≤ c^a*t) :
    d ≤ c^a/(1-c^a/c)*t := by
  rw [div_mul_eq_mul_div, le_div_iff₀ h]
  linarith

theorem twoChains (s : Finset ι) (t : Finset κ) (d k : ℝ) (a : ι → ℝ)
    (w : ι → κ → ℝ) (hk : 0 ≤ k)
    (h₀ : d ≤ k * ∑ i ∈ s, a i)
    (h₁ : ∀ i ∈ s, a i ≤ k * ∑ j ∈ t, w i j) :
    d ≤ k^2 * ∑ i ∈ s, ∑ j ∈ t, w i j := by
  refine h₀.trans ?_
  have hh := sum_le_sum h₁
  rw [← mul_sum] at hh
  rw [sq, mul_assoc]
  exact mul_le_mul_of_nonneg_left hh hk

theorem powerTail (s : Finset ι) (p f : ι → ℝ) (g : ℝ) (t : Finset ι)
    (hs : s ⊆ t) (hp : ∀ i ∈ t, 0 ≤ p i)
    (hf : ∀ i ∈ t, 0 ≤ f i) (he : ∀ i ∈ s, g ≤ f i) :
    g * (∑ i ∈ s, p i) ≤ ∑ i ∈ t, p i*f i := by
  rw [mul_comm, sum_mul]
  exact (sum_le_sum (fun i hi => mul_le_mul_of_nonneg_left (he i hi) (hp i (hs hi)))).trans
    (sum_le_sum_of_subset_of_nonneg hs (fun i hi _ => mul_nonneg (hp i hi) (hf i hi)))

/- Two replicas and the conditional staple criterion. -/
theorem pairing (p q a b : ℝ) :
    p*(1-a) + q*(1-b) = (p+q) - (p*a + q*b) := by ring

theorem symmetricBound (p q a b : ℝ) (h : p*a + q*b ≤ p+q)
    (hpq : 0 < p+q) (hab : 0 ≤ p*a+q*b) :
    0 ≤ 1 - (p*a+q*b)/(p+q) ∧ 1 - (p*a+q*b)/(p+q) ≤ 1 := by
  exact ⟨sub_nonneg.mpr ((div_le_one hpq).mpr h), sub_le_self _ (div_nonneg hab hpq.le)⟩

theorem fourPoint (a b c d f g u v : ℝ) :
    ((a+f+u)+(b+g+v))-((c+f+v)+(d+g+u)) = a+b-c-d := by ring

theorem covDerivative (z zx zy zxy : ℝ) (hz : 0 < z) :
    (zxy*z-zx*zy)/z^2 = zxy/z - (zx/z)*(zy/z) := by
  field_simp


theorem anchoredChord (a b : ℝ) : (2*a+b)^2 ≤ 5*(a^2+b^2) := by
  nlinarith [sq_nonneg (a-2*b)]

theorem twoChord (a b : ℝ) : (a+b)^2 ≤ 2*(a^2+b^2) := by
  nlinarith [sq_nonneg (a-b)]

theorem anchorEnergy (a b e : ℝ) (ha : a ≤ e) (hb : b ≤ e) :
    2*a+12*b ≤ 14*e := by linarith

theorem weightCost (m t u : ℝ) :
    (28*m + 60*(t+u))/199 + (10/199 : ℝ)*(t+u) ≤
       (28/199 : ℝ)*m + (70/199 : ℝ)*t + (70/199 : ℝ)*u := by linarith

theorem holderPair : (1/200 : ℝ) + 199/200 = 1 := by norm_num

theorem squareAverage (s : Finset ι) (w y : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (h : ∑ i ∈ s, w i = 1) :
    (∑ i ∈ s, w i * y i)^2 ≤ ∑ i ∈ s, w i * (y i)^2 := by
  have hh := sum_sq_le_sum_mul_sum_of_sq_le_mul s hw
    (fun i hi => mul_nonneg (hw i hi) (sq_nonneg (y i)))
    (fun i _ => by ring_nf; exact le_rfl : ∀ i ∈ s, (w i * y i)^2 ≤ w i * (w i * y i^2))
  rwa [h, one_mul] at hh

theorem chargedMass (x y b g k w : ℝ) (hg : 0 ≤ g)
    (he : x ≤ y+b) (hc : g*y ≤ k^2 * w) :
    g*(x-b) ≤ k^2 * w :=
  (mul_le_mul_of_nonneg_left (by linarith : x-b ≤ y) hg).trans hc

theorem boxLower (s : Finset ι) (a w : ι → ℝ) (p : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (ha : ∀ i ∈ s, p ≤ a i) :
    p * (∑ i ∈ s, w i) ≤ ∑ i ∈ s, w i*a i := by
  rw [mul_comm, sum_mul]
  exact sum_le_sum (fun i hi => mul_le_mul_of_nonneg_left (ha i hi) (hw i hi))

theorem detectorUpper (p y q e u : ℝ) (h₁ : p ≤ y+e) (h₂ : y ≤ q+u) :
    p ≤ q+u+e := by linarith

end Continuum230

#print axioms Continuum230.splitCut
#print axioms Continuum230.lowerWhole
#print axioms Continuum230.upperCut
#print axioms Continuum230.removeSeam
#print axioms Continuum230.fourSectors
#print axioms Continuum230.rectangle
#print axioms Continuum230.noJointSwitch
#print axioms Continuum230.threeByThree
#print axioms Continuum230.fourCharge
#print axioms Continuum230.psiOne
#print axioms Continuum230.psiNonneg
#print axioms Continuum230.capOne
#print axioms Continuum230.tangentAt
#print axioms Continuum230.powerIncrement
#print axioms Continuum230.tangentDefect
#print axioms Continuum230.capLe
#print axioms Continuum230.lowerIdentity
#print axioms Continuum230.capGe
#print axioms Continuum230.belowCap
#print axioms Continuum230.aboveCap
#print axioms Continuum230.psiAntitone
#print axioms Continuum230.capStep
#print axioms Continuum230.chargeOne
#print axioms Continuum230.finiteStep
#print axioms Continuum230.telescope
#print axioms Continuum230.chargeChain
#print axioms Continuum230.twoChains
#print axioms Continuum230.powerTail
#print axioms Continuum230.pairing
#print axioms Continuum230.symmetricBound
#print axioms Continuum230.fourPoint
#print axioms Continuum230.covDerivative
#print axioms Continuum230.anchoredChord
#print axioms Continuum230.twoChord
#print axioms Continuum230.anchorEnergy
#print axioms Continuum230.weightCost
#print axioms Continuum230.holderPair
#print axioms Continuum230.squareAverage
#print axioms Continuum230.chargedMass
#print axioms Continuum230.boxLower
#print axioms Continuum230.detectorUpper
