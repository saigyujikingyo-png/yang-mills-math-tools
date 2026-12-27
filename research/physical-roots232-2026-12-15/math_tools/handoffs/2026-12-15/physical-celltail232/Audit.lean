import Mathlib.Analysis.MeanInequalities
import Mathlib.Analysis.MeanInequalitiesPow
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Finite identities and inequalities used by CTL. -/
noncomputable section
namespace CellTail232
open Finset
variable {ι κ : Type*}

theorem twoMargins [Fintype ι] [Fintype κ] (q : ι → κ → ℝ)
    (u : ι → ℝ) (v : κ → ℝ)
    (hr : ∀ i, ∑ j, q i j = 0) (hc : ∀ j, ∑ i, q i j = 0) :
    ∑ i, ∑ j, q i j * (u i + v j) = 0 := by
  simp_rw [mul_add, sum_add_distrib]
  have h₁ : ∑ i, ∑ j, q i j * u i = 0 := by
    simp_rw [← sum_mul, hr, zero_mul, sum_const_zero]
  rw [h₁, zero_add, sum_comm]
  simp_rw [← sum_mul, hc, zero_mul, sum_const_zero]

theorem ordinaryMass (w k : ℝ) :
    (k+1)*w + k*w*(1+2*(1/32)) = (1+33*k/16)*w := by ring

theorem collisionMean (n s : ℝ) (hn : 0 < n) :
    (n*(s/n)+n*(n-1)*(1/n))/n-1 = (s-1)/n := by
  field_simp
  ring

theorem varianceBound (n s : ℝ) (hn : 0 < n) (hs : s ≤ 2*n) :
    1024/n + 2*(s-1)/n^2 ≤ 1028/n := by
  field_simp
  linarith

theorem padBound (w k t n : ℝ) (hk : 1 ≤ k) (hw : 0 < w)
    (he : n = (1+33*k/16)*w) (hp : t*(65536*k) ≤ 5*n) :
    t ≤ w/4096 := by
  apply le_of_mul_le_mul_right _ (show (0:ℝ) < 65536*k by linarith)
  nlinarith [mul_le_mul_of_nonneg_right hk hw.le]

theorem occupancyRates :
    (3/4:ℝ)*(1/4)-(1/4-(1/4)^2/2) ≤ -(1/32) ∧
    (1/2:ℝ)*(1/16)-(9/16)*(1/16-(1/16)^2/2) ≤ -(1/512) ∧
    (1/4096:ℝ) ≤ (2*(2/3)-32/31)*(1/32)^2 := by norm_num

theorem privateShift (l r d L R D t u : ℝ)
    (hv : l-L+(d-D) = -t) (hu : r-R+(d-D) = -u) :
    r-R-(l-L) = t-u := by linarith

theorem outerShift (b B A C s r : ℝ)
    (hs : b-B = -C-s) (hr : b-B = -A-r) :
    A-C = s-r := by linarith

theorem partialShift (s : Finset ι) (x y : ι → ℝ) (t : ℝ)
    (hx : ∀ i ∈ s, 0 ≤ x i) (hy : ∀ i ∈ s, 0 ≤ y i)
    (ht : ∑ i ∈ s, x i ≤ t) (hu : ∑ i ∈ s, y i ≤ t) :
    |∑ i ∈ s, (x i-y i)| ≤ t := by
  rw [sum_sub_distrib, abs_le]
  constructor <;> linarith [sum_nonneg hx, sum_nonneg hy]

theorem bridgeBound (w z t b B : ℝ) (hw : 0 ≤ w) (hB : 3*w/4 ≤ B)
    (hb : B-z-2*t ≤ b) (hz : z ≤ w/1024) (ht : t ≤ w/4096) :
    w/2 ≤ b := by linarith

theorem localLoss (l L r R t u : ℝ)
    (hl : 0 ≤ l) (hr : 0 ≤ r) (ht : 0 ≤ t) (hu : 0 ≤ u)
    (h : r-R-(l-L) = t-u) :
    0 ≤ l-L+t+min L R := by
  rcases le_total L R with h' | h'
  · rw [min_eq_left h']; linarith
  · rw [min_eq_right h']; linarith

theorem layerSum [Fintype ι] (s : Finset ι) (f p : ι → ℝ)
    (hp : ∀ i, 0 ≤ p i) (hf : ∀ i, 0 ≤ f i + p i) :
    ∑ i ∈ s, f i ≤ (∑ i, f i) + ∑ i, p i := by
  rw [← sum_add_distrib]
  calc
    _ ≤ ∑ i ∈ s, (f i + p i) := sum_le_sum fun i _ => le_add_of_nonneg_right (hp i)
    _ ≤ ∑ i, (f i + p i) := sum_le_sum_of_subset_of_nonneg
      (subset_univ s) (fun i _ _ => hf i)

theorem selectBranch (s : Finset ι) (f : ι → ℝ) (w A M z t : ℝ)
    (hw : 0 < w) (hc : w/2 ≤ (s.card : ℝ))
    (hf : ∑ i ∈ s, f i ≤ A + t + M)
    (ha : A ≤ z+t) (hm : M ≤ 2*w/1024)
    (hz : z ≤ w/1024) (ht : t ≤ w/4096) :
    ∃ i ∈ s, f i ≤ 7/1024 := by
  by_contra h
  have h₁ : ∀ i ∈ s, (7/1024:ℝ) < f i :=
    fun i hi => lt_of_not_ge (fun hn => h ⟨i, hi, hn⟩)
  have h₂ : s.Nonempty := by
    by_contra hh
    rw [not_nonempty_iff_eq_empty.mp hh, card_empty, Nat.cast_zero] at hc
    linarith
  have hs := sum_lt_sum_of_nonempty h₂ h₁
  rw [sum_const, nsmul_eq_mul] at hs
  linarith

theorem branchRatio (l r d D t u : ℝ) (hl : 0 ≤ l) (hr : 0 ≤ r)
    (ht : 0 ≤ t) (hu : 0 ≤ u) (he : l+t ≤ 7/1024)
    (h₁ : r = l+t-u) (h₂ : d = D-l-t) (hD : 1 ≤ D) :
    0 ≤ l*r/((1/32)^2*d) ∧ l*r/((1/32)^2*d) ≤ 1/8 := by
  have hd : 1/2 ≤ d := by linarith
  have hdp : 0 < d := by linarith
  constructor
  · positivity
  rw [div_le_iff₀ (by positivity : (0:ℝ) < (1/32)^2*d)]
  have hh := mul_le_mul (show l ≤ 1/128 by linarith)
    (show r ≤ 1/128 by linarith) hr (by norm_num : (0:ℝ) ≤ 1/128)
  linarith

theorem branchFactor (a x y u v : ℝ) (ha : 0 < a) (hu : 0 < u) (hv : 0 < v) :
    (x*v*a)*(u*y*a)/(a^2*(u*v)) = x*y := by field_simp

theorem cyclicProduct [Fintype ι] (p : Equiv.Perm ι) (x y : ι → ℝ) :
    (∏ i, x i * y i) = ∏ i, x (p i) * y i := by
  rw [prod_mul_distrib, prod_mul_distrib, Equiv.prod_comp p x]

theorem cycleBarrier (k : ℕ) (a : Fin k → ℝ) (b : Fin (k+1) → ℝ) (w z : ℝ)
    (hw : 0 < w) (hz : 0 ≤ z)
    (ha : ∀ i, 0 ≤ a i) (ha' : ∀ i, a i ≤ 1/8) (hb : ∀ i, 1/2 ≤ b i)
    (h : z*2^k*(∏ i, a i) = w*(∏ i, b i)) :
    w/1024 < z := by
  have l : (1/2:ℝ)^(k+1) ≤ ∏ i, b i := by
    simpa using prod_le_prod (s := univ) (f := fun _ => (1/2:ℝ))
      (fun _ _ => by norm_num) (fun i _ => hb i)
  have u : (∏ i, a i) ≤ (1/8:ℝ)^k := by
    simpa using prod_le_prod (s := univ) (g := fun _ => (1/8:ℝ))
      (fun i _ => ha i) (fun i _ => ha' i)
  have h₁ : w/2*(1/2)^k ≤ z*(1/2)^k := by
    calc
      _ = w*(1/2)^(k+1) := by rw [pow_succ]; ring
      _ ≤ w*(∏ i, b i) := mul_le_mul_of_nonneg_left l hw.le
      _ = z*2^k*(∏ i, a i) := h.symm
      _ ≤ z*2^k*(1/8)^k := mul_le_mul_of_nonneg_left u (by positivity)
      _ = z*(1/4)^k := by rw [mul_assoc, ← mul_pow]; norm_num
      _ ≤ z*(1/2)^k := mul_le_mul_of_nonneg_left
        (pow_le_pow_left₀ (by norm_num) (by norm_num) k) hz
  have h₂ := le_of_mul_le_mul_right h₁ (by positivity)
  linarith

theorem massUpdate (w g : ι → ℝ) (s : Finset ι)
    (hh : 0 < ∑ i ∈ s, w i) (h : 0 < ∑ i ∈ s, w i*g i) :
    ∑ i ∈ s, w i*g i/((∑ j ∈ s, w j*g j)/(∑ j ∈ s, w j)) =
       ∑ i ∈ s, w i := by
  rw [← sum_div]
  field_simp

theorem relativeEntropy (p q : ι → ℝ) (s : Finset ι)
    (hp : ∀ i ∈ s, 0 < p i) (hq : ∀ i ∈ s, 0 < q i)
    (ht : ∑ i ∈ s, p i = ∑ i ∈ s, q i) :
    ∑ i ∈ s, p i * Real.log (q i / p i) ≤ 0 := by
  calc
    _ ≤ ∑ i ∈ s, (q i - p i) := by
      apply sum_le_sum
      intro i hi
      have a := hp i hi
      have b := hq i hi
      have h := mul_le_mul_of_nonneg_left
        (Real.log_le_sub_one_of_pos (div_pos b a)) a.le
      rw [mul_sub, mul_one, mul_div_cancel₀ _ a.ne'] at h
      exact h
    _ = 0 := by rw [sum_sub_distrib, ht, sub_self]

theorem capacitySum (s : Finset ι) (R Z G H : ι → ℝ) (c n z : ℝ)
    (hr : ∑ i ∈ s, R i = n) (hz : ∑ i ∈ s, R i * Z i = z)
    (hg : ∀ i ∈ s, G i = c + Z i + H i)
    (hh : ∑ i ∈ s, R i * H i ≤ 0) :
    ∑ i ∈ s, R i * G i ≤ n*c+z := by
  have he : ∑ i ∈ s, R i * G i =
      ∑ i ∈ s, (R i*c + R i*Z i + R i*H i) := by
    apply sum_congr rfl
    intro i hi
    rw [hg i hi]; ring
  rw [he, sum_add_distrib, sum_add_distrib, ← sum_mul, hr, hz]
  linarith

theorem densityCancel (C C' r f : ℝ) (hc : 0 < C) (hr : 0 < r) (hf : 0 < f) :
    (C*r/f)*(C'/(r*C)) = C'/f := by field_simp

theorem tiltValue (n v b d c : ℝ) (hn : 0 < n) (h : d = v*b/n-c) :
    v*b - n*d = n*c := by
  rw [h]
  field_simp
  ring

theorem tiltSecant (s : Finset ι) (p x y : ι → ℝ) (t d f : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hu : ∑ i ∈ s, p i = 1)
    (hx : ∑ i ∈ s, p i*x i = f)
    (hy : ∀ i ∈ s, 1+x i/d*t ≤ y i) :
    1+f/d*t ≤ ∑ i ∈ s, p i*y i := by
  calc
    _ = ∑ i ∈ s, p i * (1+x i/d*t) := by
      simp_rw [mul_add, mul_one, ← mul_assoc, ← mul_div_assoc,
        sum_add_distrib, ← sum_mul, ← sum_div, hu, hx]
    _ ≤ _ := sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (hy i hi) (hp i hi)

theorem tailDivide (c p n t d : ℝ) (hn : 0 < n) (ht : 0 < t) (hd : 0 < d)
    (h : 1 + n*p/d*t ≤ 2*c) :
    p ≤ d*(2*c-1)/(n*t) := by
  rw [le_div_iff₀ (by positivity)]
  field_simp at h
  linarith

theorem jumpWeights (k w : ℝ) :
    2*k*w+(k-1)*w+k*w*(1+2*(1/32)) = (65*k/16-1)*w := by ring

theorem poissonSquare (u : ℝ) (hu : 0 < u) :
    (u^4+6*u^3+7*u^2+u)/u^2-(1+u)^2=4*u+6+1/u := by
  field_simp
  ring

theorem bridgeRate : (3/4:ℝ)*(1/4)-(99/100)*(1/4-(1/4)^2/2) ≤ -(1/64) := by
  norm_num

theorem jumpPad (w k n t : ℝ) (hw : 0 < w) (hk : 0 < k)
    (hn : n ≤ 5*k*w) (ht : t*(262144*k) ≤ 6*n) : t ≤ w/4096 := by
  apply le_of_mul_le_mul_right _ (show (0:ℝ) < 262144*k by positivity)
  nlinarith [mul_pos hk hw]

theorem jumpShift (C A b B s r incoming outgoing old next : ℝ)
    (hc : b-B = -C-incoming-s) (ha : b-B = -A-outgoing-r)
    (h : next = old+outgoing-incoming) :
    A+next-(C+old) = s-r := by linarith

theorem jumpBridge (C b B s fin V U t z : ℝ)
    (hc : C+V-U-z ≤ t) (hs : s ≤ t)
    (hf : fin ≤ V) (hb : b-B = -C-fin-s) :
    B-z-2*t-U ≤ b := by linarith

theorem routeBound (k w z t M U S : ℝ) (hk : 0 < k)
    (hw : w = 2^30) (hz : z ≤ w/1024) (ht : t ≤ w/4096)
    (hm : M ≤ 2*w*k/1024) (hu : U ≤ 4*k)
    (hs : S ≤ k*(z+2*t)+M+U) :
    S ≤ 4*w*k/1024 := by
  subst w
  nlinarith [mul_le_mul_of_nonneg_left hz hk.le, mul_le_mul_of_nonneg_left ht hk.le]

theorem goodHead (w z t M U A : ℝ) (hw : 0 < w)
    (hz : z ≤ w/1024) (ht : t ≤ w/4096) (hm : M ≤ 2*w/1024)
    (hu : U ≤ w/4096) (ha : A ≤ z+2*t+M+U) :
    A < (w/2)*(1/128) := by linarith

theorem badLayers (k q : ℝ) (hk : 0 < k)
    (hq : q ≤ k/2048+16*k/((1/32)^2*2^30)) :
    q ≤ k/1024 := by linarith

theorem jumpExponent (k q U : ℝ) (hq : q ≤ k/1024) (hu : U ≤ 4*k/1024) :
    30*q+2*U+2*q ≤ 40*k/1024 := by linarith

theorem routeContradiction (k q : ℝ) (hk : 2 ≤ k) (hq : q ≤ k/1024) :
    k-3*(k-2*q)+40*k/1024 < -k-1 := by linarith

theorem jointEntropy (n L T logR H rows logQ : ℝ)
    (hl : n*L = -rows-logQ) (ht : T = rows-H) (hr : -logR = -H-logQ) :
    -logR = n*L+T := by linarith

theorem weightedStart (s : Finset ι) (Z : ι → ℝ) (n d avg : ℝ)
    (hs : ∑ i ∈ s, Z i = d*avg) (hd : 0 < d) (ha : 0 < avg) :
    ∑ i ∈ s, n/d*Z i/avg = n := by
  rw [← sum_div, ← mul_sum, hs]
  field_simp

theorem weightedFinish (n d avg z K P : ℝ)
    (hd : 0 < d) (ha : 0 < avg) (hz : 0 < z) (hp : 0 < P) :
    (n/d*z/avg)*(K/z)/P = n/d*K/(avg*P) := by field_simp

theorem tiltLower (n d L f T ratio logR : ℝ)
    (hr : -logR = n*L + T) (hc : n*f-n*d ≤ ratio) (hn : 0 < n) :
    n*(L+T/n+f-d) ≤ ratio-logR := by
  rw [show n*(L+T/n+f-d) = n*L+T+n*f-n*d by field_simp]
  linarith

theorem fullBudget (n L T D d phi a z c : ℝ) (hn : 0 < n)
    (he : n*(L+T/n+phi-d-z-c) ≤ D) (ha : a ≤ phi-z) :
    a+(L+T/n) ≤ c+D/n+d := by
  have h : L+T/n+phi-d-z-c ≤ D/n := by
    rw [le_div_iff₀ hn, mul_comm]
    exact he
  linarith

end CellTail232

#print axioms CellTail232.twoMargins
#print axioms CellTail232.ordinaryMass
#print axioms CellTail232.collisionMean
#print axioms CellTail232.varianceBound
#print axioms CellTail232.padBound
#print axioms CellTail232.occupancyRates
#print axioms CellTail232.privateShift
#print axioms CellTail232.outerShift
#print axioms CellTail232.partialShift
#print axioms CellTail232.bridgeBound
#print axioms CellTail232.localLoss
#print axioms CellTail232.layerSum
#print axioms CellTail232.selectBranch
#print axioms CellTail232.branchRatio
#print axioms CellTail232.branchFactor
#print axioms CellTail232.cyclicProduct
#print axioms CellTail232.cycleBarrier
#print axioms CellTail232.massUpdate
#print axioms CellTail232.relativeEntropy
#print axioms CellTail232.capacitySum
#print axioms CellTail232.densityCancel
#print axioms CellTail232.tiltValue
#print axioms CellTail232.tiltSecant
#print axioms CellTail232.tailDivide
#print axioms CellTail232.jumpWeights
#print axioms CellTail232.poissonSquare
#print axioms CellTail232.bridgeRate
#print axioms CellTail232.jumpPad
#print axioms CellTail232.jumpShift
#print axioms CellTail232.jumpBridge
#print axioms CellTail232.routeBound
#print axioms CellTail232.goodHead
#print axioms CellTail232.badLayers
#print axioms CellTail232.jumpExponent
#print axioms CellTail232.routeContradiction
#print axioms CellTail232.jointEntropy
#print axioms CellTail232.weightedStart
#print axioms CellTail232.weightedFinish
#print axioms CellTail232.tiltLower
#print axioms CellTail232.fullBudget
