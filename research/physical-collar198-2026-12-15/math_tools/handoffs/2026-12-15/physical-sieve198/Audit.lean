import Mathlib.Analysis.MeanInequalities
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- ESI. 有限表、任意长非交换字的恒等式和离散核的局部平方估计。 -/
noncomputable section
namespace Sieve198
open Finset

section Windows

theorem bayesCollar (joint m n base c q : ℝ)
    (hj : 0 < joint) (hm : 0 < m) (hn : 0 < n) (hb : 0 < base)
    (hc : 0 < c) (hq : 0 < q) :
    (joint/m)/(n/base) = (c/q)*((joint/n)/c)*(q/(m/base)) := by
  field_simp

theorem sumCollar (a b c d loss₁ loss₂ z t : ℝ)
    (h : t ≤ a+b+c+d+loss₁+loss₂) (h₁ : loss₁ ≤ z) (h₂ : loss₂ ≤ z) :
    t-2*z ≤ a+b+c+d := by linarith

theorem fourWindows (a b c d u t : ℝ) (hu : 10*u ≤ t)
    (ha : a < t/5) (hb : b < t/5) (hc : c < t/5) (hd : d < t/5) :
    a+b+c+d < t-2*u := by linarith

theorem conditionalArc (k c w a x u : ℝ)
    (h : c-x ≤ a) (h' : x-w ≤ u) : k-w ≤ k-c+a+u := by linarith

theorem fourToOne (a b c d z u r : ℝ) (h : r ≤ a+b+c+d+u)
    (ha : a < z) (hb : b < z) (hc : c < z) (hd : d < z) :
    r < 4*z+u := by linarith

theorem densityCharge (a b x : ℝ) (h : a ≤ x*b) (hx : 0 < x) : a/x ≤ b := by
  rw [div_le_iff₀ hx]
  linarith

theorem squareConvex (p x y : ℝ) (hp : 0 ≤ p) (hq : p ≤ 1) :
    (p*x+(1-p)*y)^2 ≤ p*x^2+(1-p)*y^2 := by
  nlinarith only [mul_nonneg (mul_nonneg hp (sub_nonneg.mpr hq)) (sq_nonneg (x-y))]

theorem fourthConvex (p x y : ℝ) (hp : 0 ≤ p) (hq : p ≤ 1) :
    (p*x+(1-p)*y)^4 ≤ p*x^4+(1-p)*y^4 := by
  have hs := pow_le_pow_left₀ (sq_nonneg _) (squareConvex p x y hp hq) 2
  simpa only [← pow_mul] using hs.trans (squareConvex p (x^2) (y^2) hp hq)

theorem prefixPosterior (a b c : ℝ) (hb : b ≠ 0) (hc : c ≠ 0) :
    (a/b)*(b/c) = a/c := by field_simp

theorem listCharge (m z t w : ℝ) (hm : 0 < m) (ht : 0 < t)
    (hz : z ≤ t/10) (hw : w ≤ m*t/20) :
    m*(z+t/40)+w < m*t/5 := by
  nlinarith only [mul_le_mul_of_nonneg_left hz hm.le, hw, mul_pos hm ht]

theorem trueRowSubstitution (k q g t : ℝ) (h : t ≤ k-q) (h' : k-g < t/2) :
    t/2 < g-q := by linarith

end Windows

section Words
variable {ι M : Type*} [Ring M]

/-- 从右向左揭开的误差。输入按反读顺序给。 -/
def rightTrail (F : M) (D T : ι → M) : List ι → M
  | [] => 0
  | y::ys => (ys.reverse.map T).prod * (T y * F - F * D y)
              + rightTrail F D T ys * D y

theorem rightTrailExact (F : M) (D T : ι → M) (ys : List ι) :
    (ys.reverse.map T).prod * F =
      F * (ys.reverse.map D).prod + rightTrail F D T ys := by
  induction ys with
  | nil => simp [rightTrail]
  | cons y ys ih =>
    simp only [List.reverse_cons, List.map_append, List.prod_append,
               List.map_cons, List.map_nil, List.prod_cons, List.prod_nil,
               mul_one, rightTrail]
    rw [← sub_eq_iff_eq_add'.mpr ih]
    noncomm_ring

/-- 给定已经出现的第一件余项，对后缀至多展开另一件。 -/
def suffixExpansion (F B : M) (D T : ι → M) : List ι → M
  | [] => 1
  | y::ys =>
    F * (ys.reverse.map D).prod * D y * B
    + (ys.reverse.map T).prod * (T y - F * D y * B)
    + rightTrail F D T ys * D y * B

theorem suffixExact (F B : M) (D T : ι → M) (ys : List ι) :
    suffixExpansion F B D T ys = (ys.reverse.map T).prod := by
  cases ys with
  | nil => simp [suffixExpansion]
  | cons y ys =>
    simp only [suffixExpansion, List.reverse_cons, List.map_append, List.prod_append,
               List.map_cons, List.map_nil, List.prod_cons, List.prod_nil, mul_one]
    have he := rightTrailExact F D T ys
    rw [← sub_eq_iff_eq_add'.mpr he]
    noncomm_ring

theorem suffixForward (F B : M) (D T : ι → M) (xs : List ι) :
    suffixExpansion F B D T xs.reverse = (xs.map T).prod := by
  rw [suffixExact, List.reverse_reverse]

def leftTrail (F B : M) (D T : ι → M) : List ι → M
  | [] => 0
  | x::xs =>
    (B * T x - D x * B) * suffixExpansion F B D T xs.reverse
    + D x * leftTrail F B D T xs

theorem leftTrailExact (F B : M) (D T : ι → M) (xs : List ι) :
    B * (xs.map T).prod =
      (xs.map D).prod * B + leftTrail F B D T xs := by
  induction xs with
  | nil => simp [leftTrail]
  | cons x xs ih =>
    simp only [List.map_cons, List.prod_cons, leftTrail, suffixForward]
    rw [← sub_eq_iff_eq_add'.mpr ih]
    noncomm_ring

theorem twoErrorsAllLengths (F B : M) (D T : ι → M) (x : ι) (xs : List ι) :
    ((x::xs).map T).prod =
      F * ((x::xs).map D).prod * B
      + (T x - F * D x * B) * suffixExpansion F B D T xs.reverse
      + F * D x * leftTrail F B D T xs := by
  simp only [List.map_cons, List.prod_cons, suffixForward]
  have he := leftTrailExact F B D T xs
  rw [← sub_eq_iff_eq_add'.mpr he]
  noncomm_ring

theorem gramError (F B D T : M) :
    B*T-D*B = B*(T-F*D*B)+(B*F-1)*D*B := by noncomm_ring

theorem sleeveError (A K T : M) :
    A*T*A-K*T*K = (A-K)*T*A + K*T*(A-K) := by noncomm_ring

end Words

section Local
variable {ι κ ν : Type*}

theorem absoluteCharge (x y : ℝ) (hx : 0 ≤ x) (h : x ≤ y) :
    x^2 ≤ x*y := by nlinarith

theorem localSquareCost (J : Finset ι) (K : Finset κ) (X : ι → κ → ℝ) (Y : κ → ℝ)
    (h : ∀ r ∈ K, 0 ≤ ∑ z ∈ J, X z r)
    (hy : ∀ r ∈ K, (∑ z ∈ J, X z r) ≤ Y r) :
    ∑ r ∈ K, (∑ z ∈ J, X z r)^2 ≤ ∑ z ∈ J, ∑ r ∈ K, X z r * Y r := by
  rw [sum_comm (s := J)]
  apply sum_le_sum
  intro r hr
  rw [← sum_mul]
  exact absoluteCharge _ _ (h r hr) (hy r hr)

theorem endpointBound (J : Finset ι) (u v : ι → ℝ) (C : ℝ)
    (hc : 0 ≤ C) (hu : ∑ i ∈ J, (u i)^2 ≤ C) (hv : ∑ i ∈ J, (v i)^2 ≤ C) :
    ∑ i ∈ J, u i * v i ≤ C := by
  have hs : (∑ i ∈ J, u i * v i)^2 ≤ C^2 := by
    rw [sq C]
    exact (sum_mul_sq_le_sq_mul_sq J u v).trans (mul_le_mul hu hv
      (sum_nonneg fun _ _ => sq_nonneg _) hc)
  exact (le_abs_self _).trans ((sq_le_sq.mp hs).trans (le_of_eq (abs_of_nonneg hc)))

theorem disjointCells (J : Finset ι) (u v A : ι → ℝ) (C L : ℝ)
    (hc : 0 ≤ C) (hl : 0 ≤ L)
    (hu : ∑ i ∈ J, (u i)^2 ≤ C) (hv : ∑ i ∈ J, (v i)^2 ≤ C)
    (h : ∀ i ∈ J, A i ≤ L*(u i*v i)) :
    ∑ i ∈ J, A i ≤ L*C := by
  refine (sum_le_sum h).trans ?_
  rw [← mul_sum]
  exact mul_le_mul_of_nonneg_left (endpointBound J u v C hc hu hv) hl

theorem heavyRatio (x y : ℝ) (hx : 0 < x) (hy : 0 < y) :
    1-x/y ≤ Real.log y - Real.log x := by
  have h := Real.log_le_sub_one_of_pos (div_pos hx hy)
  rw [Real.log_div hx.ne' hy.ne'] at h
  linarith

theorem paddedSum (u : ℕ → ℝ) (m : ℕ) (h : ∀ j, 0 < u j) :
    ∑ j ∈ range m, (1-u j / u (j+1)) ≤ Real.log (u m) - Real.log (u 0) := by
  induction m with
  | zero => simp
  | succ m ih =>
    rw [sum_range_succ]
    linarith [heavyRatio _ _ (h m) (h (m+1))]

theorem paddingRate (a b m x : ℝ) (hm : 0 < m) (ha : x ≤ b-a)
    (hb : 4*(b-a) ≤ m) : x/m ≤ 1/4 :=
  (div_le_iff₀ hm).mpr (by linarith)

theorem insideFirstClock (r d u : ℝ) (h : d ≤ r-u) : d+u ≤ r := by linarith

theorem outerClock (r d u : ℝ) (h : d ≤ r+u) : d-u ≤ r := by linarith

theorem highFrame (J : Finset ι) (s : ι → ℝ) (a C : ℝ) (ha : 0 ≤ a)
    (hs : ∀ i ∈ J, 1+a ≤ s i) (h : ∑ i ∈ J, (s i-1)^2 ≤ C) :
    (J.card : ℝ)*a^2 ≤ C := by
  have hd : ∀ i ∈ J, a^2 ≤ (s i-1)^2 := fun i hi =>
    pow_le_pow_left₀ ha (show a ≤ s i-1 by linarith [hs i hi]) 2
  simpa only [sum_const, nsmul_eq_mul] using (sum_le_sum hd).trans h

theorem highExcess (x : ℝ) : 1+x ≤ Real.exp x := by
  linarith [Real.add_one_le_exp x]

theorem liftProbability (J : Finset ι) (x : ι → ℝ) (t : ℝ)
    (ht : t ≠ 0) (h : ∑ i ∈ J, x i = t) :
    ∑ i ∈ J, x i / t = 1 := by
  rw [← sum_div, h, div_self ht]

theorem liftedSquare (J : Finset ι) (p : ι → ℝ) (u : ℝ)
    (h : ∑ i ∈ J, p i = 1) :
    (∑ i ∈ J, p i*u^2) = u^2 := by rw [← sum_mul, h, one_mul]

theorem doubleLift (J : Finset ι) (L : Finset κ) (p : ι → ℝ) (q : κ → ℝ) (x : ℝ)
    (hp : ∑ i ∈ J, p i = 1) (hq : ∑ j ∈ L, q j = 1) :
    (∑ i ∈ J, ∑ j ∈ L, p i*q j*x) = x := by
  simp only [← sum_mul, ← mul_sum, hq, mul_one, hp, one_mul]

theorem liftedPair (p q x u v : ℝ) :
    (p*u)*(p*q*x)*(q*v) = (p^2*u)*x*(q^2*v) := by ring

theorem twoSidesSquare (x y l z : ℝ)
    (h : |z| ≤ l*x*y) : z^2 ≤ l^2*x^2*y^2 := by
  rw [← mul_pow, ← mul_pow]
  exact sq_le_sq.mpr (h.trans (le_abs_self _))

theorem sideProductMass (J : Finset ι) (L : Finset κ) (u : ι → ℝ)
    (v : κ → ℝ) (t : ℝ) :
    (∑ i ∈ J, ∑ j ∈ L, t^2*(u i)^2*(v j)^2)
        = t^2*(∑ i ∈ J, (u i)^2)*(∑ j ∈ L, (v j)^2) := by
  simp only [← mul_sum, ← sum_mul]

theorem localizedGram (J : Finset ι) (L : Finset κ) (A : ι → κ → ℝ)
    (overlap : ι → ι → ℝ) (C D : ℝ) (hd : 0 ≤ D)
    (ht : (∑ i ∈ J, ∑ l ∈ L, (A i l)^2) ≤ C)
    (hs : ∀ i ∈ J, (∑ j ∈ J, overlap i j) ≤ D)
    (h : ∀ i ∈ J, ∀ j ∈ J, (∑ l ∈ L, A i l*A j l)^2 ≤
        (∑ l ∈ L, (A i l)^2)*overlap i j) :
    (∑ i ∈ J, ∑ j ∈ J, (∑ l ∈ L, A i l*A j l)^2) ≤ C*D := by
  refine le_trans ?_ (mul_le_mul_of_nonneg_right ht hd)
  rw [sum_mul]
  apply sum_le_sum
  intro i hi
  refine (sum_le_sum (h i hi)).trans ?_
  rw [← mul_sum]
  exact mul_le_mul_of_nonneg_left (hs i hi) (sum_nonneg fun _ _ => sq_nonneg _)

theorem sparseGram (J : Finset ι) (L : Finset κ) (A : ι → κ → ℝ)
    (connected : ι → ι → Prop) [DecidableRel connected] (C D : ℝ) (hd : 0 ≤ D)
    (ht : (∑ i ∈ J, ∑ l ∈ L, (A i l)^2) ≤ C)
    (hl : ∀ i ∈ J, (∑ j ∈ J, if connected i j then ∑ l ∈ L, (A j l)^2 else 0) ≤ D)
    (hz : ∀ i ∈ J, ∀ j ∈ J, ¬ connected i j → (∑ l ∈ L, A i l*A j l) = 0) :
    (∑ i ∈ J, ∑ j ∈ J, (∑ l ∈ L, A i l*A j l)^2) ≤ C*D := by
  refine localizedGram J L A (fun i j => if connected i j then ∑ l ∈ L, (A j l)^2 else 0)
    C D hd ht hl ?_
  intro i hi j hj
  by_cases hc : connected i j
  · rw [if_pos hc]
    exact sum_mul_sq_le_sq_mul_sq L (A i) (A j)
  · rw [if_neg hc, hz i hi j hj hc]
    simp

theorem fourthScaling (p x b : ℝ) (hp : 1 ≤ p) (hx : p^12*x^4 ≤ b^4)
    (hb : 0 ≤ b) : p^2*x ≤ b := by
  have hy : 0 ≤ p := by linarith
  have hq : p^8 ≤ p^12 := pow_le_pow_right₀ hp (by decide)
  have hr : (p^2*x)^4 ≤ b^4 := by
    rw [mul_pow, ← pow_mul]
    exact (mul_le_mul_of_nonneg_right hq (by positivity : 0 ≤ x^4)).trans hx
  exact le_of_not_gt (fun hh =>
    (not_lt_of_ge hr) (pow_lt_pow_left₀ hh hb (by decide)))

end Local

section Graph
variable {ι κ : Type*}

theorem twoReports (x y t : ℝ) (h : x ≤ t/2) (h' : y ≤ t/2) :
    x+y ≤ t := by linarith

theorem invariantSelection (a b r : ℝ) (h : a ≥ 1/2) (h' : b > 3/4)
    (hr : a+b-1 ≤ r) : 0 < r := by linarith

theorem reportRadius (x y z r : ℝ) (hx : x ≤ 4*r) (hy : y ≤ 2*r) (hz : z ≤ x+y) :
    z ≤ 6*r := by linarith

theorem posteriorMass (I : Finset ι) (J : Finset κ)
    (b : ι → κ → ℝ) (m : κ → ℝ) (i : ι)
    (hb : ∀ t ∈ J, (∑ j ∈ I, b j t) = 1)
    (hi : ∑ t ∈ J, b i t * m t = 1) :
    (∑ j ∈ I, ∑ t ∈ J, b i t * b j t * m t) = 1 := by
  rw [sum_comm]
  rw [← hi]
  refine sum_congr rfl fun t ht => ?_
  rw [← sum_mul, ← mul_sum, hb t ht, mul_one]

theorem posteriorSymmetric (J : Finset κ)
    (b : ι → κ → ℝ) (m : κ → ℝ) (i j : ι) :
    (∑ t ∈ J, b i t * b j t * m t) = ∑ t ∈ J, b j t * b i t * m t := by
  refine sum_congr rfl fun _ _ => ?_
  ring

theorem posteriorCut (I L : Finset ι) (J : Finset κ)
    (b : ι → κ → ℝ) (m x : κ → ℝ)
    (hb : ∀ t ∈ J, (∑ i ∈ I, b i t) = x t)
    (hl : ∀ t ∈ J, (∑ j ∈ L, b j t) = 1-x t) :
    (∑ i ∈ I, ∑ j ∈ L, ∑ t ∈ J, b i t * b j t * m t)
      = ∑ t ∈ J, x t * (1-x t) * m t := by
  simp_rw [sum_comm (s := L) (t := J)]
  rw [sum_comm]
  refine sum_congr rfl fun t ht => ?_
  simp only [← sum_mul, ← mul_sum, hb t ht, hl t ht]

theorem binaryLoss (x : ℝ) (hx : 0 ≤ x) (hx' : x ≤ 1) :
    x*(1-x) ≤ min x (1-x) ∧ min x (1-x) ≤ 2*x*(1-x) := by
  constructor
  · exact le_min (by nlinarith) (by nlinarith)
  · rcases le_total x (1-x) with hl|hl
    · rw [min_eq_left hl]
      nlinarith
    · rw [min_eq_right hl]
      nlinarith

theorem classifierLoss (J : Finset κ) (x m : κ → ℝ)
    (hx : ∀ t ∈ J, 0 ≤ x t) (hy : ∀ t ∈ J, x t ≤ 1)
    (hm : ∀ t ∈ J, 0 ≤ m t) :
    (∑ t ∈ J, min (x t) (1-x t) * m t) ≤ 2*∑ t ∈ J, x t * (1-x t) * m t := by
  rw [mul_sum]
  refine sum_le_sum fun t ht => ?_
  rw [← mul_assoc, ← mul_assoc]
  exact mul_le_mul_of_nonneg_right (binaryLoss _ (hx t ht) (hy t ht)).2 (hm t ht)

theorem pairUnion (I : Finset ι) (b bad : ι → ℝ)
    (hb : ∑ i ∈ I, b i = 1) :
    (∑ i ∈ I, ∑ j ∈ I, (bad i + bad j)* (b i * b j))
     = 2*∑ i ∈ I, bad i * b i := by
  have ha : ∀ i j, (bad i + bad j)* (b i * b j) =
      bad i*b i*b j + b i*(bad j*b j) := by intros; ring
  simp only [ha, sum_add_distrib, ← mul_sum, ← sum_mul, hb, one_mul, mul_one]
  ring

theorem oneArmMismatch (x y p z : ℝ) (h : x ≤ 2*y) (hz : z ≤ 2*x+2*p) :
    z ≤ 4*y+2*p := by linarith

theorem squaredFailure (a b : ℝ) (ha : 0 ≤ a) (ha' : a ≤ 1) :
    (a+b)^2 ≤ 2*a+2*b^2 := by nlinarith [sq_nonneg (a-b)]

theorem initialWeightedLoss (I : Finset ι) (w r : ι → ℝ) (u v : ℝ)
    (hu : ∑ i ∈ I, (w i)^2 ≤ u) (hv : ∑ i ∈ I, (r i)^2 ≤ v)
    (hu' : 0 ≤ u) : (∑ i ∈ I, w i*r i)^2 ≤ u*v := by
  exact (sum_mul_sq_le_sq_mul_sq I w r).trans
    (mul_le_mul hu hv (sum_nonneg fun _ _ => sq_nonneg _) hu')

theorem retainedTerm (n x : ℝ) (hn : 1/2 ≤ n) (hx : 0 ≤ x) :
    x ≤ 4*(n^2*x) := by
  nlinarith only [mul_le_mul_of_nonneg_right
    (pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 1/2) hn 2) hx]

theorem extendCut (a c v K : ℝ) (ha : a ≤ 1) (hv : 0 ≤ v) (hk : 0 < K)
    (h : c ≤ K → a ≤ v) (hc : 0 ≤ c) : a ≤ v+c/K := by
  rcases le_total c K with hh|hh
  · exact (h hh).trans (le_add_of_nonneg_right (div_nonneg hc hk.le))
  · linarith [(le_div_iff₀ hk).mpr (show 1*K ≤ c by linarith)]

theorem cutToFlow (a sigma err cost : ℝ) (h : sigma-a ≤ err+cost) :
    sigma-err ≤ a+cost := by linarith

theorem sourceCut (x sigma : ℝ) (h : sigma ≤ 1) (hx : 2 ≤ x) :
    sigma < x := by linarith

theorem truncatedCost (a c K E : ℝ) (hk : 0 < K) (h : a-c ≤ E) :
    a/K-c/K ≤ E/K := by rw [← sub_div]; exact div_le_div_of_nonneg_right h hk.le

theorem residualFlow (f sigma err cut : ℝ) (he : err ≤ sigma/16)
    (hc : cut ≤ sigma/16) (h : sigma-err-cut ≤ f) : 7*sigma/8 ≤ f := by linarith

theorem pathStep (x y a d : ℝ) (hx : x ≤ a) (h : y-x ≤ d) : y ≤ a+d := by linarith

theorem shellCount (n t s K : ℝ) (hk : 0 < K)
    (hn : t ≤ n/K) (ht : 7*s/8 ≤ s/2+t) : 3*K*s/8 ≤ n := by
  have h := (le_div_iff₀ hk).mp hn
  nlinarith only [h, mul_le_mul_of_nonneg_right ht hk.le]

theorem listLoss (s z x : ℝ) (hs : 0 ≤ s) (hz : 7*s/8 ≤ z) (hx : x ≤ s/16) :
    3*s/4 ≤ z-x := by linarith

theorem smallExcessSum (I : Finset ι) (d : ι → ℝ) (a C : ℝ)
    (hs : ∑ i ∈ I, (d i+a/2)^2 ≤ C) :
    a*(∑ i ∈ I, d i) ≤ C := by
  rw [mul_sum]
  refine le_trans (sum_le_sum ?_) hs
  intro i hi
  nlinarith [sq_nonneg (d i), sq_nonneg a]

theorem positiveExcess (s x q d : ℝ) (hs : 1+d < s) (h : s ≤ x)
    (hx : x ≤ 1+d/2+q) : d/2 < q := by linarith

theorem squareTrace (s q d mass : ℝ) (hq : d/2 < q) (hm : s^2*q ≤ mass) :
    d/2*s^2 ≤ mass := by nlinarith only [mul_le_mul_of_nonneg_left hq.le (sq_nonneg s), hm]

theorem hotDirection (I : Finset ι) (d u : ι → ℝ) (a C : ℝ)
    (ha : 0 < a) (hc : 0 < C)
    (h : a/2 ≤ ∑ i ∈ I, d i * u i) (hd : ∀ i ∈ I, 0 ≤ d i)
    (hs : a*(∑ i ∈ I, d i) ≤ C) : ∃ i ∈ I, a^2/(4*C) < u i := by
  by_contra! hx
  have hy : (∑ i ∈ I, d i * u i) ≤ (∑ i ∈ I, d i)*(a^2/(4*C)) := by
    rw [sum_mul]
    exact sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (hx i hi) (hd i hi)
  have hz := h.trans hy
  rw [← mul_div_assoc, le_div_iff₀ (by positivity : 0 < 4*C)] at hz
  nlinarith only [hz, mul_le_mul_of_nonneg_left hs ha.le, mul_pos ha hc]

end Graph

section Packing
variable {ι κ : Type*}

theorem residualSamples (f s x : ℝ) (hf : 7*s/8 ≤ f) (hx : x ≤ s/16) :
    13*s/16 ≤ f-x := by linarith

theorem sampleHitProduct (n : ℕ) (x : ℝ) (hu : x ≤ 1) :
    (1-x)^n * (1+n*x) ≤ 1 := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [pow_succ, Nat.cast_succ, mul_assoc]
    refine le_trans ?_ ih
    refine mul_le_mul_of_nonneg_left ?_ (pow_nonneg (by linarith) _)
    nlinarith [mul_nonneg (by positivity : 0 ≤ (n:ℝ)) (sq_nonneg x)]

theorem sampleHit (n : ℕ) (x : ℝ) (hx : 0 ≤ x) (hu : x ≤ 1) :
    n*x/(1+n*x) ≤ 1-(1-x)^n := by
  rw [div_le_iff₀ (by positivity : 0 < 1+n*x)]
  linarith [sampleHitProduct n x hu]

theorem halfHit (n : ℕ) (x : ℝ) (hx : 0 ≤ x) (hu : x ≤ 1)
    (h : 1 ≤ n*x) : 1/2 ≤ 1-(1-x)^n := by
  refine le_trans ?_ (sampleHit n x hx hu)
  rw [le_div_iff₀ (by positivity : 0 < 1+n*x)]
  linarith

theorem smallHit (n : ℕ) (x : ℝ) (hx : 0 ≤ x) (hu : x ≤ 1)
    (h : n*x ≤ 1) : n*x/2 ≤ 1-(1-x)^n := by
  refine le_trans ?_ (sampleHit n x hx hu)
  rw [le_div_iff₀ (by positivity : 0 < 1+n*x)]
  have hm : 0 ≤ n*x := by positivity
  nlinarith [mul_le_mul_of_nonneg_right h hm]

theorem coveredMass (J : Finset ι) (m y : ι → ℝ) (s : ℝ)
    (hm : ∀ i ∈ J, 0 ≤ m i) (hy : ∀ i ∈ J, 1/2 ≤ y i)
    (hs : (∑ i ∈ J, m i*y i) ≤ s/32) :
    (∑ i ∈ J, m i) ≤ s/16 := by
  have ha : (∑ i ∈ J, m i)*(1/2) ≤ s/32 := by
    rw [sum_mul]
    exact le_trans (sum_le_sum fun i hi => mul_le_mul_of_nonneg_left
      (hy i hi) (hm i hi)) hs
  linarith

theorem selectGroup (J : Finset ι) (a b : ι → ℝ) (s : ℝ)
    (hs : 0 < s) (ha : 13*s/16 ≤ ∑ i ∈ J, a i) (hb : (∑ i ∈ J, b i) ≤ s/16) :
    ∃ i ∈ J, 2*b i < a i := by
  by_contra! hx
  have h := sum_le_sum hx
  rw [← mul_sum] at h
  linarith

theorem renormalizeSparse (x m v : ℝ)
    (hm : 0 < m) (hv : 1/2 < v) (hx : x < 1/m) :
    x/v < 2/m := by
  rw [div_lt_iff₀ (by linarith : 0 < v), div_mul_eq_mul_div]
  exact hx.trans ((div_lt_div_iff_of_pos_right hm).mpr (by linarith))

theorem avoidArrows (n m : ℝ) (hm : 0 < m) (hn : 0 ≤ n)
    (hs : 16*n^2 ≤ m) : n*(n-1)*(2/m) < 1 := by
  rw [← mul_div_assoc, div_lt_iff₀ hm]
  nlinarith

theorem disjointCounterpart (x y s : ℝ) (h : y < x/2) (hx : s/16 ≤ x) :
    s/32 < x-y := by linarith

theorem jointLog (h a b t : ℝ) (ha : t/40 < a) (hb : b ≤ t/80)
    (hc : h = a-b) : t/80 < h := by linarith

theorem tvFromEvent (m n x : ℝ) (h : n ≤ x*m) :
    (1-x)*m ≤ m-n := by linarith

theorem packedDistance (s b : ℝ) (hs : 0 < s) (hb : b ≤ s/128) (hb' : b ≤ 1/4) :
    s/64 ≤ (1-b)*(s/32-b) := by
  nlinarith only [mul_le_mul (show (3:ℝ)/4 ≤ 1-b by linarith)
    (show 3*s/128 ≤ s/32-b by linarith) (by positivity) (by linarith : 0 ≤ 1-b), hs]

theorem onlineNormalize (J : Finset ι) (w q : ι → ℝ) (u : ℝ)
    (hw : ∑ i ∈ J, w i = 1) (hu : u ≠ 0)
    (hq : ∑ i ∈ J, w i*q i = u) :
    (∑ i ∈ J, w i / 2 * (1 + q i / u)) = 1 := by
  have h : ∀ i, w i / 2 * (1 + q i / u) = (w i + w i*q i/u)/2 := by
    intro i
    ring
  simp only [h, ← sum_div, sum_add_distrib, hw, hq, div_self hu]
  norm_num

theorem onlineFloor (w q u : ℝ) (hw : 0 ≤ w) (hq : 0 ≤ q) (hu : 0 < u) :
    w/2 ≤ w/2*(1+q/u) := by
  linarith [mul_nonneg hw (div_nonneg hq hu.le)]

theorem onlineHit (x y v z t : ℝ) (hx : t/5 ≤ x-y)
    (hv : x-v ≤ t/10) (hz : v-z ≤ t/40) : 3*t/40 ≤ z-y := by linarith

theorem onlineStep (w q u : ℝ) (hw : 0 < w) (hq : 0 < q) (hu : 0 < u) :
    Real.log w - Real.log 2 + (Real.log q - Real.log u) ≤
      Real.log (w/2*(1+q/u)) := by
  rw [← Real.log_div hw.ne' (by norm_num), ← Real.log_div hq.ne' hu.ne',
      ← Real.log_mul (by positivity) (by positivity)]
  exact Real.log_le_log (by positivity) (mul_le_mul_of_nonneg_left
    (by linarith) (by positivity))

theorem onlineTelescope (n : ℕ) (a hit : ℕ → ℝ) (c t : ℝ)
    (h : ∀ i, a i - c + hit i*t ≤ a (i+1)) :
    a 0 - n*c + (∑ i ∈ range n, hit i)*t ≤ a n := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ, Nat.cast_succ]
    linarith [h n]

theorem onlineCount (a b m c n hit t : ℝ)
    (h : a-n*c+hit*(3*t/40) ≤ b)
    (ha : a = -m) (hb : b ≤ 0) :
    3*t/40*hit ≤ m+n*c := by linarith

theorem onlineTail (m c n hit t a : ℝ)
    (h : 3*t/40*hit ≤ m+n*c) (hm : m ≤ a*t/20)
    (hc : n*c < a*t/40) (ht : 0 < t) : hit < a := by
  by_contra! hz
  nlinarith only [mul_le_mul_of_nonneg_right hz ht.le, h, hm, hc]

theorem diluteScale (x u : ℝ) (hx : 0 < x) (hu : 0 < u) (h : x ≤ u) :
    x ≤ u / (1+Real.log (u/x)) := by
  have hl := Real.log_nonneg (show 1 ≤ u/x by
    rw [le_div_iff₀ hx]; linarith)
  rw [le_div_iff₀ (by linarith : 0 < 1+Real.log (u/x))]
  have hr : 1+Real.log (u/x) ≤ u/x := by
    linarith [Real.log_le_sub_one_of_pos (div_pos hu hx)]
  linarith [(le_div_iff₀ hx).mp hr]

theorem denseScale (x u : ℝ) (h : u ≤ x) : x+u ≤ 2*x := by linarith

theorem chainCut (x n : ℝ) (hn : n ≠ 0) : n^2*(x/(2*n)) = n*x/2 := by
  field_simp

theorem highSingleBall (x : ℝ) (p : ℕ) :
    1+((1+x)^p-1) = (1+x)^p := by ring

theorem thermalDifference (u v m n : ℝ) :
    (m*u+n*v)*(m*u^3+n*v^3)-(m*u^2+n*v^2)^2 = m*n*u*v*(u-v)^2 := by ring

theorem independentFlux : ((4:ℝ)/3)^3 = 64/27 := by norm_num

end Packing

section Training
variable {ι κ : Type*}

theorem gridScale (c h s w a b n : ℝ) (ha : a*(2*h) = w)
    (hb : b*(8*n*h) = w) (hh : 0 < h) (hc : c*s*w ≥ 2*h) :
    4*n*b = a ∧ 1 ≤ c*s*a := by
  constructor
  · apply mul_right_cancel₀ (show 2*h ≠ 0 by positivity)
    linarith
  · have h₁ : (2*h)*1 ≤ (2*h)*(c*s*a) := by
      calc
        _ ≤ c*s*w := by linarith
        _ = _ := by rw [← ha]; ring
    exact (mul_le_mul_iff_right₀ (show 0 < 2*h by positivity)).mp h₁

theorem fixedSpectralCharge (a b c s : ℝ) (ha : a ≤ c*s/2) (hb : b ≤ c*s/2) :
    a+b ≤ c*s := by linarith

theorem varianceFromCenter (f y c : ℝ) :
    (f-y)^2 = (f-c)^2-2*(f-y)*(y-c)-(y-c)^2 := by ring

theorem tiltMean (J : Finset ι) (p x f : ι → ℝ) (u : ℝ)
    (hp : ∀ i ∈ J, 0 ≤ p i) (ho : ∑ i ∈ J, p i = 1)
    (hz : ∑ i ∈ J, p i*x i = 0)
    (ht : ∀ i ∈ J, f i ≤ 1+u*x i+2*u^2*x i^2) :
    (∑ i ∈ J, p i*f i) ≤ 1+2*u^2*∑ i ∈ J, p i*x i^2 := by
  have h : ∀ i ∈ J, p i*f i ≤ p i + u*(p i*x i)+2*u^2*(p i*x i^2) := by
    intro i hi
    linarith [mul_le_mul_of_nonneg_left (ht i hi) (hp i hi)]
  refine (sum_le_sum h).trans ?_
  simp only [sum_add_distrib, ← mul_sum, ho, hz, mul_zero, add_zero, le_refl]

theorem tiltDeviation (J : Finset ι) (p x f : ι → ℝ) (u : ℝ)
    (hp : ∀ i ∈ J, 0 ≤ p i)
    (ht : ∀ i ∈ J, (f i-1)^2 ≤ 4*u^2*x i^2) :
    (∑ i ∈ J, p i*(f i-1)^2) ≤ 4*u^2*∑ i ∈ J, p i*x i^2 := by
  rw [mul_sum]
  refine sum_le_sum fun i hi => ?_
  linarith [mul_le_mul_of_nonneg_left (ht i hi) (hp i hi)]

theorem tiltCross (z x y : ℝ) : 4*z*x*y ≤ 8*z^2*x^2+y^2/2 := by
  nlinarith only [sq_nonneg (4*z*x-y)]

theorem twoBlocks (z x y : ℝ) :
    (1+2*z^2)*x^2+4*z*x*y+y^2/4 ≤ (1+10*z^2)*(x^2+y^2) := by
  nlinarith only [tiltCross z x y, sq_nonneg y, sq_nonneg (z*y)]

theorem oneStepFactor (u v b : ℝ) :
    Real.exp b * (1+10*u^2*v) ≤ Real.exp (b+10*u^2*v) := by
  rw [Real.exp_add]
  exact mul_le_mul_of_nonneg_left (highExcess _) (Real.exp_pos _).le

theorem halfIteration (A : ℕ → ℝ) (n : ℕ) (q d : ℝ)
    (hq : 0 ≤ q) (hu : q ≤ 1) (hd : 0 ≤ d)
    (h₀ : A 0 ≤ 1) (hs : ∀ k, A (k+1) ≤ q*A k+d) :
    A n ≤ q^n+n*d := by
  induction n with
  | zero => simpa using h₀
  | succ n ih =>
    refine (hs n).trans ?_
    rw [Nat.cast_succ, pow_succ]
    nlinarith only [mul_le_mul_of_nonneg_left ih hq,
      mul_le_mul_of_nonneg_right hu (by positivity : 0 ≤ (n:ℝ)*d)]

theorem additiveOpen (x y : ℝ) (hx : x ≤ 1) (hy : 0 ≤ y) :
    (x+y)^2 ≤ x^2+2*y+y^2 := by nlinarith

theorem maskAbsolute (x y z : ℝ) (h : y ≤ x) : |x-z| ≤ x-z+2*|y-z| := by
  rw [abs_le]
  constructor <;> linarith [abs_nonneg (y-z), neg_le_abs (y-z)]

theorem discriminationMean (x y : ℝ) :
    x*((x-y)/(x+y))-y*((x-y)/(x+y)) = (x-y)^2/(x+y) := by
  rw [← sub_mul, ← mul_div_assoc, sq]

theorem discriminationLow (x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    (x-y)^2*(x^2+y^2) ≤ (x^2-y^2)^2 := by
  nlinarith only [mul_nonneg (mul_nonneg hx hy) (sq_nonneg (x-y))]

theorem discriminationHigh (x y : ℝ) :
    (x^2-y^2)^2 ≤ 2*(x-y)^2*(x^2+y^2) := by
  nlinarith only [sq_nonneg ((x-y)^2)]

theorem midpointSafe (b r : ℝ) (hr : 0 ≤ r) (hb : 16*r ≤ b) :
    r*(2*b+r) ≤ b^2/4 ∧ (b+r)^2 ≤ 2*b^2 := by
  constructor <;> nlinarith [mul_nonneg hr (sub_nonneg.mpr hb)]

theorem midpointGap (p q x b : ℝ) (h : p-q = b) (hx : p-x ≤ b/4) :
    b/4 ≤ x-(p+q)/2 := by linarith

theorem badGroups (b x : ℝ) (h : b/4 ≤ b/8+2*x) : b/16 ≤ x := by linarith

theorem varianceTail (c u v b : ℝ) (hu : 0 ≤ u) (hc : 0 ≤ c)
    (h : c*u ≤ 1/32) (hv : v ≤ 2*b) (hb : 0 ≤ b) :
    c*u^2*v-u*b/8 ≤ -u*b/16 := by
  nlinarith only [mul_le_mul_of_nonneg_left hv (by positivity : 0 ≤ c*u^2),
    mul_le_mul_of_nonneg_right h (by positivity : 0 ≤ u*b)]

theorem acceptDistance (r t d : ℝ) (hr : 0 ≤ r) (ht : 0 ≤ t)
    (h : d ≤ max (16*r) t) : r+d ≤ 17*r+t := by
  rcases le_total (16*r) t with hh|hh
  · rw [max_eq_right hh] at h
    linarith
  · rw [max_eq_left hh] at h
    linarith

theorem carryAccuracy (x y r t : ℝ) (hx : x ≤ 18*r) (h : y ≤ 17*x+t)
    (hr : 18*r ≤ t) : y ≤ 18*t := by linarith

theorem majorityDistance (x y z r : ℝ) (hx : x ≤ 2*r) (hy : y ≤ r)
    (h : z ≤ x+y) : z ≤ 3*r := by linarith

theorem tailMarginal (x y t : ℝ) (hx : t/40 < x) (hy : y ≤ t/80) :
    t/80 < x-y := by linarith

theorem hellingerTail (x y a : ℝ) (h : y ≤ a*x) (ha : a ≤ 1) (hx : 0 ≤ x) :
    (1-a)^2*x^2 ≤ (x-y)^2 := by
  rw [← mul_pow]
  exact pow_le_pow_left₀ (mul_nonneg (by linarith) hx) (by linarith) _

theorem outsideDetection (p e d : ℝ) (h : e ≤ p+3*d) (he : 4*d < e) :
    d < p := by linarith

theorem badStageCount (n e s : ℝ) (h : n*e ≤ s) (he : 0 < e) :
    n ≤ s/e := (le_div_iff₀ he).mpr h

theorem inputMass (I : Finset ι) (p w : ι → ℝ) (B t : ℝ)
    (hw : ∀ i ∈ I, 0 ≤ w i) (hp : ∀ i ∈ I, 0 ≤ p i)
    (hs : (∑ i ∈ I, w i * p i) = B) (hb : 0 < B) :
    t*(∑ i ∈ I, if t*B < p i then w i else 0) ≤ 1 := by
  apply le_of_mul_le_mul_right _ hb
  rw [one_mul, mul_sum, sum_mul]
  refine le_trans ?_ hs.le
  refine sum_le_sum fun i hi => ?_
  split
  · next h =>
      linarith [mul_le_mul_of_nonneg_left h.le (hw i hi)]
  · simp only [mul_zero, zero_mul]
    exact mul_nonneg (hw i hi) (hp i hi)

theorem averageCharge (I : Finset ι) (J : Finset κ) (w : ι → ℝ) (r : ι → κ → ℝ) (t : ℝ)
    (h : ∀ j ∈ J, t*(∑ i ∈ I, w i*r i j) ≤ 1) :
    t*(∑ i ∈ I, w i*(∑ j ∈ J, r i j)) ≤ (J.card : ℝ) := by
  simp_rw [mul_sum]
  rw [sum_comm]
  simpa only [mul_sum, sum_const, nsmul_eq_mul, mul_one] using sum_le_sum h

theorem updateDenominator (I : Finset ι) (w r : ι → ℝ) (t : ℝ)
    (hw : (∑ i ∈ I, w i) = 1) (hr : t*(∑ i ∈ I, w i*r i) ≤ 1) :
    (∑ i ∈ I, w i*(1+t*r i)) ≤ 2 := by
  have h : ∀ i, w i*(1+t*r i) = w i + t*(w i*r i) := by intro i; ring
  simp only [h, sum_add_distrib, ← mul_sum, hw]
  linarith

theorem updateFloor (w f c : ℝ) (hw : 0 ≤ w) (hf : 1 ≤ f)
    (hc : 0 < c) (h : c ≤ 2) : w/2 ≤ w*f/c := by
  rw [le_div_iff₀ hc]
  nlinarith

theorem stepThreshold (w a y r c : ℝ) (hw : 0 ≤ w) (ha : 0 ≤ a)
    (hr : y/4 ≤ r) (hc : 0 < c) (h : c ≤ 2) (hy : 0 ≤ y) :
    w*(a*y/8) ≤ w*(1+a*r)/c := by
  rw [le_div_iff₀ hc]
  nlinarith only [hw, mul_le_mul_of_nonneg_left hr (by positivity : 0 ≤ w*a),
      mul_le_mul_of_nonneg_left h (by positivity : 0 ≤ w*a*y)]

theorem impossiblePosterior (m s t hit z : ℝ)
    (h : -s + hit*(t/100)-m*z ≤ 0)
    (hs : s+m*z < m*t/200) (ht : 0 < t) : hit < m/2 := by
  by_contra! hh
  nlinarith only [hs, h, mul_le_mul_of_nonneg_right hh ht.le]

theorem blockSignal (e y b bad gap : ℝ) (h : y < e) (he : e-y/4-b ≤ bad)
    (hg : bad-gap ≤ b) (hb : b ≤ y/8) : y/2 < gap := by linarith

theorem signalIndicator (x : ℝ) : x*(1-x) ≤ x := by nlinarith [sq_nonneg x]

theorem blockFailure (x y θ : ℝ) (h : x < y/4) (ht : y/2 ≤ θ) :
    x-θ < -θ/2 := by linarith

theorem trainingUnion (m : ℕ) :
    (2:ℝ)^(2*m)*(1/100)^m = (1/25)^m := by
  rw [pow_mul, ← mul_pow]
  norm_num

theorem heldOutBound (p n y e : ℝ) (h : n*(y/4) ≤ p) (hy : 0 < y) (he : p ≤ e) :
    n ≤ 4*e/y := (le_div_iff₀ hy).mpr (by linarith)

theorem pooledRisk (J : Finset ι) (w p bad : ι → ℝ) (y e : ℝ)
    (hw : (∑ i ∈ J, w i) = 1) (hw' : ∀ i ∈ J, 0 ≤ w i)
    (h : ∀ i ∈ J, p i ≤ y + bad i)
    (he : (∑ i ∈ J, w i*bad i) ≤ e) :
    (∑ i ∈ J, w i*p i) ≤ y+e := by
  refine le_trans (sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (h i hi) (hw' i hi)) ?_
  simp only [mul_add, sum_add_distrib, ← sum_mul, hw, one_mul]
  exact add_le_add_right he _

end Training

section CoupledNorm

theorem pairedYoung (x y z : ℝ) :
    (1+2*z^2)*x*y ≤ (1+2*z^2)*(x^2+y^2)/2 := by
  nlinarith only [mul_nonneg (show 0 ≤ 1+2*z^2 by positivity) (sq_nonneg (x-y))]

theorem pairedCross (x y z : ℝ) :
    2*z*x*y ≤ 4*z^2*x^2+y^2/4 := by
  nlinarith only [sq_nonneg (4*z*x-y)]

theorem coupledEnergy (x y u v z : ℝ) :
    u*((1+2*z^2)*x+2*z*y)+v*(2*z*x+y/4)
       ≤ (1+10*z^2)*(x^2+y^2+u^2+v^2)/2 := by
  nlinarith only [pairedYoung x u z, pairedCross x v z, pairedCross u y z,
       sq_nonneg (y-v), sq_nonneg y, sq_nonneg v, sq_nonneg (z*y), sq_nonneg (z*v)]

theorem coupledBound (x y u v z : ℝ)
    (hu : 0 ≤ u) (hv : 0 ≤ v)
    (hu' : u ≤ (1+2*z^2)*x+2*z*y)
    (hv' : v ≤ 2*z*x+y/4) :
    u^2+v^2 ≤ (1+10*z^2)^2*(x^2+y^2) := by
  let l := 1+10*z^2
  have hl : 0 < l := by unfold l; positivity
  have hc : u*((1+2*z^2)*(l*x)+2*z*(l*y))+v*(2*z*(l*x)+(l*y)/4)
     ≤ l*((l*x)^2+(l*y)^2+u^2+v^2)/2 := coupledEnergy (l*x) (l*y) u v z
  have hd : l*(u^2+v^2) ≤ l*(l^2*(x^2+y^2)) := by
    nlinarith only [hc, mul_le_mul_of_nonneg_left hu' (by positivity : 0 ≤ l*u),
      mul_le_mul_of_nonneg_left hv' (by positivity : 0 ≤ l*v)]
  exact (mul_le_mul_iff_right₀ hl).mp hd

theorem coupledOriginal (x y u v z : ℝ) (hx : 0 ≤ x) (hz : 0 ≤ z)
    (hu : 0 ≤ u) (hv : 0 ≤ v)
    (hu' : u ≤ (1+2*z^2)*x+2*z*y)
    (hv' : v ≤ z*x/4+y/4) :
    u^2+v^2 ≤ (1+10*z^2)^2*(x^2+y^2) := by
  exact coupledBound x y u v z hu hv hu' (by nlinarith)

theorem exponentsTraining (v : ℝ) :
    (v^6)*(v^9)*(v^6)^2 = v^27 ∧ ((v^6)*(v^9))^2 = (v^6)^5 := by
  constructor <;> ring

theorem varianceBlockTail (c t v a : ℝ) (hv : 0 ≤ v) (ht : 0 ≤ t)
    (ha : a ≤ v) (hc : c*t ≤ 1/4) (hc' : 0 ≤ c) :
    -t*v/2+c*t^2*a ≤ -t*v/4 := by
  nlinarith only [mul_le_mul_of_nonneg_right hc (by positivity : 0 ≤ t*v),
       mul_le_mul_of_nonneg_left ha (by positivity : 0 ≤ c*t^2)]

end CoupledNorm

#print axioms bayesCollar
#print axioms sumCollar
#print axioms fourWindows
#print axioms conditionalArc
#print axioms fourToOne
#print axioms densityCharge
#print axioms squareConvex
#print axioms fourthConvex
#print axioms prefixPosterior
#print axioms listCharge
#print axioms trueRowSubstitution
#print axioms rightTrailExact
#print axioms suffixExact
#print axioms suffixForward
#print axioms leftTrailExact
#print axioms twoErrorsAllLengths
#print axioms gramError
#print axioms sleeveError
#print axioms absoluteCharge
#print axioms localSquareCost
#print axioms endpointBound
#print axioms disjointCells
#print axioms heavyRatio
#print axioms paddedSum
#print axioms paddingRate
#print axioms insideFirstClock
#print axioms outerClock
#print axioms highFrame
#print axioms highExcess
#print axioms liftProbability
#print axioms liftedSquare
#print axioms doubleLift
#print axioms liftedPair
#print axioms twoSidesSquare
#print axioms sideProductMass
#print axioms localizedGram
#print axioms sparseGram
#print axioms fourthScaling
#print axioms twoReports
#print axioms invariantSelection
#print axioms reportRadius
#print axioms posteriorMass
#print axioms posteriorSymmetric
#print axioms posteriorCut
#print axioms binaryLoss
#print axioms classifierLoss
#print axioms pairUnion
#print axioms oneArmMismatch
#print axioms squaredFailure
#print axioms initialWeightedLoss
#print axioms retainedTerm
#print axioms extendCut
#print axioms cutToFlow
#print axioms sourceCut
#print axioms truncatedCost
#print axioms residualFlow
#print axioms pathStep
#print axioms shellCount
#print axioms listLoss
#print axioms smallExcessSum
#print axioms positiveExcess
#print axioms squareTrace
#print axioms hotDirection
#print axioms residualSamples
#print axioms sampleHitProduct
#print axioms sampleHit
#print axioms halfHit
#print axioms smallHit
#print axioms coveredMass
#print axioms selectGroup
#print axioms renormalizeSparse
#print axioms avoidArrows
#print axioms disjointCounterpart
#print axioms jointLog
#print axioms tvFromEvent
#print axioms packedDistance
#print axioms onlineNormalize
#print axioms onlineFloor
#print axioms onlineHit
#print axioms onlineStep
#print axioms onlineTelescope
#print axioms onlineCount
#print axioms onlineTail
#print axioms diluteScale
#print axioms denseScale
#print axioms chainCut
#print axioms highSingleBall
#print axioms thermalDifference
#print axioms independentFlux
#print axioms gridScale
#print axioms fixedSpectralCharge
#print axioms varianceFromCenter
#print axioms tiltMean
#print axioms tiltDeviation
#print axioms tiltCross
#print axioms twoBlocks
#print axioms oneStepFactor
#print axioms halfIteration
#print axioms additiveOpen
#print axioms maskAbsolute
#print axioms discriminationMean
#print axioms discriminationLow
#print axioms discriminationHigh
#print axioms midpointSafe
#print axioms midpointGap
#print axioms badGroups
#print axioms varianceTail
#print axioms acceptDistance
#print axioms carryAccuracy
#print axioms majorityDistance
#print axioms tailMarginal
#print axioms hellingerTail
#print axioms outsideDetection
#print axioms badStageCount
#print axioms inputMass
#print axioms averageCharge
#print axioms updateDenominator
#print axioms updateFloor
#print axioms stepThreshold
#print axioms impossiblePosterior
#print axioms blockSignal
#print axioms signalIndicator
#print axioms blockFailure
#print axioms trainingUnion
#print axioms heldOutBound
#print axioms pooledRisk
#print axioms pairedYoung
#print axioms pairedCross
#print axioms coupledEnergy
#print axioms coupledBound
#print axioms coupledOriginal
#print axioms exponentsTraining
#print axioms varianceBlockTail

end Sieve198
