import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite sums. All reference measures need only have nonnegative weights.
   The row projection is specified by its reproducing equation and its budget. -/
noncomputable section
namespace Slab220

open Finset
variable {X Y : Type*} [Fintype X] [Fintype Y]

def mean (p : X → ℝ) (f : X → ℝ) : ℝ := ∑ x, p x * f x

theorem mean_congr (p f g : X → ℝ) (h : ∀ x, f x = g x) :
    mean p f = mean p g := by rw [funext h]

theorem mean_mono (p : X → ℝ) (hp : ∀ x, 0 ≤ p x)
    {f g : X → ℝ} (h : ∀ x, f x ≤ g x) : mean p f ≤ mean p g :=
  sum_le_sum fun x _ => mul_le_mul_of_nonneg_left (h x) (hp x)

theorem mean_pos (p : X → ℝ) (hp : ∀ x, 0 ≤ p x)
    {f : X → ℝ} (h : ∀ x, 0 ≤ f x) : 0 ≤ mean p f :=
  sum_nonneg fun x _ => mul_nonneg (hp x) (h x)

theorem mean_left (p : X → ℝ) (f : X → ℝ) (c : ℝ) :
    mean p (fun x => c * f x) = c * mean p f := by
  unfold mean
  rw [Finset.mul_sum]
  exact sum_congr rfl fun x _ => by ring

theorem mean_right (p : X → ℝ) (f : X → ℝ) (c : ℝ) :
    mean p (fun x => f x * c) = mean p f * c := by
  unfold mean
  rw [Finset.sum_mul]
  exact sum_congr rfl fun x _ => by ring

theorem mean_cross (p : X → ℝ) (q : Y → ℝ) (f : X → Y → ℝ) :
    mean p (fun x => mean q (f x)) = mean q (fun y => mean p (fun x => f x y)) := by
  unfold mean
  simp only [Finset.mul_sum]
  rw [Finset.sum_comm]
  exact sum_congr rfl fun _ _ => sum_congr rfl fun _ _ => by ring

theorem mean_prod (p : X → ℝ) (q : Y → ℝ) (f : X × Y → ℝ) :
    mean (fun z : X × Y => p z.1 * q z.2) f =
      mean p (fun x => mean q (fun y => f (x,y))) := by
  unfold mean
  rw [Fintype.sum_prod_type]
  simp only [Finset.mul_sum, mul_assoc]

theorem mean_cs (p f g : X → ℝ) (hp : ∀ x, 0 ≤ p x) :
    mean p (fun x => f x * g x) ^ 2 ≤
      mean p (fun x => f x ^ 2) * mean p (fun x => g x ^ 2) := by
  have h := sum_mul_sq_le_sq_mul_sq (univ : Finset X)
    (fun x => Real.sqrt (p x) * f x) (fun x => Real.sqrt (p x) * g x)
  have t (x : X) : Real.sqrt (p x) * f x * (Real.sqrt (p x) * g x) =
      p x * (f x * g x) := by
    rw [show Real.sqrt (p x)* f x * (Real.sqrt (p x) * g x) =
      (Real.sqrt (p x))^2 * (f x*g x) by ring, Real.sq_sqrt (hp x)]
  simpa only [t, mul_pow, Real.sq_sqrt (hp _), mean] using h

theorem mean_sq (p f : X → ℝ) (hp : ∀ x, 0 ≤ p x) (h : ∑ x, p x = 1) :
    mean p f ^ 2 ≤ mean p (fun x => f x ^ 2) := by
  simpa [mean, h] using mean_cs p f (fun _ => 1) hp

theorem pair_cs (p : X → ℝ) (q : Y → ℝ) (f g : X → Y → ℝ)
    (hp : ∀ x, 0 ≤ p x) (hq : ∀ y, 0 ≤ q y) :
    mean p (fun x => mean q (fun y => f x y * g x y)) ^ 2 ≤
      mean p (fun x => mean q (fun y => f x y ^ 2)) *
      mean p (fun x => mean q (fun y => g x y ^ 2)) := by
  have h := mean_cs (fun z : X × Y => p z.1 * q z.2)
    (fun z => f z.1 z.2) (fun z => g z.1 z.2) (fun _ => mul_nonneg (hp _) (hq _))
  simp only [mean_prod] at h
  exact h

theorem pair_sq (p : X → ℝ) (q : Y → ℝ) (f : X → Y → ℝ)
    (hp : ∀ x, 0 ≤ p x) (hq : ∀ y, 0 ≤ q y)
    (pu : ∑ x, p x = 1) (qu : ∑ y, q y = 1) :
    mean p (fun x => mean q (f x)) ^ 2 ≤
      mean p (fun x => mean q (fun y => f x y ^ 2)) :=
  (mean_sq p _ hp pu).trans (mean_mono p hp fun x => mean_sq q (f x) hq qu)

def mass (p : X → ℝ) (q : Y → ℝ) (L E : X → Y → ℝ) : ℝ :=
  mean p fun x => mean q fun y => E x y * L x y

def swap (L : X → Y → ℝ) (x : X) (y : Y) (u : X) (z : Y) : ℝ :=
  min (L x y * L u z) (L x z * L u y)

def fourth (p : X → ℝ) (q : Y → ℝ) (H : X → Y → X → Y → ℝ) : ℝ :=
  mean p fun x => mean q fun y => mean p fun u => mean q fun z => H x y u z

def acc (p : X → ℝ) (q : Y → ℝ) (L E : X → Y → ℝ) : ℝ :=
  fourth p q fun x y u z => E x y * swap L x y u z

def corr (q : Y → ℝ) (F G : X → Y → ℝ) (x u : X) : ℝ :=
  mean q fun y => F x y * G u y

def gram (p : X → ℝ) (q : Y → ℝ) (F G : X → Y → ℝ) : ℝ :=
  mean p fun x => mean p fun u => corr q F G x u ^ 2

theorem gram_pos (p : X → ℝ) (q : Y → ℝ) (F G : X → Y → ℝ)
    (hp : ∀ x, 0 ≤ p x) : 0 ≤ gram p q F G :=
  mean_pos p hp fun _ => mean_pos p hp fun _ => sq_nonneg _

theorem gram_expand (p : X → ℝ) (q : Y → ℝ) (F G : X → Y → ℝ) :
    gram p q F G = fourth p q
      (fun x y u z => (F x y * G u y) * (F x z * G u z)) := by
  unfold gram fourth corr
  apply mean_congr
  intro x
  rw [mean_cross q p]
  apply mean_congr
  intro u
  simp only [mean_left, mean_right, sq]

theorem gram_lower (p : X → ℝ) (q : Y → ℝ) (F : X → Y → ℝ)
    (hp : ∀ x, 0 ≤ p x) (hq : ∀ y, 0 ≤ q y)
    (pu : ∑ x, p x = 1) (qu : ∑ y, q y = 1) :
    mean p (fun x => mean q (F x)) ^ 4 ≤ gram p q F F := by
  have e : mean p (fun x => mean p (corr q F F x)) =
      mean q (fun y => mean p (fun x => F x y)^2) := by
    unfold corr
    simp_rw [mean_cross p q (fun u y => F _ y * F u y)]
    rw [mean_cross]
    apply mean_congr
    intro y
    simp only [mean_left, mean_right, sq]
  have h : mean p (fun x => mean q (F x)) ^ 2 ≤
      mean p (fun x => mean p (corr q F F x)) := by
    rw [e, mean_cross]
    exact mean_sq q _ hq qu
  rw [show 4 = 2 * 2 by decide, pow_mul]
  exact (pow_le_pow_left₀ (sq_nonneg _) h 2).trans (pair_sq p p _ hp hp pu pu)

theorem projection_trace (p : X → ℝ) (q : Y → ℝ) (F K : X → Y → ℝ) (P : X → X → ℝ)
    (repro : ∀ x y, mean p (fun u => P x u * K u y) = K x y) :
    mass p q K F = mean p fun x => mean p fun u => P x u * corr q F K x u := by
  unfold mass corr
  apply mean_congr
  intro x
  simp_rw [← mean_left q]
  rw [mean_cross p q]
  apply mean_congr
  intro y
  rw [← repro x y, ← mean_left]
  exact mean_congr _ _ _ fun u => by ring

theorem gram_rank (p : X → ℝ) (q : Y → ℝ) (F K : X → Y → ℝ) (P : X → X → ℝ)
    (hp : ∀ x, 0 ≤ p x) {R : ℝ}
    (repro : ∀ x y, mean p (fun u => P x u * K u y) = K x y)
    (budget : mean p (fun x => mean p fun u => P x u ^ 2) ≤ R) :
    mass p q K F ^ 2 ≤ R * gram p q F K := by
  rw [projection_trace _ _ _ _ _ repro]
  exact (pair_cs p p P (corr q F K) hp hp).trans
    (mul_le_mul_of_nonneg_right budget (gram_pos _ _ _ _ hp))

theorem fourth_mono (p : X → ℝ) (q : Y → ℝ)
    (hp : ∀ x, 0 ≤ p x) (hq : ∀ y, 0 ≤ q y)
    {F G : X → Y → X → Y → ℝ} (h : ∀ x y u z, F x y u z ≤ G x y u z) :
    fourth p q F ≤ fourth p q G :=
  mean_mono p hp fun x => mean_mono q hq fun y =>
    mean_mono p hp fun u => mean_mono q hq fun z => h x y u z

theorem fourth_scaled (p : X → ℝ) (q : Y → ℝ) (F : X → Y → X → Y → ℝ) (c : ℝ) :
    fourth p q (fun x y u z => c * F x y u z) = c * fourth p q F := by
  unfold fourth
  simp_rw [mean_left]

theorem mass_pos (p : X → ℝ) (q : Y → ℝ) (L E : X → Y → ℝ)
    (hp : ∀ x, 0 ≤ p x) (hq : ∀ y, 0 ≤ q y)
    (hL : ∀ x y, 0 ≤ L x y) (hE : ∀ x y, 0 ≤ E x y) :
    0 ≤ mass p q L E :=
  mean_pos p hp fun x => mean_pos q hq fun y => mul_nonneg (hE _ _) (hL x y)

theorem mass_mono (p : X → ℝ) (q : Y → ℝ) (E : X → Y → ℝ)
    (hp : ∀ x, 0 ≤ p x) (hq : ∀ y, 0 ≤ q y)
    {F G : X → Y → ℝ} (hE : ∀ x y, 0 ≤ E x y) (h : ∀ x y, F x y ≤ G x y) :
    mass p q F E ≤ mass p q G E :=
  mean_mono p hp fun x => mean_mono q hq fun y => mul_le_mul_of_nonneg_left (h x y) (hE _ _)

theorem mass_split (p : X → ℝ) (q : Y → ℝ) (L E A B : X → Y → ℝ)
    (h : ∀ x y, E x y = A x y + B x y) :
    mass p q L E = mass p q L A + mass p q L B := by
  simp only [mass, h, add_mul, mean, Finset.sum_add_distrib, mul_add]

omit [Fintype X] [Fintype Y] in
theorem swap_pos (L : X → Y → ℝ) (h : ∀ x y, 0 ≤ L x y) (x u : X) (y z : Y) :
    0 ≤ swap L x y u z :=
  le_min (mul_nonneg (h _ _) (h _ _)) (mul_nonneg (h _ _) (h _ _))

theorem acceptance_budget (p : X → ℝ) (q : Y → ℝ) (L E : X → Y → ℝ)
    (hp : ∀ x, 0 ≤ p x) (hq : ∀ y, 0 ≤ q y)
    {t : ℝ} (hE : ∀ x y, 0 ≤ E x y)
    (h : ∀ x y, 0 < E x y → mean p (fun u => mean q (swap L x y u)) ≤ t * L x y) :
    acc p q L E ≤ t * mass p q L E := by
  unfold acc fourth mass
  rw [← mean_left]
  apply mean_mono p hp
  intro x
  rw [← mean_left]
  apply mean_mono q hq
  intro y
  simp_rw [mean_left]
  rcases (hE x y).eq_or_lt with h0 | h1
  · simp [← h0]
  · rw [mul_left_comm t]
    exact mul_le_mul_of_nonneg_left (h x y h1) h1.le

theorem cell_low {a b c d r f g h i : ℝ}
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) (hd : 0 ≤ d)
    (hf : 0 ≤ f) (hg : 0 ≤ g) (hh : 0 ≤ h) (hi : 0 ≤ i)
    (ar : 0 < f → a ≤ r) (gu : g ≤ 1) (hu : h ≤ 1) (iu : i ≤ 1)
    (gr : g*b ≤ r) (hr : h*c ≤ r) (ir : i*d ≤ r) :
    (f*a*(g*b))*(h*c*(i*d)) ≤ r^2 * (f * min (a*d) (c*b)) := by
  rcases hf.eq_or_lt with h0 | h1
  · simp [← h0]
  have h2 := ar h1
  have _hr := ha.trans h2
  rcases le_total (a*d) (c*b) with h₀ | h₀
  · rw [min_eq_left h₀]
    calc
      _ = (g*b)*(h*c)*(f*(a*(i*d))) := by ring
      _ ≤ r*r*(f*(a*(1*d))) := by gcongr
      _ = _ := by ring
  · rw [min_eq_right h₀]
    calc
      _ = (h*c)*(g*b)*(f*(a*(i*d))) := by ring
      _ = (a*(i*d))*(f*((h*c)*(g*b))) := by ring
      _ ≤ (r*r)*(f*((1*c)*(1*b))) := by gcongr
      _ = _ := by ring

theorem low_bound (p : X → ℝ) (q : Y → ℝ) (L E : X → Y → ℝ)
    (hp : ∀ x, 0 ≤ p x) (hq : ∀ y, 0 ≤ q y)
    (pu : ∑ x, p x = 1) (qu : ∑ y, q y = 1)
    (hL : ∀ x y, 0 ≤ L x y) (hE : ∀ x y, 0 ≤ E x y) (eu : ∀ x y, E x y ≤ 1)
    {b : ℝ} (hb : 0 ≤ b) (h : ∀ x y, 0 < E x y → L x y ≤ b) :
    mass p q L E ^ 4 ≤ b^2 * acc p q L E := by
  have clip (x : X) (y : Y) : E x y * L x y ≤ b := by
    rcases (hE x y).eq_or_lt with h0 | h1
    · simpa [← h0] using hb
    exact (mul_le_of_le_one_left (hL x y) (eu x y)).trans (h x y h1)
  refine (gram_lower p q (fun x y => E x y * L x y) hp hq pu qu).trans ?_
  unfold acc
  rw [gram_expand, ← fourth_scaled]
  exact fourth_mono p q hp hq fun x y u z =>
    cell_low (hL x y) (hL u y) (hL x z) (hL u z)
      (hE x y) (hE u y) (hE x z) (hE u z) (h x y)
      (eu u y) (eu x z) (eu u z) (clip u y) (clip x z) (clip u z)

theorem cell_high {a b c d b' d' f g H k s : ℝ}
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) (hd : 0 ≤ d)
    (hf : 0 ≤ f) (hg : 0 ≤ g) (gu : g ≤ 1)
    (hs : 0 ≤ s) (hk : 0 ≤ k)
    (af : 0 < f → s ≤ a) (cg : 0 < g → s ≤ c)
    (bu : b ≤ H) (du : d ≤ H)
    (_b0 : 0 ≤ b') (d0 : 0 ≤ d') (bk : b' ≤ k*b) (dk : d' ≤ k*d) :
    s*((f*b')*(g*d')) ≤ k^2 * H * (f * min (a*d) (c*b)) := by
  have hm := hb.trans bu
  have hn := le_min (mul_nonneg ha hd) (mul_nonneg hc hb)
  rcases hf.eq_or_lt with h0 | h1
  · simp [← h0]
  rcases hg.eq_or_lt with h2 | h3
  · rw [← h2]
    simpa using mul_nonneg (mul_nonneg (sq_nonneg k) hm) (mul_nonneg hf hn)
  have hu := af h1
  have hv := cg h3
  calc
    _ ≤ s*((f*(k*b))*(1*(k*d))) := by gcongr
    _ = k^2 * (f * (s*b*d)) := by ring
    _ ≤ k^2 * (f * (H * min (a*d) (c*b))) := by
      apply mul_le_mul_of_nonneg_left _ (sq_nonneg _)
      apply mul_le_mul_of_nonneg_left _ hf
      rcases le_total (a*d) (c*b) with h | h
      · rw [min_eq_left h]
        calc
          _ ≤ a*H*d := by gcongr
          _ = _ := by ring
      · rw [min_eq_right h]
        calc
          _ ≤ c*b*H := by gcongr
          _ = _ := by ring
    _ = _ := by ring

theorem high_bound (p : X → ℝ) (q : Y → ℝ) (L E K : X → Y → ℝ)
    (P : X → X → ℝ) (hp : ∀ x, 0 ≤ p x) (hq : ∀ y, 0 ≤ q y)
    (hL : ∀ x y, 0 ≤ L x y) (hE : ∀ x y, 0 ≤ E x y) (eu : ∀ x y, E x y ≤ 1)
    {b H k R : ℝ} (hb : 0 ≤ b) (hk : 0 ≤ k) (hr : 0 ≤ R)
    (h : ∀ x y, 0 < E x y → b ≤ L x y)
    (clip : ∀ x y, L x y ≤ H)
    (minor : ∀ x y, L x y ≤ K x y) (major : ∀ x y, K x y ≤ k * L x y)
    (repro : ∀ x y, mean p (fun u => P x u * K u y) = K x y)
    (budget : mean p (fun x => mean p fun u => P x u ^ 2) ≤ R) :
    b * mass p q L E ^ 2 ≤ (R * k^2 * H) * acc p q L E := by
  have tr := gram_rank p q E K P hp repro budget
  have tr' := (pow_le_pow_left₀ (mass_pos p q L E hp hq hL hE)
    (mass_mono p q E hp hq hE minor) 2).trans tr
  have high : b * gram p q E K ≤ k^2 * H * acc p q L E := by
    unfold acc
    rw [gram_expand, ← fourth_scaled, ← fourth_scaled]
    exact fourth_mono p q hp hq fun x y u z =>
      cell_high (hL x y) (hL u y) (hL x z) (hL u z) (hE x y) (hE x z) (eu x z)
        hb hk (h x y) (h x z) (clip u y) (clip u z) ((hL u y).trans (minor u y))
        ((hL u z).trans (minor u z)) (major u y) (major u z)
  calc
    _ ≤ b * (R * gram p q E K) := mul_le_mul_of_nonneg_left tr' hb
    _ = R * (b * gram p q E K) := by ring
    _ ≤ R * (k^2 * H * acc p q L E) := mul_le_mul_of_nonneg_left high hr
    _ = _ := by ring

theorem low_cancel {x b t : ℝ} (hx : 0 ≤ x) (ht : 0 ≤ t)
    (h : x ^ 4 ≤ b^2 * (t*x)) : x ^ 3 ≤ b^2 * t := by
  rcases hx.eq_or_lt with h0 | h1
  · rw [← h0]
    simpa using mul_nonneg (sq_nonneg b) ht
  apply le_of_mul_le_mul_right _ h1
  rw [← pow_succ, mul_assoc]
  exact h

theorem high_cancel {x b C t : ℝ} (hx : 0 ≤ x) (ht : 0 ≤ t) (hc : 0 ≤ C)
    (h : b * x^2 ≤ C * (t*x)) : b*x ≤ C*t := by
  rcases hx.eq_or_lt with h0 | h1
  · rw [← h0]
    simpa using mul_nonneg hc ht
  apply le_of_mul_le_mul_right _ h1
  rw [mul_assoc, mul_assoc, ← sq]
  exact h

theorem split_power {l r α b C t : ℝ} (ha : 0 < α) (hb : 0 < b)
    (e : α = l+r) (defb : b*α = 2*C*t)
    (lo : l^3 ≤ b^2*t) (hi : b*r ≤ C*t) :
    α^5 ≤ 32*C^2*t^3 := by
  have h : r ≤ α/2 := by
    apply le_of_mul_le_mul_left _ hb
    linarith
  have l0 : α/2 ≤ l := by linarith
  have lh := (pow_le_pow_left₀ (by positivity : 0 ≤ α/2) l0 3).trans lo
  calc
    _ = (8*α^2)*((α/2)^3) := by ring
    _ ≤ (8*α^2)*(b^2*t) := mul_le_mul_of_nonneg_left lh (by positivity)
    _ = 8*(b*α)^2*t := by ring
    _ = _ := by rw [defb]; ring

def leftPart (E L : X → Y → ℝ) (b : ℝ) (x : X) (y : Y) : ℝ :=
  if L x y ≤ b then E x y else 0

def rightPart (E L : X → Y → ℝ) (b : ℝ) (x : X) (y : Y) : ℝ :=
  if L x y ≤ b then 0 else E x y

theorem swap_tail (p : X → ℝ) (q : Y → ℝ) (L E K : X → Y → ℝ)
    (P : X → X → ℝ) (hp : ∀ x, 0 ≤ p x) (hq : ∀ y, 0 ≤ q y)
    (pu : ∑ x, p x = 1) (qu : ∑ y, q y = 1)
    (hL : ∀ x y, 0 ≤ L x y) (hE : ∀ x y, 0 ≤ E x y) (eu : ∀ x y, E x y ≤ 1)
    {t H k R : ℝ} (ht : 0 < t) (hk : 0 < k) (hr : 0 < R) (hH : 0 < H)
    (hit : ∀ x y, 0 < E x y → mean p (fun u => mean q (swap L x y u)) ≤ t * L x y)
    (clip : ∀ x y, L x y ≤ H)
    (minor : ∀ x y, L x y ≤ K x y) (major : ∀ x y, K x y ≤ k * L x y)
    (repro : ∀ x y, mean p (fun u => P x u * K u y) = K x y)
    (budget : mean p (fun x => mean p fun u => P x u ^ 2) ≤ R) :
    mass p q L E ^ 5 ≤ 32*(R*k^2*H)^2*t^3 := by
  let C := R*k^2*H
  have hc : 0 < C := by unfold C; positivity
  rcases (mass_pos p q L E hp hq hL hE).eq_or_lt with h0 | ha
  · rw [← h0]
    norm_num
    positivity
  let b := 2*C*t/mass p q L E
  have hb : 0 < b := by unfold b; positivity
  let A := leftPart E L b
  let B := rightPart E L b
  have e : ∀ x y, E x y = A x y + B x y := by
    intro x y
    unfold A B leftPart rightPart
    split <;> simp
  have al : ∀ x y, 0 ≤ A x y := by
    intro x y
    unfold A leftPart
    split <;> simp [hE]
  have bl : ∀ x y, 0 ≤ B x y := by
    intro x y
    unfold B rightPart
    split <;> simp [hE]
  have au (x : X) (y : Y) : A x y ≤ E x y := by linarith [e x y, bl x y]
  have bu (x : X) (y : Y) : B x y ≤ E x y := by linarith [e x y, al x y]
  have ag (x : X) (y : Y) (h : 0 < A x y) : L x y ≤ b := by
    unfold A leftPart at h
    split at h
    · assumption
    · exact False.elim (lt_irrefl 0 h)
  have bg (x : X) (y : Y) (h : 0 < B x y) : b ≤ L x y := by
    unfold B rightPart at h
    split at h
    · exact False.elim (lt_irrefl 0 h)
    · exact (lt_of_not_ge (by assumption)).le
  have ba := acceptance_budget p q L A hp hq al
    (fun x y h => hit x y (lt_of_lt_of_le h (au x y)))
  have bb := acceptance_budget p q L B hp hq bl
    (fun x y h => hit x y (lt_of_lt_of_le h (bu x y)))
  have lo := low_bound p q L A hp hq pu qu hL al
    (fun x y => (au x y).trans (eu x y)) hb.le ag
  have hi := high_bound p q L B K P hp hq hL bl
    (fun x y => (bu x y).trans (eu x y)) hb.le hk.le hr.le bg clip minor major repro budget
  refine split_power ha hb (mass_split p q L E A B e) (div_mul_cancel₀ _ ha.ne') ?_ ?_
  · exact low_cancel (mass_pos p q L A hp hq hL al) ht.le
      (lo.trans (mul_le_mul_of_nonneg_left ba (sq_nonneg _)))
  · exact high_cancel (mass_pos p q L B hp hq hL bl) ht.le hc.le
      (hi.trans (mul_le_mul_of_nonneg_left bb hc.le))

/- Changing the reference density on the second coordinate only. -/
def refWeight (q h : Y → ℝ) (y : Y) : ℝ := q y * h y

def refKernel (L : X → Y → ℝ) (h : Y → ℝ) (x : X) (y : Y) : ℝ :=
  L x y / h y

theorem ref_mass (p : X → ℝ) (q : Y → ℝ) (L E : X → Y → ℝ)
    (h : Y → ℝ) (hh : ∀ y, 0 < h y) :
    mass p (refWeight q h) (refKernel L h) E = mass p q L E := by
  unfold mass
  apply mean_congr
  intro x
  unfold mean refWeight refKernel
  apply sum_congr rfl
  intro y _
  have h0 := hh y
  field_simp

omit [Fintype X] [Fintype Y] in
theorem ref_swap (L : X → Y → ℝ) (h : Y → ℝ) (hh : ∀ y, 0 < h y)
    (x u : X) (y z : Y) :
    swap (refKernel L h) x y u z = swap L x y u z / h y / h z := by
  have a := hh y
  have b := hh z
  unfold swap refKernel
  rw [← min_div_div_right a.le, ← min_div_div_right b.le]
  congr 1 <;> field_simp

theorem ref_score (p : X → ℝ) (q : Y → ℝ) (L : X → Y → ℝ)
    (h : Y → ℝ) (hh : ∀ y, 0 < h y) (x : X) (y : Y) :
    mean p (fun u => mean (refWeight q h) (swap (refKernel L h) x y u)) =
      mean p (fun u => mean q (swap L x y u)) / h y := by
  rw [div_eq_mul_inv, ← mean_right]
  apply mean_congr
  intro u
  unfold mean refWeight
  rw [Finset.sum_mul]
  apply sum_congr rfl
  intro z _
  rw [ref_swap _ _ hh]
  have a := hh y
  have b := hh z
  field_simp

omit [Fintype Y] in
theorem ref_repro (p : X → ℝ) (K : X → Y → ℝ) (P : X → X → ℝ)
    (h : Y → ℝ) (repro : ∀ x y, mean p (fun u => P x u * K u y) = K x y)
    (x : X) (y : Y) :
    mean p (fun u => P x u * refKernel K h u y) = refKernel K h x y := by
  unfold refKernel
  simp only [div_eq_mul_inv, ← mul_assoc]
  rw [mean_right, repro]

omit [Fintype X] in
theorem ref_total (q h : Y → ℝ) (H : ℝ) (hH : 0 < H) (cap : mean q h = H) :
    ∑ y, refWeight q (fun z => h z / H) y = 1 := by
  simp only [refWeight, div_eq_mul_inv, ← mul_assoc, ← Finset.sum_mul]
  unfold mean at cap
  rw [cap, mul_inv_cancel₀ hH.ne']

theorem actual_tail (p : X → ℝ) (q h : Y → ℝ) (L E K : X → Y → ℝ)
    (P : X → X → ℝ) (hp : ∀ x, 0 ≤ p x) (hq : ∀ y, 0 ≤ q y)
    (pu : ∑ x, p x = 1) (hh : ∀ y, 0 < h y)
    (hL : ∀ x y, 0 ≤ L x y) (hE : ∀ x y, 0 ≤ E x y) (eu : ∀ x y, E x y ≤ 1)
    {t H k R : ℝ} (ht : 0 < t) (hk : 0 < k) (hr : 0 < R) (hH : 0 < H)
    (hit : ∀ x y, 0 < E x y → mean p (fun u => mean q (swap L x y u)) ≤ t * L x y)
    (clip : ∀ x y, L x y ≤ h y) (cap : mean q h = H) (leak : H ≤ k*R)
    (minor : ∀ x y, L x y ≤ K x y) (major : ∀ x y, K x y ≤ k * L x y)
    (repro : ∀ x y, mean p (fun u => P x u * K u y) = K x y)
    (budget : mean p (fun x => mean p fun u => P x u ^ 2) ≤ R) :
    mass p q L E ^ 5 ≤ 32*k^6*R^4*t^3 := by
  let d := fun y => h y / H
  have hd (y : Y) : 0 < d y := div_pos (hh y) hH
  have hn (y : Y) : 0 ≤ refWeight q d y := mul_nonneg (hq y) (hd y).le
  have r0 (x : X) (y : Y) : 0 ≤ refKernel L d x y :=
    div_nonneg (hL x y) (hd y).le
  have r1 (x : X) (y : Y) : refKernel L d x y ≤ H := by
    rw [refKernel, div_le_iff₀ (hd y)]
    unfold d
    rw [mul_div_cancel₀ _ hH.ne']
    exact clip x y
  have rc (x : X) (y : Y) (he : 0 < E x y) :
      mean p (fun u => mean (refWeight q d) (swap (refKernel L d) x y u)) ≤
        t * refKernel L d x y := by
    rw [ref_score _ _ _ _ hd, refKernel, ← mul_div_assoc]
    exact div_le_div_of_nonneg_right (hit x y he) (hd y).le
  have r2 (x : X) (y : Y) : refKernel K d x y ≤ k * refKernel L d x y := by
    rw [refKernel, refKernel, ← mul_div_assoc]
    exact div_le_div_of_nonneg_right (major x y) (hd y).le
  rw [← ref_mass p q L E d hd]
  refine (swap_tail p _ _ E (refKernel K d) P hp hn pu (ref_total _ _ _ hH cap)
    r0 hE eu ht hk hr hH rc r1
    (fun x y => div_le_div_of_nonneg_right (minor x y) (hd y).le)
    r2 (ref_repro _ _ _ _ repro) budget).trans ?_
  calc
    _ ≤ 32*(R*k^2*(k*R))^2*t^3 := by gcongr
    _ = _ := by ring

section Ortho
variable {J : Type*} [Fintype J]

omit [Fintype X] in
def proj (u : J → X → ℝ) (x y : X) : ℝ := ∑ j, u j x * u j y

theorem mean_sum (p : X → ℝ) (f : J → X → ℝ) :
    mean p (fun x => ∑ j, f j x) = ∑ j, mean p (f j) := by
  unfold mean
  simp only [Finset.mul_sum]
  exact Finset.sum_comm

theorem proj_expansion (p : X → ℝ) (u : J → X → ℝ) (x : X) (f : X → ℝ) :
    mean p (fun y => proj u x y * f y) =
      ∑ j, u j x * mean p (fun y => u j y * f y) := by
  simp only [proj, sum_mul, mul_assoc]
  rw [mean_sum p (fun j y => u j x * (u j y * f y))]
  simp only [mean_left]

theorem proj_basis [DecidableEq J] (p : X → ℝ) (u : J → X → ℝ)
    (orth : ∀ i j, mean p (fun y => u i y * u j y) = if i = j then 1 else 0)
    (x : X) (j : J) :
    mean p (fun y => proj u x y * u j y) = u j x := by
  rw [proj_expansion]
  simp [orth]

omit [Fintype Y] in
theorem proj_coeff [DecidableEq J] (p : X → ℝ) (u : J → X → ℝ) (K : X → Y → ℝ)
    (v : J → Y → ℝ) (gen : ∀ x y, K x y = ∑ i, u i x * v i y)
    (orth : ∀ i j, mean p (fun y => u i y * u j y) = if i = j then 1 else 0)
    (x : X) (z : Y) :
    mean p (fun y => proj u x y * K y z) = K x z := by
  simp only [gen, Finset.mul_sum, ← mul_assoc]
  rw [mean_sum p (fun i y => proj u x y * u i y * v i z)]
  exact sum_congr rfl fun i _ => by rw [mean_right, proj_basis p u orth]

theorem proj_cost [DecidableEq J] (p : X → ℝ) (u : J → X → ℝ)
    (orth : ∀ i j, mean p (fun y => u i y * u j y) = if i = j then 1 else 0) :
    mean p (fun x => mean p fun y => proj u x y ^ 2) = (Fintype.card J : ℝ) := by
  have h (x : X) : mean p (fun y => proj u x y ^ 2) = ∑ i, u i x * u i x := by
    simp_rw [sq]
    conv_lhs =>
      enter [2,y,2]
      unfold proj
    simp only [Finset.mul_sum]
    rw [mean_sum p (fun i y => proj u x y * (u i x * u i y))]
    apply sum_congr rfl
    intro i _
    simp_rw [mul_left_comm (proj u x _) (u i x)]
    rw [mean_left, proj_basis p u orth]
  simp_rw [h]
  rw [mean_sum p (fun i x => u i x * u i x)]
  simp [orth]

theorem gram_feature (p : X → ℝ) (u : J → X → ℝ) (f : X → ℝ) :
    mean p (fun x => mean p fun y => f x * proj u x y * f y) =
      ∑ j, mean p (fun y => f y * u j y)^2 := by
  have inner (x : X) :
      mean p (fun y => f x * proj u x y * f y) =
      ∑ j, f x * u j x * mean p (fun y => f y * u j y) := by
    simp only [proj, mul_sum, sum_mul]
    rw [mean_sum p (fun j y => f x * (u j x * u j y) * f y)]
    apply sum_congr rfl
    intro i _
    rw [← mean_left]
    exact mean_congr _ _ _ fun y => by ring
  simp_rw [inner]
  rw [mean_sum p (fun j x => f x * u j x * mean p (fun y => f y * u j y))]
  exact sum_congr rfl fun i _ => by rw [mean_right, sq]

omit [Fintype X] in
theorem product_feature {I : Type*} [Fintype I]
    (u : J → X → ℝ) (v : I → X → ℝ) (x y : X) :
    proj u x y * proj v x y =
      proj (fun z : J × I => fun s => u z.1 s * v z.2 s) x y := by
  unfold proj
  rw [Fintype.sum_prod_type, Finset.sum_mul]
  apply sum_congr rfl
  intro j _
  rw [Finset.mul_sum]
  exact sum_congr rfl fun i _ => by ring

theorem symmetric_contraction (p : X → ℝ) (M : X → X → ℝ) (f : X → ℝ)
    (hp : ∀ x, 0 ≤ p x) (hu : ∀ x y, 0 ≤ M x y) (h : ∀ x y, M y x = M x y) :
    mean p (fun x => mean p fun y => f x * M x y * f y) ≤
    mean p (fun x => f x ^ 2 * mean p (M x)) := by
  let g := fun x y => f x ^ 2 * M x y
  have aux : mean p (fun x => mean p fun y =>
      f x * M x y * f y + f x * M x y * f y) ≤
      mean p (fun x => mean p fun y => g x y + g y x) := by
    apply mean_mono p hp
    intro x
    apply mean_mono p hp
    intro y
    dsimp [g]
    rw [h x y]
    nlinarith [mul_nonneg (hu x y) (sq_nonneg (f x - f y))]
  have back := mean_cross p p g
  have add (a b : X → ℝ) : mean p (fun x => a x + b x) = mean p a + mean p b := by
    simp [mean, mul_add, sum_add_distrib]
  simp only [add] at aux
  have line (x : X) : mean p (g x) = f x ^ 2 * mean p (M x) :=
    mean_left p (M x) _
  rw [← back] at aux
  simp_rw [line] at aux
  linarith

theorem contraction (p : X → ℝ) (u : J → X → ℝ) (f : X → ℝ)
    (hp : ∀ x, 0 ≤ p x) (hu : ∀ x y, 0 ≤ proj u x y) :
    mean p (fun x => mean p fun y => f x * proj u x y * f y) ≤
    mean p (fun x => f x ^ 2 * mean p (proj u x)) := by
  exact symmetric_contraction p (proj u) f hp hu (fun x y =>
    sum_congr rfl fun i _ => mul_comm _ _)

theorem trace_component (p d : X → ℝ) (u : J → X → ℝ)
    (hp : ∀ x, 0 ≤ p x) (hu : ∀ x y, 0 ≤ proj u x y)
    (hd : ∀ x, 0 < d x) (degree : ∀ x, mean p (proj u x) = d x) (j : J) :
    mean p (fun x => u j x * u j x / d x) ≤ 1 := by
  let f := fun x => u j x / d x
  have h := contraction p u f hp hu
  rw [gram_feature] at h
  have term := single_le_sum (s := (univ : Finset J))
    (f := fun i => mean p (fun y => f y * u i y)^2)
    (fun i _ => sq_nonneg _) (mem_univ j)
  have b := term.trans h
  have left (x : X) : f x * u j x = u j x * u j x / d x := by
    dsimp [f]
    ring
  have right (x : X) :
      f x ^ 2 * mean p (proj u x) = u j x * u j x / d x := by
    rw [degree]
    dsimp [f]
    have := hd x
    field_simp
  simp only [left, right] at b
  nlinarith

theorem rank_trace (p d : X → ℝ) (u : J → X → ℝ)
    (hp : ∀ x, 0 ≤ p x) (hu : ∀ x y, 0 ≤ proj u x y)
    (hd : ∀ x, 0 < d x) (degree : ∀ x, mean p (proj u x) = d x) :
    mean p (fun x => proj u x x / d x) ≤ (Fintype.card J : ℝ) := by
  have t (x : X) : proj u x x / d x = ∑ j, u j x * u j x / d x := by
    simp only [proj, div_eq_mul_inv, Finset.sum_mul]
  simp_rw [t]
  rw [mean_sum p (fun j x => u j x * u j x / d x)]
  simpa using sum_le_sum (s := (univ : Finset J))
    (fun i _ => trace_component p d u hp hu hd degree i)

theorem inv_row (p d a : X → ℝ) (u : J → X → ℝ) {H k b : ℝ}
    (hp : ∀ x, 0 ≤ p x) (hu : ∀ x y, 0 ≤ proj u x y)
    (hd : ∀ x, 0 < d x) (degree : ∀ x, mean p (proj u x) = d x)
    (ha : ∀ x, 0 < a x) (hH : 0 < H) (hb : 0 < b)
    (diag : ∀ x, 1 ≤ H * proj u x x)
    (accbound : ∀ x, d x ≤ k^2 * b * a x) :
    mean p (fun x => 1 / a x) ≤ k^2 * b * H * (Fintype.card J : ℝ) := by
  refine le_trans ?_ (mul_le_mul_of_nonneg_left (rank_trace p d u hp hu hd degree)
    (by positivity : 0 ≤ k^2 * b * H))
  rw [← mean_left]
  apply mean_mono p hp
  intro x
  rw [← mul_div_assoc, div_le_div_iff₀ (ha x) (hd x), one_mul]
  calc
    _ ≤ k^2 * b * a x := accbound x
    _ ≤ k^2 * b * a x * (H * proj u x x) :=
      le_mul_of_one_le_right (mul_nonneg (by positivity) (ha x).le) (diag x)
    _ = _ := by ring

theorem inv_cross {a b c d t s r w k : ℝ}
    (ha : 0 < a) (hb : 0 ≤ b) (hc : 0 ≤ c) (hd : 0 ≤ d)
    (ha' : a ≤ t) (hb' : b ≤ t) (hc' : c ≤ s) (hd' : d ≤ s)
    (hr : 0 ≤ r) (hw : 0 ≤ w) (hr' : r ≤ k*c) (hw' : w ≤ k*d) :
    b*r*w ≤ k^2 * t * s * min d (b*c/a) := by
  have ht := ha.trans_le ha'
  have hs := hc.trans hc'
  have aux : b*r*w ≤ k^2 * b * c * d := calc
    _ ≤ b*(k*c)*(k*d) := mul_le_mul (mul_le_mul_of_nonneg_left hr' hb)
      hw' hw (mul_nonneg hb (hr.trans hr'))
    _ = _ := by ring
  refine aux.trans ?_
  rw [mul_min_of_nonneg _ _ (by positivity : 0 ≤ k^2*t*s)]
  apply le_min
  · rw [mul_assoc (k^2) b c, mul_assoc (k^2) t s]
    exact mul_le_mul_of_nonneg_right
      (mul_le_mul_of_nonneg_left (mul_le_mul hb' hc' hc ht.le) (sq_nonneg k)) hd
  · rw [← mul_div_assoc, le_div_iff₀ ha]
    have h := mul_le_mul_of_nonneg_left (mul_le_mul ha' hd' hd ht.le)
      (by positivity : 0 ≤ k^2*b*c)
    linarith

theorem clip_control {s t c : ℝ} (hc : 1 ≤ c) (h : s ≤ c*t) :
    min 1 s ≤ c * min 1 t := by
  rw [mul_min_of_nonneg _ _ (by linarith : 0 ≤ c), mul_one]
  exact le_min ((min_le_left _ _).trans hc) ((min_le_right _ _).trans h)

theorem clip_energy (p : X → ℝ) (K L : X → X → ℝ) (g : X → ℝ)
    {c : ℝ} (hc : 1 ≤ c) (hp : ∀ x, 0 ≤ p x)
    (hs : ∀ x y, L y x = L x y) (hl : ∀ x y, 0 ≤ L x y)
    (hg : ∀ x, 0 ≤ g x) (hb : ∀ x y, K x y ≤ c * L x y) :
    mean p (fun x => mean p fun y => g x * min 1 (K x y) * g y) ≤
      c * mean p (fun x => g x ^ 2 * mean p (fun y => min 1 (L x y))) := by
  have h := symmetric_contraction p (fun x y => min 1 (L x y)) g hp
    (fun x y => le_min zero_le_one (hl x y))
    (fun x y => by rw [hs x y])
  refine le_trans ?_ (mul_le_mul_of_nonneg_left h (by linarith : 0 ≤ c))
  rw [← mean_left]
  apply mean_mono p hp
  intro x
  rw [← mean_left]
  apply mean_mono p hp
  intro y
  calc
    _ ≤ g x * (c * min 1 (L x y)) * g y :=
      mul_le_mul_of_nonneg_right
        (mul_le_mul_of_nonneg_left (clip_control hc (hb x y)) (hg x)) (hg y)
    _ = _ := by ring

theorem local_inverse (p : X → ℝ) (K L : X → X → ℝ)
    {c d : ℝ} (hc : 1 ≤ c) (hd : 0 ≤ d) (hp : ∀ x, 0 ≤ p x)
    (hs : ∀ x y, L y x = L x y) (hl : ∀ x y, 0 ≤ L x y)
    (hb : ∀ x y, K x y ≤ c * L x y)
    (ha : ∀ x, 0 < mean p (fun y => min 1 (L x y)))
    (lower : ∀ g : X → ℝ, (∀ x, 0 ≤ g x) → mean p g ^ 2 ≤
      d * mean p (fun x => mean p fun y => g x * min 1 (K x y) * g y)) :
    mean p (fun x => 1 / mean p (fun y => min 1 (L x y))) ≤ c * d := by
  let g := fun x => 1 / mean p (fun y => min 1 (L x y))
  have hg (x : X) : 0 ≤ g x := div_nonneg zero_le_one (ha x).le
  have a := (lower g hg).trans (mul_le_mul_of_nonneg_left
    (clip_energy p K L g hc hp hs hl hg hb) hd)
  have b (x : X) : g x ^ 2 * mean p (fun y => min 1 (L x y)) = g x := by
    dsimp [g]
    have := ha x
    field_simp
  simp_rw [b] at a
  change mean p g ≤ c * d
  by_contra! h
  have he : 0 ≤ c * d := mul_nonneg (by linarith) hd
  have bad := mul_pos (sub_pos.mpr h) (he.trans_lt h)
  nlinarith

theorem skew_negative (a : J → J → ℝ)
    (ha : ∀ i j, a i j + a j i = 0) :
    ∑ i, ∑ j, a i j * a j i ≤ 0 := by
  apply sum_nonpos
  intro i _
  apply sum_nonpos
  intro j _
  rw [show a j i = -a i j by linarith [ha i j]]
  nlinarith [sq_nonneg (a i j)]

theorem flip_feature (p : X → ℝ) (u v : X → J → ℝ) :
    mean p (fun x => mean p fun y =>
       (∑ i, u x i * v y i) * (∑ j, u y j * v x j)) =
    ∑ i, ∑ j, mean p (fun x => u x i * v x j) *
                    mean p (fun y => u y j * v y i) := by
  have h (x y : X) :
      (∑ i, u x i * v y i) * (∑ j, u y j * v x j) =
       ∑ i, ∑ j, (u x i * v x j) * (u y j * v y i) := by
    rw [Finset.sum_mul]
    apply sum_congr rfl
    intro i _
    rw [Finset.mul_sum]
    exact sum_congr rfl fun j _ => by ring
  have inner (x : X) :
      mean p (fun y => (∑ i, u x i * v y i) * (∑ j, u y j * v x j)) =
      ∑ i, ∑ j, (u x i * v x j) * mean p (fun y => u y j * v y i) := by
    simp_rw [h]
    rw [mean_sum p (fun i y => ∑ j, (u x i * v x j) * (u y j * v y i))]
    apply sum_congr rfl
    intro i _
    rw [mean_sum p (fun j y => (u x i * v x j) * (u y j * v y i))]
    exact sum_congr rfl fun j _ => mean_left _ _ _
  simp_rw [inner]
  rw [mean_sum p (fun i x => ∑ j, (u x i * v x j) * mean p (fun y => u y j * v y i))]
  apply sum_congr rfl
  intro i _
  rw [mean_sum p (fun j x => (u x i * v x j) * mean p (fun y => u y j * v y i))]
  exact sum_congr rfl fun j _ => mean_right _ _ _

theorem local_relax {z d c t e : ℝ} (hd : 0 ≤ d) (hc : 0 ≤ c)
    (ht : 0 ≤ t) (he : 0 ≤ e) (h : z^2 ≤ d * (e + c*t*z)) :
    z ≤ c*d*t + Real.sqrt (d*e) := by
  have hs := Real.sq_sqrt (mul_nonneg hd he)
  by_contra! hz
  have h1 : Real.sqrt (d*e) < z - c*d*t := by linarith
  have hm := mul_self_lt_mul_self (Real.sqrt_nonneg (d*e)) h1
  have h3 := mul_nonneg (mul_nonneg (mul_nonneg hc hd) ht) ((Real.sqrt_nonneg _).trans h1.le)
  nlinarith

theorem clip_nondiag {a b : ℝ} (hd : a = 1)
    (hstrict : 0 < a + a - 2 * min 1 b) : b < 1 := by
  by_contra! h
  rw [min_eq_left h] at hstrict
  linarith

theorem clip_gap {a b c u : ℝ} (hu : u ≠ 0) (hb : b = 0) (hc : 0 < c)
    (ha : 0 < a) : 0 < u^2 * a + 2 * u * b + c := by
  rw [hb, mul_zero, add_zero]
  exact add_pos (mul_pos (sq_pos_of_ne_zero hu) ha) hc

theorem spectral_window (p v q : X → ℝ) {t : ℝ}
    (hp : ∀ x, 0 ≤ p x) (unit : ∑ x, p x = 1)
    (hlo : ∀ x, t * q x ≤ v x) (hhi : ∀ x, (1-t)*(1-q x) ≤ 1-v x) :
    t * mean p q ≤ mean p v ∧ (1-t)*(1-mean p q) ≤ 1-mean p v := by
  constructor
  · rw [← mean_left]
    exact mean_mono p hp hlo
  · have sub (f : X → ℝ) : mean p (fun x => 1-f x) = 1-mean p f := by
      simp [mean, mul_sub, sum_sub_distrib, unit]
    have h := mean_mono p hp hhi
    rw [mean_left p (fun x => 1-q x) (1-t), sub q, sub v] at h
    exact h

theorem row_mass (f : X → ℝ) (i : X) {m : ℝ}
    (hf : ∀ x, 0 ≤ f x) (sumf : ∑ x, f x = 1) (hmax : ∀ x, f x ≤ m) :
    ∑ x, f x ^ 2 ≤ m ∧ 1-∑ x, f x ^ 2 ≤ 2*(1-f i) := by
  constructor
  · have h := sum_le_sum (s := (univ : Finset X)) (f := fun x => f x ^ 2)
      (g := fun x => f x * m) (fun x _ => by
        rw [sq]
        exact mul_le_mul_of_nonneg_left (hmax x) (hf x))
    rwa [← Finset.sum_mul, sumf, one_mul] at h
  · have h := single_le_sum (s := (univ : Finset X)) (f := fun x => f x ^ 2)
      (fun x _ => sq_nonneg _) (mem_univ i)
    nlinarith [sq_nonneg (1-f i)]

end Ortho

section Scaling

def cost (A R : X → Y → ℝ) : ℝ :=
  ∑ x, ∑ y, A x y * (Real.log (A x y) - Real.log (R x y))

theorem kl_term {p q : ℝ} (hp : 0 < p) (hq : 0 < q) :
    p-q ≤ p * (Real.log p - Real.log q) := by
  have h := Real.log_le_sub_one_of_pos (show 0 < q/p by positivity)
  rw [Real.log_div hq.ne' hp.ne'] at h
  have e := mul_le_mul_of_nonneg_left h hp.le
  rw [mul_sub, mul_sub, mul_div_cancel₀ _ hp.ne'] at e
  linarith

theorem row_pos (f g : Y → ℝ) (hf : ∀ y, 0 < f y) (hg : ∀ y, 0 < g y)
    (e : ∑ y, f y = ∑ y, g y) :
    0 ≤ ∑ y, f y * (Real.log (f y) - Real.log (g y)) := by
  have h := sum_le_sum (s := (univ : Finset Y)) fun y _ => kl_term (hf y) (hg y)
  rw [sum_sub_distrib, e, sub_self] at h
  exact h

theorem cost_pos (A R : X → Y → ℝ) (ha : ∀ x y, 0 < A x y) (hr : ∀ x y, 0 < R x y)
    (h : ∀ x, ∑ y, A x y = ∑ y, R x y) : 0 ≤ cost A R :=
  sum_nonneg fun x _ => row_pos _ _ (ha x) (hr x) (h x)

theorem cancel_scales (A D : X → Y → ℝ) (u : X → ℝ) (v : Y → ℝ)
    (row : ∀ x, ∑ y, A x y = ∑ y, D x y)
    (col : ∀ y, ∑ x, A x y = ∑ x, D x y) :
    (∑ x, ∑ y, (A x y - D x y)*(u x + v y)) = 0 := by
  simp only [mul_add, Finset.sum_add_distrib]
  have r (x : X) : ∑ y, (A x y - D x y) * u x = 0 := by
    rw [← sum_mul, sum_sub_distrib, row x]; ring
  have c (y : Y) : ∑ x, (A x y - D x y) * v y = 0 := by
    rw [← sum_mul, sum_sub_distrib, col y]; ring
  simp only [r, sum_const_zero, zero_add]
  rw [sum_comm]
  simp only [c, sum_const_zero]

theorem scaling_identity (A D R E : X → Y → ℝ) (u : X → ℝ) (v : Y → ℝ)
    (row : ∀ x, ∑ y, A x y = ∑ y, D x y)
    (col : ∀ y, ∑ x, A x y = ∑ x, D x y)
    (rel : ∀ x y, Real.log (D x y) - Real.log (R x y) = u x + v y + E x y) :
    cost A R - cost A D - cost D R =
      ∑ x, ∑ y, (A x y - D x y)*E x y := by
  unfold cost
  rw [← zero_add (∑ x, ∑ y, (A x y-D x y)*E x y), ← cancel_scales A D u v row col]
  simp only [← Finset.sum_sub_distrib, ← Finset.sum_add_distrib]
  apply sum_congr rfl
  intro x _
  apply sum_congr rfl
  intro y _
  rw [show u x + v y = Real.log (D x y) - Real.log (R x y) - E x y by
    linarith [rel x y]]
  ring

theorem scaling_bound (A D R E : X → Y → ℝ) (u : X → ℝ) (v : Y → ℝ)
    (row : ∀ x, ∑ y, A x y = ∑ y, D x y)
    (col : ∀ y, ∑ x, A x y = ∑ x, D x y)
    (du : ∀ x, ∑ y, D x y = 1)
    (ha : ∀ x y, 0 ≤ A x y) (hd : ∀ x y, 0 ≤ D x y)
    (rel : ∀ x y, Real.log (D x y) - Real.log (R x y) = u x + v y + E x y)
    {w : ℝ} (e0 : ∀ x y, 0 ≤ E x y) (eu : ∀ x y, E x y ≤ w) :
    cost A D + cost D R ≤ cost A R + Fintype.card X * w := by
  have b (x : X) : (∑ y, (A x y - D x y) * E x y) ≥ -w := by
    calc
      _ ≥ ∑ y, D x y * (-w) := by
        apply sum_le_sum
        intro y _
        nlinarith [mul_nonneg (ha x y) (e0 x y), mul_le_mul_of_nonneg_left (eu x y) (hd x y)]
      _ = -w := by rw [← sum_mul, du, one_mul]
  have h := sum_le_sum (s := (univ : Finset X)) fun x _ => b x
  rw [sum_const, card_univ, nsmul_eq_mul] at h
  linarith [scaling_identity A D R E u v row col rel]

omit [Fintype X] [Fintype Y] in
theorem abs_log_cost {p q : ℝ} (hp : 0 < p) (hq : 0 < q) :
    p * |Real.log p - Real.log q| ≤ p * (Real.log p - Real.log q) + 2*q := by
  rw [abs_eq_max_neg]
  rcases le_total (Real.log p-Real.log q) (-(Real.log p-Real.log q)) with h | h
  · rw [max_eq_right h]
    linarith [kl_term hp hq]
  · rw [max_eq_left h]
    linarith

theorem cross_loss (A D R : X → Y → ℝ)
    (hA : ∀ x y, 0 < A x y) (hD : ∀ x y, 0 < D x y) (hR : ∀ x y, 0 < R x y)
    (du : ∀ x, ∑ y, D x y = 1) (ru : ∀ x, ∑ y, R x y = 1) :
    (∑ x, ∑ y, A x y * |Real.log (D x y) - Real.log (R x y)|) ≤
        cost A D + cost A R + 4*Fintype.card X := by
  have h (x : X) (y : Y) :
      A x y * |Real.log (D x y) - Real.log (R x y)| ≤
      A x y * (Real.log (A x y) - Real.log (D x y)) +
      A x y * (Real.log (A x y) - Real.log (R x y)) + 2*D x y + 2*R x y := by
    have w := abs_sub_le (Real.log (D x y)) (Real.log (A x y)) (Real.log (R x y))
    rw [abs_sub_comm (Real.log (D x y)) (Real.log (A x y))] at w
    have k := mul_le_mul_of_nonneg_left w (hA x y).le
    linarith [abs_log_cost (hA x y) (hD x y), abs_log_cost (hA x y) (hR x y)]
  have s := sum_le_sum (s := univ) fun x _ =>
    sum_le_sum (s := univ) fun y _ => h x y
  simp only [sum_add_distrib, ← mul_sum, ru, du, mul_one, sum_const, card_univ,
    nsmul_eq_mul] at s
  unfold cost
  linarith

theorem projection_cycle {a b c d i j k l : ℝ} (h1 : a = i + j)
    (h2 : b = k + j) (h3 : c = i + l) (h4 : d = k + l) :
    a + d - b - c = 0 := by linarith

end Scaling

section Thermal

theorem saddle_tangent {x y : ℝ} :
    4*x^3*y ≤ 3*x^4 + y^4 := by
  have h := mul_nonneg (sq_nonneg (x-y)) (add_nonneg (sq_nonneg (x+y))
    (show 0 ≤ 2*x^2 by positivity))
  linarith

theorem saddle_min {b c x : ℝ} (_hb : 0 < b) (_hc : 0 < c) (hx : 0 < x)
    (e : b^4 = 3*c) :
    4*b/3 ≤ x + c/x^3 := by
  field_simp
  linarith [saddle_tangent (x := x) (y := b)]

theorem heat_cut {a z h v x : ℝ} (h1 : 0 < h)
    (w : h*x ≤ a + h*v + z) :
    x ≤ a/h + v + z/h := by
  field_simp
  linarith

theorem cut_fraction {t h e g v : ℝ} (ht : 0 < t) (hh : 0 < h)
    (he : h/t*(g+v) ≤ e) :
    g - e*t/h ≤ -v := by
  field_simp at he ⊢
  linarith

theorem pressure_scale {h n V c u v : ℝ} (hh : 0 < h) (hn : 0 < n)
    (hv : v = n*V/h^4) (hu : 0 < u) :
    c * V/(u*h)^3 + u*h/n*v = (V/h^3)*(u+c/u^3) := by
  rw [hv]
  field_simp
  ring

theorem surface_ratio {h k β : ℝ} (hh : 0 < h) (hk : 0 < k) :
    β*k^2*h / (k^3/h^3) = β*h^4/k := by
  field_simp

theorem two_strips {x y p h : ℝ} (ha : x - h ≤ 2*y)
    (hb : 2*y ≤ x + h) (e : y = p) :
    |p - x/2| ≤ h/2 := by rw [abs_le]; constructor <;> linarith

theorem lower_pair {A B v g : ℝ}
    (minor : A ≥ B - g) (head : -v + g < B) : -v < A := by linarith

end Thermal
end Slab220

#print axioms Slab220.mean
#print axioms Slab220.mean_congr
#print axioms Slab220.mean_mono
#print axioms Slab220.mean_pos
#print axioms Slab220.mean_left
#print axioms Slab220.mean_right
#print axioms Slab220.mean_cross
#print axioms Slab220.mean_prod
#print axioms Slab220.mean_cs
#print axioms Slab220.mean_sq
#print axioms Slab220.pair_cs
#print axioms Slab220.pair_sq
#print axioms Slab220.mass
#print axioms Slab220.swap
#print axioms Slab220.fourth
#print axioms Slab220.acc
#print axioms Slab220.corr
#print axioms Slab220.gram
#print axioms Slab220.gram_pos
#print axioms Slab220.gram_expand
#print axioms Slab220.gram_lower
#print axioms Slab220.projection_trace
#print axioms Slab220.gram_rank
#print axioms Slab220.fourth_mono
#print axioms Slab220.fourth_scaled
#print axioms Slab220.mass_pos
#print axioms Slab220.mass_mono
#print axioms Slab220.mass_split
#print axioms Slab220.swap_pos
#print axioms Slab220.acceptance_budget
#print axioms Slab220.cell_low
#print axioms Slab220.low_bound
#print axioms Slab220.cell_high
#print axioms Slab220.high_bound
#print axioms Slab220.low_cancel
#print axioms Slab220.high_cancel
#print axioms Slab220.split_power
#print axioms Slab220.leftPart
#print axioms Slab220.rightPart
#print axioms Slab220.swap_tail
#print axioms Slab220.refWeight
#print axioms Slab220.refKernel
#print axioms Slab220.ref_mass
#print axioms Slab220.ref_swap
#print axioms Slab220.ref_score
#print axioms Slab220.ref_repro
#print axioms Slab220.ref_total
#print axioms Slab220.actual_tail
#print axioms Slab220.proj
#print axioms Slab220.mean_sum
#print axioms Slab220.proj_expansion
#print axioms Slab220.proj_basis
#print axioms Slab220.proj_coeff
#print axioms Slab220.proj_cost
#print axioms Slab220.gram_feature
#print axioms Slab220.product_feature
#print axioms Slab220.symmetric_contraction
#print axioms Slab220.contraction
#print axioms Slab220.trace_component
#print axioms Slab220.rank_trace
#print axioms Slab220.inv_row
#print axioms Slab220.inv_cross
#print axioms Slab220.clip_control
#print axioms Slab220.clip_energy
#print axioms Slab220.local_inverse
#print axioms Slab220.skew_negative
#print axioms Slab220.flip_feature
#print axioms Slab220.local_relax
#print axioms Slab220.clip_nondiag
#print axioms Slab220.clip_gap
#print axioms Slab220.spectral_window
#print axioms Slab220.row_mass
#print axioms Slab220.cost
#print axioms Slab220.kl_term
#print axioms Slab220.row_pos
#print axioms Slab220.cost_pos
#print axioms Slab220.cancel_scales
#print axioms Slab220.scaling_identity
#print axioms Slab220.scaling_bound
#print axioms Slab220.abs_log_cost
#print axioms Slab220.cross_loss
#print axioms Slab220.projection_cycle
#print axioms Slab220.saddle_tangent
#print axioms Slab220.saddle_min
#print axioms Slab220.heat_cut
#print axioms Slab220.cut_fraction
#print axioms Slab220.pressure_scale
#print axioms Slab220.surface_ratio
#print axioms Slab220.two_strips
#print axioms Slab220.lower_pair
