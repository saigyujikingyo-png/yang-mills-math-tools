import Std

/-!
Round 102. The ordinary trace, fixed-prefix extraction and phase hypotheses
are explicit. Nothing here constructs a Wilson measure or takes a continuum
limit. The field need not be complete. The only analytic operations used
are an ordered exponential and its inverse on the positive half-line.
-/
namespace Round102
open Lean.Grind Std
open OrderedRing
variable {K : Type} [Field K] [LE K] [LT K] [LawfulOrderLT K] [IsLinearOrder K] [OrderedRing K]
attribute [local instance] Semiring.natCast Ring.intCast
set_option maxHeartbeats 1200000

/-- Samples of a single log trace at 1, 2, 4, 8, 17/2, 16, 33/2, 24, 32. -/
structure Row (K : Type) where
  a : K
  b : K
  c : K
  d : K
  e : K
  f : K
  g : K
  h : K
  i : K

namespace Row
variable (z : Row K)
def convex : Prop :=
  z.b-z.a ≤ (z.c-z.b)/2 ∧
  (z.c-z.b)/2 ≤ (z.d-z.c)/4 ∧
  (z.d-z.c)/4 ≤ 2*(z.e-z.d) ∧
  2*(z.e-z.d) ≤ 2*(z.f-z.e)/15 ∧
  2*(z.f-z.e)/15 ≤ 2*(z.g-z.f) ∧
  2*(z.g-z.f) ≤ 2*(z.h-z.g)/15 ∧
  2*(z.h-z.g)/15 ≤ (z.i-z.h)/8

def J := (z.a+z.i)/2-z.g
def left := (z.a+z.f)/2-z.e
def right := (z.f+z.i)/2-z.h
def A := (2*z.a-3*z.b+z.c)/45 + 43*(2*z.b-3*z.c+z.d)/35 +
  29*(2*z.c-3*z.d+z.f)/15 + 8*(2*z.d-3*z.f+z.i)/3
def cost := 256*z.J/45

/-- Both bounds and the two nonnegative midpoint terms follow just from
the seven consecutive slope tests. -/
theorem compare (hc : z.convex) :
    0 ≤ z.J ∧ 4*z.J/45 ≤ z.A ∧ z.A ≤ z.cost ∧
    10*z.left/9 + 16*z.right/45 ≤ z.cost-z.A := by
  unfold convex at hc
  unfold cost A left right J
  grind

/-- A hinge at 16 attains the upper constant, and one at 2 the lower. -/
theorem sharp :
    let u : Row Rat := ⟨0,0,0,0,0,0,1/2,8,16⟩
    let l : Row Rat := ⟨0,0,2,6,13/2,14,29/2,22,30⟩
    (u.convex ∧ 0 < u.J ∧ u.A = u.cost) ∧
    (l.convex ∧ 0 < l.J ∧ l.A = 4*l.J/45) := by
  dsimp [convex, J, A, cost]
  decide +kernel

end Row

/-- Ordinary elementary analysis inputs, independent of the scale data. -/
structure ExpLog (K : Type) [Field K] [LE K] [LT K] where
  E : K → K
  L : K → K
  pos : ∀ x, 0 < E x
  zero : E 0 = 1
  add : ∀ x y, E (x+y) = E x * E y
  mono : ∀ {x y}, x ≤ y → E x ≤ E y
  tan : ∀ x, 1+x ≤ E x
  EL : ∀ {x}, 0 < x → E (L x) = x
  LE' : ∀ x, L (E x) = x
  arch : ∀ x : K, ∃ n : Nat, x < (n:K)

namespace ExpLog
variable (t : ExpLog K)

theorem logMono {x y : K} (hx : 0 < x) (h : x ≤ y) : t.L x ≤ t.L y := by
  have hy : 0 < y := by grind
  have hxx := t.EL hx
  have hyy := t.EL hy
  by_cases a : t.L x ≤ t.L y
  · exact a
  · have b := t.mono (show t.L y ≤ t.L x by grind)
    have he : x = y := by grind
    rw [he]
    exact Std.le_refl _

omit [LawfulOrderLT K] [IsLinearOrder K] [OrderedRing K] in
theorem log_one : t.L 1 = 0 := by
  have := t.LE' 0
  rw [t.zero] at this
  exact this

theorem log_nonneg {x : K} (hx : 1 ≤ x) : 0 ≤ t.L x := by
  have := t.logMono (show (0:K) < 1 by grind) hx
  rw [t.log_one] at this
  exact this

omit [LawfulOrderLT K] [IsLinearOrder K] [OrderedRing K] in
theorem shift_exp (x y : K) : t.E (x-y) * t.E y = t.E x := by
  rw [← t.add, show x-y+y=x by grind]

theorem log_diff {x y : K} (hx : 0 < x) (hy : 0 < y) :
    (t.L y - t.L x) * x ≤ y-x := by
  have h := mul_le_mul_of_nonneg_right (t.tan (t.L y - t.L x)) (Std.le_of_lt hx)
  have k := t.shift_exp (t.L y) (t.L x)
  rw [t.EL hx, t.EL hy] at k
  grind

theorem exp_twice {x b : K} (hb : 0 ≤ b) (h : b ≤ t.E x) : b*b ≤ t.E (x+x) := by
  rw [t.add]
  exact Std.le_trans (mul_le_mul_of_nonneg_right h hb)
    (mul_le_mul_of_nonneg_left h (Std.le_of_lt (t.pos x)))

theorem twenty : (16:K) ≤ t.E (20*45/256) := by
  have a : (23:K)/16 ≤ t.E (7/16) := by have := t.tan (7/16); grind
  have b := t.exp_twice (by grind) a
  have c := t.exp_twice (by grind) b
  have d := t.exp_twice (by grind) c
  refine Std.le_trans ?_ (t.mono (show (7/16+7/16+(7/16+7/16)) +
    (7/16+7/16+(7/16+7/16)) ≤ (20:K)*45/256 by grind))
  grind

theorem double_lower {x y a b : K} (h : a ≤ t.E x)
    (ha : 0 ≤ a) (hb : b ≤ a*a) (hy : x+x = y) : b ≤ t.E y := by
  rw [← hy]
  exact Std.le_trans hb (t.exp_twice ha h)

/-- A coarse certified exponential bound, by ten doublings. -/
theorem exp27 : (200000000001:K) ≤ t.E 27 := by
  have h0 : (10263:K)/10000 ≤ t.E (27/1024) := by
    have := t.tan (27/1024)
    grind
  have h1 : (10532:K)/10000 ≤ t.E (27/512) :=
    t.double_lower h0 (by grind) (by grind) (by grind)
  have h2 : (11092:K)/10000 ≤ t.E (27/256) :=
    t.double_lower h1 (by grind) (by grind) (by grind)
  have h3 : (12303:K)/10000 ≤ t.E (27/128) :=
    t.double_lower h2 (by grind) (by grind) (by grind)
  have h4 : (15136:K)/10000 ≤ t.E (27/64) :=
    t.double_lower h3 (by grind) (by grind) (by grind)
  have h5 : (22909:K)/10000 ≤ t.E (27/32) :=
    t.double_lower h4 (by grind) (by grind) (by grind)
  have h6 : (52482:K)/10000 ≤ t.E (27/16) :=
    t.double_lower h5 (by grind) (by grind) (by grind)
  have h7 : (275436:K)/10000 ≤ t.E (27/8) :=
    t.double_lower h6 (by grind) (by grind) (by grind)
  have h8 : (7586499:K)/10000 ≤ t.E (27/4) :=
    t.double_lower h7 (by grind) (by grind) (by grind)
  have h9 : (5755496707:K)/10000 ≤ t.E (27/2) :=
    t.double_lower h8 (by grind) (by grind) (by grind)
  have h10 : (3312574234428784:K)/10000 ≤ t.E (27/1) :=
    t.double_lower h9 (by grind) (by grind) (by grind)
  rw [show (27:K)/1 = 27 by grind] at h10
  grind

omit [LawfulOrderLT K] [IsLinearOrder K] [OrderedRing K] in
theorem cancel (x : K) : t.E x * t.E (-x) = 1 := by
  rw [← t.add, show x + -x = 0 by grind, t.zero]

theorem small {j c : K} (hj : 0 ≤ j) (hc : 256*j/45 ≤ c) :
    256*j/45 ≤ (256/45+c)*(1-t.E (-j)) := by
  have h := mul_le_mul_of_nonneg_right (t.tan j) (Std.le_of_lt (t.pos (-j)))
  rw [t.cancel] at h
  have p := t.mono (show -j ≤ 0 by grind)
  rw [t.zero] at p
  have q := mul_le_mul_of_nonneg_right hc (show 0 ≤ 1-t.E (-j) by grind)
  grind

theorem large {j : K} (hj : 20 ≤ 256*j/45) : t.E (-j) ≤ 1/16 := by
  have b := Std.le_trans t.twenty (t.mono (show 20*45/256 ≤ j by grind))
  have h := mul_le_mul_of_nonneg_right b (Std.le_of_lt (t.pos (-j)))
  rw [t.cancel] at h
  grind

end ExpLog

/-- For the unit vectors at times 1, 16 and 32 this is the square norm
of p v₁ - r v₁₆ + q v₃₂. No angle or inverse trigonometry is used. -/
def Gram (t : ExpLog K) (z : Row K) : Prop :=
  ∀ p r q : K, 0 ≤ p^2 + r^2 + q^2 - 2*p*r*t.E (-z.left) -
    2*q*r*t.E (-z.right) + 2*p*q*t.E (-z.J)

/-- Two evaluations of the same positive quadratic form. -/
theorem chord (t : ExpLog K) (z : Row K) (hc : z.convex) (hg : Gram t z) :
    80*(1-t.E (-z.J))/297 ≤ z.cost-z.A ∧
    (20 ≤ z.cost → 271/1000 ≤ z.cost-z.A) := by
  have h := (z.compare hc).2.2.2
  have hl := t.tan (-z.left)
  have hr := t.tan (-z.right)
  constructor
  · have := hg (10/9) (22/15) (16/45)
    grind
  · intro h20
    have := hg (10/9) (6/5) (16/45)
    have he := t.large (j := z.J) h20
    grind

/-- d will be the increment of log(1+G). s = min(x,1). -/
theorem rebate (t : ExpLog K) (z : Row K) (hc : z.convex) (hg : Gram t z)
    (d : K) (hx : d ≤ z.cost) (hd : d ≤ 27) :
    ∃ s : K, 0 ≤ s ∧ s ≤ 1 ∧ s ≤ z.cost ∧ (s = z.cost ∨ s = 1) ∧
      10*d + s ≤ 1000*(z.cost-z.A) := by
  have h := chord t z hc hg
  have hj := (z.compare hc).1
  unfold Row.cost at *
  by_cases h1 : 256*z.J/45 ≤ 1
  · have k := t.small hj (c := 1) h1
    exact ⟨256*z.J/45, by grind, h1, by grind, Or.inl rfl, by grind⟩
  refine ⟨1, by grind, by grind, by grind, Or.inr rfl, ?_⟩
  by_cases h10 : 256*z.J/45 ≤ 10
  · have k := t.small hj h10
    grind
  by_cases h20 : 256*z.J/45 ≤ 20
  · have k := t.small hj h20
    grind
  grind

/-- A prefix contains scales 0,...,N-1. The outer series begins at N=1. -/
def pref (f : Nat → K) : Nat → K
  | 0 => 0
  | n+1 => pref f n + f n

def partialSum (u : Nat → K) : Nat → K
  | 0 => 0
  | n+1 => partialSum u n + u (n+1)

def Diverges (u : Nat → K) := ∀ b : K, ∃ n, b < partialSum u n

def Eventually (p : Nat → Prop) := ∃ m, ∀ n, m ≤ n → p n

def H (z : Nat → Row K) := pref (fun n => (z n).A)
def G (z : Nat → Row K) := pref (fun n => (z n).cost)

theorem sandwich (z : Nat → Row K) (hc : ∀ n, (z n).convex) (n : Nat) :
    0 ≤ H z n ∧ H z n ≤ G z n := by
  induction n with
  | zero => simp only [H, G, pref]; grind
  | succ n ih =>
    have k := (z n).compare (hc n)
    unfold Row.cost at k
    change 0 ≤ H z n + (z n).A ∧ H z n + (z n).A ≤ G z n + 256*(z n).J/45
    grind

/-- Affine PROOF (5), left as the conditional pressure estimate. -/
def Count (t : ExpLog K) (z : Nat → Row K) : Prop :=
  ∃ C : K, 0 < C ∧ ∀ n : Nat, (n:K) ≤ C*(1+H z n)*t.E (H z n)

/-- Q and F below refer to n-2. These bounds precede the jump estimate. -/
def Earlier (z : Nat → Row K) : Prop :=
  ∃ q : K, 0 ≤ q ∧ ∀ n, 4 ≤ n →
    ∃ Q F : K, Q ≤ q + H z n ∧ F/1000 ≤ Q + 495*H z n ∧ 2*(z n).J ≤ 131072*F

theorem jumps (t : ExpLog K) (z : Nat → Row K) (hc : ∀ n, (z n).convex)
    (cnt : Count t z) (prev : Earlier z) :
    Eventually (fun n => (z n).cost ≤ 200000000000 * G z n) := by
  obtain ⟨C,hC,hcnt⟩ := cnt
  obtain ⟨q,hq,hprev⟩ := prev
  obtain ⟨m,hm⟩ := t.arch (C*(1+q)*t.E q)
  refine ⟨m+4, ?_⟩
  intro n hn
  have h := sandwich z hc n
  have hqn : q ≤ H z n := by
    apply Classical.byContradiction
    intro hlt
    have hq' : H z n ≤ q := by grind
    have h1 := mul_le_mul_of_nonneg_left (show 1+H z n ≤ 1+q by grind) (Std.le_of_lt hC)
    have h2 := mul_le_mul_of_nonneg_right h1 (Std.le_of_lt (t.pos (H z n)))
    have h3 := mul_le_mul_of_nonneg_left (t.mono hq')
      (mul_nonneg (Std.le_of_lt hC) (show 0 ≤ 1+q by grind))
    have h4 := natCast_le_natCast_of_le (R := K) m n (by omega)
    have h5 := hcnt n
    grind
  obtain ⟨Q,F,h1,h2,h3⟩ := hprev n (by omega)
  unfold Row.cost
  grind

namespace ExpLog
variable (t : ExpLog K)

theorem log_cap {g x : K} (hg : 0 ≤ g) (hx : 0 ≤ x) (h : x ≤ 200000000000*g) :
    let d := t.L (1+(g+x)) - t.L (1+g)
    0 ≤ d ∧ d ≤ x ∧ d ≤ 27 := by
  have hp : 0 < 1+g := by grind
  have hq : 0 < 1+(g+x) := by grind
  have a := t.logMono hp (show 1+g ≤ 1+(g+x) by grind)
  have b := t.log_diff hp hq
  have c := mul_nonneg (show 0 ≤ t.L (1+(g+x)) - t.L (1+g) by grind) hg
  have e := mul_le_mul_of_nonneg_right t.exp27 (Std.le_of_lt hp)
  have f : 1+(g+x) ≤ t.E (27+t.L (1+g)) := by
    rw [t.add, t.EL hp]
    grind
  have i := t.logMono hq f
  rw [t.LE'] at i
  dsimp
  grind

/-- The sign is chosen so B=exp(-D) is decreasing. -/
def D (g a : K) := g-a-t.L (1+g)/100
def B (g a : K) := t.E (-t.D g a)
def weight (g : K) := t.E (-g-99*t.L (1+g)/100)
def term (g : K) (n : Nat) := t.E (-g-99*t.L (1+t.L (n:K))/100)

theorem count_weight {n g a C : K} (hC : 0 < C) (ha : 0 ≤ a)
    (hg : a ≤ g) (hn : n ≤ C*(1+a)*t.E a) :
    n * t.weight g ≤ C*t.B g a := by
  have h1 := mul_le_mul_of_nonneg_left (show 1+a ≤ 1+g by grind) (Std.le_of_lt hC)
  have h2 := mul_le_mul_of_nonneg_right h1 (Std.le_of_lt (t.pos a))
  have h3 := mul_le_mul_of_nonneg_right (Std.le_trans hn h2)
    (Std.le_of_lt (t.pos (-g-99*t.L (1+g)/100)))
  have h4 : t.B g a = t.E (t.L (1+g)) * t.E a * t.weight g := by
    unfold B D weight
    rw [← t.add, ← t.add]
    congr 1
    grind
  rw [t.EL (show 0 < 1+g by grind)] at h4
  rw [h4]
  unfold weight
  grind

/-- One exponential contraction pays for one loss in weight. -/
theorem contract {s y z : K} (hs : 0 ≤ s) (hs' : s ≤ 1)
    (h : s ≤ 1000*(z-y)) :
    s*t.E (-y) ≤ 2000*(t.E (-y)-t.E (-z)) := by
  have h1 := mul_le_mul_of_nonneg_right
    (show 1+s/1000 ≤ t.E (-y- -z) by have := t.tan (-y- -z); grind)
    (Std.le_of_lt (t.pos (-z)))
  rw [t.shift_exp] at h1
  have h2 := mul_nonneg hs (Std.le_of_lt (t.pos (-z)))
  have h3 := mul_le_mul_of_nonneg_right hs' (show 0 ≤ t.E (-y)-t.E (-z) by grind)
  grind

theorem loss {g x s : K} (hs : s = x ∨ s = 1)
    (hd : t.L (1+(g+x)) - t.L (1+g) ≤ x) (hx : 0 ≤ x) :
    t.weight g - t.weight (g+x) ≤ 2*s*t.weight g := by
  unfold weight
  rcases hs with rfl | rfl
  · let u := -g-99*t.L (1+g)/100
    let v := -(g+s)-99*t.L (1+(g+s))/100
    have hv : 1-2*s ≤ t.E (v-u) := by
      have := t.tan (v-u)
      unfold u v at *
      grind
    have h := mul_le_mul_of_nonneg_right hv (Std.le_of_lt (t.pos u))
    rw [t.shift_exp] at h
    unfold u v at *
    grind
  · have := t.pos (-g-99*t.L (1+g)/100)
    have := t.pos (-(g+x)-99*t.L (1+(g+x))/100)
    grind

end ExpLog

theorem abel_step {n w v C b d s : K} (hn : 0 ≤ n) (hC : 0 < C)
    (hs : 0 ≤ s) (hc : n*w ≤ C*b) (hl : w-v ≤ 2*s*w)
    (hcut : s*b ≤ 2000*(b-d)) :
    n*w - 4000*C*b + v ≤ (n+1)*v - 4000*C*d := by
  have h1 := mul_le_mul_of_nonneg_left hl hn
  have h2 := mul_le_mul_of_nonneg_left hc hs
  have h3 := mul_le_mul_of_nonneg_left hcut (Std.le_of_lt hC)
  grind

theorem step (t : ExpLog K) (z : Row K) (hc : z.convex) (hg : Gram t z)
    {n C g a : K} (hn : 0 ≤ n) (hC : 0 < C) (ha : 0 ≤ a) (hag : a ≤ g)
    (cnt : n ≤ C*(1+a)*t.E a) (jump : z.cost ≤ 200000000000*g) :
    n * t.weight g - 4000*C*t.B g a + t.weight (g+z.cost) ≤
      (n+1) * t.weight (g+z.cost) - 4000*C*t.B (g+z.cost) (a+z.A) := by
  have hx : 0 ≤ z.cost := by
    have := (z.compare hc).1
    unfold Row.cost
    grind
  have hd := t.log_cap (show 0 ≤ g by grind) hx jump
  obtain ⟨s,h0,h1,_,h2,h3⟩ := rebate t z hc hg _ hd.2.1 hd.2.2
  apply abel_step hn hC h0 (t.count_weight hC ha hag cnt) (t.loss h2 hd.2.1 hx)
  apply t.contract h0 h1
  unfold ExpLog.D
  grind

/-- The upper bound on the increment suffices for telescoping. -/
theorem sum_bound (u v : Nat → K) (m : Nat) (c : K)
    (h : ∀ n, m ≤ n → v n + u (n+1) ≤ v (n+1))
    (cap : ∀ n, m ≤ n → v n ≤ c) :
    ∃ b, ∀ n, m ≤ n → partialSum u n ≤ b := by
  refine ⟨partialSum u m - v m + c, ?_⟩
  intro n hn
  have a : partialSum u n ≤ partialSum u m - v m + v n := by
    induction hn with
    | refl => grind
    | @step n hn ih =>
      rw [partialSum]
      have := h n hn
      grind
  have := cap n hn
  grind

theorem partial_mono (u : Nat → K) (pos : ∀ n, 0 ≤ u (n+1)) {n m : Nat} (h : n ≤ m) :
    partialSum u n ≤ partialSum u m := by
  induction h with
  | refl => exact Std.le_refl _
  | @step i _ ih =>
    rw [partialSum]
    have := pos i
    grind

theorem global_bound (u : Nat → K) (pos : ∀ n, 0 ≤ u (n+1)) (m : Nat)
    (bound : ∃ b, ∀ n, m ≤ n → partialSum u n ≤ b) :
    ∃ b, ∀ n, partialSum u n ≤ b := by
  obtain ⟨b,h⟩ := bound
  refine ⟨b, ?_⟩
  intro n
  by_cases hn : m ≤ n
  · exact h n hn
  have hnm : n ≤ m := by omega
  exact Std.le_trans (partial_mono u pos hnm) (h m (Nat.le_refl _))

theorem weight_bounded (t : ExpLog K) (z : Nat → Row K) (hc : ∀ n, (z n).convex)
    (hg : ∀ n, Gram t (z n)) (cnt : Count t z) (prev : Earlier z) :
    ∃ b, ∀ n, partialSum (fun i => t.weight (G z i)) n ≤ b := by
  obtain ⟨m,hm⟩ := jumps t z hc cnt prev
  obtain ⟨C,hC,hcnt⟩ := cnt
  let V := fun n : Nat => (n:K)*t.weight (G z n) - 4000*C*t.B (G z n) (H z n)
  apply global_bound _ (fun _ => Std.le_of_lt (t.pos _)) m
  apply sum_bound _ V m 0
  · intro n hn
    unfold V
    rw [Semiring.natCast_succ]
    have h := sandwich z hc n
    exact step t (z n) (hc n) (hg n) natCast_nonneg hC h.1 h.2 (hcnt n) (hm n hn)
  · intro n _
    have h := sandwich z hc n
    have a := t.count_weight hC h.1 h.2 (hcnt n)
    have b : 0 ≤ C*t.B (G z n) (H z n) := Std.le_of_lt (mul_pos hC (t.pos _))
    unfold V
    grind

namespace ExpLog
variable (t : ExpLog K)
def invN (n : Nat) : K := t.E (-t.L (n:K))
def ell (n : Nat) : K := t.L (1+t.L (n:K))

theorem atLeastOne {n : Nat} (hn : 1 ≤ n) : (1:K) ≤ (n:K) := by
  have h := natCast_le_natCast_of_le (R := K) 1 n hn
  rw [Semiring.natCast_one] at h
  exact h

theorem one_over {n : Nat} (hn : 1 ≤ n) : (n:K)*t.invN n = 1 := by
  have h := t.cancel (t.L (n:K))
  rw [t.EL (show 0 < (n:K) by have := atLeastOne (K := K) hn; grind)] at h
  exact h

theorem invN_mono {n : Nat} (hn : 1 ≤ n) : t.invN (n+1) ≤ t.invN n := by
  have hn' := atLeastOne (K := K) hn
  have h : (n:K) ≤ ((n+1:Nat):K) := by rw [Semiring.natCast_succ]; grind
  have a := t.logMono (show 0 < (n:K) by grind) h
  apply t.mono
  grind

theorem square {n : Nat} (hn : 1 ≤ n) : t.E (-2*t.L (n:K)) ≤ 2*(t.invN n - t.invN (n+1)) := by
  have hn' := atLeastOne (K := K) hn
  have h1 := t.one_over hn
  have h2 := t.one_over (show 1 ≤ n+1 by omega)
  rw [Semiring.natCast_succ] at h2
  have h3 := mul_nonneg (show 0 ≤ (n:K)-1 by grind)
    (show 0 ≤ t.invN n by exact Std.le_of_lt (t.pos _))
  have a : t.E (-2*t.L (n:K)) = t.invN n * t.invN n := by
    unfold invN
    rw [← t.add]
    congr 1
    grind
  rw [a]
  have b : t.invN n ≤ 2*t.invN (n+1) := by
    apply (Field.IsOrdered.mul_le_mul_iff_of_pos_left (show 0 < (n:K)+1 by grind)).mp
    grind
  apply (Field.IsOrdered.mul_le_mul_iff_of_pos_left (show 0 < (n:K) by grind)).mp
  have c : (n:K)*t.invN n*t.invN n = t.invN n := by rw [h1]; grind
  grind

theorem near {g : K} {n : Nat} (hn : 1 ≤ n) (hg : 0 ≤ g) (h : g ≤ 2*t.L (n:K)) :
    t.term g n ≤ 2*t.weight g := by
  have h1 := t.log_nonneg (atLeastOne (K := K) hn)
  have h2 : 1+g ≤ t.E (t.L 2 + t.L (1+t.L (n:K))) := by
    rw [t.add, t.EL (show (0:K) < 2 by grind), t.EL (show 0 < 1+t.L (n:K) by grind)]
    grind
  have h3 := t.logMono (show 0 < 1+g by grind) h2
  rw [t.LE'] at h3
  have h4 := t.log_nonneg (show (1:K) ≤ 2 by grind)
  have h5 : 2*t.weight g = t.E (t.L 2 + (-g-99*t.L (1+g)/100)) := by
    rw [t.add, t.EL (show (0:K) < 2 by grind)]
    rfl
  rw [h5]
  apply t.mono
  grind

theorem transfer {g : K} {n : Nat} (hn : 1 ≤ n) (hg : 0 ≤ g) :
    t.term g n ≤ 2*t.weight g + 2*(t.invN n - t.invN (n+1)) := by
  by_cases h : g ≤ 2*t.L (n:K)
  · have a := t.near hn hg h
    have b := t.invN_mono hn
    grind
  · have a := t.log_nonneg (atLeastOne (K := K) hn)
    have b := t.log_nonneg (show 1 ≤ 1+t.L (n:K) by grind)
    have c : t.term g n ≤ t.E (-2*t.L (n:K)) := by apply t.mono; grind
    have d := t.square hn
    have e : 0 < t.weight g := t.pos _
    grind

end ExpLog

def Actual (t : ExpLog K) (z : Nat → Row K) := fun n => t.term (G z n) n

/-- Divergence is unboundedness of finite sums of nonnegative terms.
This formulation does not invoke completeness of the ordered field. -/
theorem bounded (t : ExpLog K) (z : Nat → Row K) (hc : ∀ n, (z n).convex)
    (hg : ∀ n, Gram t (z n)) (cnt : Count t z) (prev : Earlier z) :
    ∃ b, ∀ n, partialSum (Actual t z) n ≤ b := by
  obtain ⟨b,hb⟩ := weight_bounded t z hc hg cnt prev
  let W := fun i => t.weight (G z i)
  let V := fun n => 2*partialSum W n - 2*t.invN (n+1)
  apply global_bound _ (fun _ => Std.le_of_lt (t.pos _)) 0
  apply sum_bound _ V 0 (2*b)
  · intro n _
    have a := sandwich z hc (n+1)
    have h := t.transfer (show 1 ≤ n+1 by omega) (Std.le_trans a.1 a.2)
    unfold V W Actual
    rw [partialSum]
    grind
  · intro n _
    have h : partialSum W n ≤ b := hb n
    have p : 0 < t.invN (n+1) := t.pos _
    unfold V
    grind

theorem divergence_mono {u v : Nat → K} (h : ∀ n, 1 ≤ n → u n ≤ v n)
    (d : Diverges u) : Diverges v := by
  intro b
  obtain ⟨n,hn⟩ := d b
  have e : partialSum u n ≤ partialSum v n := by
    clear hn
    induction n with
    | zero => exact Std.le_refl _
    | succ n ih =>
      rw [partialSum, partialSum]
      have := h (n+1) (by omega)
      grind
  exact ⟨n, Std.lt_of_lt_of_le hn e⟩

namespace ExpLog
variable (t : ExpLog K)

theorem ell_unbounded (b : K) (m : Nat) : ∃ n, m ≤ n ∧ b < t.ell n := by
  obtain ⟨n, hn⟩ := t.arch (t.E (t.E (b+1)))
  let k := m+n+1
  have hk := natCast_le_natCast_of_le (R := K) n k (by unfold k; omega)
  have h1 := t.logMono (t.pos _) (show t.E (t.E (b+1)) ≤ (k:K) by grind)
  rw [t.LE'] at h1
  have h2 := t.logMono (t.pos _) (show t.E (b+1) ≤ 1+t.L (k:K) by grind)
  rw [t.LE'] at h2
  exact ⟨k, by unfold k; omega, by unfold ell; grind⟩

/-- The pointwise integral-test comparison, with log(e n)=1+log n. -/
theorem ell_step {n : Nat} (hn : 1 ≤ n) {g c : K} (hh : g ≤ t.L (n:K)+c) :
    t.ell (n+1) - t.ell n ≤ t.E c * t.term g n := by
  have h := atLeastOne (K := K) hn
  have hn' : 0 < (n:K) := by grind
  have h1 := t.log_nonneg h
  have h2 := t.log_nonneg (atLeastOne (K := K) (show 1 ≤ n+1 by omega))
  have hp : 0 < 1+t.L (n:K) := by grind
  have a := t.log_diff hn' (show 0 < ((n+1:Nat):K) by rw [Semiring.natCast_succ]; grind)
  have b := t.log_diff hp (show 0 < 1+t.L ((n+1:Nat):K) by grind)
  have w := mul_le_mul_of_nonneg_right b (Std.le_of_lt hn')
  let u := t.L (n:K) + t.L (1+t.L (n:K))
  have eq : t.E u = (1+t.L (n:K))*(n:K) := by
    unfold u
    rw [t.add, t.EL hn', t.EL hp]
    grind
  have j : t.ell (n+1) - t.ell n ≤ t.E (-u) := by
    apply (Field.IsOrdered.mul_le_mul_iff_of_pos_left (t.pos u)).mp
    rw [t.cancel, eq]
    unfold ell
    have hc := Semiring.natCast_succ (α := K) n
    grind
  apply Std.le_trans j
  unfold term
  rw [← t.add]
  apply t.mono
  have h3 := t.log_nonneg (show 1 ≤ 1+t.L (n:K) by grind)
  unfold u
  grind

end ExpLog

/-- In particular the endpoint G_N ≤ log N + O(1) is included. -/
theorem log_bound_diverges (t : ExpLog K) (z : Nat → Row K) (c : K)
    (h : Eventually (fun n => G z n ≤ t.L (n:K)+c)) : Diverges (Actual t z) := by
  obtain ⟨m,hm⟩ := h
  intro b
  obtain ⟨n,hn,hbig⟩ := t.ell_unbounded
    (t.ell (m+1) + t.E c * (b - partialSum (Actual t z) m)) (m+1)
  have a : ∀ i, m ≤ i → t.ell (i+1) ≤ t.ell (m+1) +
      t.E c * (partialSum (Actual t z) i - partialSum (Actual t z) m) := by
    intro i hi
    induction hi with
    | refl => grind
    | @step j hj ih =>
      have e : t.ell (j+1+1) - t.ell (j+1) ≤ t.E c * Actual t z (j+1) :=
        t.ell_step (n:=j+1) (by omega) (hm (j+1) (Nat.le.step hj))
      rw [partialSum]
      grind
  have k := a (n-1) (by omega)
  rw [show n-1+1 = n by omega] at k
  refine ⟨n-1, ?_⟩
  apply (Field.IsOrdered.mul_lt_mul_iff_of_pos_left (t.pos c)).mp
  grind

theorem upper_diverges (t : ExpLog K) (z : Nat → Row K) (U : Nat → K)
    (hu : ∀ n, 1 ≤ n → G z n ≤ U n)
    (hd : Diverges (fun n => t.term (U n) n)) : Diverges (Actual t z) := by
  apply divergence_mono _ hd
  intro n hn
  have h := hu n hn
  apply t.mono
  grind

/-- A single extracted history. r indexes the chosen outer subsequence,
k the refinement of that fixed r. There is no common threshold in N. -/
def Tail₂ (P : Nat → Nat → Prop) :=
  ∃ r₀, ∀ r, r₀ ≤ r → ∃ k₀, ∀ k, k₀ ≤ k → P r k
def Often₂ (P : Nat → Nat → Prop) :=
  ∀ r₀, ∃ r, r₀ ≤ r ∧ ∀ k₀, ∃ k, k₀ ≤ k ∧ P r k

theorem meet {P Q : Nat → Nat → Prop} (h : Tail₂ P) (q : Often₂ Q) :
    ∃ r k, P r k ∧ Q r k := by
  obtain ⟨r₀,hr⟩ := h
  obtain ⟨r,hrr,hk⟩ := q r₀
  obtain ⟨k₀,hk₀⟩ := hr r hrr
  obtain ⟨k,hkk,qk⟩ := hk k₀
  exact ⟨r,k,hk₀ k hkk,qk⟩

theorem tailPair {P Q T : Nat → Nat → Prop} (h : Tail₂ P) (k : Tail₂ Q)
    (f : ∀ r i, P r i → Q r i → T r i) : Tail₂ T := by
  obtain ⟨a,ha⟩ := h
  obtain ⟨b,hb⟩ := k
  refine ⟨a+b, ?_⟩
  intro r hr
  obtain ⟨c,hc⟩ := ha r (by omega)
  obtain ⟨d,hd⟩ := hb r (by omega)
  exact ⟨c+d, fun i hi => f r i (hc i (by omega)) (hd i (by omega))⟩

def product (a : Nat → K) : Nat → K
  | 0 => 1
  | n+1 => product a n * a n

def prodAt (a : Nat → Nat → Nat → K) (N r k : Nat) :=
  product (fun n => a n r k) N

def AffinityLimit (t : ExpLog K) (z : Nat → Row K) (a : Nat → Nat → Nat → K) : Prop :=
  ∀ n ε, 0 < ε → Tail₂ (fun r k => 0 ≤ a n r k ∧ a n r k ≤ 1 ∧
    a n r k ≤ t.E (-(z n).J)+ε)

theorem product_upper (t : ExpLog K) (z : Nat → Row K) (hc : ∀ n, (z n).convex)
    (a : Nat → Nat → Nat → K) (ha : AffinityLimit t z a) (N : Nat) :
    ∀ ε, 0 < ε → Tail₂ (fun r k => prodAt a N r k ≤ t.E (-45*G z N/256)+ε) := by
  induction N with
  | zero =>
    intro ε hε
    refine ⟨0, fun r _ => ⟨0, fun k _ => ?_⟩⟩
    change (1:K) ≤ t.E (-45*0/256)+ε
    rw [show (-45:K)*0/256=0 by grind, t.zero]
    grind
  | succ n ih =>
    intro ε hε
    have hx : 0 < ε/2 := by grind
    apply tailPair (ih _ hx) (ha n _ hx)
    intro r k hp hq
    let u := -45*G z n/256
    let v := -(z n).J
    have h1 := sandwich z hc n
    have h2 : t.E u ≤ 1 := by
      have h := t.mono (show u ≤ 0 by unfold u; grind)
      rw [t.zero] at h
      exact h
    have h3 := mul_le_mul_of_nonneg_right hp hq.1
    have h4 := mul_le_mul_of_nonneg_left hq.2.2 (Std.le_of_lt (t.pos u))
    have h5 := mul_le_mul_of_nonneg_left hq.2.1 (Std.le_of_lt hx)
    have h6 := mul_le_mul_of_nonneg_right h2 (Std.le_of_lt hx)
    change prodAt a n r k * a n r k ≤ t.E (-45*(G z n+(z n).cost)/256)+ε
    rw [show -45*(G z n+(z n).cost)/256 = u+v by unfold Row.cost u v; grind, t.add]
    unfold u v at *
    grind

/-- Finite-prefix testing and the lower-approximation half of the iterated
limsup. The finite inequality is needed only on the tail for this N. -/
structure TestData (t : ExpLog K) (z : Nat → Row K) (pbar : Nat → K) where
  a : Nat → Nat → Nat → K
  p : Nat → Nat → Nat → K
  prob : ∀ N, 1 ≤ N → 0 ≤ pbar N ∧ 2*pbar N ≤ 1
  lim : AffinityLimit t z a
  test : ∀ N, 1 ≤ N → Tail₂ (fun r k => 2*p N r k ≤ prodAt a N r k)
  approx : ∀ N, 1 ≤ N → ∀ ε, 0 < ε → Often₂ (fun r k => pbar N - ε ≤ p N r k)

theorem test_upper (t : ExpLog K) (z : Nat → Row K) (hc : ∀ n, (z n).convex)
    (pbar : Nat → K) (o : TestData t z pbar) (N : Nat) (hn : 1 ≤ N) :
    2*pbar N ≤ t.E (-45*G z N/256) := by
  apply Classical.byContradiction
  intro h
  let ε := (2*pbar N - t.E (-45*G z N/256))/4
  have hp : 0 < ε := by unfold ε; grind
  have h1 := product_upper t z hc o.a o.lim N ε hp
  have h2 : Tail₂ (fun r k => 2*o.p N r k ≤ t.E (-45*G z N/256)+ε) :=
    tailPair (o.test N hn) h1 (fun _ _ u v => Std.le_trans u v)
  obtain ⟨r,k,h3,h4⟩ := meet h2 (o.approx N hn ε hp)
  unfold ε at *
  grind

open Classical in
noncomputable def powered (t : ExpLog K) (p : K) (n : Nat) : K :=
  if 0 < 2*p then t.E (256*t.L (2*p)/45-99*t.ell n/100) else 0

theorem test_diverges (t : ExpLog K) (z : Nat → Row K) (hc : ∀ n, (z n).convex)
    (pbar : Nat → K) (o : TestData t z pbar)
    (hd : Diverges (fun n => powered t (pbar n) n)) : Diverges (Actual t z) := by
  apply divergence_mono _ hd
  intro n hn
  unfold powered
  split
  · next hp =>
      have h := t.logMono hp (test_upper t z hc pbar o n hn)
      rw [t.LE'] at h
      unfold ExpLog.ell
      apply t.mono
      grind
  · exact Std.le_of_lt (t.pos _)

/-- A candidate keeps k low eigenvalues. h=k+1 and T₀ are fixed before r. -/
structure Seed (K : Type) [LT K] [Zero K] where
  k : Nat
  T₀ : K
  pos : 0 < T₀

namespace Seed
def h (s : Seed K) : K := ((s.k+1:Nat):K)
def g (s : Seed K) : K := 16*s.h/s.T₀
def time (s : Seed K) (j : Nat) : K := (2:K)^j * s.T₀

theorem height (s : Seed K) : 1 ≤ s.h := ExpLog.atLeastOne (by omega)

theorem rate (s : Seed K) : 0 < s.g ∧ s.g*s.T₀ = 16*s.h := by
  have h1 := s.height
  have h2 := s.pos
  have h3 : s.T₀ ≠ 0 := by grind
  unfold g
  rw [Field.div_eq_mul_inv]
  constructor
  · exact mul_pos (by grind) (Field.IsOrdered.inv_pos_iff.mpr h2)
  · rw [Semiring.mul_assoc, Field.inv_mul_cancel h3]
    grind

omit [LE K] [LawfulOrderLT K] [IsLinearOrder K] [OrderedRing K] in
theorem twice (s : Seed K) (j : Nat) : s.time (j+1) = 2*s.time j := by
  unfold time
  rw [Semiring.pow_succ]
  grind

theorem large_time (s : Seed K) (j : Nat) : ((j:K)+1)*s.T₀ ≤ s.time j := by
  induction j with
  | zero =>
    unfold time
    rw [Semiring.pow_zero,Semiring.natCast_zero]
    grind
  | succ j ih =>
    rw [s.twice, Semiring.natCast_succ]
    have := mul_nonneg (natCast_nonneg (R := K) (a := j)) (Std.le_of_lt s.pos)
    grind

theorem time_pos (s : Seed K) (j : Nat) : 0 < s.time j := by
  have a := s.large_time j
  have b := mul_pos (show 0 < (j:K)+1 by have := natCast_nonneg (R := K) (a := j); grind) s.pos
  exact Std.lt_of_lt_of_le b a

/-- Only the number of steps depends on the original period. -/
theorem select (s : Seed K) (t : ExpLog K) (R : K) (hR : 2*s.T₀ ≤ R) :
    ∃ j, 2*s.time j ≤ R ∧ R < 4*s.time j := by
  apply Classical.byContradiction
  intro h
  have a : ∀ j, 2*s.time j ≤ R := by
    intro j
    induction j with
    | zero =>
      unfold time
      rw [Semiring.pow_zero]
      grind
    | succ j ih =>
      have e : ¬R < 4*s.time j := fun e => h ⟨j,ih,e⟩
      rw [s.twice]
      grind
  obtain ⟨n,hn⟩ := t.arch (R*s.T₀⁻¹)
  have b := mul_lt_mul_of_pos_right hn s.pos
  rw [Semiring.mul_assoc, Field.inv_mul_cancel (show s.T₀ ≠ 0 by have := s.pos; grind)] at b
  have c := a n
  have d := s.large_time n
  have e := s.time_pos n
  have f := s.pos
  grind

end Seed

/-- r indexes the original periods along one extraction. i indexes refinement
at that fixed r. Φ is the type of designated supported phases. -/
structure History (K Φ : Type) [Field K] [LT K] where
  R : Nat → K
  D₂ : Seed K → K
  D₁ : Seed K → Nat → K
  trace₁ : Nat → K → K
  tail₁ : Nat → K → Nat → K
  entropy : Nat → Nat → K
  rawTail : Nat → Nat → K → Nat → K
  rank : Nat → Nat → K → Nat
  spectrum : Φ → K → Prop

variable {Φ : Type}
def Strict (t : ExpLog K) (X : History K Φ) (s : Seed K) :=
  X.D₂ s < t.E (-112*s.h)

def Gap (X : History K Φ) (g : K) : Prop :=
  ∀ ξ e, X.spectrum ξ e → 0 < e → g ≤ e

/-- Independent physical hypotheses. entropy denotes S_R(R/2).
The low-window statement uses unbounded rank under a bounded entropy cap.
It does not assume a spectral gap or a uniform raw count. -/
structure Bridge (t : ExpLog K) (X : History K Φ) : Prop where
  large : ∀ b, Eventually (fun r => b ≤ X.R r)
  compact : ∀ s ε, 0 < ε → Eventually (fun r => X.D₁ s r ≤ X.D₂ s + ε)
  boots : ∀ s r j, X.D₁ s r < t.E (-112*s.h) →
    s.time j ≤ X.R r → X.R r ≤ 8*s.time j →
    X.trace₁ r (s.time j) ≤ s.h ∧
    X.tail₁ r (s.time j) s.k ≤ t.E (-(16*(2:K)^j + 6*(j:K) + 96)*s.h)
  cool : ∀ r T, 0 < T → 2*T ≤ X.R r → X.trace₁ r (X.R r/2) ≤ X.trace₁ r T
  refineS : ∀ r h, 0 < h → X.trace₁ r (X.R r/2) ≤ h →
    Eventually (fun i => X.entropy r i ≤ t.L h + 1)
  refineT : ∀ r T k b, 0 < T → X.tail₁ r T k < b →
    Eventually (fun i => X.rawTail r i T k < b)
  heat : ∀ r i T k a, 0 < T → k < X.rank r i a →
    t.E (-a*T) ≤ X.rawTail r i T k
  low : ∀ ξ e a, X.spectrum ξ e → 0 < e → e < a → ∀ c k,
    Often₂ (fun r i => c < X.entropy r i ∨ k < X.rank r i a)

theorem time_tail (t : ExpLog K) (s : Seed K) (j : Nat) {a : K} (ha : a < s.g) :
    t.E (-(16*(2:K)^j+6*(j:K)+96)*s.h) < t.E (-a*s.time j) := by
  have h1 := mul_lt_mul_of_pos_right ha (s.time_pos j)
  have h2 : s.g * s.time j = 16*(2:K)^j*s.h := by
    unfold Seed.time
    have := s.rate.2
    rw [show s.g * (2^j * s.T₀) = 2^j*(s.g*s.T₀) by grind, this]
    grind
  have h3 := s.height
  have h4 := mul_nonneg (natCast_nonneg (R := K) (a := j)) (show 0 ≤ s.h by grind)
  apply Classical.byContradiction
  intro h
  have h5 := t.logMono (t.pos (-a*s.time j))
    (show t.E (-a*s.time j) ≤ t.E (-(16*(2:K)^j+6*(j:K)+96)*s.h) by grind)
  rw [t.LE',t.LE'] at h5
  grind

theorem return_raw (t : ExpLog K) (X : History K Φ) (b : Bridge t X)
    (s : Seed K) (hs : Strict t X s) {a : K} (ha : a < s.g) :
    Tail₂ (fun r i => X.entropy r i ≤ t.L s.h + 1 ∧ X.rank r i a ≤ s.k) := by
  unfold Strict at hs
  let ε := (t.E (-112*s.h) - X.D₂ s)/2
  obtain ⟨r₀,h₀⟩ := b.compact s ε (by unfold ε; grind)
  obtain ⟨r₁,h₁⟩ := b.large (2*s.T₀)
  refine ⟨r₀+r₁, ?_⟩
  intro r hr
  have h₂ := h₀ r (by omega)
  have h₃ : X.D₁ s r < t.E (-112*s.h) := by unfold ε at h₂; grind
  obtain ⟨j,hj,hj'⟩ := s.select t (X.R r) (h₁ r (by omega))
  have hp := s.time_pos j
  obtain ⟨hu,hv⟩ := b.boots s r j h₃ (by grind) (by grind)
  have hw := Std.le_trans (b.cool r (s.time j) hp hj) hu
  obtain ⟨i₀,hi₀⟩ := b.refineS r s.h (by have := s.height; grind) hw
  obtain ⟨i₁,hi₁⟩ := b.refineT r (s.time j) s.k _ hp
    (Std.lt_of_le_of_lt hv (time_tail t s j ha))
  refine ⟨i₀+i₁, ?_⟩
  intro i hi
  refine ⟨hi₀ i (by omega), ?_⟩
  by_cases hc : X.rank r i a ≤ s.k
  · exact hc
  have u := b.heat r i (s.time j) s.k a hp (by omega)
  have v := hi₁ i (by omega)
  grind

theorem return_phase (t : ExpLog K) (X : History K Φ) (b : Bridge t X)
    (s : Seed K) (hs : Strict t X s) : Gap X s.g := by
  intro ξ e he hp
  apply Classical.byContradiction
  intro h
  let a := (e+s.g)/2
  have h₁ := return_raw t X b s hs (a := a) (by unfold a; grind)
  have h₂ := b.low ξ e a he hp (by unfold a; grind) (t.L s.h + 1) s.k
  obtain ⟨r,i,h₃,h₄⟩ := meet h₁ h₂
  grind

/-- Endpoint equalities alone do not yield the extra spectral information. -/
theorem hinge_no_gram (t : ExpLog K) :
    let u : Row K := ⟨0,0,0,0,0,0,1/2,8,16⟩
    u.convex ∧ ¬Gram t u := by
  intro u
  have hc : u.convex := by unfold Row.convex u; grind
  refine ⟨hc, ?_⟩
  intro hg
  have h := (chord t u hc hg).2
  unfold Row.cost Row.A Row.J u at h
  grind

/-- No regularity or jump restriction on a measured upper bound. -/
theorem prefix_upper (z : Nat → Row K) (B : Nat → K)
    (hb : ∀ n, (z n).J ≤ B n) (N : Nat) : G z N ≤ 256*pref B N/45 := by
  induction N with
  | zero =>
    change (0:K) ≤ 256*0/45
    grind
  | succ n ih =>
    change G z n + 256*(z n).J/45 ≤ 256*(pref B n+B n)/45
    have := hb n
    grind

/-- Physics still required on the same trace and extraction. In particular,
the affine pressure estimate is conditional on absence of a strict seed. -/
structure Inputs (t : ExpLog K) (X : History K Φ) (z : Nat → Row K) : Prop where
  convex : ∀ n, (z n).convex
  gram : ∀ n, Gram t (z n)
  earlier : Earlier z
  count : (¬∃ s, Strict t X s) → Count t z
  bridge : Bridge t X

def Conclusion (t : ExpLog K) (X : History K Φ) : Prop :=
  ∃ s, Strict t X s ∧ 0 < s.g ∧ s.g*s.T₀ = 16*s.h ∧ Gap X s.g

theorem series_gap (t : ExpLog K) (X : History K Φ) (z : Nat → Row K)
    (i : Inputs t X z) (d : Diverges (Actual t z)) : Conclusion t X := by
  have start : ∃ s, Strict t X s := by
    apply Classical.byContradiction
    intro h
    obtain ⟨b,hb⟩ := bounded t z i.convex i.gram (i.count h) i.earlier
    obtain ⟨n,hn⟩ := d b
    have := hb n
    grind
  obtain ⟨s,hs⟩ := start
  exact ⟨s,hs,s.rate.1,s.rate.2,return_phase t X i.bridge s hs⟩

theorem error_series_gap (t : ExpLog K) (X : History K Φ) (z : Nat → Row K)
    (i : Inputs t X z) (pbar : Nat → K) (o : TestData t z pbar)
    (d : Diverges (fun n => powered t (pbar n) n)) : Conclusion t X :=
  series_gap t X z i (test_diverges t z i.convex pbar o d)

theorem upper_series_gap (t : ExpLog K) (X : History K Φ) (z : Nat → Row K)
    (i : Inputs t X z) (B : Nat → K) (hb : ∀ n, (z n).J ≤ B n)
    (d : Diverges (fun n => t.term (256*pref B n/45) n)) : Conclusion t X :=
  series_gap t X z i (upper_diverges t z _ (fun n _ => prefix_upper z B hb n) d)

theorem log_gap (t : ExpLog K) (X : History K Φ) (z : Nat → Row K)
    (i : Inputs t X z) (h : ∃ c, Eventually (fun n => G z n ≤ t.L (n:K)+c)) :
    Conclusion t X := by
  obtain ⟨c,hc⟩ := h
  exact series_gap t X z i (log_bound_diverges t z c hc)

#print axioms Row.compare
#print axioms Row.sharp
#print axioms ExpLog.logMono
#print axioms ExpLog.log_one
#print axioms ExpLog.log_nonneg
#print axioms ExpLog.shift_exp
#print axioms ExpLog.log_diff
#print axioms ExpLog.exp_twice
#print axioms ExpLog.twenty
#print axioms ExpLog.double_lower
#print axioms ExpLog.exp27
#print axioms ExpLog.cancel
#print axioms ExpLog.small
#print axioms ExpLog.large
#print axioms chord
#print axioms rebate
#print axioms sandwich
#print axioms jumps
#print axioms ExpLog.log_cap
#print axioms ExpLog.count_weight
#print axioms ExpLog.contract
#print axioms ExpLog.loss
#print axioms abel_step
#print axioms step
#print axioms sum_bound
#print axioms partial_mono
#print axioms global_bound
#print axioms weight_bounded
#print axioms ExpLog.atLeastOne
#print axioms ExpLog.one_over
#print axioms ExpLog.invN_mono
#print axioms ExpLog.square
#print axioms ExpLog.near
#print axioms ExpLog.transfer
#print axioms bounded
#print axioms divergence_mono
#print axioms ExpLog.ell_unbounded
#print axioms ExpLog.ell_step
#print axioms log_bound_diverges
#print axioms upper_diverges
#print axioms meet
#print axioms tailPair
#print axioms product_upper
#print axioms test_upper
#print axioms test_diverges
#print axioms Seed.height
#print axioms Seed.rate
#print axioms Seed.twice
#print axioms Seed.large_time
#print axioms Seed.time_pos
#print axioms Seed.select
#print axioms time_tail
#print axioms return_raw
#print axioms return_phase
#print axioms hinge_no_gram
#print axioms prefix_upper
#print axioms series_gap
#print axioms error_series_gap
#print axioms upper_series_gap
#print axioms log_gap

end Round102
