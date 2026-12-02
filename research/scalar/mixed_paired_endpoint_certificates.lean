import Std

/-! Finite rational versions of two inequalities used for the Wilson thermal trace.
The passage to the Wilson measure and the limiting theory is addressed in the accompanying notes. -/
namespace WilsonEndpoint

def moment (k : Nat) (weights : List Rat) : Rat :=
  (weights.map (· ^ k)).sum

def pairSum : List Rat → Rat
  | [] => 0
  | x :: xs => x * xs.sum + pairSum xs

def tripleSum : List Rat → Rat
  | [] => 0
  | x :: xs => x * pairSum xs + tripleSum xs

theorem second_identity (xs : List Rat) :
    xs.sum ^ 2 = moment 2 xs + 2 * pairSum xs := by
  induction xs with
  | nil => decide +kernel
  | cons x xs ih =>
    simp only [List.sum_cons, moment, List.map_cons, pairSum] at *
    grind

theorem third_identity (xs : List Rat) :
    xs.sum ^ 3 = 3 * xs.sum * moment 2 xs - 2 * moment 3 xs + 6 * tripleSum xs := by
  induction xs with
  | nil => decide +kernel
  | cons x xs ih =>
    have h := second_identity xs
    simp only [List.sum_cons, moment, List.map_cons, tripleSum] at *
    grind

private theorem sums_nonneg (xs : List Rat) (h : ∀ x ∈ xs, 0 ≤ x) :
    0 ≤ xs.sum ∧ 0 ≤ pairSum xs ∧ 0 ≤ tripleSum xs := by
  induction xs with
  | nil => decide +kernel
  | cons x xs ih =>
    have hx := h x (by simp)
    obtain ⟨hs,hp,ht⟩ := ih (fun y hy => h y (by simp [hy]))
    have hp' := Rat.mul_nonneg hx hs
    have ht' := Rat.mul_nonneg hx hp
    simp only [List.sum_cons, pairSum, tripleSum]
    grind

/-- A high-purity trajectory crossing a threshold has a minimum three-circle excess. -/
theorem three_circle_crossing (xs : List Rat) (h : ∀ x ∈ xs, 0 ≤ x)
    (unit : xs.sum = 1) (c p : Rat)
    (pdef : p = moment 2 xs) (cdef : c * p^2 = moment 3 xs) :
    (1-p)*(2*p-1) ≤ 2*p^2*(c-1) := by
  have h3 := third_identity xs
  rw [unit, ← pdef, ← cdef] at h3
  have hpos := (sums_nonneg xs h).2.2
  grind

abbrev Entry := Rat × Rat
def normL (z : List Entry) : Rat := (z.map (fun e => e.1^2)).sum
def normR (z : List Entry) : Rat := (z.map (fun e => e.2^2)).sum
def inner (z : List Entry) : Rat := (z.map (fun e => e.1*e.2)).sum

private theorem residual_nonneg (x y : Rat) (z : List Entry) :
    0 ≤ x^2*normR z + y^2*normL z - 2*x*y*inner z := by
  induction z with
  | nil => simp [normR,normL,inner] <;> decide +kernel
  | cons e z ih =>
    have hs : 0 ≤ (x*e.2-y*e.1)^2 := Lean.Grind.OrderedRing.sq_nonneg
    simp only [normR,normL,inner,List.map_cons,List.sum_cons] at *
    grind

theorem finite_cauchy (z : List Entry) : (inner z)^2 ≤ normL z * normR z := by
  induction z with
  | nil => decide +kernel
  | cons e z ih =>
    have h := residual_nonneg e.1 e.2 z
    simp only [normR,normL,inner,List.map_cons,List.sum_cons] at *
    grind

structure Atom where
  a : Rat
  b : Rat
  v : Rat

def columns : List Atom → List Entry
  | [] => []
  | o :: os => (o.b,(1-o.v)*o.a) :: (o.a,(1+o.v)*o.b) :: columns os

def weight (z : List Atom) : Rat := (z.map (fun o => o.a^2+o.b^2)).sum
def affinity (z : List Atom) : Rat := (z.map (fun o => 2*o.a*o.b)).sum
def witness (z : List Atom) : Rat :=
  (z.map (fun o => 2*o.v*(o.a^2-o.b^2)-o.v^2*(o.a^2+o.b^2))).sum

private theorem orbit_columns (z : List Atom) :
    normL (columns z) = weight z ∧ normR (columns z) = weight z - witness z ∧
      inner (columns z) = affinity z := by
  induction z with
  | nil => decide +kernel
  | cons o z ih =>
    obtain ⟨ha,hb,hc⟩ := ih
    simp only [columns,normL,normR,inner,weight,witness,affinity,List.map_cons,List.sum_cons] at *
    grind

/-- On each pair of atoms interchanged by the endpoint symmetry the amplitude
is a or b, and the classifier is v or -v. Homogeneous in the total weight. -/
theorem endpoint_affinity_witness (z : List Atom) :
    (affinity z)^2 ≤ weight z * (weight z - witness z) := by
  obtain ⟨ha,hb,hc⟩ := orbit_columns z
  have h := finite_cauchy (columns z)
  rwa [ha,hb,hc] at h

#print axioms three_circle_crossing
#print axioms endpoint_affinity_witness

end WilsonEndpoint
