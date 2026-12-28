import Std

/-!
Finite lemmas for SKT. All sums, weights and entries in this file are rational.
The continuum, operator-norm and thermal-limit arguments are in README.md.
-/
namespace Socket261

def tot {A : Type} (l : List A) (f : A → Rat) := (l.map f).sum

section Sums
variable {A : Type}

theorem totCons (a : A) (l : List A) (f : A → Rat) :
    tot (a::l) f = f a + tot l f := by simp [tot]

theorem totMono (l : List A) (f g : A → Rat)
    (h : ∀ i ∈ l, f i ≤ g i) : tot l f ≤ tot l g := by
  induction l with
  | nil => simp [tot]
  | cons a l ih =>
    rw [totCons, totCons]
    have h₁ := h a (by simp)
    have h₂ := ih (fun i hi => h i (by simp [hi]))
    grind

theorem totAdd (l : List A) (f g : A → Rat) :
    tot l (fun i => f i + g i) = tot l f + tot l g := by
  induction l with
  | nil => simp [tot, Rat.add_zero]
  | cons a l ih => rw [totCons, totCons, totCons, ih]; grind

theorem totScale (l : List A) (c : Rat) (f : A → Rat) :
    tot l (fun i => c * f i) = c * tot l f := by
  induction l with
  | nil => simp [tot]
  | cons a l ih => rw [totCons, totCons, ih]; grind

theorem square (x : Rat) : 0 ≤ x*x := by
  rcases (Rat.le_total (a := 0) (b := x)) with h|h
  · exact Rat.mul_nonneg h h
  · have h' : 0 ≤ -x := by grind
    have := Rat.mul_nonneg h' h'
    grind

theorem totPositive (l : List A) (f : A → Rat)
    (h : ∀ i ∈ l, 0 ≤ f i) : 0 ≤ tot l f := by
  induction l with
  | nil => simp [tot]
  | cons a l ih =>
    rw [totCons]
    exact Rat.add_nonneg (h a (by simp)) (ih (fun i hi => h i (by simp [hi])))

end Sums

section Distinct
/-- Pick ordered distinct slot indices. Equal entries retain multiplicity. -/
def pick : Nat → List Rat → Rat
  | 0, _ => 1
  | n+1, l => tot l (fun x => x * pick n (l.erase x))

theorem eraseWeight (l : List Rat) (x : Rat) (h : x ∈ l) :
    (l.erase x).sum + x = l.sum := by
  induction l with
  | nil => simp at h
  | cons y l ih =>
    by_cases hxy : y = x
    · subst y
      rw [List.erase_cons_head, List.sum_cons]
      grind
    · rw [List.erase_cons_tail (by simpa using hxy), List.sum_cons, List.sum_cons]
      have := ih (by simpa [Ne.symm hxy] using h)
      grind

theorem scalarSum (l : List Rat) (t : Rat) : tot l (fun x => x*t) = l.sum*t := by
  induction l with
  | nil => simp [tot]
  | cons x l ih => rw [totCons, List.sum_cons, ih]; grind

theorem pickNonnegative (n : Nat) (l : List Rat)
    (h : ∀ x ∈ l, 0 ≤ x) : 0 ≤ pick n l := by
  induction n generalizing l with
  | zero => simp [pick]; decide
  | succ n ih =>
    rw [pick]
    exact totPositive _ _ (fun x hx =>
      Rat.mul_nonneg (h x hx) (ih _ (fun y hy => h _ (List.mem_of_mem_erase hy))))

/-- The remaining weight after at most n erasures covers x. -/
theorem distinctLower (n : Nat) (l : List Rat) (x η : Rat)
    (hx : 0 ≤ x) (he : 0 ≤ η) (hb : ∀ y ∈ l, 0 ≤ y ∧ y ≤ η)
    (hs : x + (n : Rat)*η ≤ l.sum) : x^n ≤ pick n l := by
  induction n generalizing l with
  | zero => simp [pick]
  | succ n ih =>
    rw [Rat.pow_succ, pick]
    rw [Rat.natCast_add] at hs
    have ho : ((1 : Nat) : Rat) = 1 := rfl
    rw [ho] at hs
    have h₁ := totMono l (fun y => y * x^n) (fun y => y * pick n (l.erase y)) (by
      intro y hy
      apply Rat.mul_le_mul_of_nonneg_left _ (hb y hy).1
      apply ih (l.erase y) (fun z hz => hb z (List.mem_of_mem_erase hz))
      have h₂ := eraseWeight l y hy
      have h₃ := (hb y hy).2
      grind)
    rw [scalarSum] at h₁
    have h₄ := Rat.mul_nonneg (Rat.natCast_nonneg (a := n)) he
    have h₅ : x ≤ l.sum := by grind
    have h₆ := Rat.mul_le_mul_of_nonneg_left h₅ (Rat.pow_nonneg (n := n) hx)
    grind

theorem bernoulli (x : Rat) (n : Nat) (hx : 0 ≤ x) :
    1 + (n : Rat)*(x-1) ≤ x^n := by
  induction n with
  | zero => simp [Rat.pow_zero]; grind
  | succ n ih =>
    rw [Rat.pow_succ, Rat.natCast_add]
    have ho : ((1 : Nat) : Rat) = 1 := rfl
    rw [ho]
    have h₁ := Rat.mul_le_mul_of_nonneg_right ih hx
    have h₂ := Rat.mul_nonneg (Rat.natCast_nonneg (a := n)) (square (x-1))
    grind

theorem distinctExcess (l : List Rat) (n : Nat) {η : Rat}
    (he : 0 ≤ η) (hb : ∀ y ∈ l, 0 ≤ y ∧ y ≤ η) :
    (n : Rat) * max 0 (l.sum - 1)
       ≤ n * (n * η) + pick n l := by
  have hn : 0 ≤ (n : Rat) := Rat.natCast_nonneg
  have hp := pickNonnegative n l (fun x hx => (hb x hx).1)
  have hη := Rat.mul_nonneg hn he
  rw [Rat.max_def]
  split
  · by_cases h : 0 ≤ l.sum - n * η
    · have h₁ := bernoulli _ n h
      have h₂ := distinctLower n l _ _ h he hb (by grind)
      grind
    · have h₁ := Rat.mul_le_mul_of_nonneg_left
        (show l.sum - 1 ≤ n * η by grind) hn
      grind
  · have := Rat.mul_nonneg hn hη
    grind

theorem clipLoss (x t : Rat) (hx : 0 ≤ x) (ht : 0 ≤ t) :
    t*(x - min x t) ≤ x*x := by
  rw [Rat.min_def]
  split
  · have := square x
    grind
  · have h := Rat.mul_le_mul_of_nonneg_right (show t ≤ x by grind) hx
    have h₂ := Rat.mul_nonneg ht ht
    grind

theorem splitExcess (x y u v : Rat) (hx : u ≤ x) (hy : v ≤ y) :
    x-u ≤ x+y-(u+v) ∧ y-v ≤ x+y-(u+v) := by grind

end Distinct

section FiniteBounds
variable {I : Type}

theorem weightedSquare (l : List I) (p f : I → Rat)
    (hp : ∀ i ∈ l, 0 ≤ p i) (hz : tot l p ≤ 1) :
    let s := tot l (fun i => p i * f i)
    s*s ≤ tot l (fun i => p i * (f i * f i)) := by
  let s := tot l (fun i => p i * f i)
  have h := totMono l (fun i => (2*s) * (p i * f i))
    (fun i => (s*s)*p i + p i * (f i * f i)) (by
      intro i hi
      have := Rat.mul_nonneg (hp i hi) (square (s - f i))
      grind)
  rw [totAdd, totScale, totScale] at h
  have h₁ := Rat.mul_le_mul_of_nonneg_left hz (square s)
  change s*s ≤ _
  grind

/-- SKT8 after the pointwise log second difference estimate. -/
theorem oneStep (l : List I) (p f g : I → Rat) (d : Rat)
    (hp : ∀ i ∈ l, 0 ≤ p i) (hz : tot l p ≤ 1)
    (h : ∀ i ∈ l, f i * f i ≤ d*g i) :
    let s := tot l (fun i => p i * f i)
    s*s ≤ d * tot l (fun i => p i * g i) := by
  have h₁ := totMono l (fun i => p i * (f i * f i))
    (fun i => d * (p i * g i)) (by
      intro i hi
      have := Rat.mul_le_mul_of_nonneg_left (h i hi) (hp i hi)
      grind)
  rw [totScale] at h₁
  exact Rat.le_trans (weightedSquare l p f hp hz) h₁

theorem twoSpeeds (x y : Rat) : (x+y)*(x+y) ≤ 2*(x*x+y*y) := by
  have := square (x-y)
  grind

theorem differenceSum (l : List I) (p q : I → Rat) :
    tot l (fun i => (p i-q i)*(p i-q i))
       = tot l (fun i => p i*p i) + tot l (fun i => q i*q i)
           - 2*tot l (fun i => p i*q i) := by
  induction l with
  | nil => simp [tot]; grind
  | cons a l ih => rw [totCons, totCons, totCons, totCons, ih]; grind

theorem fiveFaces (d e t : Rat) (he : e ≤ 4*d) (ht : t ≤ d) :
    e+t ≤ 5*d ∧ 2*e+2*t ≤ 10*d := by grind

theorem blockBound (a b g h m : Rat) (h₁ : a*a ≤ b*g) (h₂ : m*m ≤ h) :
    (a+m)*(a+m) ≤ 2*(b*g+h) := by
  have := twoSpeeds a m
  grind

theorem massFromMedian (x m : Rat) :
    m*m ≤ 2*x*x+2*(x-m)*(x-m) := by
  have := square (2*x-m)
  grind

theorem badEdges (r l β e b : Rat) (hr : r*β ≤ l) (he : 0 ≤ e)
    (hb : 0 ≤ b) (hl : 0 ≤ l) :
    r*β*e ≤ l*(e+b) := by
  have := Rat.mul_le_mul_of_nonneg_right hr he
  have := Rat.mul_nonneg hb hl
  grind

theorem capTotal (t : Rat) (l : List I) (f : I → Rat)
    (hf : ∀ i ∈ l, 0 ≤ f i) (ht : ∀ i ∈ l, f i ≤ t) :
    tot l (fun i => f i * f i) ≤ t * tot l f := by
  rw [← totScale]
  exact totMono l _ _ (fun i hi => Rat.mul_le_mul_of_nonneg_right (ht i hi) (hf i hi))

theorem fourthLoss (h : Rat) (h₁ : 0 ≤ h) (h₂ : h ≤ 1) :
    1 - (h*h)*(h*h) ≤ 4*(1-h) := by
  have h₃ := Rat.mul_le_mul_of_nonneg_left h₂ h₁
  have h₄ : h*h ≤ 1 := by grind
  have h₅ := Rat.mul_nonneg (show 0 ≤ 1 - h*h by grind)
    (show 0 ≤ 1 - h*h by grind)
  have := square (1-h)
  grind

end FiniteBounds

section Affinities
variable {I : Type}

/-- A Cauchy estimate for an inner product with the second column of norm at most one. -/
theorem columnSquare (l : List I) (x y : I → Rat)
    (hy : tot l (fun i => y i * y i) ≤ 1) :
    let s := tot l (fun i => x i * y i)
    s*s ≤ tot l (fun i => x i * x i) := by
  let s := tot l (fun i => x i * y i)
  have h := totMono l (fun i => (2*s)*(x i*y i))
    (fun i => (s*s)*(y i*y i) + x i*x i) (by
      intro i _
      have := square (x i - s*y i)
      grind)
  rw [totAdd, totScale, totScale] at h
  have h₁ := Rat.mul_le_mul_of_nonneg_left hy (square s)
  change s*s ≤ _
  grind

/-- SKT17. The hidden affinities are h, the two marginal density roots are x and y. -/
theorem transferLoss (l : List I) (x y h : I → Rat)
    (hy : tot l (fun i => y i * y i) ≤ 1)
    (hh : ∀ i ∈ l, 0 ≤ h i ∧ h i ≤ 1) :
    let s := tot l (fun i => (x i*h i) * y i)
    1 - tot l (fun i => x i*x i*h i) ≤ 2*(1-s) := by
  let s := tot l (fun i => (x i*h i) * y i)
  have h₁ := columnSquare l (fun i => x i*h i) y hy
  have h₂ := totMono l (fun i => (x i*h i) * (x i*h i))
             (fun i => x i*x i*h i) (by
    intro i hi
    have h₃ := Rat.mul_nonneg (square (x i)) (hh i hi).1
    have h₄ := Rat.mul_le_mul_of_nonneg_left (hh i hi).2 h₃
    grind)
  have h₄ := Rat.le_trans h₁ h₂
  have := square (1-s)
  change 1 - _ ≤ 2*(1-s)
  grind

theorem hiddenSplit (l : List I) (w h : I → Rat) :
    1 - tot l (fun i => w i*h i)
     = 1 - tot l w + tot l (fun i => w i*(1-h i)) := by
  induction l with
  | nil => simp [tot]; grind
  | cons a l ih => rw [totCons, totCons, totCons]; grind

theorem twoWalls (l : List I) (p q : I → Rat) (m : Rat)
    (hp : tot l (fun i => p i*p i) = m)
    (hq : tot l (fun i => q i*q i) = m) :
    tot l (fun i => (p i-q i)*(p i-q i))
      = 2*(m-tot l (fun i => p i*q i)) := by
  rw [differenceSum, hp, hq]
  grind

theorem zeroBySquare (l : List I) (p : I → Rat)
    (hp : tot l (fun i => p i*p i) = 0) : ∀ i ∈ l, p i = 0 := by
  induction l with
  | nil => simp
  | cons a l ih =>
    rw [totCons] at hp
    have := totPositive l _ (fun i _ => square (p i))
    have := square (p a)
    have ht : p a*p a=0 := by grind
    have ha := (Rat.mul_eq_zero.mp ht).elim id id
    have hh := ih (by grind)
    grind

theorem oppositeBoxes (l : List I) (p q : I → Rat) (b c : Rat)
    (hb : 0 ≤ b) (hc : 0 ≤ c)
    (hp : tot l (fun i => p i*p i) = b*b)
    (hq : tot l (fun i => q i*q i) = c*c) :
    tot l (fun i => p i*q i) ≤ b*c := by
  by_cases h : 0 < b*c
  · have h₁ := totMono l (fun i => (2*b*c)*(p i*q i))
      (fun i => (c*c)*(p i*p i)+(b*b)*(q i*q i)) (by
        intro i _
        have := square (c*p i - b*q i)
        grind)
    rw [totAdd, totScale, totScale, totScale, hp, hq] at h₁
    apply Rat.le_of_mul_le_mul_left _ h
    grind
  · have h₂ : b*c=0 := by have := Rat.mul_nonneg hb hc; grind
    have hi := totMono l (fun i => p i*q i) (fun i => (0 : Rat)*p i) (by
      intro i hh
      rcases Rat.mul_eq_zero.mp h₂ with h₃|h₃
      · have hz := zeroBySquare l p (by rw [hp,h₃]; grind) _ hh
        rw [hz]; grind
      · have hz := zeroBySquare l q (by rw [hq,h₃]; grind) _ hh
        rw [hz]; grind)
    rw [totScale] at hi
    grind

end Affinities

section Seam
variable {I J : Type}

/-- Evaluate either adjacent wall by first integrating the actual seam variables. -/
theorem exchange (l : List I) (m : List J) (f : I → J → Rat) :
    tot l (fun i => tot m (f i)) = tot m (fun j => tot l (fun i => f i j)) := by
  induction l with
  | nil =>
    change 0 = tot m (fun _ => (0 : Rat))
    induction m with
    | nil => rfl
    | cons j m ih => rw [totCons, ← ih]; grind
  | cons i l ih =>
    rw [totCons]
    simp only [totCons]
    rw [totAdd, ih]

/-- Frobenius pairing for the opposite wall after fixing a pair of control values. -/
theorem oppositeTrace (l : List I) (m : List J)
    (u v : I → J → Rat) (K : I → I → Rat) :
    tot l (fun i => tot l (fun j =>
       K i j * tot m (fun w => u i w * v j w))) =
    tot l (fun i => tot m (fun w =>
       u i w * tot l (fun j => K i j * v j w))) := by
  have h : ∀ i,
      tot l (fun j => K i j * tot m (fun w => u i w * v j w)) =
      tot m (fun w => u i w * tot l (fun j => K i j * v j w)) := by
    intro i
    simp only [← totScale]
    rw [exchange]
    have hs : ∀ j w, K i j * (u i w * v j w) = u i w * (K i j * v j w) := by
      intro j w; grind
    simp only [hs]
  simp only [h]

/-- If both base and shifted weights use the same flip, their product agrees. -/
theorem slotFlip (l : List I) (a : Rat) (K x y : I → Rat)
    (h : ∀ i ∈ l, y i = x i) (ratio : Rat)
    (hr : a*ratio = tot l (fun i => K i * y i)) :
    tot l (fun i => K i*x i) = a*ratio := by
  rw [hr]
  clear hr
  induction l with
  | nil => rfl
  | cons i l ih =>
    rw [totCons, totCons, h i (by simp), ih (fun j hj => h j (by simp [hj]))]

theorem cutoffLoss (f a : Rat) (hf : 0 ≤ f) :
    let g := if f ≤ a then f else 0
    0 ≤ g ∧ g ≤ f ∧ g*g ≤ a*g := by
  split
  · exact ⟨hf, Rat.le_refl, Rat.mul_le_mul_of_nonneg_right (by assumption) hf⟩
  · grind

theorem slotsSecond (k a : Rat) (hk : 0 ≤ k) :
    k*(k-1) + k*(a*k) ≤ (1+a)*k*k := by grind

theorem orbitRestriction (a b : Rat) (i j : I) (τ : I → I)
    [DecidableEq I] (h : (if i=j then a else 0) + (if τ i=j then b else 0) > 0) :
    j=i ∨ j=τ i := by grind

end Seam
end Socket261
#print axioms Socket261.totCons
#print axioms Socket261.totMono
#print axioms Socket261.totAdd
#print axioms Socket261.totScale
#print axioms Socket261.square
#print axioms Socket261.totPositive
#print axioms Socket261.eraseWeight
#print axioms Socket261.scalarSum
#print axioms Socket261.pickNonnegative
#print axioms Socket261.distinctLower
#print axioms Socket261.bernoulli
#print axioms Socket261.distinctExcess
#print axioms Socket261.clipLoss
#print axioms Socket261.splitExcess
#print axioms Socket261.weightedSquare
#print axioms Socket261.oneStep
#print axioms Socket261.twoSpeeds
#print axioms Socket261.differenceSum
#print axioms Socket261.fiveFaces
#print axioms Socket261.blockBound
#print axioms Socket261.massFromMedian
#print axioms Socket261.badEdges
#print axioms Socket261.capTotal
#print axioms Socket261.fourthLoss
#print axioms Socket261.columnSquare
#print axioms Socket261.transferLoss
#print axioms Socket261.hiddenSplit
#print axioms Socket261.twoWalls
#print axioms Socket261.zeroBySquare
#print axioms Socket261.oppositeBoxes
#print axioms Socket261.exchange
#print axioms Socket261.oppositeTrace
#print axioms Socket261.slotFlip
#print axioms Socket261.cutoffLoss
#print axioms Socket261.slotsSecond
#print axioms Socket261.orbitRestriction
