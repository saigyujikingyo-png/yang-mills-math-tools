import Std

/-!
Rotor260. Rational finite packing estimates and permutation counting.
This file is self-contained in Lean Std. It never opens a project lake directory.
-/
namespace Rotor260

section Packing
variable {A : Type} {a b c d : Rat}

def total (l : List A) (f : A → Rat) : Rat := (l.map f).sum

theorem totalCons (a : A) (l : List A) (f : A → Rat) :
    total (a :: l) f = f a + total l f := by
  simp [total]

theorem totalMono (l : List A) (f g : A → Rat)
    (h : ∀ x ∈ l, f x ≤ g x) : total l f ≤ total l g := by
  induction l with
  | nil => simp [total]
  | cons a l ih =>
    rw [totalCons, totalCons]
    have h₁ := h a (by simp)
    have h₂ := ih (fun x hx => h x (by simp [hx]))
    grind

theorem totalAdd (l : List A) (f g : A → Rat) :
    total l (fun x => f x + g x) = total l f + total l g := by
  induction l with
  | nil => simp [total, Rat.add_zero]
  | cons a l ih => rw [totalCons, totalCons, totalCons, ih]; grind

theorem totalScale (l : List A) (k : Rat) (f : A → Rat) :
    total l (fun x => k * f x) = k * total l f := by
  induction l with
  | nil => simp [total]
  | cons a l ih => rw [totalCons, totalCons, ih]; grind

theorem totalNonneg (l : List A) (f : A → Rat) (h : ∀ x ∈ l, 0 ≤ f x) :
    0 ≤ total l f := by
  induction l with
  | nil => simp [total]
  | cons a l ih =>
    rw [totalCons]
    exact Rat.add_nonneg (h a (by simp)) (ih (fun x hx => h x (by simp [hx])))

theorem ratSquare (a : Rat) : 0 ≤ a * a := by
  rcases (Rat.le_total (a := 0) (b := a)) with h | h
  · exact Rat.mul_nonneg h h
  · have u : 0 ≤ -a := by grind
    have v := Rat.mul_nonneg u u
    grind

/-- The thinned law has weights w. The original law has weights w x. -/
theorem marginalBound (l : List A) (w x : A → Rat) {r m : Rat}
    (hr : 0 ≤ r) (hm : 0 ≤ m)
    (hw : ∀ i ∈ l, 0 ≤ w i) (hx : ∀ i ∈ l, 1 ≤ x i)
    (hd : ∀ i ∈ l, r ≤ x i)
    (hs : total l (fun i => w i * x i) ≤ r * m) :
    total l w ≤ m := by
  by_cases h : r = 0
  · have lt := totalMono l w (fun i => w i * x i) (by
      intro i hi
      have he := Rat.mul_le_mul_of_nonneg_left (hx i hi) (hw i hi)
      grind)
    rw [h, Rat.zero_mul] at hs; grind
  · have lt := totalMono l (fun i => r * w i) (fun i => w i * x i) (by
      intro i hi
      have he := Rat.mul_le_mul_of_nonneg_left (hd i hi) (hw i hi)
      grind)
    rw [totalScale] at lt
    exact Rat.le_of_mul_le_mul_left (Rat.le_trans lt hs) (by grind)

theorem youngPoint (u v x h : Rat) (hh : 0 ≤ h) :
    2*u*v*(h*x) ≤ u*u*h + v*v*(h*(x*x)) := by
  have hk := Rat.mul_nonneg hh (ratSquare (u-v*x))
  grind

theorem weightedSecond (l : List A) (w x f : A → Rat) {d : Rat}
    (hd : 0 ≤ d) (hw : ∀ i ∈ l, 0 ≤ w i) (hf : ∀ i ∈ l, f i ≤ d)
    (hb : total l (fun i => w i * (x i * x i)) ≤ 3) :
    total l (fun i => (w i * f i) * (x i * x i)) ≤ 3*d := by
  have h := totalMono l (fun i => (w i * f i) * (x i * x i))
      (fun i => d * (w i * (x i * x i))) (by
    intro i hi
    have ht := Rat.mul_le_mul_of_nonneg_right
      (Rat.mul_le_mul_of_nonneg_left (hf i hi) (hw i hi)) (ratSquare (x i))
    grind)
  rw [totalScale] at h
  have hm := Rat.mul_le_mul_of_nonneg_left hb hd
  grind

theorem weightedCauchy (l : List A) (h x : A → Rat) {b : Rat}
    (hb : 0 < b) (hh : ∀ i ∈ l, 0 ≤ h i)
    (hd : total l (fun i => h i * (x i * x i)) ≤ b) :
    let s := total l (fun i => h i * x i)
    s * s ≤ b * total l h := by
  let s := total l (fun i => h i * x i)
  have h₁ := totalMono l
    (fun i => 2*b*s*(h i*x i))
    (fun i => b*b*h i + s*s*(h i*(x i*x i)))
    (fun i hi => youngPoint b s (x i) (h i) (hh i hi))
  rw [totalAdd, totalScale, totalScale, totalScale] at h₁
  have h₂ := Rat.mul_le_mul_of_nonneg_left hd (ratSquare s)
  change s * s ≤ b * total l h
  apply Rat.le_of_mul_le_mul_left _ hb
  grind

/-- Simultaneous quantitative preservation of each entry of the finite matrix. -/
theorem packingSandwich (l : List A) (w x f : A → Rat) {d : Rat}
    (hd : 0 < d) (hw : ∀ i ∈ l, 0 ≤ w i) (hx : ∀ i ∈ l, 1 ≤ x i)
    (hf : ∀ i ∈ l, 0 ≤ f i ∧ f i ≤ d)
    (hb : total l (fun i => w i * (x i * x i)) ≤ 3) :
    let s := total l (fun i => (w i * f i) * x i)
    let t := total l (fun i => w i * f i)
    s*s ≤ 3*d*t ∧ t ≤ s := by
  have hf₀ := fun i hi => Rat.mul_nonneg (hw i hi) (hf i hi).1
  have he := weightedSecond l w x f (by exact (show 0 ≤ d by grind))
    hw (fun i hi => (hf i hi).2) hb
  constructor
  · exact weightedCauchy l (fun i => w i * f i) x (by grind) hf₀ he
  · apply totalMono
    intro i hi
    have ht := Rat.mul_le_mul_of_nonneg_left (hx i hi) (hf₀ i hi)
    grind

theorem zeroPattern {s t : Rat}
    (hl : s*s ≤ d*t) (hu : t ≤ s) (ht : 0 ≤ t) : s = 0 ↔ t = 0 := by
  constructor
  · intro h; grind
  · intro h
    have hs : s*s = 0 := by rw [h, Rat.mul_zero] at hl; exact Rat.le_antisymm hl (ratSquare s)
    exact (Rat.mul_eq_zero.mp hs).elim id id

theorem squareUnique (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hs : a*a = b*b) : a = b := by
  have hz : (a-b)*(a+b) = 0 := by grind
  rcases Rat.mul_eq_zero.mp hz with h | h <;> grind

/-- The incoming and outgoing squared weights of a normal cycle agree. -/
theorem normalCycle (w : Nat → Rat) (hn : ∀ i, 0 ≤ w i)
    (hb : ∀ i, w i * w i = w (i+1) * w (i+1)) (k : Nat) :
    w k = w 0 := by
  induction k with
  | zero => rfl
  | succ k ih => exact (squareUnique (hn k) (hn (k+1)) (hb k)).symm.trans ih

end Packing

section Counting
variable {A B : Type} [DecidableEq A] [DecidableEq B]

omit [DecidableEq A] in
/-- A finite injection, proved by erasing one image at a time. -/
theorem injectiveCount (xs : List A) (ys : List B) (f : A → B)
    (hd : xs.Nodup) (hr : ∀ x ∈ xs, f x ∈ ys)
    (hi : ∀ x ∈ xs, ∀ y ∈ xs, f x = f y → x = y) :
    xs.length ≤ ys.length := by
  induction xs generalizing ys with
  | nil => simp
  | cons a xs ih =>
    obtain ⟨hna, hxs⟩ := List.nodup_cons.mp hd
    have ha := hr a (by simp)
    have ht : ∀ x ∈ xs, f x ∈ ys.erase (f a) := by
      intro x hx
      have hn : f x ≠ f a := by
        intro he
        have hx' := hi x (by simp [hx]) a (by simp) he
        exact hna (hx' ▸ hx)
      exact (List.mem_erase_of_ne hn).mpr (hr x (by simp [hx]))
    have hz := ih (ys.erase (f a)) hxs ht
      (fun x hx y hy => hi x (by simp [hx]) y (by simp [hy]))
    rw [List.length_erase_of_mem ha] at hz
    have hp := List.length_pos_of_mem ha
    simp only [List.length_cons]
    omega

structure Cell (A : Type) where
  i : A
  j : A
  u : A
  v : A
  deriving DecidableEq

def left (x : Cell A) := (x.i, x.u)
def right (x : Cell A) := (x.j, x.v)

/-- A common entry belongs to A⊗B and (C⊗D)F. One of its indices
    determines the other three by injectivity in the four graphs. -/
structure Crossing (xs : List (Cell A)) where
  a : ∀ x ∈ xs, ∀ y ∈ xs, x.i = y.i → x.u = y.u
  b : ∀ x ∈ xs, ∀ y ∈ xs, x.j = y.j → x.v = y.v
  c : ∀ x ∈ xs, ∀ y ∈ xs, x.v = y.v → x.i = y.i
  d : ∀ x ∈ xs, ∀ y ∈ xs, x.u = y.u → x.j = y.j

omit [DecidableEq A] in
theorem leftUnique {xs : List (Cell A)} (h : Crossing xs)
    (x : Cell A) (hx : x ∈ xs) (y : Cell A) (hy : y ∈ xs)
    (he : x.i = y.i) : x = y := by
  have hu := h.a x hx y hy he
  have hj := h.d x hx y hy hu
  have hv := h.b x hx y hy hj
  cases x; cases y; simp_all

omit [DecidableEq A] in
theorem rightUnique {xs : List (Cell A)} (h : Crossing xs)
    (x : Cell A) (hx : x ∈ xs) (y : Cell A) (hy : y ∈ xs)
    (he : x.j = y.j) : x = y := by
  exact leftUnique h x hx y hy (h.c x hx y hy (h.b x hx y hy he))

theorem commonEntryCount {xs : List (Cell A)} (h : Crossing xs)
    (hn : xs.Nodup) (idx : List A) (hall : ∀ a, a ∈ idx) :
    xs.length ≤ idx.length :=
  injectiveCount xs idx Cell.i hn (fun x _ => hall x.i) (leftUnique h)

def grid (l : List A) (m : List B) : List (A × B) :=
  l.flatMap (fun x => m.map (fun y => (x,y)))

omit [DecidableEq A] [DecidableEq B] in
theorem gridLength (l : List A) (m : List B) :
    (grid l m).length = l.length * m.length := by
  induction l with
  | nil => simp [grid]
  | cons a l ih =>
    simp only [grid, List.flatMap_cons, List.length_append, List.length_map,
               List.length_cons, Nat.add_mul, Nat.one_mul] at *
    omega

omit [DecidableEq A] [DecidableEq B] in
theorem gridMem {a : A} {b : B} {l : List A} {m : List B} (ha : a ∈ l) (hb : b ∈ m) :
    (a,b) ∈ grid l m :=
  List.mem_flatMap.mpr ⟨a, ha, List.mem_map.mpr ⟨b,hb,rfl⟩⟩

/-- In a tensor of partial permutations a prescribed edge in one
    coordinate leaves at most N choices for the other. -/
theorem oneCoordinateCount (pairs : List (A × B)) (xs : List A)
    (idx : List B) (key : B → B)
    (hn : pairs.Nodup) (hxs : ∀ p ∈ pairs, p.1 ∈ xs)
    (hk : ∀ p ∈ pairs, key p.2 ∈ idx)
    (hu : ∀ p ∈ pairs, ∀ q ∈ pairs, p.1 = q.1 → key p.2 = key q.2 → p.2 = q.2) :
    pairs.length ≤ xs.length * idx.length := by
  rw [← gridLength]
  apply injectiveCount pairs (grid xs idx) (fun p => (p.1,key p.2)) hn
  · exact fun p hp => gridMem (hxs p hp) (hk p hp)
  · intro p hp q hq he
    obtain ⟨hl,hr⟩ := Prod.mk.inj he
    exact Prod.ext hl (hu p hp q hq hl hr)

omit [DecidableEq A] [DecidableEq B] in
theorem twoBounds {t r s n : Nat} (h : t ≤ n*r) (j : t ≤ n*s) :
    t*t ≤ n*n*(r*s) := by
  have z := Nat.mul_le_mul h j
  rw [show n*r*(n*s)=n*n*(r*s) by grind] at z
  exact z

omit [DecidableEq A] [DecidableEq B] in
theorem bothFree {t r s n : Nat} (h : t ≤ r*s)
    (hr : r ≤ n*n) (hs : s ≤ n*n) :
    t*t ≤ (n*n)*(n*n)*(r*s) := by
  exact Nat.mul_le_mul (Nat.le_trans h (Nat.mul_le_mul hr hs)) h

end Counting

section Transfer
variable {z u v w r s t a b d m : Rat}

/-- The four virtual boundary sectors in the order DD, DO, OD, OO. -/
structure Quad where
  x : Rat
  y : Rat
  z : Rat
  w : Rat

def evenStep (a : Rat) (u : Quad) : Quad :=
  ⟨u.x, a*(u.y+u.z)/2, a*(u.y+u.z)/2, a*a*u.w⟩

def oddStep (a : Rat) (u : Quad) : Quad :=
  ⟨0, a*(u.y-u.z)/2, a*(u.z-u.y)/2, 0⟩

theorem evenMultiply (a b : Rat) (x : Quad) :
    evenStep a (evenStep b x) = evenStep (a*b) x := by
  unfold evenStep
  congr 1 <;> grind

theorem oddMultiply (a b : Rat) (x : Quad) :
    oddStep a (oddStep b x) = oddStep (a*b) x := by
  unfold oddStep
  congr 1 <;> grind

theorem crossKilled (a b : Rat) (x : Quad) :
    oddStep a (evenStep b x) = ⟨0,0,0,0⟩ ∧
    evenStep a (oddStep b x) = ⟨0,0,0,0⟩ := by
  unfold evenStep oddStep
  constructor <;> congr 1 <;> grind

def diagSum (f : Quad → Quad) : Rat :=
  (f ⟨1,0,0,0⟩).x + (f ⟨0,1,0,0⟩).y + (f ⟨0,0,1,0⟩).z + (f ⟨0,0,0,1⟩).w

theorem transferTrace (a : Rat) :
    diagSum (evenStep a) = 1+a+a*a ∧ diagSum (oddStep a) = a := by
  unfold diagSum evenStep oddStep
  constructor <;> grind

theorem partitionWeights (a : Rat) :
    diagSum (evenStep a) + diagSum (oddStep a) = (1+a)*(1+a) ∧
    diagSum (evenStep a) - diagSum (oddStep a) = 1+a*a := by
  rw [(transferTrace a).1, (transferTrace a).2]
  constructor <;> grind

/-- One two-copy kernel has the diagonal and off-diagonal eigenvectors. -/
theorem pairStep (n p q ell : Rat) (hp : q*p = n) (hl : ell*(n-1) = p-1) :
    q*p*(p-1) = n*(n-1)*ell := by
  rw [hp, ← hl]; grind

theorem errorPolynomial (ha : 0 ≤ a)
    (h₁ : v ≤ d*u) (h₂ : w ≤ d*u) (h₃ : z ≤ d*d*u) :
    a*v + a*w + a*a*z ≤ (2*a*d + (a*d)*(a*d))*u := by
  have k₁ := Rat.mul_le_mul_of_nonneg_left h₁ ha
  have k₂ := Rat.mul_le_mul_of_nonneg_left h₂ ha
  have k₃ := Rat.mul_le_mul_of_nonneg_left h₃ (ratSquare a)
  grind

theorem simplifyError (hs : 0 ≤ s) (hm : 0 ≤ m) (hu : m ≤ 2*s)
    (hs₁ : s ≤ 1) : 2*m + m*m ≤ 8*s := by
  have h₁ := Rat.mul_le_mul_of_nonneg_left hu hm
  have h₂ := Rat.mul_le_mul_of_nonneg_right hu hs
  have h₃ := Rat.mul_le_mul_of_nonneg_left hs₁ hs
  grind

theorem positivePairing {A : Type} (l : List A) (k f h : A → Rat)
    (hk : ∀ i ∈ l, 0 ≤ k i)
    (hf : ∀ i ∈ l, f i ≤ r + s*h i)
    (hr : 0 ≤ r) (hs : 0 ≤ s)
    (h₁ : total l k ≤ 1) (h₂ : total l (fun i => k i*h i) ≤ 1) :
    total l (fun i => k i*f i) ≤ r+s := by
  have hd := totalMono l (fun i => k i*f i)
      (fun i => r*k i + s*(k i*h i)) (by
        intro i hi
        have ht := Rat.mul_le_mul_of_nonneg_left (hf i hi) (hk i hi)
        grind)
  rw [totalAdd, totalScale, totalScale] at hd
  have hh := Rat.mul_le_mul_of_nonneg_left h₁ hr
  have hu := Rat.mul_le_mul_of_nonneg_left h₂ hs
  grind

/-- A signed detector with separation 1 cannot have bounded positive expansion cost. -/
theorem separationCost {A : Type} (l : List A) (c f : A → Rat)
    (hc : ∀ i ∈ l, 0 ≤ c i) (hf : ∀ i ∈ l, f i ≤ d)
    (h : 1 ≤ total l (fun i => c i*f i)) : 1 ≤ d * total l c := by
  have ht := totalMono l (fun i => c i*f i) (fun i => d*c i) (by
    intro i hi
    have hk := Rat.mul_le_mul_of_nonneg_left (hf i hi) (hc i hi)
    grind)
  rw [totalScale] at ht
  exact Rat.le_trans h ht

end Transfer

section Gauge

/-- Halving the angle between two unit quaternions, with d the squared
    Frobenius distance. This does not invoke a choice of logarithm. -/
theorem halfAngle (c d : Rat) (hc : 0 ≤ c) (hu : c ≤ 1)
    (h : 8*(1-c*c) = d) :
    d ≤ 16*(1-c) ∧ 8*(1-c) ≤ d := by
  have hs := ratSquare (1-c)
  have ht := Rat.mul_nonneg hc (show 0 ≤ 1-c by grind)
  constructor <;> grind

theorem normDeficit (j k e : Rat) (hk : k ≤ 1)
    (he : e = 1+k-2*j) : e ≤ 2*(1-j) := by grind

/-- Compare one deficit simultaneously over all entries of a finite positive
    contraction, including its missing mass. -/
theorem mixedDeficit {A : Type} (l : List A) (w r f : A → Rat) (c : Rat)
    (hw : ∀ i ∈ l, 0 ≤ w i)
    (hf : ∀ i ∈ l, c*f i ≤ 1-r i ∧ 1-r i ≤ f i) :
    let z := total l w
    let j := total l (fun i => w i*r i)
    let a := total l (fun i => w i*f i)
    (1-z)+c*a ≤ 1-j ∧ 1-j ≤ (1-z)+a := by
  have hu := totalMono l (fun i => c*(w i*f i)+w i*r i) w (by
    intro i hi
    have hk := Rat.mul_le_mul_of_nonneg_left (hf i hi).1 (hw i hi)
    grind)
  have hv := totalMono l w (fun i => w i*f i+w i*r i) (by
    intro i hi
    have hk := Rat.mul_le_mul_of_nonneg_left (hf i hi).2 (hw i hi)
    grind)
  rw [totalAdd, totalScale] at hu
  rw [totalAdd] at hv
  constructor <;> grind

theorem centerProduct (a b c d : Rat) :
    (a*c+b*d) + (a*d+b*c) = (a+b)*(c+d) ∧
    (a*c+b*d) - (a*d+b*c) = (a-b)*(c-d) := by
  constructor <;> grind

theorem strictCenterSelector (a b : Rat) (ha : 0 < a) (hb : 0 < b) :
    (a-b)*(a-b) < (a+b)*(a+b) := by
  have := Rat.mul_pos ha hb
  grind

end Gauge

section NearCenter
variable {A : Type} {a b d t x y h u v : Rat}

/-- In the two-loop calculation, the Gram determinant equals x times
    the squared length transverse to the longer vector. -/
theorem transverseBound (hx : 0 < x) (hy : y ≤ x) (ht : 0 ≤ t)
    (hgram : x * d ≤ (x+y)*t) : d ≤ 2*t := by
  have hi := Rat.mul_le_mul_of_nonneg_right hy ht
  apply Rat.le_of_mul_le_mul_left _ hx
  grind

/-- On the majority side of a threshold between -1/2 and 1/2. -/
theorem signCost (hu : -1 ≤ 2*u) (hv : u ≤ 1) :
    4*(1-u) ≤ 8*(1-u*u) := by
  have hk := Rat.mul_nonneg (show 0 ≤ 1+2*u by grind) (show 0 ≤ 1-u by grind)
  grind

theorem coareaAssembly (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hcut : t*t ≤ a*(h+a)) (hminor : u ≤ b*(t*t))
    (hc : d ≤ 8*h+8*u) (hblock : h ≤ v*a) :
    d ≤ 8*v*a+8*b*(v+1)*(a*a) := by
  have h₁ := Rat.mul_le_mul_of_nonneg_left hblock ha
  have h₂ : t*t ≤ (v+1)*(a*a) := by grind
  have h₃ := Rat.mul_le_mul_of_nonneg_left h₂ hb
  grind

/-- Cauchy with an arbitrary non-normalized first column and a subunit second column.
    Use an envelope exactly 1, including when either column is zero. -/
theorem columnBound (l : List A) (x y : A → Rat)
    (hy : total l (fun i => y i*y i) ≤ 1) :
    let s := total l (fun i => x i*y i)
    s*s ≤ total l (fun i => x i*x i) := by
  let s := total l (fun i => x i*y i)
  have h₁ := totalMono l
    (fun i => 2*s*(x i*y i))
    (fun i => x i*x i + s*s*(y i*y i))
    (by
      intro i hi
      have h := ratSquare (x i-s*y i)
      grind)
  rw [totalAdd, totalScale, totalScale] at h₁
  have h₂ := Rat.mul_le_mul_of_nonneg_left hy (ratSquare s)
  change s*s ≤ total l (fun i => x i*x i)
  grind

/-- The two finite Cauchy steps that convert the tilted affinity to
    a moment of only the first conditional law. -/
theorem affinityFourth (l : List A) (p q x y : A → Rat)
    (hp : ∀ i ∈ l, 0 ≤ p i*q i)
    (hq : total l (fun i => q i*q i) ≤ 1)
    (hn : ∀ i ∈ l, 0 ≤ y i)
    (hxy : ∀ i ∈ l, x i*y i = 1)
    (ht : total l (fun i => (p i*q i)*x i) ≤ 1) :
    let s := total l (fun i => p i*q i)
    s*s*(s*s) ≤ total l (fun i => (p i*y i)*(p i*y i)) := by
  let s := total l (fun i => p i*q i)
  have h₁ := totalMono l
    (fun i => 2*s*(p i*q i))
    (fun i => (p i*y i)*q i + s*s*((p i*q i)*x i))
    (by
      intro i hi
      have h₀ := hxy i hi
      have hy := hn i hi
      have hh := Rat.mul_nonneg (hp i hi) (Rat.mul_nonneg hy (ratSquare (1-s*x i)))
      have heq : p i*q i*(y i*((1-s*x i)*(1-s*x i))) =
          (p i*y i)*q i+s*s*((p i*q i)*x i)-2*s*(p i*q i) := by grind
      grind)
  rw [totalAdd, totalScale, totalScale] at h₁
  have h₂ := Rat.mul_le_mul_of_nonneg_left ht (ratSquare s)
  let r := total l (fun i => (p i*y i)*q i)
  have h₃ : s*s ≤ r := by grind
  have h₄ := Rat.mul_le_mul_of_nonneg_right h₃ (ratSquare s)
  have h₅ := Rat.mul_le_mul_of_nonneg_left h₃ (Rat.le_trans (ratSquare s) h₃)
  have h₆ := columnBound l (fun i => p i*y i) q hq
  exact Rat.le_trans h₄ (Rat.le_trans h₅ h₆)

end NearCenter
end Rotor260

#print axioms Rotor260.totalCons
#print axioms Rotor260.totalMono
#print axioms Rotor260.totalAdd
#print axioms Rotor260.totalScale
#print axioms Rotor260.totalNonneg
#print axioms Rotor260.ratSquare
#print axioms Rotor260.marginalBound
#print axioms Rotor260.youngPoint
#print axioms Rotor260.weightedSecond
#print axioms Rotor260.weightedCauchy
#print axioms Rotor260.packingSandwich
#print axioms Rotor260.zeroPattern
#print axioms Rotor260.squareUnique
#print axioms Rotor260.normalCycle
#print axioms Rotor260.injectiveCount
#print axioms Rotor260.leftUnique
#print axioms Rotor260.rightUnique
#print axioms Rotor260.commonEntryCount
#print axioms Rotor260.gridLength
#print axioms Rotor260.gridMem
#print axioms Rotor260.oneCoordinateCount
#print axioms Rotor260.twoBounds
#print axioms Rotor260.bothFree
#print axioms Rotor260.evenMultiply
#print axioms Rotor260.oddMultiply
#print axioms Rotor260.crossKilled
#print axioms Rotor260.transferTrace
#print axioms Rotor260.partitionWeights
#print axioms Rotor260.pairStep
#print axioms Rotor260.errorPolynomial
#print axioms Rotor260.simplifyError
#print axioms Rotor260.positivePairing
#print axioms Rotor260.separationCost
#print axioms Rotor260.halfAngle
#print axioms Rotor260.normDeficit
#print axioms Rotor260.mixedDeficit
#print axioms Rotor260.centerProduct
#print axioms Rotor260.strictCenterSelector
#print axioms Rotor260.transverseBound
#print axioms Rotor260.signCost
#print axioms Rotor260.coareaAssembly
#print axioms Rotor260.columnBound
#print axioms Rotor260.affinityFourth
