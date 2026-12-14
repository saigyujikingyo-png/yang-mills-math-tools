import Std

/-!
Integer walks on the cycle of length 2n, with two consecutive steps grouped
as a single lazy step on the cycle of length n. The operators below count
oriented steps with multiplicity even for n = 1 or 2.
-/
namespace PathTrace

def cycle (n : Nat) : Nat → Int → Int
  | 0, z => if 2*(n : Int) ∣ z then 1 else 0
  | k+1, z => cycle n k (z-1) + cycle n k (z+1)

/-- Exactly 4^p times the lazy trace. -/
def trace (n p : Nat) : Int := (n : Int) * cycle n (2*p) 0

theorem periodic (n k : Nat) (z : Int) :
    cycle n k (z + 2*(n : Int)) = cycle n k z := by
  induction k generalizing z with
  | zero =>
    have hd : 2*(n : Int) ∣ z + 2*(n : Int) ↔ 2*(n : Int) ∣ z := by
      constructor
      · rintro ⟨c,h⟩
        exact ⟨c-1, by rw [Int.mul_sub, Int.mul_one]; omega⟩
      · rintro ⟨c,h⟩
        exact ⟨c+1, by rw [Int.mul_add, Int.mul_one]; omega⟩
    simp only [cycle,hd]
  | succ k ih =>
    simp only [cycle]
    rw [show z + 2*(n:Int) - 1 = z-1 + 2*(n:Int) by omega,
        show z + 2*(n:Int) + 1 = z+1 + 2*(n:Int) by omega, ih, ih]

theorem reflected (n k : Nat) (z : Int) : cycle n k (-z) = cycle n k z := by
  induction k generalizing z with
  | zero => simp only [cycle, Int.dvd_neg]
  | succ k ih =>
    simp only [cycle]
    rw [show -z-1 = -(z+1) by omega, show -z+1 = -(z-1) by omega, ih, ih, Int.add_comm]

theorem lazy_step (n p : Nat) (x : Int) :
    cycle n (2*(p+1)) (2*x) =
    cycle n (2*p) (2*(x-1)) + 2 * cycle n (2*p) (2*x) + cycle n (2*p) (2*(x+1)) := by
  rw [show 2*(p+1) = 2*p+1+1 by omega]
  simp only [cycle]
  rw [show 2*x-1-1 = 2*(x-1) by omega, show 2*x-1+1 = 2*x by omega,
      show 2*x+1-1 = 2*x by omega, show 2*x+1+1 = 2*(x+1) by omega]
  omega

def sumN : Nat → (Int → Int) → Int
  | 0, _ => 0
  | k+1, f => sumN k f + f k

theorem sum_eq (n : Nat) (f g : Int → Int)
    (h : ∀ x, 0 ≤ x → x < (n:Int) → f x = g x) :
    sumN n f = sumN n g := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [sumN]
    rw [ih (fun x hx hxn => h x hx (by omega)), h n (by omega) (by omega)]

theorem sum_bound (n : Nat) (f : Int → Int) (c : Int)
    (h : ∀ x, 0 ≤ x → x < (n:Int) → c ≤ f x) :
    (n:Int)*c ≤ sumN n f := by
  induction n with
  | zero => simp [sumN]
  | succ n ih =>
    rw [sumN, Int.natCast_succ, Int.add_mul, Int.one_mul]
    exact Int.add_le_add (ih (fun x hx hxn => h x hx (by omega)))
      (h n (by omega) (by omega))

theorem sum_sub (n : Nat) (f g : Int → Int) :
    sumN n (fun x => f x - g x) = sumN n f - sumN n g := by
  induction n with
  | zero => simp [sumN]
  | succ n ih => simp only [sumN,ih]; omega

theorem sum_const (n : Nat) (c : Int) :
    sumN n (fun _ => c) = (n:Int) * c := by
  induction n with
  | zero => simp [sumN]
  | succ n ih => rw [sumN, ih, Int.natCast_succ, Int.add_mul, Int.one_mul]

theorem sum_shift (n : Nat) (f : Int → Int) :
    sumN n (fun x => f (x+1)) = sumN (n+1) f - f 0 := by
  induction n with
  | zero => simp [sumN]
  | succ n ih =>
    simp only [sumN, Int.natCast_succ] at ih ⊢
    omega

theorem sum_lazy (n : Nat) (f : Int → Int) :
    sumN n (fun x => f (x-1) + 2 * f x + f (x+1)) =
      4 * sumN n f + f (-1) - f 0 + f n - f ((n:Int)-1) := by
  induction n with
  | zero => simp only [sumN, Int.natCast_zero, Int.zero_sub]; omega
  | succ n ih =>
    simp only [sumN,ih,Int.natCast_succ,Int.add_sub_cancel]
    omega

theorem sum_zeroMode (n : Nat) :
    sumN (n+1) (fun x => if x = 0 then 1 else 0) = 1 := by
  induction n with
  | zero => decide
  | succ n ih =>
    rw [sumN, ih, if_neg (by omega)]
    omega

theorem small_delta (n : Nat) (z : Int)
    (hl : -2*(n:Int) < z) (hr : z < 2*(n:Int)) :
    cycle n 0 z = if z = 0 then 1 else 0 := by
  have hd : 2*(n:Int) ∣ z ↔ z = 0 := by
    constructor
    · intro h
      exact Int.eq_zero_of_dvd_of_natAbs_lt_natAbs h (by omega)
    · intro h
      rw [h]
      exact Int.dvd_zero _
  simp only [cycle,hd]

theorem total (n p : Nat) (hn : 0 < n) :
    sumN n (fun x => cycle n (2*p) (2*x)) = 4^p := by
  induction p with
  | zero =>
    have h := sum_eq n (fun x => cycle n 0 (2*x))
        (fun x => if x = 0 then 1 else 0) (by
      intro x hl hr
      rw [small_delta n _ (by omega) (by omega)]
      split <;> split <;> omega)
    rw [Nat.mul_zero, h, Int.pow_zero]
    cases n with
    | zero => omega
    | succ k => exact sum_zeroMode k
  | succ p ih =>
    let f := fun (x : Int) => cycle n (2*p) (2*x)
    have hper : ∀ x, f (x+n) = f x := by
      intro x
      unfold f
      rw [Int.mul_add,periodic]
    rw [sum_eq n _ (fun x => f (x-1) + 2 * f x + f (x+1))
      (fun x _ _ => lazy_step n p x), sum_lazy]
    have h1 : f n = f 0 := by simpa using hper 0
    have h2 : f ((n:Int)-1) = f (-1) := by
      rw [show (n:Int)-1 = -1+(n:Int) by omega, hper]
    change sumN n f = 4^p at ih
    rw [h1,h2,ih,Int.pow_succ]
    omega

/-- Counts paths from z to 0 in the integer interval (-a,b), with absorbing
boundaries. Both endpoints and all intermediate vertices are tested. -/
def box (a b : Int) : Nat → Int → Int
  | 0, z => if -a < z ∧ z < b then (if z = 0 then 1 else 0) else 0
  | k+1, z => if -a < z ∧ z < b then box a b k (z-1) + box a b k (z+1) else 0

theorem outside {a b z : Int} (k : Nat) (h : z ≤ -a ∨ b ≤ z) :
    box a b k z = 0 := by
  have he : ¬(-a < z ∧ z < b) := by omega
  cases k <;> simp only [box,if_neg he]

theorem image (n k : Nat) (a b z : Int)
    (hn : a+b = n) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hl : -a ≤ z) (hr : z ≤ b) :
    box a b k z = cycle n k z - cycle n k (z+2*a) := by
  induction k generalizing z with
  | zero =>
    by_cases hi : -a < z ∧ z < b
    · rw [box, if_pos hi, small_delta n z (by omega) (by omega),
          small_delta n (z+2*a) (by omega) (by omega), if_neg (by omega : z+2*a ≠ 0)]
      omega
    · rw [outside 0 (by omega)]
      by_cases hz : z = -a
      · rw [show z+2*a = -z by omega, reflected, Int.sub_self]
      · rw [show z+2*a = -z+2*(n:Int) by omega, periodic, reflected, Int.sub_self]
  | succ k ih =>
    by_cases hi : -a < z ∧ z < b
    · rw [box,if_pos hi,ih (z-1) (by omega) (by omega),ih (z+1) (by omega) (by omega)]
      simp only [cycle]
      rw [show z-1+2*a = z+2*a-1 by omega,show z+1+2*a = z+2*a+1 by omega]
      omega
    · rw [outside (k+1) (by omega)]
      by_cases hz : z = -a
      · rw [show z+2*a = -z by omega, reflected, Int.sub_self]
      · rw [show z+2*a = -z+2*(n:Int) by omega, periodic, reflected, Int.sub_self]

/-- The path has n-1 vertices. The summand at offset zero vanishes. -/
def line (n p : Nat) := sumN n (fun a => box a ((n:Int)-a) (2*p) 0)

theorem bridge (n p : Nat) (hn : 0 < n) : line n p = trace n p - 4^p := by
  unfold line trace
  rw [sum_eq n _ (fun a => cycle n (2*p) 0 - cycle n (2*p) (2*a)) (by
    intro a h1 h2
    rw [image n _ _ _ _ (by omega) h1 (by omega) (by omega) (by omega), Int.zero_add]),
    sum_sub n (fun _ => cycle n (2*p) 0) (fun a => cycle n (2*p) (2*a)),
    sum_const, total n p hn]

theorem box_nn (a b z : Int) (k : Nat) : 0 ≤ box a b k z := by
  induction k generalizing z with
  | zero => rw [box]; split <;> (try split) <;> omega
  | succ k ih =>
    rw [box]
    split
    · exact Int.add_nonneg (ih _) (ih _)
    · omega

theorem box_rev (a b z : Int) (k : Nat) : box b a k (-z) = box a b k z := by
  have h : -b < -z ∧ -z < a ↔ -a < z ∧ z < b := by omega
  induction k generalizing z with
  | zero => simp only [box,h,Int.neg_eq_zero]
  | succ k ih =>
    simp only [box,h]
    rw [show -z-1 = -(z+1) by omega, show -z+1 = -(z-1) by omega,
        ih (z+1) (by omega), ih (z-1) (by omega), Int.add_comm]

/-- Count paths which reach the right endpoint. -/
def hit (a b : Int) (k : Nat) (z : Int) :=
  box (a+1) (b+1) k z - box (a+1) b k z

theorem hit_step (a b z : Int) (k : Nat) (hl : -a ≤ z) (hr : z < b) :
    hit a b (k+1) z = hit a b k (z-1) + hit a b k (z+1) := by
  unfold hit
  simp only [box, if_pos (by omega : -(a+1) < z ∧ z < b+1),
    if_pos (by omega : -(a+1) < z ∧ z < b)]
  omega

theorem hit_nn (a b z : Int) (k : Nat) : 0 ≤ hit a b k z := by
  induction k generalizing z with
  | zero =>
    simp only [hit,box]
    split <;> split <;> (try split) <;> omega
  | succ k ih =>
    by_cases hi : -a ≤ z ∧ z < b
    · rw [hit_step a b z k hi.1 hi.2]
      exact Int.add_nonneg (ih _) (ih _)
    · unfold hit
      rw [outside (a := a+1) (b := b) (k+1) (by omega), Int.sub_zero]
      exact box_nn _ _ _ _

/-- Inclusion-exclusion counts the paths which reach both endpoints. -/
def both (a b : Int) (k : Nat) (z : Int) :=
  (box (a+1) (b+1) k z - box (a+1) b k z) - (box a (b+1) k z - box a b k z)

theorem both_rev (a b z : Int) (k : Nat) : both b a k (-z) = both a b k z := by
  unfold both
  rw [box_rev,box_rev,box_rev,box_rev]
  omega

theorem both_left (a b z : Int) (k : Nat) (hl : z ≤ -a) :
    both a b k z = hit a b k z := by
  unfold both hit
  rw [outside (a := a) (b := b+1) k (Or.inl hl),outside (a := a) (b := b) k (Or.inl hl)]
  omega

theorem both_step (a b z : Int) (k : Nat) (hl : -a < z) (hr : z < b) :
    both a b (k+1) z = both a b k (z-1) + both a b k (z+1) := by
  unfold both
  simp only [box, if_pos (by omega : -(a+1) < z ∧ z < b+1),
    if_pos (by omega : -(a+1) < z ∧ z < b), if_pos (by omega : -a < z ∧ z < b+1),
    if_pos (And.intro hl hr)]
  omega

theorem both_nn (a b z : Int) (k : Nat) : 0 ≤ both a b k z := by
  induction k generalizing z with
  | zero =>
    by_cases hl : z ≤ -a
    · rw [both_left a b z 0 hl]; exact hit_nn _ _ _ _
    by_cases hr : b ≤ z
    · rw [← both_rev a b, both_left b a (-z) 0 (by omega)]; exact hit_nn _ _ _ _
    simp only [both,box,if_pos (by omega : -(a+1) < z ∧ z < b+1),
      if_pos (by omega : -(a+1) < z ∧ z < b), if_pos (by omega : -a < z ∧ z < b+1),
      if_pos (by omega : -a < z ∧ z < b)]
    omega
  | succ k ih =>
    by_cases hl : z ≤ -a
    · rw [both_left a b z (k+1) hl]; exact hit_nn _ _ _ _
    by_cases hr : b ≤ z
    · rw [← both_rev a b, both_left b a (-z) (k+1) (by omega)]; exact hit_nn _ _ _ _
    rw [both_step a b z k (by omega) (by omega)]
    exact Int.add_nonneg (ih _) (ih _)

theorem shifted_line (n p : Nat) :
    sumN n (fun a => box (a+1) ((n:Int)-a) (2*p) 0) = line (n+1) p := by
  rw [sum_eq n _ (fun a => box (a+1) (((n+1:Nat):Int)-(a+1)) (2*p) 0) (by
    intro a _ _
    rw [show (((n+1:Nat):Int)-(a+1)) = (n:Int)-a by omega])]
  rw [sum_shift n (fun a => box a (((n+1:Nat):Int)-a) (2*p) 0),
      outside (a := 0) (2*p) (by omega), Int.sub_zero]
  rfl

theorem anchor_line (n p : Nat) :
    sumN (n+1) (fun a => box a ((n:Int)-a) (2*p) 0) = line n p := by
  rw [sumN,outside (a := (n:Int)) (2*p) (by omega), Int.add_zero]
  rfl

theorem anchor_shift (n p : Nat) :
    sumN (n+1) (fun a => box (a+1) ((n:Int)-a) (2*p) 0) = line (n+1) p := by
  rw [sumN,outside (a := (n:Int)+1) (2*p) (by omega), Int.add_zero]
  exact shifted_line n p

/-- For n+1 as the center, the second difference counts walks of span n. -/
theorem both_sum (n p : Nat) (hn : 0 < n) :
    sumN (n+1) (fun a => both a ((n:Int)-a) (2*p) 0) =
      trace (n+2) p + trace n p - 2 * trace (n+1) p := by
  have h1 := shifted_line (n+1) p
  have h2 := anchor_shift n p
  have h3 : sumN (n+1) (fun a => box a (((n+1:Nat):Int)-a) (2*p) 0) =
              line (n+1) p := rfl
  have h4 := anchor_line n p
  rw [sum_eq (n+1) _ (fun a =>
    (box (a+1) (((n+1:Nat):Int)-a) (2*p) 0 - box (a+1) ((n:Int)-a) (2*p) 0) -
    (box a (((n+1:Nat):Int)-a) (2*p) 0 - box a ((n:Int)-a) (2*p) 0)) (by
      intro a _ _
      unfold both
      rw [show (n:Int)-a+1 = (((n+1:Nat):Int)-a) by omega])]
  rw [sum_sub, sum_sub, sum_sub, h1,h2,h3,h4,bridge (n+2) p (by omega),
      bridge (n+1) p (by omega),bridge n p hn]
  omega

theorem convex (n p : Nat) (hn : 2 ≤ n) :
    2 * trace n p ≤ trace (n-1) p + trace (n+1) p := by
  have hs := both_sum (n-1) p (by omega)
  have hb := sum_bound (n-1+1) (fun a => both a (((n-1:Nat):Int)-a) (2*p) 0)
    0 (fun _ _ _ => both_nn _ _ _ _)
  rw [Int.mul_zero, hs, show n-1+2 = n+1 by omega, show n-1+1 = n by omega] at hb
  omega

/- A shortest walk starts at 0, reaches -a, then b, then 0.
   Any even number of extra steps can be spent on one incident edge. -/
theorem box_pos (a b z : Int) (k r : Nat) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hs : 0 < a+b) (hl : 0 ≤ z) (hr : z ≤ b)
    (hk : (k:Int) = z + 2*(r:Int)) : 1 ≤ box (a+1) (b+1) k z := by
  induction k generalizing a b z r with
  | zero =>
    rw [box,if_pos (by omega),if_pos (by omega)]
    omega
  | succ k ih =>
    rw [box,if_pos (by omega)]
    have h1 := box_nn (a+1) (b+1) (z-1) k
    have h2 := box_nn (a+1) (b+1) (z+1) k
    by_cases hz : z = 0
    · by_cases hb0 : b = 0
      · have h := ih b a 1 (r-1) hb ha (by omega) (by omega) (by omega) (by omega)
        rw [show z-1 = -1 by omega,box_rev (b+1) (a+1) 1 k]
        omega
      · have h := ih a b (z+1) (r-1) ha hb hs (by omega) (by omega) (by omega)
        omega
    · have h := ih a b (z-1) r ha hb hs (by omega) (by omega) (by omega)
      omega

theorem hit_pos (a b z : Int) (k r : Nat) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hs : 0 < a+b) (hl : -a ≤ z) (hr : z ≤ b)
    (hk : (k:Int) = 2*b-z + 2*(r:Int)) : 1 ≤ hit a b k z := by
  induction k generalizing z with
  | zero =>
    have hz : z = b := by omega
    unfold hit
    rw [outside (a := a+1) (b := b) 0 (by omega), Int.sub_zero]
    exact box_pos a b z 0 r ha hb hs (by omega) hr (by omega)
  | succ k ih =>
    by_cases h : z = b
    · unfold hit
      rw [outside (a := a+1) (b := b) (k+1) (by omega), Int.sub_zero]
      exact box_pos a b z (k+1) r ha hb hs (by omega) hr (by omega)
    · rw [hit_step a b z k hl (by omega)]
      have h1 := hit_nn a b (z-1) k
      have h2 := ih (z+1) (by omega) (by omega) (by omega)
      omega

theorem both_pos (a b z : Int) (k r : Nat) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hs : 0 < a+b) (hl : -a ≤ z) (hr : z ≤ 0)
    (hk : (k:Int) = 2*(a+b)+z + 2*(r:Int)) : 1 ≤ both a b k z := by
  induction k generalizing z with
  | zero => omega
  | succ k ih =>
    by_cases h : z = -a
    · rw [both_left a b z (k+1) (by omega)]
      exact hit_pos a b z (k+1) r ha hb hs hl (by omega) (by omega)
    by_cases h0 : z = b
    · rw [←both_rev a b, both_left b a (-z) (k+1) (by omega)]
      exact hit_pos b a (-z) (k+1) r hb ha (by omega) (by omega) (by omega) (by omega)
    rw [both_step a b z k (by omega) (by omega)]
    have h1 := ih (z-1) (by omega) (by omega) (by omega)
    have h2 := both_nn a b (z+1) k
    omega

theorem both_two (a b : Int) (p : Nat) (ha : 0 < a) (hb : 0 < b)
    (hs : a+b ≤ p) : 2 ≤ both a b (2*p) 0 := by
  let r : Nat := p - (a+b).toNat
  let k := 2*p-1
  have hk : 2*p = k+1 := by unfold k; omega
  have h1 := both_pos a b (-1) k r (by omega) (by omega)
    (by omega) (by omega) (by omega) (by unfold r; omega)
  have h2 := both_pos b a (-1) k r (by omega) (by omega)
    (by omega) (by omega) (by omega) (by unfold r; omega)
  rw [hk,both_step a b 0 k (by omega) (by omega), Int.zero_sub, Int.zero_add]
  rw [both_rev a b 1 k] at h2
  omega

theorem sharp (n p : Nat) (hn : 0 < n) (hp : n ≤ p) :
    2*(n:Int) ≤ trace (n+2) p + trace n p - 2 * trace (n+1) p := by
  rw [←both_sum n p hn]
  let f := fun a => both a ((n:Int)-a) (2*p) 0
  have hedge : ∀ a, 0 ≤ a → a ≤ (n:Int) → 1 ≤ f a := by
    intro a h1 h2
    exact both_pos a ((n:Int)-a) 0 (2*p) (p-n) h1 (by omega)
      (by omega) (by omega) (by omega) (by omega)
  have h1 := hedge 0 (by omega) (by omega)
  have h2 := hedge n (by omega) (by omega)
  have hi := sum_bound (n-1) (fun x => f (x+1)) 2 (by
    intro x h3 h4
    exact both_two (x+1) ((n:Int)-(x+1)) p (by omega) (by omega) (by omega))
  rw [sum_shift (n-1) f, show n-1+1 = n by omega] at hi
  change 2*(n:Int) ≤ sumN (n+1) f
  rw [sumN]
  omega

theorem box_zero (a b z : Int) (k : Nat) (hk : (k:Int) < z) :
    box a b k z = 0 := by
  induction k generalizing z with
  | zero => simp only [box, if_neg (by omega : z ≠ 0),ite_self]
  | succ k ih =>
    rw [box,ih (z-1) (by omega),ih (z+1) (by omega),Int.zero_add,ite_self]

theorem hit_zero (a b z : Int) (k : Nat) (hl : -a ≤ z) (hr : z ≤ b)
    (hk : (k:Int) < 2*b-z) : hit a b k z = 0 := by
  induction k generalizing z with
  | zero =>
    by_cases h : z = b
    · unfold hit
      rw [box_zero _ _ z 0 (by omega),box_zero _ _ z 0 (by omega),Int.sub_self]
    · simp only [hit,box, if_pos (by omega : -(a+1) < z ∧ z < b+1),
        if_pos (by omega : -(a+1) < z ∧ z < b), Int.sub_self]
  | succ k ih =>
    by_cases h : z = b
    · unfold hit
      rw [box_zero _ _ z (k+1) (by omega),box_zero _ _ z (k+1) (by omega),Int.sub_self]
    rw [hit_step a b z k hl (by omega),ih (z+1) (by omega) (by omega) (by omega),
        Int.add_zero]
    by_cases h' : z = -a
    · unfold hit
      rw [outside (a := a+1) (b := b+1) k (by omega),
          outside (a := a+1) (b := b) k (by omega), Int.sub_self]
    · exact ih (z-1) (by omega) (by omega) (by omega)

theorem both_zero (a b z : Int) (k : Nat) (hl : -a ≤ z) (hr : z ≤ b)
    (h1 : (k:Int) < 2*(a+b)+z) (h2 : (k:Int) < 2*(a+b)-z) :
    both a b k z = 0 := by
  induction k generalizing z with
  | zero =>
    by_cases h : z = -a
    · rw [both_left a b z 0 (by omega)]
      exact hit_zero a b z 0 hl hr (by omega)
    by_cases h' : z = b
    · rw [←both_rev a b,both_left b a (-z) 0 (by omega)]
      exact hit_zero b a (-z) 0 (by omega) (by omega) (by omega)
    simp only [both,box, if_pos (by omega : -(a+1) < z ∧ z < b+1),
      if_pos (by omega : -(a+1) < z ∧ z < b), if_pos (by omega : -a < z ∧ z < b+1),
      if_pos (by omega : -a < z ∧ z < b),Int.sub_self]
  | succ k ih =>
    by_cases h : z = -a
    · rw [both_left a b z (k+1) (by omega)]
      exact hit_zero a b z (k+1) hl hr (by omega)
    by_cases h' : z = b
    · rw [←both_rev a b,both_left b a (-z) (k+1) (by omega)]
      exact hit_zero b a (-z) (k+1) (by omega) (by omega) (by omega)
    rw [both_step a b z k (by omega) (by omega),
        ih (z-1) (by omega) (by omega) (by omega) (by omega),
        ih (z+1) (by omega) (by omega) (by omega) (by omega), Int.add_zero]

theorem affine (n p : Nat) (hn : 0 < n) (hp : p < n) :
    trace (n+2) p + trace n p = 2 * trace (n+1) p := by
  have hs := both_sum n p hn
  rw [sum_eq (n+1) _ (fun _ => 0) (by
    intro a h1 h2
    exact both_zero a ((n:Int)-a) 0 (2*p) (by omega) (by omega) (by omega) (by omega)),
    sum_const, Int.mul_zero] at hs
  omega

theorem equality_iff (n p : Nat) (hn : 2 ≤ n) :
    trace (n-1) p + trace (n+1) p = 2 * trace n p ↔ p < n-1 := by
  by_cases hp : p < n-1
  · have h := affine (n-1) p (by omega) hp
    rw [show n-1+2 = n+1 by omega, show n-1+1 = n by omega] at h
    omega
  · have h := sharp (n-1) p (by omega) (by omega)
    rw [show n-1+2 = n+1 by omega, show n-1+1 = n by omega] at h
    omega

end PathTrace

#print axioms PathTrace.lazy_step
#print axioms PathTrace.bridge
#print axioms PathTrace.both_sum
#print axioms PathTrace.convex
#print axioms PathTrace.sharp
#print axioms PathTrace.equality_iff
