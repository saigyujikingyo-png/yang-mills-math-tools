import Mathlib.Analysis.MeanInequalities
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- EVT. 只形式化有限表和正文中的实数不等式。 -/
noncomputable section
namespace Veto197
open Finset

section Finite
variable {ι κ : Type*}

theorem positiveRoot (x y : ℝ) (hy : 0 ≤ y) (h : x^2 ≤ y^2) : x ≤ y := by
  by_contra! h'
  nlinarith [mul_pos (sub_pos.mpr h') (show 0 < x+y by linarith)]

theorem endpointCauchy (J : Finset ι) (u v : ι → ℝ) (P Q : ℝ)
    (hp : 0 ≤ P) (hq : 0 ≤ Q)
    (hu : ∑ i ∈ J, (u i)^2 ≤ P^2) (hv : ∑ i ∈ J, (v i)^2 ≤ Q^2) :
    ∑ i ∈ J, u i*v i ≤ P*Q := by
  apply positiveRoot _ _ (mul_nonneg hp hq)
  rw [mul_pow]
  exact (sum_mul_sq_le_sq_mul_sq J u v).trans (mul_le_mul hu hv
    (sum_nonneg fun _ _ => sq_nonneg _) (sq_nonneg _))

theorem twoEndpointMixture (x y z t a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    (a*x*y+b*z*t)^2 ≤ (a*x^2+b*z^2)*(a*y^2+b*t^2) := by
  nlinarith only [mul_nonneg (mul_nonneg ha hb) (sq_nonneg (x*t-z*y))]

theorem longPulse (x y : ℝ) (hy : 0 ≤ y) (h : 2*y ≤ x) :
    x^2 ≤ 4*(x-y)^2 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr h) (show 0 ≤ 3*x-2*y by linarith)]

theorem shortComplement (a b c d : ℝ) (ha : 0 ≤ a) (hd : 0 ≤ d) (h : b ≤ 2*c) :
    a*b*d ≤ 2*(a*c*d) := by
  linarith [mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left h ha) hd]

theorem powerTail (x A : ℝ) (n : ℕ) (hx : 0 ≤ x) (h : x ≤ A) :
    x^(n+2) ≤ x^2*A^n := by
  rw [pow_add, mul_comm]
  exact mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hx h n) (sq_nonneg _)

theorem floorBound (J : Finset ι) (f : ι → ℝ) (d Q : ℝ)
    (h : ∀ i ∈ J, d ≤ f i) (hQ : ∑ i ∈ J, f i ≤ Q) :
    (J.card : ℝ)*d ≤ Q := by
  simpa only [sum_const, nsmul_eq_mul] using
    (sum_le_sum (s := J) (f := fun _ => d) h).trans hQ

theorem hingeSupport (a z t : ℝ) (ha : 0 ≤ a) (hat : a ≤ t) :
    a*(1-z) ≤ t*max (1-z) 0 := by
  exact (mul_le_mul_of_nonneg_left (le_max_left _ _) ha).trans
    (mul_le_mul_of_nonneg_right hat (le_max_right _ _))

theorem hingeWitness (t z : ℝ) :
    (if z ≤ 1 then t else 0)*(1-z) = t*max (1-z) 0 := by
  split
  · next h => rw [max_eq_left (by linarith)]
  · next h => rw [max_eq_right (by linarith), zero_mul, mul_zero]

theorem finiteWeakDual (J : Finset ι) (a t z : ι → ℝ) (K c : ℝ)
    (ha : ∀ i ∈ J, 0 ≤ a i) (hat : ∀ i ∈ J, a i ≤ t i)
    (hcost : (∑ i ∈ J, a i*z i) ≤ K*c) :
    (∑ i ∈ J, a i) - K*c ≤ ∑ i ∈ J, t i*max (1-z i) 0 := by
  refine (sub_le_sub_left hcost _).trans ?_
  rw [← sum_sub_distrib]
  apply sum_le_sum
  intro i hi
  simpa only [mul_sub, mul_one] using hingeSupport (a i) (z i) (t i) (ha i hi) (hat i hi)

theorem optimalRecord (M K c A : ℝ) (hA : 0 ≤ A) (hc : 0 ≤ c) (hk : 0 ≤ K)
    (h : A = M-K*c) : A ≤ M ∧ K*c ≤ M := by
  constructor <;> linarith [mul_nonneg hk hc]

theorem normalizeRecord (M K c z m : ℝ) (hM : 0 < M) (hK : 0 < K)
    (h : K*c ≤ M) (hz : z ≤ c*m) (hm : 0 ≤ m) :
    z/M ≤ m/K := by
  apply (div_le_div_iff₀ hM hK).mpr
  nlinarith [mul_le_mul_of_nonneg_left hz hK.le, mul_le_mul_of_nonneg_right h hm]

theorem reverseRecord (M K c : ℝ) (h : K*c ≤ M) : M/2 ≤ M-(K/2)*c := by
  linarith

theorem coneCombination (x y a b c : ℝ) (hx : x ≤ c*a) (hy : y ≤ c*b) :
    x+y ≤ c*(a+b) := by linarith

theorem diagonalEnergy (q r a b : ℝ) :
    q*(a-b)^2+r*(b-a)^2=(q+r)*(a-b)^2 := by ring

theorem independentMeans (x x' y y' : ℝ) :
    ((x-y)^2+(x-y')^2+(x'-y)^2+(x'-y')^2)/4 =
    ((x-x')/2)^2+((y-y')/2)^2+((x+x')/2-(y+y')/2)^2 := by ring

theorem sharedMeans (a b c d : ℝ) :
    ((a-b)^2+(c-d)^2)/2 = ((a+c)/2-(b+d)/2)^2+((a-c)/2-(b-d)/2)^2 := by ring

theorem sphereComplement (a b : ℝ) :
    1-a*b = (1-a^2)/2+(1-b^2)/2+(a-b)^2/2 := by ring

theorem heatFactor (m x y : ℝ) :
    Real.exp (-m*(x-y)^2) =
      Real.exp (-m*x^2)*Real.exp (-m*y^2)*Real.exp (2*m*x*y) := by
  rw [← Real.exp_add, ← Real.exp_add]
  congr 1
  ring

theorem screenLoss (m z : ℝ) : 1-Real.exp (-m*z) ≤ m*z := by
  linarith [Real.add_one_le_exp (-m*z)]

theorem screenControl (m z : ℝ) (hm : 0 ≤ m) (hz : 0 ≤ z) :
    Real.exp (-m*z) ≤ 2*max (1-z) 0 + Real.exp (-m/2) := by
  by_cases h : z ≤ 1/2
  · have hu := Real.exp_le_exp.mpr (show -m*z ≤ 0 by nlinarith)
    rw [Real.exp_zero] at hu
    linarith [le_max_left (1-z) 0, Real.exp_pos (-m/2)]
  · have hu := Real.exp_le_exp.mpr (show -m*z ≤ -m/2 by nlinarith)
    linarith [le_max_right (1-z) 0]

theorem screenNorm (T C A R : ℝ) (h : T ≤ C+2*(A+1)+R) (hr : R ≤ 1) :
    T ≤ C+3+2*A := by linarith

theorem highOverlap (x u b e : ℝ) (he : 1 ≤ e) (h : 2*e ≤ x) (hx : x ≤ e+b*u) :
    1 ≤ b*u := by linarith

theorem poweredCompression (x u b g : ℝ) (n : ℕ)
    (hx : 0 ≤ x) (hb : 0 ≤ b) (h : 1 ≤ b*u) (hg : x^n*u ≤ g^n) :
    x^n ≤ b*g^n := by
  calc
    _ ≤ x^n*(b*u) := le_mul_of_one_le_right (pow_nonneg hx _) h
    _ = b*(x^n*u) := by ring
    _ ≤ _ := mul_le_mul_of_nonneg_left hg hb

theorem heatRoot (x g c : ℝ) (n : ℕ) (hn : n ≠ 0)
    (hg : 0 ≤ g) (hc : 0 ≤ c) (h : x^n ≤ c^n*g^n) :
    x ≤ c*g := by
  rw [← mul_pow] at h
  exact le_of_pow_le_pow_left₀ hn (mul_nonneg hc hg) h

theorem rowSecondMoment (w m d b : ℝ) (hm : m ≠ 0) (hd : d ≠ 0) :
    (w/(m*d))^2*(b*d^2) = b*w^2/m^2 := by field_simp

theorem tailGiven (p q t : ℝ) (hp : 0 < p) (h : q/p < t) :
    q ≤ t*p := ((div_lt_iff₀ hp).mp h).le

theorem effectiveArm (a b q : ℝ) (hb : 0 ≤ b) (h : a+b ≤ 2*q) :
    a ≤ 2*q := by linarith

theorem posteriorMass (M q L P : ℝ) (hm : 0 ≤ M)
    (h : 1-q ≤ L) (hp : M*L ≤ P) : M*max (1-q) 0 ≤ max P 0 := by
  rcases le_total 0 (1-q) with h' | h'
  · rw [max_eq_left h']
    exact ((mul_le_mul_of_nonneg_left h hm).trans hp).trans (le_max_left _ _)
  · rw [max_eq_right h', mul_zero]
    exact le_max_right _ _

theorem combinedMiss (x y z : ℝ) (h : x+y+z ≤ 1/2) :
    1/2 ≤ 1-(x+y+z) := by linarith

theorem shiftBound (q v r s c : ℝ) (h : q^2 ≤ v) (hr : |v-r| ≤ c*q)
    (hs : |v-s| ≤ c*q) : s ≤ 3*r+2*c^2 := by
  rw [abs_le] at hr hs
  nlinarith [sq_nonneg (q-c), sq_nonneg (q-2*c)]

theorem hellingerAtom (x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    (x-y)^2*y^2 ≤ (x^2-y^2)^2 := by
  nlinarith only [mul_nonneg (sq_nonneg (x-y))
    (show 0 ≤ x^2+2*x*y by positivity)]

theorem eventTransfer (x y : ℝ) : x^2 ≤ 2*y^2+2*(x-y)^2 := by
  nlinarith [sq_nonneg (x-2*y)]

theorem positivePartLoss (x y : ℝ) : x - min x y = max (x-y) 0 := by
  rcases le_total x y with h | h
  · rw [min_eq_left h, max_eq_right (by linarith)]
    ring
  · rw [min_eq_right h, max_eq_left (by linarith)]

theorem thinRows (a b s : ℝ) (ha : a ≤ b) (hb : 0 < b) (hs : 0 ≤ s) :
    s*(a/b) ≤ s := mul_le_of_le_one_right hs ((div_le_one hb).mpr ha)

end Finite


section Cylinder

theorem shiftedSquare (x : ℝ) : x^2-2*x^3+x^4=(x^2-x)^2 := by ring

theorem residueStep (x : ℝ) (n : ℕ) :
    x^(n+4)-2*x^(n+3)+x^(n+2) = (x^2-x)^2*x^n := by
  rw [pow_add, pow_add, pow_add]
  ring

theorem shortSquare (x y z a b c E : ℝ)
    (h : |x-a| ≤ E) (k : |y-b| ≤ E) (l : |z-c| ≤ E) :
    |(x-2*y+z)-(a-2*b+c)| ≤ 4*E := by
  rw [abs_le] at *
  constructor <;> linarith

theorem oddWeight (a b : ℝ) : (a+b)-(a-b)=2*b := by ring

theorem commutePair (a b c d : ℝ) (h : a=d) (k : b=c) :
    a-b = (a-b-c+d)/2 := by linarith

theorem screwPeriods (a r b : ℝ) :
    (48*a*b)*r = (4*a*b)*(12*r) ∧ (48*a*b)*r = (2*a*b)*(24*r) := by
  constructor <;> ring

theorem screwChord (d x s : ℝ) (hd : 0 ≤ d) (hs : 0 < s)
    (h : 2*s ≤ d) (hh : d^2=2*(1-x)) : d ≤ (1-x)/s := by
  apply (le_div_iff₀ hs).mpr
  nlinarith [mul_le_mul_of_nonneg_right h hd]

theorem unitGap (a b : ℝ) : (a+b)^2-(a+b)-(a^2-a)=(2*a-1)*b+b^2 := by ring

theorem centerFlip (x y a b : ℝ) :
    -(x*(b-a)+y*(a-b))=(x-y)*(a-b) := by ring

theorem rowNormalization (x y p q : ℝ) :
    x*y*p*q-p*q=(x-1)*p*y*q+p*(y-1)*q := by ring

theorem hardRate (u d l : ℝ) (h : l*(1+d) ≤ u) : l*d ≤ u-l := by
  linarith

theorem remainingRooms (l p : ℝ) (hl : 4 ≤ l) (hp : 0 ≤ p) :
    p*l ≤ 2*(l-2)*p := by nlinarith

theorem groupError (x m a : ℝ) (hm : 0 < m) (h : x*m/2 ≤ m*a) : x ≤ 2*a := by
  apply le_of_mul_le_mul_left _ hm
  linarith

theorem crowdBound (x y t d : ℝ) (ht : 0 < t)
    (h : t*x ≤ y+d) (h' : y ≤ t*x/2) : x ≤ 2*d/t := by
  apply (le_div_iff₀ ht).mpr
  linarith

theorem firstChain (h b j₁ j₂ L L' J s : ℝ)
    (hc : L' = J+L-j₁-j₂-h+b)
    (a : -s ≤ L') (a₁ : -s ≤ j₁) (a₂ : -s ≤ j₂) (c : L ≤ 1) (d : b ≤ s) :
    h-4*s-1 ≤ J := by linarith

theorem secondChain (K h J J' F G s : ℝ)
    (h₀ : K-s ≤ h) (h₁ : h-4*s-1 ≤ J)
    (h₂ : J' = J+F-G) (h₃ : -s ≤ F) (h₄ : G ≤ 1) :
    K-6*s-2 ≤ J' := by linarith

theorem rectangleChain (K J a b c s Z : ℝ)
    (hJ : K-6*s-2 ≤ J) (ha : a ≤ s) (hb : b ≤ s)
    (hc : c ≤ s) (hZ : Z = J-a-b-c) :
    K-9*s-2 ≤ Z := by linarith

theorem groupThreshold (K J U s n m : ℝ)
    (h : n*(U-s)-m*Real.log 2-s-1 ≤ K)
    (h' : K-9*s-2 ≤ J) :
    n*(U-s)-m*Real.log 2-10*s-3 ≤ J := by linarith

theorem hingeLoss (z t : ℝ) (ht : 0 < t) (h : z ≤ t) :
    max (1-z/t) 0 ≤ 1+max (-z) 0/t := by
  have h₀ : z/t ≤ 1 := (div_le_one ht).mpr h
  rw [max_eq_left (by linarith : 0 ≤ 1-z/t)]
  have h₁ := div_le_div_of_nonneg_right (le_max_left (-z) 0) ht.le
  rw [neg_div] at h₁
  linarith

theorem publicList (n t u g x j : ℝ) (h : n*t/2-u-g ≤ j) (h' : j ≤ x+u) :
    n*t/2 ≤ x+2*u+g := by linarith

theorem informationFloor (n t u g j : ℝ) (hn : 1 ≤ n) (ht : 0 ≤ t)
    (ha : u+g ≤ t/6) (h : n*t/2-u-g ≤ j) :
    n*t/3 ≤ j := by nlinarith

theorem likelihoodTail (r t : ℝ) (h : t/3 ≤ r) :
    Real.exp (r/2) ≤ Real.exp r*Real.exp (-t/6) := by
  rw [← Real.exp_add]
  exact Real.exp_le_exp.mpr (by linarith)

theorem conditionalEntropy (H I U K t e E : ℝ)
    (h : I ≤ H) (h' : t*(K*e-E)/6-U ≤ I) :
    t*K*e/6-(U+t*E/6) ≤ H := by linarith

end Cylinder

section Short
variable {ι κ : Type*}

theorem singularMember (v t s : ℝ) (hs : 1 ≤ s) (h : s*|v| ≤ t) :
    v^2 ≤ t^2 := by
  have h' : |v| ≤ t := (le_mul_of_one_le_left (abs_nonneg v) hs).trans h
  exact sq_le_sq.mpr (h'.trans (le_abs_self t))

theorem singularFrame (J : Finset ι) (v t s : ι → ℝ) (M : ℝ)
    (hs : ∀ i ∈ J, 1 ≤ s i) (h : ∀ i ∈ J, s i*|v i| ≤ t i)
    (hm : ∑ i ∈ J, (t i)^2 ≤ M) :
    ∑ i ∈ J, (v i)^2 ≤ M :=
  (sum_le_sum fun i hi => singularMember _ _ _ (hs i hi) (h i hi)).trans hm

theorem heatDirection (x d : ℝ) (h : x ≤ 1+d) (hx : 1 ≤ x) :
    (x-1)^2 ≤ d^2 := by
  nlinarith [mul_nonneg (show 0 ≤ d-(x-1) by linarith)
    (show 0 ≤ d+(x-1) by linarith)]

theorem heatFrame (J : Finset ι) (P : Finset κ) (s : ι → ℝ)
    (D : κ → ι → ℝ) (r : κ → ℝ) (C : ℝ)
    (hs : ∀ i ∈ J, (s i-1)^2 ≤ ∑ j ∈ P, (D j i)^2)
    (h : ∀ j ∈ P, ∑ i ∈ J, (D j i)^2 ≤ C*(r j)^2) :
    ∑ i ∈ J, (s i-1)^2 ≤ C*(∑ j ∈ P, (r j)^2) := by
  refine (sum_le_sum hs).trans ?_
  rw [sum_comm, mul_sum]
  exact sum_le_sum h

theorem highClassCount (J : Finset ι) (s : ι → ℝ) (p t C : ℝ)
    (hp : 0 < p) (ht : 0 < t) (hs : ∀ i ∈ J, 1+t/p < s i)
    (h : (∑ i ∈ J, (s i-1)^2) ≤ C) :
    (J.card : ℝ) ≤ C*p^2/t^2 := by
  have h' : (J.card : ℝ)*(t/p)^2 ≤ C := by
    apply floorBound J (fun i => (s i-1)^2) _ _ _ h
    intro i hi
    have h1 : t/p ≤ s i-1 := by linarith [hs i hi]
    exact pow_le_pow_left₀ (by positivity) h1 2
  rw [div_pow, ← mul_div_assoc] at h'
  exact (le_div_iff₀ (sq_pos_of_pos ht)).mpr ((div_le_iff₀ (sq_pos_of_pos hp)).mp h')

theorem lowMiddle (J : Finset ι) (x a b : ι → ℝ) (R C : ℝ)
    (hr : 0 ≤ R) (hc : 0 ≤ C)
    (ha : ∑ i ∈ J, (a i)^2 ≤ C^2) (hb : ∑ i ∈ J, (b i)^2 ≤ C^2)
    (hx : ∀ i ∈ J, x i ≤ R*(a i*b i)) :
    ∑ i ∈ J, x i ≤ R*C^2 := by
  refine (sum_le_sum hx).trans ?_
  rw [← mul_sum, sq]
  exact mul_le_mul_of_nonneg_left (endpointCauchy J a b _ _ hc hc ha hb) hr

theorem growthBudget (t p : ℝ) (hp : 0 < p) :
    (4*p)*(t/p)=4*t := by field_simp

theorem singleStep (x : ℝ) : 1+x ≤ Real.exp x := by
  linarith [Real.add_one_le_exp x]

theorem pathStep (x : ℝ) (n : ℕ) (hx : 0 ≤ x) :
    (1+x)^n ≤ Real.exp (n*x) := by
  rw [Real.exp_nat_mul]
  exact pow_le_pow_left₀ (by positivity) (singleStep x) n

theorem selectScale (A : ℝ) (ha : 0 < A) :
    Real.exp (4*(Real.log A/8))^2 = A := by
  rw [sq, ← Real.exp_add, show 4*(Real.log A/8)+4*(Real.log A/8) = Real.log A by ring]
  exact Real.exp_log ha

theorem unitShift (x y r t c : ℝ) (hr : |r-x| ≤ c*t) (hy : |y-r| ≤ c*t) :
    |y-x| ≤ 2*c*t := by
  rw [abs_le] at *
  constructor <;> linarith

theorem armToll (p X Y R L E : ℝ) (hp : 0 ≤ p)
    (hx : X ≤ R+E) (hy : Y ≤ L+E) :
    p*X+Y ≤ p*R+L+(p+1)*E := by linarith [mul_le_mul_of_nonneg_left hx hp]

theorem armFeasible (p R L E K c : ℝ)
    (h : 2*c*(p*R+L) ≤ K/2) (h' : 2*c*E ≤ K/2) :
    2*(c*(p*R+L+E)) ≤ K := by linarith

theorem repeatedReport (j a b c d : ℝ)
    (h : 1 ≤ j+a+b) (ha : a ≤ c) (hb : b ≤ d) :
    1-c-d ≤ j := by linarith

theorem matchedIndicators (a b : ℝ) :
    ((a-b)^2+((1-a)-(1-b))^2)/2=(a-b)^2 := by ring

theorem decoderChange (x y z d C : ℝ) (hx : x ≤ d) (hy : y ≤ d)
    (hz : z ≤ x+y+C) : z ≤ 2*d+C := by linarith

theorem decoderClass (q m d a b : ℝ) (h : a ≤ q) (hh : b ≤ a+d*m) :
    b ≤ q+d*m := by linarith

theorem decoderBudget (p R L R₀ m C : ℝ) (hp : 0 ≤ p) (h : R ≤ 2*R₀+C)
    (k : L ≤ R₀+C*p^2*m) :
    p*R+L ≤ (2*p+1)*R₀+C*(p+p^2*m) := by
  linarith [mul_le_mul_of_nonneg_left h hp]

end Short


section Posterior
variable {ι κ : Type*}

theorem atomRow (J : Finset ι) (w : ι → ℝ) (b : ℝ)
    (h : ∑ i ∈ J, w i = 1) :
    (∑ i ∈ J, b*w i) = b := by rw [← mul_sum, h, mul_one]

theorem posteriorRows (J : Finset ι) (P : Finset κ) (w : κ → ι → ℝ) (m : κ → ℝ) (i : ι)
    (h : ∀ r ∈ P, ∑ l ∈ J, w r l = 1) (hi : ∑ r ∈ P, m r*w r i=1) :
    ∑ l ∈ J, ∑ r ∈ P, (m r*w r i)*w r l = 1 := by
  rw [sum_comm]
  exact (sum_congr rfl (fun r hr => atomRow J (w r) (m r*w r i) (h r hr))).trans hi

theorem posteriorReversal (P : Finset κ) (w : κ → ι → ℝ) (m : κ → ℝ) (i l : ι) :
    ∑ r ∈ P, m r*w r i*w r l = ∑ r ∈ P, m r*w r l*w r i := by
  apply sum_congr rfl
  intro r _
  ring

theorem posteriorCut (J : Finset ι) (w : ι → ℝ)
    (h : ∑ i ∈ J, w i = 1) :
    ∑ i ∈ J, w i*(1-w i) = 1-∑ i ∈ J, (w i)^2 := by
  simp only [mul_sub, mul_one, ← sq, sum_sub_distrib, h]

theorem posteriorLargest (J : Finset ι) (w : ι → ℝ) (i : ι)
    (hi : i ∈ J) (ha : ∀ l ∈ J, 0 ≤ w l) (hm : ∀ l ∈ J, w l ≤ w i)
    (hs : ∑ l ∈ J, w l = 1) :
    1-w i ≤ 1-(∑ l ∈ J, (w l)^2) ∧ 1-(∑ l ∈ J, (w l)^2) ≤ 2*(1-w i) := by
  have hu : (∑ l ∈ J, (w l)^2) ≤ w i := by
    refine le_trans ?_ (atomRow J w (w i) hs).le
    apply sum_le_sum
    intro l hl
    rw [sq]
    exact mul_le_mul_of_nonneg_right (hm l hl) (ha l hl)
  have hl : (w i)^2 ≤ ∑ l ∈ J, (w l)^2 :=
    single_le_sum (f := fun l => (w l)^2) (fun _ _ => sq_nonneg _) hi
  constructor
  · linarith
  · nlinarith [sq_nonneg (1-w i)]

theorem affinityAtom (x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (hx' : x ≤ 1) (hy' : y ≤ 1) :
    x*y ≤ Real.sqrt (x*y) := by
  have hn := mul_nonneg hx hy
  have hu : x*y ≤ 1 := (mul_le_of_le_one_right hx hy').trans hx'
  apply positiveRoot _ _ (Real.sqrt_nonneg _)
  rw [Real.sq_sqrt hn, sq]
  exact mul_le_of_le_one_right hn hu

theorem posteriorCharge (r t m c a b : ℝ) (h : r ≤ t) (hc : 0 ≤ c)
    (ht : m ≤ c*r+a) (hm : c*t+a ≤ b) : m ≤ b := by
  linarith [mul_le_mul_of_nonneg_left h hc]

theorem leakageLower (q r d k : ℝ) (hq : 0 < q)
    (h : k < q*r+d) (hd : d ≤ k/2) :
    k/(2*q) ≤ r := by
  apply (div_le_iff₀ (by positivity : 0 < 2*q)).mpr
  linarith

theorem listScale (p q j k : ℝ) (hp : 0 < p) (hq : 0 < q)
    (hk : 0 ≤ k) (h : j*q ≤ p) :
    k*j/(2*p) ≤ k/(2*q) := by
  apply (div_le_div_iff₀ (by positivity) (by positivity)).mpr
  linarith [mul_le_mul_of_nonneg_left h hk]

theorem shortListRate (U A j C : ℝ) (hu : 0 ≤ U) (ha : 0 ≤ A)
    (h : 1+A ≤ C*j) : U/(C*j) ≤ U/(1+A) :=
  div_le_div_of_nonneg_left hu (by linarith) h

end Posterior

section Selection

theorem rejectOnce (x y : ℝ) (hx : 0 ≤ x) (h : x ≤ y) :
    0 ≤ x*(y-x) := mul_nonneg hx (sub_nonneg.mpr h)

theorem strippedRow (x m c : ℝ) (h : x^2 ≤ m+c*x) :
    x^2 ≤ 2*m+c^2 := by nlinarith [sq_nonneg (x-c)]

theorem splitLoss {R : Type*} [Ring R] (A B : R) :
    A^2-A=A*(B-1)-A*(B-A) := by rw [mul_sub, mul_sub, mul_one, sq, sub_right_comm (A * B) A, sub_sub_cancel]

theorem shortLine (a b t : ℝ) :
    a+(t-2)*(b-a)=(3*a-2*b)+t*(b-a) := by ring

theorem slopeFromTwo (h f d : ℝ) (h₂ : |h+2*f| ≤ d) (h₃ : |h+3*f| ≤ d) :
    |f| ≤ 2*d ∧ |h| ≤ 5*d := by
  rw [abs_le] at h₂ h₃
  constructor <;> rw [abs_le] <;> constructor <;> linarith

theorem shiftedLine (h f t d : ℝ) (ht : 0 ≤ t) (hh : |h| ≤ d) (hf : |f| ≤ d) :
    |h+t*f| ≤ (1+t)*d := by
  rw [abs_le] at *
  constructor <;> nlinarith

theorem normReject (x e y : ℝ) (he : 0 ≤ e) (hy : 0 ≤ y)
    (h : x^2 ≤ y^2+e*x) : x ≤ y+e := by
  by_contra! h'
  have hx : 0 < x := by linarith
  nlinarith [mul_pos (sub_pos.mpr h') hx, mul_le_mul_of_nonneg_right h'.le hy]

theorem retainedSquare (x a z : ℝ) (hx : 1/2 ≤ x)
    (ha : 0 ≤ a) (hz : 0 ≤ z) : a*z ≤ 4*a*x^2*z := by
  have h : 1 ≤ 4*x^2 := by nlinarith
  linarith [mul_le_mul_of_nonneg_right h (mul_nonneg ha hz)]

theorem weightedDelete (d r u : ℝ) (hd : r ≤ d) (hr : r ≤ 1)
    (hu : 0 ≤ u) : u*r ≤ u*min 1 d :=
  mul_le_mul_of_nonneg_left (le_min hr hd) hu

theorem positivePadding (x g : ℝ) (hx : 0 ≤ x) (hg : 0 < g) (hg' : g ≤ 1) :
    0 < g+(1-g)*x := by
  linarith [mul_nonneg (sub_nonneg.mpr hg') hx]

theorem paddingLoss (x g : ℝ) : 1-(g+(1-g)*x)=(1-g)*(1-x) := by ring

theorem retainedClass (x p q : ℝ)  :
    (p-x)*q ≤ p*q ↔ 0 ≤ x*q := by
  constructor <;> intro k <;> linarith

theorem classHeight (x y A : ℝ) (n : ℕ) (hx : 0 ≤ x) (h : x ≤ y)
    (ha : y^n ≤ A) : x^n ≤ A := (pow_le_pow_left₀ hx h n).trans ha

end Selection

section Concentration
variable {ι : Type*}

theorem nondeterministicMass (r t : ℝ) (hr : 0 ≤ r) (h : r ≤ 1-t) :
    r*t ≤ r*(1-r) := mul_le_mul_of_nonneg_left (by linarith) hr

theorem rowDisagreement (J : Finset ι) (r : ι → ℝ) (h : ∑ i ∈ J, r i = 1)
    (hl : ∀ i ∈ J, 0 ≤ r i) (hu : ∀ i ∈ J, r i ≤ 1) :
    (∑ i ∈ J, r i*(1-r i))^2 ≤ ∑ i ∈ J, r i*(1-r i) := by
  have hv := posteriorCut J r h
  have hp : 0 ≤ ∑ i ∈ J, r i*(1-r i) := by
    exact sum_nonneg fun i hi => mul_nonneg (hl i hi) (sub_nonneg.mpr (hu i hi))
  have hh : 0 ≤ ∑ i ∈ J, (r i)^2 := sum_nonneg fun _ _ => sq_nonneg _
  rw [sq]
  exact mul_le_of_le_one_right hp (by linarith)

theorem visibleCount (J : Finset ι) (a : ι → ℝ) (s A : ℝ)
    (hs : 0 ≤ s) (h : s ≤ ∑ i ∈ J, a i) (hA : ∑ i ∈ J, (a i)^2 ≤ A) :
    s^2 ≤ A*(J.card : ℝ) := by
  have h' := sum_mul_sq_le_sq_mul_sq J a (fun _ => (1 : ℝ))
  simp only [one_pow, mul_one, sum_const, nsmul_eq_mul] at h'
  refine (pow_le_pow_left₀ hs h 2).trans (h'.trans ?_)
  exact mul_le_mul_of_nonneg_right hA (by positivity)

end Concentration

section Controls

theorem rankRule {R : Type*} [Ring R] (P : R) (h : P*P=P) :
    (1+P)*(1+P)=1+P+P+P := by
  rw [add_mul, one_mul, mul_add, mul_one, h, ← add_assoc]

theorem rankHeat (x y : ℝ) : x+y+x*y=(1+x)*(1+y)-1 := by ring

theorem rankJ (x n : ℝ) (hn : n ≠ 0) : n*(n-1)*(x/n)^2=x^2*(1-1/n) := by
  field_simp

theorem rankSleeves (x n a : ℝ) (hn : n ≠ 0) :
    (1+a)^2*((n-1)*(x/n))=(1+a)^2*x*(1-1/n) := by
  field_simp

theorem uninformativePair (x y z : ℝ) :
    ((x+x)+(y+y))/2+z*(x-x)^2+z*(y-y)^2=x+y := by ring

theorem parityPair : (((0 : ℝ)-1)^2+(1-0)^2)/2 = 1 := by norm_num

theorem positiveHeatCurvature (p q u v : ℝ) :
    (p*u+q*v)*(p*u^3+q*v^3)-(p*u^2+q*v^2)^2=p*q*u*v*(u-v)^2 := by ring

theorem maxwellRatio : ((4 : ℝ)/3)^3 = 64/27 := by norm_num

theorem affinityStrict (x y : ℝ) (h : x ≠ y) :
    4*x*y < (x+y)^2 := by nlinarith [sq_pos_of_ne_zero (sub_ne_zero.mpr h)]

theorem adjointTest : (2 : ℝ)-40*(1/20)=0 := by norm_num

end Controls


#print axioms positiveRoot
#print axioms endpointCauchy
#print axioms twoEndpointMixture
#print axioms longPulse
#print axioms shortComplement
#print axioms powerTail
#print axioms floorBound
#print axioms hingeSupport
#print axioms hingeWitness
#print axioms finiteWeakDual
#print axioms optimalRecord
#print axioms normalizeRecord
#print axioms reverseRecord
#print axioms coneCombination
#print axioms diagonalEnergy
#print axioms independentMeans
#print axioms sharedMeans
#print axioms sphereComplement
#print axioms heatFactor
#print axioms screenLoss
#print axioms screenControl
#print axioms screenNorm
#print axioms highOverlap
#print axioms poweredCompression
#print axioms heatRoot
#print axioms rowSecondMoment
#print axioms tailGiven
#print axioms effectiveArm
#print axioms posteriorMass
#print axioms combinedMiss
#print axioms shiftBound
#print axioms hellingerAtom
#print axioms eventTransfer
#print axioms positivePartLoss
#print axioms thinRows
#print axioms shiftedSquare
#print axioms residueStep
#print axioms shortSquare
#print axioms oddWeight
#print axioms commutePair
#print axioms screwPeriods
#print axioms screwChord
#print axioms unitGap
#print axioms centerFlip
#print axioms rowNormalization
#print axioms hardRate
#print axioms remainingRooms
#print axioms groupError
#print axioms crowdBound
#print axioms firstChain
#print axioms secondChain
#print axioms rectangleChain
#print axioms groupThreshold
#print axioms hingeLoss
#print axioms publicList
#print axioms informationFloor
#print axioms likelihoodTail
#print axioms conditionalEntropy
#print axioms singularMember
#print axioms singularFrame
#print axioms heatDirection
#print axioms heatFrame
#print axioms highClassCount
#print axioms lowMiddle
#print axioms growthBudget
#print axioms singleStep
#print axioms pathStep
#print axioms selectScale
#print axioms unitShift
#print axioms armToll
#print axioms armFeasible
#print axioms repeatedReport
#print axioms matchedIndicators
#print axioms decoderChange
#print axioms decoderClass
#print axioms decoderBudget
#print axioms atomRow
#print axioms posteriorRows
#print axioms posteriorReversal
#print axioms posteriorCut
#print axioms posteriorLargest
#print axioms affinityAtom
#print axioms posteriorCharge
#print axioms leakageLower
#print axioms listScale
#print axioms shortListRate
#print axioms rejectOnce
#print axioms strippedRow
#print axioms splitLoss
#print axioms shortLine
#print axioms slopeFromTwo
#print axioms shiftedLine
#print axioms normReject
#print axioms retainedSquare
#print axioms weightedDelete
#print axioms positivePadding
#print axioms paddingLoss
#print axioms retainedClass
#print axioms classHeight
#print axioms nondeterministicMass
#print axioms rowDisagreement
#print axioms visibleCount
#print axioms rankRule
#print axioms rankHeat
#print axioms rankJ
#print axioms rankSleeves
#print axioms uninformativePair
#print axioms parityPair
#print axioms positiveHeatCurvature
#print axioms maxwellRatio
#print axioms affinityStrict
#print axioms adjointTest

end Veto197
