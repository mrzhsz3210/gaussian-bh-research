import Init

/- The Gaussian distribution, real interpolation errors and numerical certificate
   are external.  This file checks the deterministically reduced assertions. -/
namespace BH5.Mid

/-- The six integers are floors of normalized angles times 32, ordered as
    (12,13,14,23,24,34).  Each appearance of a pair of disjoint edges is explicit. -/
def paired (m x y : Nat) : Prop :=
   (x < m ∧ y < m) ∨ (x < m ∧ m ≤ y) ∨ (y < m ∧ m ≤ x)

theorem modes (m a b c d e f : Nat) :
    (m ≤ a ∧ m ≤ b ∧ m ≤ c ∧ m ≤ d ∧ m ≤ e ∧ m ≤ f) ∨
    paired m a f ∨ paired m b e ∨ paired m c d := by
  unfold paired
  omega

/-- Only the order of finitely many probability thresholds is needed here. -/
def Allowed (r s L H x y : Nat) : Prop :=
  (y ≤ L → r ≤ s) ∧ (H ≤ x → s < r)

theorem gate (r s L H x y c v : Nat) (hc : L ≤ c ∧ c ≤ H)
    (hv : x < v ∧ v ≤ y) (status : r ≤ s ↔ v ≤ c) :
    Allowed r s L H x y := by
  unfold Allowed
  omega

structure Truth where
  a : Nat
  b : Nat
  c : Nat
  d : Nat

def swX (t : Truth) : Truth := ⟨t.b,t.a,t.c,t.d⟩
def swY (t : Truth) : Truth := ⟨t.a,t.b,t.d,t.c⟩
def bounded (t : Truth) : Prop := t.a ≤ 5 ∧ t.b ≤ 5 ∧ t.c ≤ 5 ∧ t.d ≤ 5

def hit (b k : Nat) := if b < k then 1 else 0
def num (t : Truth) (k : Nat) := hit t.a k + hit t.b k + hit t.c k + hit t.d k

def Ranked (t : Truth) (s k : Nat) : Prop :=
  k ≤ 5 ∧ k ≤ num t k + hit s k ∧
  ∀ j, j ≤ 5 → j ≤ num t j + hit s j → j ≤ k

theorem exactCount (t : Truth) (s k : Nat) (h : Ranked t s k) :
    num t k + hit s k = k := by
  have mt (x : Nat) : hit x k ≤ hit x (k+1) := by
    unfold hit
    split <;> split <;> omega
  have ub (x : Nat) : hit x k ≤ 1 := by unfold hit; split <;> omega
  obtain ⟨a,b,c⟩ := h
  have q := c (k+1)
  have mA := mt t.a
  have mB := mt t.b
  have mC := mt t.c
  have mD := mt t.d
  have mS := mt s
  have uA := ub t.a
  have uB := ub t.b
  have uC := ub t.c
  have uD := ub t.d
  have uS := ub s
  unfold num at *
  omega

theorem rankX (t : Truth) (s k : Nat) (h : Ranked t s k) :
    Ranked (swX t) s k := by
  have he (j : Nat) : num (swX t) j = num t j := by simp only [num,swX]; omega
  simpa only [Ranked,he] using h

theorem rankY (t : Truth) (s k : Nat) (h : Ranked t s k) :
    Ranked (swY t) s k := by
  have he (j : Nat) : num (swY t) j = num t j := by simp only [num,swY]; omega
  simpa only [Ranked,he] using h

inductive Mode where
  | U
  | M
  | P
structure Scores where
  f : Nat → Nat → Nat → Int
  g : Nat → Nat → Nat → Int
  h : Nat → Nat → Nat → Int
  z : Nat → Nat → Nat → Int
def Sym (f : Nat → Nat → Nat → Int) : Prop := ∀ i j k, f i j k = f k j i
structure Valid (m : Mode) (C : Scores) : Prop where
  f : Sym C.f
  g : Sym C.g
  h : Sym C.h
  z : Sym C.z
  left : m = .U → ∀ i j k, C.f i j k = C.f j i k
  right : m = .U → ∀ i j k, C.f i j k = C.f i k j

/-- All averages are multiplied by 60. -/
def value (m : Mode) (C : Scores) (t : Truth) (u : Nat) : Int :=
  let a := t.a
  let b := t.b
  let c := t.c
  let d := t.d
  match m with
  | .U => 15*(C.f a b c+C.f a b d+C.f a c d+C.f b c d)
        + 10*(C.g a u b+C.g a u c+C.g a u d+C.g b u c+C.g b u d+C.g c u d)
  | .M => 15*(C.f a c b+C.f a d b+C.f c a d+C.f c b d)
        + 30*(C.g a u b+C.g c u d)
  | .P => 30*(C.f a c b+C.f a d b+C.g c a d+C.g c b d)
        + 60*(C.h a u b+C.z c u d)

theorem priceX (m : Mode) (C : Scores) (t : Truth) (u : Nat) (v : Valid m C) :
    value m C (swX t) u = value m C t u := by
  have hx := v.g t.a u t.b
  have hy := v.h t.a u t.b
  have ha := v.f t.a t.c t.b
  have hb := v.f t.a t.d t.b
  cases m <;> simp only [value,swX]
  · have hc := v.left rfl t.a t.b t.c
    have hd := v.left rfl t.a t.b t.d
    omega
  · omega
  · omega

theorem priceY (m : Mode) (C : Scores) (t : Truth) (u : Nat) (v : Valid m C) :
    value m C (swY t) u = value m C t u := by
  have hx := v.g t.c u t.d
  have hy := v.z t.c u t.d
  have fa := v.f t.c t.a t.d
  have fb := v.f t.c t.b t.d
  have ga := v.g t.c t.a t.d
  have gb := v.g t.c t.b t.d
  cases m <;> simp only [value,swY]
  · have hc := v.right rfl t.a t.c t.d
    have hd := v.right rfl t.b t.c t.d
    omega
  · omega
  · omega

def Covers (m : Mode) (C : Scores) (t : Truth) (u k : Nat) : Prop :=
  24000 * (((60 / max 1 k) * num t k : Nat) : Int) ≤ value m C t u

/-- Reduction to the 21 x 21 ordered pairs, admissible gate status, and
    integer comparison with FDP multiplied by 60. -/
theorem reduce (m : Mode) (C : Scores) (valid : Valid m C)
    (u r L H x y : Nat)
    (check : ∀ t s k, bounded t → t.a ≤ t.b → t.c ≤ t.d → s ≤ 5 →
      Allowed r s L H x y → Ranked t s k → Covers m C t u k)
    (t : Truth) (s k c v : Nat) (ht : bounded t) (hs : s ≤ 5)
    (hc : L ≤ c ∧ c ≤ H) (hv : x < v ∧ v ≤ y)
    (status : r ≤ s ↔ v ≤ c) (rank : Ranked t s k) :
    1440000 * (num t k : Int) ≤ value m C t u * (max 1 k : Nat) := by
  have ok := gate r s L H x y c v hc hv status
  have step (w : Truth) (hw : bounded w) (ord : w.a ≤ w.b) (hr : Ranked w s k) :
      Covers m C w u k := by
    by_cases h : w.c ≤ w.d
    · exact check w s k hw ord h hs ok hr
    have pw : bounded (swY w) := by simp only [bounded,swY] at *; omega
    have ys : (swY w).c ≤ (swY w).d := by simp only [swY]; omega
    have yn : num (swY w) k = num w k := by simp only [num,swY]; omega
    have p := check (swY w) s k pw ord ys hs ok (rankY w s k hr)
    simpa only [Covers,priceY m C w u valid,yn] using p
  have bound : Covers m C t u k := by
    by_cases h : t.a ≤ t.b
    · exact step t ht h rank
    have pw : bounded (swX t) := by simp only [bounded,swX] at *; omega
    have xs : (swX t).a ≤ (swX t).b := by simp only [swX]; omega
    have xn : num (swX t) k = num t k := by simp only [num,swX]; omega
    have p := step (swX t) pw xs (rankX t s k rank)
    simpa only [Covers,priceX m C t u valid,xn] using p
  unfold Covers at bound
  have limits : k = 0 ∨ k = 1 ∨ k = 2 ∨ k = 3 ∨ k = 4 ∨ k = 5 := by
    have := rank.1
    omega
  rcases limits with h|h|h|h|h|h <;> subst k <;>
    simp [Int.natCast_mul] at bound ⊢ <;> omega

def Box (n i j k : Nat) : Prop :=
  i ≤ j ∧ j ≤ k ∧ k < n ∧ k ≤ i+j+1 ∧ i+j+k < 2*n

theorem parent (n i j k a b c : Nat) (ha : a ≤ 1) (hb : b ≤ 1) (hc : c ≤ 1)
    (h : Box (2*n) (2*i+a) (2*j+b) (2*k+c)) : Box n i j k := by
  unfold Box at *
  omega

/-- Coordinates in units of a half cell.  The center need not be sorted. -/
theorem center (n i j k : Nat) (h : Box n i j k) :
    let top := min (i+j+1) (2*n-i-j-1)
    let z := if k=top then 2*k else 2*k+1
    2*k ≤ z ∧ z ≤ 2*k+2 ∧ 2*j+1 ≤ 2*i+1+z ∧
      z ≤ 2*i+1+(2*j+1) ∧ 2*i+1+(2*j+1)+z ≤ 4*n := by
  unfold Box at h
  dsimp
  split <;> omega

/-- Algebraic sign check for the two terms of the Hessian. -/
theorem signedCharge (p q d l u : Int) (hp : 0 ≤ p) (hq : 0 ≤ q)
    (hl : -l ≤ d) (hu : d ≤ u) :
    (q-p)*d ≤ p*l+q*u := by
  have a := Int.mul_le_mul_of_nonneg_left hl hp
  have b := Int.mul_le_mul_of_nonneg_left hu hq
  rw [Int.mul_neg] at a
  rw [Int.sub_mul]
  omega

/-- Endpoint inequalities have a common denominator, with the same error
    on the two sides. The nonnegative weights need not sum to one. -/
theorem mix (a b c d e p q : Int) (hp : 0 ≤ p) (hq : 0 ≤ q)
    (l : a+e ≤ c) (r : b+e ≤ d) :
    p*a+q*b+(p+q)*e ≤ p*c+q*d := by
  have x := Int.mul_le_mul_of_nonneg_left l hp
  have y := Int.mul_le_mul_of_nonneg_left r hq
  rw [Int.mul_add] at x y
  rw [Int.add_mul]
  omega

#print axioms signedCharge
#print axioms mix
#print axioms modes
#print axioms gate
#print axioms exactCount
#print axioms reduce
#print axioms parent
#print axioms center

/-- Finite sums are indexed by 0,...,n−1. -/
def total (f : Nat → Int) : Nat → Int
  | 0 => 0
  | n+1 => total f n + f n

/-- One coordinate of the cumulative probability transform. This identity
    holds for signed arrays, so it can also be applied after differencing. -/
theorem cumulative (v w : Nat → Int) (n : Nat) :
    total (fun i => v i * w i) n =
      total (fun i => total v (i+1) * (w i - w (i+1))) n + total v n * w n := by
  induction n with
  | zero => simp [total]
  | succ n ih =>
    simp only [total, ih, Int.add_mul, Int.mul_sub]
    omega

theorem zeroExtension (v w : Nat → Int) (n : Nat) (h : w n = 0) :
    total (fun i => v i * w i) n =
      total (fun i => total v (i+1) * (w i - w (i+1))) n := by
  rw [cumulative, h, Int.mul_zero, Int.add_zero]

/-- Sum of signed contributions with an independent lower and upper bound
    for each probability. The individual coefficients can have either sign. -/
theorem scoreBound (d v l h : Nat → Int) (n : Nat)
    (bounds : ∀ i, i < n → l i ≤ v i ∧ v i ≤ h i) :
    total (fun i => d i * v i) n ≤
      total (fun i => d i * (if d i < 0 then l i else h i)) n := by
  induction n with
  | zero => simp [total]
  | succ n ih =>
    have t := ih (fun i hi => bounds i (by omega))
    have y := bounds n (by omega)
    simp only [total]
    apply Int.add_le_add t
    split
    · exact Int.mul_le_mul_of_nonpos_left (by omega) y.1
    · exact Int.mul_le_mul_of_nonneg_left y.2 (by omega)

/-- Summation by parts for the error in the successive table differences. -/
theorem abel (e b : Nat → Int) (n : Nat) :
    total (fun i => (e (i+1) - e i) * b i) n =
      total (fun i => e (i+1) * (b i - b (i+1))) n + e n * b n - e 0 * b 0 := by
  induction n with
  | zero => simp [total]
  | succ n ih =>
    simp only [total, ih]
    simp only [Int.mul_sub, Int.sub_mul]
    omega

def mag (v : Int) := max v (-v)

theorem boundedProduct (x y K : Int) (hx : -K ≤ x ∧ x ≤ K) :
    x*y ≤ K * mag y := by
  by_cases h : 0 ≤ y
  · rw [show mag y = y by unfold mag; omega]
    exact Int.mul_le_mul_of_nonneg_right hx.2 h
  · rw [show mag y = -y by unfold mag; omega, Int.mul_neg]
    have t := Int.mul_le_mul_of_nonpos_right hx.1 (by omega : y ≤ 0)
    rwa [Int.neg_mul] at t

/-- The last weight can be repeated once to avoid an exceptional last index.
    K scales the tabulation errors, P scales the conditional probabilities. -/
theorem scanUpper (e b : Nat → Int) (n : Nat) (K P : Int)
    (err : ∀ i, -K ≤ e i ∧ e i ≤ K) (prob : ∀ i, 0 ≤ b i ∧ b i ≤ P)
    (tv : total (fun i => mag (b i - b (i+1))) n ≤ 5*P) :
    total (fun i => (e (i+1) - e i) * b i) n ≤ 7*(K*P) := by
  have hk : 0 ≤ K := by have := err 0; omega
  have left := Int.mul_le_mul_of_nonneg_right (err 0).1 (prob 0).1
  rw [Int.neg_mul] at left
  have right := Int.mul_le_mul_of_nonneg_right (err n).2 (prob n).1
  have v0 := Int.mul_le_mul_of_nonneg_left (prob 0).2 hk
  have vn := Int.mul_le_mul_of_nonneg_left (prob n).2 hk
  have variation := Int.mul_le_mul_of_nonneg_left tv hk
  rw [Int.mul_left_comm] at variation
  have bound (j : Nat) :
      total (fun i => e (i+1) * (b i - b (i+1))) j ≤
      K * total (fun i => mag (b i - b (i+1))) j := by
    induction j with
    | zero => simp [total]
    | succ j ih =>
      simp only [total]
      rw [Int.mul_add]
      exact Int.add_le_add ih (boundedProduct _ _ _ (err (j+1)))
  rw [abel]
  have := bound n
  omega

theorem scanBound (e b : Nat → Int) (n : Nat) (K P : Int)
    (err : ∀ i, -K ≤ e i ∧ e i ≤ K) (prob : ∀ i, 0 ≤ b i ∧ b i ≤ P)
    (tv : total (fun i => mag (b i - b (i+1))) n ≤ 5*P) :
    mag (total (fun i => (e (i+1) - e i) * b i) n) ≤ 7*(K*P) := by
  have pos := scanUpper e b n K P err prob tv
  have neg := scanUpper (fun i => -e i) b n K P
    (fun i => by have := err i; omega) prob tv
  have opp (j : Nat) : total (fun i => (-e (i+1) - -e i) * b i) j =
      -total (fun i => (e (i+1) - e i) * b i) j := by
    induction j with
    | zero => simp [total]
    | succ j ih =>
      simp only [total, ih]
      simp only [Int.sub_mul, Int.neg_mul]
      omega
  rw [opp] at neg
  unfold mag
  omega

#print axioms zeroExtension
#print axioms scoreBound
#print axioms scanBound

theorem totalPlus (f g : Nat → Int) (n : Nat) :
    total (fun i => f i + g i) n = total f n + total g n := by
  induction n with
  | zero => simp [total]
  | succ n ih =>
    simp only [total, ih]
    omega

theorem totalComm (f : Nat → Nat → Int) (m n : Nat) :
    total (fun i => total (f i) n) m =
    total (fun j => total (fun i => f i j) m) n := by
  induction m with
  | zero =>
    simp only [total]
    induction n with
    | zero => rfl
    | succ n ih => simp only [total, ← ih, Int.add_zero]
  | succ m ih =>
    simp only [total, ih]
    exact (totalPlus (fun j => total (fun i => f i j) m) (f m) n).symm

theorem totalMonotone (f g : Nat → Int) (n : Nat) (h : ∀ i, i < n → f i ≤ g i) :
    total f n ≤ total g n := by
  induction n with
  | zero => simp [total]
  | succ n ih =>
    exact Int.add_le_add (ih (fun i hi => h i (by omega))) (h n (by omega))

abbrev Data3 := Nat → Nat → Nat → Int
def weighted (x y z : Nat) (v c : Data3) :=
  total (fun i => total (fun j => total (fun k => v i j k * c i j k) z) y) x
def shift (v : Data3) : Data3 := fun i j k => v j k i
def cStep (v : Data3) : Data3 := fun i j k => total (fun r => v j k r) (i+1)
def dStep (c : Data3) : Data3 := fun i j k => c j k i - c j k (i+1)
def cumulative3 (v : Data3) := cStep (cStep (cStep v))
def difference3 (c : Data3) := dStep (dStep (dStep c))

theorem rotate (x y z : Nat) (v c : Data3) :
    weighted x y z v c = weighted z x y (shift v) (shift c) := by
  unfold weighted shift
  calc
    _ = total (fun i => total (fun k => total (fun j => v i j k * c i j k) y) z) x := by
      apply congrArg (fun a => total a x)
      funext i
      exact totalComm (fun j k => v i j k * c i j k) y z
    _ = _ := totalComm (fun i k => total (fun j => v i j k * c i j k) y) x z

theorem weightedStep (x y z : Nat) (v c : Data3) (hz : ∀ i j, c i j z = 0) :
    weighted x y z v c = weighted z x y (cStep v) (dStep c) := by
  let f := fun (i j k : Nat) => total (fun r => v i j r) (k+1)
  let g := fun (i j k : Nat) => c i j k - c i j (k+1)
  have t : weighted x y z v c = weighted x y z f g := by
    apply congrArg (fun a => total a x)
    funext i
    apply congrArg (fun a => total a y)
    funext j
    exact zeroExtension (v i j) (c i j) z (hz i j)
  exact t.trans (rotate x y z f g)

/-- All three rotations, including the two zero-extension obligations
    inherited after the first and second finite differences. -/
theorem transform3 (x y z : Nat) (v c : Data3)
    (hx : ∀ j k, c x j k = 0) (hy : ∀ i k, c i y k = 0) (hz : ∀ i j, c i j z = 0) :
    weighted x y z v c = weighted x y z (cumulative3 v) (difference3 c) := by
  have ty (i j : Nat) : dStep c i j y = 0 := by simp [dStep, hy]
  have tx (i j : Nat) : dStep (dStep c) i j x = 0 := by simp [dStep, hx]
  rw [weightedStep x y z v c hz, weightedStep z x y _ _ ty, weightedStep y z x _ _ tx]
  rfl

/-- Signed bound on the original three-coordinate sum from the intervals
    for the cumulative array, with no sign restriction on the scores. -/
theorem cumulativeBound3 (x y z : Nat) (v c l h : Data3)
    (hx : ∀ j k, c x j k = 0) (hy : ∀ i k, c i y k = 0) (hz : ∀ i j, c i j z = 0)
    (bounds : ∀ i j k, i < x → j < y → k < z →
      l i j k ≤ cumulative3 v i j k ∧ cumulative3 v i j k ≤ h i j k) :
    weighted x y z v c ≤ weighted x y z
      (fun i j k => if difference3 c i j k < 0 then l i j k else h i j k)
      (difference3 c) := by
  rw [transform3 x y z v c hx hy hz]
  unfold weighted
  apply totalMonotone
  intro i hi
  apply totalMonotone
  intro j hj
  apply totalMonotone
  intro k hk
  have b := bounds i j k hi hj hk
  dsimp only
  split
  · exact Int.mul_le_mul_of_nonpos_right b.1 (by omega)
  · exact Int.mul_le_mul_of_nonneg_right b.2 (by omega)

#print axioms cumulativeBound3
end BH5.Mid
