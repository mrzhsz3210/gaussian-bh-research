import Init

/- Six hypotheses in the order (U,U,V,V,A,B).  Each bin i : Fin 7
   encodes the number of thresholds missed before the first success,
   so passing threshold r means i.val < r.  Bin 6 misses all six.
   All FDPs are multiplied by 60. -/
namespace BH6.Family

abbrev Bin := Fin 7
abbrev Table := Bin → Bin → Int

def hit (x : Bin) (r : Nat) : Nat := if x.val < r then 1 else 0
def truths (x y : Bin) (r : Nat) := 2 * hit x r + 2 * hit y r
def count (x y a b : Bin) (r : Nat) := truths x y r + hit a r + hit b r

/-- Descending step-up search, including rank zero. -/
def last (n : Nat → Nat) : Nat → Nat
  | 0 => 0
  | k+1 => if k+1 ≤ n (k+1) then k+1 else last n k

theorem maximal (n : Nat → Nat) (k : Nat) :
    last n k ≤ k ∧ last n k ≤ n (last n k) ∧
    ∀ j, j ≤ k → j ≤ n j → j ≤ last n k := by
  induction k with
  | zero => simp [last]
  | succ k ih =>
    rw [last]
    split
    · exact ⟨Nat.le_refl _, by assumption, fun _ hj _ => hj⟩
    · refine ⟨by omega, ih.2.1, ?_⟩
      intro j hj hp
      have ne : j ≠ k+1 := by intro h; subst j; contradiction
      exact ih.2.2 j (by omega) hp

def rank (x y a b : Bin) := last (count x y a b) 6

theorem exactCount (x y a b : Bin) :
    count x y a b (rank x y a b) = rank x y a b := by
  let k := rank x y a b
  have grow (i : Bin) : hit i k ≤ hit i (k+1) := by
    unfold hit
    split <;> split <;> omega
  have cap (i : Bin) : hit i k ≤ 1 := by unfold hit; split <;> omega
  have top : count x y a b k ≤ 6 := by
    unfold count truths
    have := cap x; have := cap y; have := cap a; have := cap b
    omega
  have mono : count x y a b k ≤ count x y a b (k+1) := by
    unfold count truths
    have := grow x; have := grow y; have := grow a; have := grow b
    omega
  have m := maximal (count x y a b) 6
  change count x y a b k = k
  apply Nat.le_antisymm _ m.2.1
  by_cases h : k+1 ≤ count x y a b k
  · have t : k+1 ≤ k := m.2.2 (k+1) (by omega) (by omega)
    omega
  · exact Nat.le_of_not_lt h

def fdp60 (x y a b : Bin) : Int :=
  let k := rank x y a b
  ((60 / max 1 k) * truths x y k : Nat)

theorem scaled (x y a b : Bin) :
    let k := rank x y a b
    fdp60 x y a b * (max 1 k : Nat) = 60 * (truths x y k : Int) := by
  have h (k v : Nat) (hk : k ≤ 6) :
      (((60 / max 1 k) * v : Nat) : Int) * (max 1 k : Nat) = 60 * (v : Int) := by
    have hs : k = 0 ∨ k = 1 ∨ k = 2 ∨ k = 3 ∨ k = 4 ∨ k = 5 ∨ k = 6 := by omega
    rcases hs with t|t|t|t|t|t|t <;> subst k <;> simp [Int.natCast_mul] <;> omega
  exact h _ _ (maximal (count x y a b) 6).1

abbrev Gate (x a : Bin) := (a.val < 4 ↔ 2 ≤ x.val)
abbrev C (x y : Bin) := x.val < 6 ∧ y.val < 6
def choice (x : Bin) : Bin := if x.val < 2 then ⟨6, by decide⟩ else ⟨3, by decide⟩
def best (x y : Bin) := fdp60 x y (choice x) (choice y)
def g (x : Bin) : Int := 30 * ((hit x 2 : Int) + hit x 4)

def insideRank (x y : Bin) : Nat :=
  if x.val < 2 ∧ y.val < 2 then 4
  else if 2 ≤ x.val ∧ 2 ≤ y.val then 6
  else if x.val < 5 ∧ y.val < 5 then 5 else 2

def insideValue (x y : Bin) : Int :=
  if x.val < 2 ∧ y.val < 2 then 60
  else if 2 ≤ x.val ∧ 2 ≤ y.val then 40
  else if x.val < 5 ∧ y.val < 5 then 48 else 60

set_option maxRecDepth 16384
set_option maxHeartbeats 5000000

theorem choiceGate : ∀ x : Bin, Gate x (choice x) := by decide +kernel

/-- Pointwise bound for every pair of alternatives satisfying the gate. -/
theorem optimal : ∀ x y a b : Bin, Gate x a → Gate y b →
    fdp60 x y a b ≤ best x y := by decide +kernel

theorem inside : ∀ x y : Bin, C x y →
    rank x y (choice x) (choice y) = insideRank x y ∧
    best x y = insideValue x y := by decide +kernel

theorem outside : ∀ x y : Bin, ¬ C x y →
    best x y = g x + g y := by decide +kernel

def rect (r s : Nat) (x y : Bin) : Int := (hit x r : Int) * hit y s
def diff (x y : Bin) := best x y - (g x + g y)
def five (x y : Bin) : Int :=
  40 * rect 6 6 x y - 20 * rect 2 6 x y - 60 * rect 4 6 x y
  + 4 * rect 2 2 x y - 24 * rect 2 5 x y

theorem fiveTerms : ∀ x y : Bin, 2 * diff x y = five x y + five y x := by
  decide +kernel

/- Finite expectations with integer numerators.  No normalization or
   independence is needed.  All weights may share an arbitrary scale. -/
def sum7 (f : Bin → Int) : Int :=
  f ⟨0, by decide⟩ + f ⟨1, by decide⟩ + f ⟨2, by decide⟩ +
  f ⟨3, by decide⟩ + f ⟨4, by decide⟩ + f ⟨5, by decide⟩ + f ⟨6, by decide⟩

theorem sumAdd (f g : Bin → Int) :
    sum7 (fun i => f i + g i) = sum7 f + sum7 g := by simp only [sum7]; omega

theorem sumSub (f g : Bin → Int) :
    sum7 (fun i => f i - g i) = sum7 f - sum7 g := by simp only [sum7]; omega

theorem sumLeft (k : Int) (f : Bin → Int) :
    sum7 (fun i => k * f i) = k * sum7 f := by simp only [sum7, Int.mul_add]

theorem sumRight (k : Int) (f : Bin → Int) :
    sum7 (fun i => f i * k) = sum7 f * k := by simp only [sum7, Int.add_mul]

theorem sumSwap (f : Table) :
    sum7 (fun i => sum7 (f i)) = sum7 (fun i => sum7 (fun j => f j i)) := by
  simp only [sum7]
  omega

theorem sumMono {f g : Bin → Int} (h : ∀ i, f i ≤ g i) :
    sum7 f ≤ sum7 g := by
  unfold sum7
  repeat' first | apply Int.add_le_add | exact h _

def mean (w f : Table) := sum7 (fun i => sum7 (fun j => w i j * f i j))
def B (w : Table) (r s : Nat) := mean w (rect r s)
def marginal (w : Table) (r : Nat) := mean w (fun i _ => (hit i r : Int))
def formula (w : Table) :=
  40 * B w 6 6 - 20 * B w 2 6 - 60 * B w 4 6 + 4 * B w 2 2 - 24 * B w 2 5
abbrev Symmetric (w : Table) := ∀ i j, w i j = w j i

theorem meanAdd (w f g : Table) :
    mean w (fun i j => f i j + g i j) = mean w f + mean w g := by
  simp only [mean, Int.mul_add, sumAdd]

theorem meanSub (w f g : Table) :
    mean w (fun i j => f i j - g i j) = mean w f - mean w g := by
  simp only [mean, Int.mul_sub, sumSub]

theorem meanScale (w : Table) (k : Int) (f : Table) :
    mean w (fun i j => k * f i j) = k * mean w f := by
  have e (x y : Int) : x * (k * y) = k * (x * y) := Int.mul_left_comm x k y
  simp only [mean, e, sumLeft]

theorem meanSwap (w f : Table) (h : Symmetric w) :
    mean w (fun i j => f j i) = mean w f := by
  unfold mean
  rw [sumSwap (fun i j => w i j * f j i)]
  apply congrArg sum7
  funext i
  apply congrArg sum7
  funext j
  rw [h j i]

theorem correction (w : Table) (h : Symmetric w) : mean w diff = formula w := by
  have p : (fun i j => 2 * diff i j) = (fun i j => five i j + five j i) :=
    funext (fun i => funext (fiveTerms i))
  have s := congrArg (mean w) p
  rw [meanScale, meanAdd, meanSwap w five h] at s
  have eq : mean w diff = mean w five := by omega
  rw [eq]
  unfold five formula B
  simp only [meanSub, meanAdd, meanScale]

theorem bestTotal (w : Table) (H : Int) (h : Symmetric w)
    (h2 : marginal w 2 = 2 * H) (h4 : marginal w 4 = 4 * H) :
    mean w best = 360 * H + formula w := by
  have a : mean w (fun i _ => g i) = 180 * H := by
    unfold g
    rw [meanScale, meanAdd]
    change 30 * (marginal w 2 + marginal w 4) = _
    omega
  have b : mean w (fun _ => g) = 180 * H := (meanSwap w (fun i _ => g i) h).trans a
  have d := correction w h
  unfold diff at d
  rw [meanSub, meanAdd] at d
  omega


/-- Weights of the four bins U,V,A,B. Alternatives need not be functions
    of the truth bins and need not have an exchangeable joint law. -/
abbrev Law := Bin → Bin → Bin → Bin → Int
def project (z : Law) (x y : Bin) := sum7 (fun a => sum7 (fun b => z x y a b))
def actual (z : Law) :=
  sum7 (fun x => sum7 (fun y => sum7 (fun a => sum7 (fun b =>
    z x y a b * fdp60 x y a b))))
def Allowed (z : Law) := ∀ x y a b,
  0 ≤ z x y a b ∧ (z x y a b ≠ 0 → Gate x a ∧ Gate y b)

theorem upper (z : Law) (hz : Allowed z) : actual z ≤ mean (project z) best := by
  unfold actual mean project
  apply sumMono
  intro x
  apply sumMono
  intro y
  rw [← sumRight]
  apply sumMono
  intro a
  rw [← sumRight]
  apply sumMono
  intro b
  by_cases e : z x y a b = 0
  · simp [e]
  have v := hz x y a b
  have h := v.2 e
  exact Int.mul_le_mul_of_nonneg_left (optimal x y a b h.1 h.2) v.1

def point (x a : Bin) : Int := if a = choice x then 1 else 0
def lift (w : Table) (x y a b : Bin) := w x y * point x a * point y b

theorem pointMass : ∀ x, sum7 (point x) = 1 := by decide +kernel

theorem projectLift (w : Table) : project (lift w) = w := by
  funext x y
  simp only [project, lift, sumLeft, pointMass, Int.mul_one]

theorem sumNonnegative {f : Bin → Int} (h : ∀ i, 0 ≤ f i) : 0 ≤ sum7 f := by
  unfold sum7
  repeat' first | apply Int.add_nonneg | exact h _

theorem allowedLift (z : Law) (hz : Allowed z) : Allowed (lift (project z)) := by
  intro x y a b
  have v : 0 ≤ project z x y :=
    sumNonnegative (fun i => sumNonnegative (fun j => (hz x y i j).1))
  unfold lift point
  split <;> split <;> simp [*]
  exact fun _ => ⟨choiceGate x, choiceGate y⟩

theorem liftValue (w : Table) : actual (lift w) = mean w best := by
  have prod (x y a b : Bin) :
      lift w x y a b * fdp60 x y a b = lift w x y a b * best x y := by
    unfold lift point best
    split <;> split <;> simp [*]
  calc
    _ = mean (project (lift w)) best := by
      simp only [actual, prod, sumRight, mean, project]
    _ = _ := by rw [projectLift]

/-- The attaining law preserves the two truth bins. The last line is
    60 times the optimal FDR, with all masses on the original scale. -/
theorem family (z : Law) (H : Int) (hz : Allowed z)
    (sym : Symmetric (project z))
    (h2 : marginal (project z) 2 = 2 * H) (h4 : marginal (project z) 4 = 4 * H) :
    let w := project z
    let c := lift w
    project c = w ∧ Allowed c ∧ actual z ≤ actual c ∧
    actual c = 360 * H + formula w := by
  refine ⟨projectLift _, allowedLift z hz, ?_, ?_⟩
  · rw [liftValue]
    exact upper z hz
  · rw [liftValue]
    exact bestTotal _ H sym h2 h4

/- Comparison with the all-null vector (U,U,U,V,V,V). -/
def null60 (x y : Bin) : Int :=
  if last (fun r => 3 * hit x r + 3 * hit y r) 6 = 0 then 0 else 60

theorem nullTable : ∀ x y : Bin, null60 x y =
    60 * ((hit x 3 : Int) + hit y 3 + rect 6 6 x y - rect 3 6 x y - rect 6 3 x y) := by
  decide +kernel

theorem transpose (w : Table) (sym : Symmetric w) (r s : Nat) :
    B w r s = B w s r := by
  unfold B
  rw [← meanSwap w (rect r s) sym]
  simp only [rect, Int.mul_comm]
  rfl

theorem nullTotal (w : Table) (H : Int) (sym : Symmetric w)
    (h3 : marginal w 3 = 3 * H) :
    mean w null60 = 360 * H + 60 * B w 6 6 - 120 * B w 3 6 := by
  let t := fun x : Bin => (hit x 3 : Int)
  have m : mean w (fun _ => t) = 3 * H := (meanSwap w (fun i _ => t i) sym).trans h3
  have eq : null60 = fun x y =>
      60 * (t x + t y + rect 6 6 x y - rect 3 6 x y - rect 6 3 x y) :=
    funext (fun i => funext (nullTable i))
  rw [eq, meanScale, meanSub, meanSub, meanAdd, meanAdd]
  change 60 * (marginal w 3 + mean w (fun _ => t) + B w 6 6 - B w 3 6 - B w 6 3) = _
  rw [transpose w sym 6 3]
  omega

theorem zeroSides (w : Table) : B w 0 6 = 0 ∧ B w 2 0 = 0 := by
  simp [B, mean, rect, hit, sum7]

/-- Discrete concavity of the cumulative masses in the two sections
    used in the nonnegative-correlation comparison. -/
def ConcaveSections (w : Table) := ∀ i : Nat, i < 5 →
  B w i 6 + B w (i+2) 6 ≤ 2 * B w (i+1) 6 ∧
  B w 2 i + B w 2 (i+2) ≤ 2 * B w 2 (i+1)

def ConvexSection (w : Table) := ∀ i : Nat, i < 5 →
  2 * B w (i+1) 6 ≤ B w i 6 + B w (i+2) 6

theorem thirds (a b c d e f : Int)
    (ab : b ≤ 2*a) (bc : a+c ≤ 2*b) (cd : b+d ≤ 2*c)
    (de : c+e ≤ 2*d) (ef : d+f ≤ 2*e) :
    f ≤ 3*b ∧ 2*f ≤ 3*d := by
  have p : d ≤ 2*b := by clear de ef; omega
  have r : b+f ≤ 2*d := by clear ab bc p; omega
  clear ab bc cd de ef
  omega

theorem tail (a b c d e f : Int)
    (ab : b ≤ 2*a) (bc : a+c ≤ 2*b) (cd : b+d ≤ 2*c)
    (de : c+e ≤ 2*d) (ef : d+f ≤ 2*e) :
    2*(f-e) ≤ b ∧ 3*(f-e) ≤ e-b := by
  have i : b-a ≤ a := by omega
  have j : c-b ≤ b-a := by omega
  have k : d-c ≤ c-b := by omega
  have l : e-d ≤ d-c := by omega
  have m : f-e ≤ e-d := by omega
  clear ab bc cd de ef
  have h : f-e ≤ c-b := Int.le_trans (Int.le_trans m l) k
  have p : f-e ≤ b-a := Int.le_trans h j
  omega

theorem fifth (a b c d e : Int)
    (ab : 2*a ≤ b) (bc : 2*b ≤ a+c) (cd : 2*c ≤ b+d)
    (de : 2*d ≤ c+e) : 5*b ≤ 2*e ∧ 2*c ≤ b+d := by
  have p : b ≤ 2*(c-b) := by clear cd de; omega
  have r : c-b ≤ d-c := by omega
  have s : d-c ≤ e-d := by omega
  clear ab bc de
  omega

theorem posAux (T X D Y Z : Int)
    (a : T ≤ 3*X) (b : 2*T ≤ 3*D)
    (c : 2*(X-Y) ≤ Z) (d : 3*(X-Y) ≤ Y-Z) :
    9*(40*T -20*X -60*D +4*Z -24*Y) + 116*T ≤ 0 := by
  have h : 14*X ≤ 18*Y -3*Z := by clear a b; omega
  clear c d
  omega

theorem negativeAux (T X W D Y Z : Int)
    (p : 2*W ≤ X + D) (g : 7*X ≤ 2*Y + 2*T)
    (a : Z ≤ Y) (b : 0 ≤ Y) :
    7*(40*T -20*X -60*D +4*Z -24*Y) + 60*T ≤ 7*(60*T -120*W) := by
  have h : 3*T ≤ 7*(T -2*X + Y) := by
    have := Int.mul_le_mul_of_nonneg_left g (by decide : (0:Int) ≤ 2)
    omega
  clear g b
  omega

theorem positiveGap (w : Table) (h : ConcaveSections w) :
    9 * formula w + 116 * B w 6 6 ≤ 0 := by
  have z := zeroSides w
  have a := h 0 (by decide)
  have b := h 1 (by decide)
  have c := h 2 (by decide)
  have d := h 3 (by decide)
  have e := h 4 (by decide)
  simp at a b c d e
  rw [z.1, z.2, Int.zero_add, Int.zero_add] at a
  have l := thirds _ _ _ _ _ _ a.1 b.1 c.1 d.1 e.1
  have r := tail _ _ _ _ _ _ a.2 b.2 c.2 d.2 e.2
  exact posAux _ _ _ _ _ l.1 l.2 r.1 r.2

theorem inclusions : ∀ i j : Bin, 0 ≤ rect 2 5 i j ∧ rect 2 2 i j ≤ rect 2 5 i j ∧
    rect 2 6 i j + rect 6 5 i j ≤ rect 6 6 i j + rect 2 5 i j := by decide +kernel

theorem meanMono (w f g : Table) (hw : ∀ i j, 0 ≤ w i j)
    (h : ∀ i j, f i j ≤ g i j) : mean w f ≤ mean w g :=
  sumMono (fun i => sumMono (fun j => Int.mul_le_mul_of_nonneg_left (h i j) (hw i j)))

theorem negativeGap (w : Table) (hw : ∀ i j, 0 ≤ w i j)
    (sym : Symmetric w) (h : ConvexSection w) :
    7 * formula w + 60 * B w 6 6 ≤ 7 * (60 * B w 6 6 - 120 * B w 3 6) := by
  have r : 0 ≤ B w 2 5 := by
    unfold B mean
    apply sumNonnegative
    intro i
    apply sumNonnegative
    intro j
    exact Int.mul_nonneg (hw i j) (inclusions i j).1
  have s : B w 2 2 ≤ B w 2 5 := meanMono w (rect 2 2) (rect 2 5) hw (fun i j => (inclusions i j).2.1)
  have t := meanMono w (fun i j => rect 2 6 i j + rect 6 5 i j)
    (fun i j => rect 6 6 i j + rect 2 5 i j) hw (fun i j => (inclusions i j).2.2)
  rw [meanAdd, meanAdd] at t
  change B w 2 6 + B w 6 5 ≤ B w 6 6 + B w 2 5 at t
  rw [transpose w sym 6 5] at t
  have z := zeroSides w
  have a := h 0 (by decide)
  have b := h 1 (by decide)
  have c := h 2 (by decide)
  have d := h 3 (by decide)
  simp at a b c d
  rw [z.1, Int.zero_add] at a
  have lo := fifth _ _ _ _ _ a b c d
  have u : 7 * B w 2 6 ≤ 2 * B w 2 5 + 2 * B w 6 6 := by
    clear a b c d z r s
    have := lo.1
    omega
  exact negativeAux _ _ _ _ _ _ lo.2 u s r

theorem positiveComparison (z : Law) (H : Int) (hz : Allowed z)
    (sym : Symmetric (project z)) (sec : ConcaveSections (project z))
    (h2 : marginal (project z) 2 = 2 * H) (h4 : marginal (project z) 4 = 4 * H) :
    9 * actual z + 116 * B (project z) 6 6 ≤ 9 * (360 * H) := by
  have a := upper z hz
  rw [bestTotal _ H sym h2 h4] at a
  have b := positiveGap _ sec
  omega

theorem negativeComparison (z : Law) (H : Int) (hz : Allowed z)
    (sym : Symmetric (project z)) (sec : ConvexSection (project z))
    (h2 : marginal (project z) 2 = 2 * H) (h3 : marginal (project z) 3 = 3 * H)
    (h4 : marginal (project z) 4 = 4 * H) :
    7 * actual z + 60 * B (project z) 6 6 ≤ 7 * mean (project z) null60 := by
  have hw (i j : Bin) : 0 ≤ project z i j :=
    sumNonnegative (fun a => sumNonnegative (fun b => (hz i j a b).1))
  have a := upper z hz
  rw [bestTotal _ H sym h2 h4] at a
  rw [nullTotal _ H sym h3]
  have b := negativeGap _ hw sym sec
  omega

#print axioms maximal
#print axioms exactCount
#print axioms scaled
#print axioms choiceGate
#print axioms optimal
#print axioms inside
#print axioms outside
#print axioms fiveTerms
#print axioms correction
#print axioms bestTotal
#print axioms upper
#print axioms family
#print axioms nullTable
#print axioms nullTotal
#print axioms positiveGap
#print axioms negativeGap
#print axioms positiveComparison
#print axioms negativeComparison
end BH6.Family
