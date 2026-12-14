import Init

/- Finite-rank part of the joint high-dimensional construction.
   Counts use Int for the subtractions in C_r. Ranks are natural numbers. -/
namespace BH.Phase

abbrev Counts := Nat → Int

/-- Minimum over positions r through r+n, both included. -/
def suffixMin (c : Counts) (r : Nat) : Nat → Int
  | 0 => c r
  | n+1 => min (c r) (suffixMin c (r+1) n)

theorem suffixSpec (c : Counts) (r n : Nat) (a : Int) :
    a ≤ suffixMin c r n ↔ ∀ s, r ≤ s → s ≤ r+n → a ≤ c s := by
  induction n generalizing r with
  | zero =>
    rw [suffixMin]
    constructor
    · intro h s lo hi
      have : s = r := by omega
      rwa [this]
    · intro h
      exact h r (by omega) (by omega)
  | succ n ih =>
    rw [suffixMin]
    constructor
    · intro h s lo hi
      by_cases e : s = r
      · subst s; omega
      have g : a ≤ suffixMin c (r+1) n := by omega
      exact (ih (r+1)).mp g s (by omega) (by omega)
    · intro h
      have p := h r (by omega) (by omega)
      have q : a ≤ suffixMin c (r+1) n := (ih (r+1)).mpr (by
        intro s lo hi
        exact h s (by omega) (by omega))
      omega

/-- The minimum always extends to K, even when the starting index
    of the minimum has already frozen at cap. -/
def fill (c : Counts) (first cap K r : Nat) : Int :=
  if r < first then 0 else suffixMin c (min r cap) (K - min r cap)

theorem fillSpec (c : Counts) {first cap K r : Nat}
    (hr : first ≤ r) (hc : cap ≤ K) (a : Int) :
    a ≤ fill c first cap K r ↔ ∀ s, min r cap ≤ s → s ≤ K → a ≤ c s := by
  rw [fill, ite_eq_right (by omega), suffixSpec, Nat.add_sub_of_le (by omega : min r cap ≤ K)]

theorem neverAbove (c : Counts) {first cap K r : Nat}
    (hr : first ≤ r) (hk : r ≤ K) (hc : cap ≤ K) :
    fill c first cap K r ≤ c r :=
  (fillSpec c hr hc _).mp (Int.le_refl _) r (by omega) hk

theorem unchanged (c : Counts) {first cap K r : Nat}
    (hr : first ≤ r) (h : r ≤ cap) (hc : cap ≤ K)
    (safe : ∀ s, r ≤ s → s ≤ K → c r ≤ c s) :
    fill c first cap K r = c r := by
  apply Int.le_antisymm (neverAbove c hr (by omega) hc)
  exact (fillSpec c hr hc _).mpr (by
    intro s lo hi
    exact safe s (by omega) hi)

theorem increasing (c : Counts) {first cap K : Nat}
    (hf : first ≤ cap) (hc : cap ≤ K)
    (nn : ∀ s, first ≤ s → s ≤ K → 0 ≤ c s) (i j : Nat) (ij : i ≤ j) :
    fill c first cap K i ≤ fill c first cap K j := by
  by_cases l : j < first
  · simp only [fill, ite_eq_left l, ite_eq_left (by omega : i < first), Int.le_refl]
  apply (fillSpec c (by omega : first ≤ j) hc _).mpr
  intro s lo hi
  by_cases e : i < first
  · rw [fill, ite_eq_left e]
    exact nn s (by omega) hi
  exact (fillSpec c (by omega : first ≤ i) hc _).mp (Int.le_refl _) s (by omega) hi

/-- Installing count(r+1)-count(r) constants at threshold r+1. -/
def installed (p : Counts) : Nat → Int
  | 0 => 0
  | r+1 => installed p r + (p (r+1) - p r)

theorem constants (c : Counts) {first cap K : Nat}
    (pos : 0 < first) (hf : first ≤ cap) (hc : cap ≤ K)
    (nn : ∀ s, first ≤ s → s ≤ K → 0 ≤ c s) :
    let p := fill c first cap K
    (∀ i, 0 ≤ p (i+1) - p i) ∧ (∀ r, installed p r = p r) ∧ p K ≤ c cap := by
  let p := fill c first cap K
  refine ⟨?_, ?_, ?_⟩
  · intro i
    exact Int.sub_nonneg.mpr (increasing c hf hc nn i (i+1) (by omega))
  · intro r
    change installed p r = p r
    induction r with
    | zero => simp [installed, p, fill, pos]
    | succ r ih => rw [installed, ih]; omega
  · exact (fillSpec c (by omega : first ≤ K) hc _).mp (Int.le_refl _) cap (by omega) hc

/-- Largest feasible rank for any count function with nonnegative value at 0. -/
def last (p : Counts) : Nat → Nat
  | 0 => 0
  | n+1 => if (↑(n+1 : Nat) : Int) ≤ p (n+1) then n+1 else last p n

theorem stepUp (p : Counts) (h : 0 ≤ p 0) (K : Nat) :
    last p K ≤ K ∧ (last p K : Int) ≤ p (last p K) ∧
    ∀ r, r ≤ K → (r : Int) ≤ p r → r ≤ last p K := by
  induction K with
  | zero => simp [last, h]
  | succ k ih =>
    rw [last]
    split
    · exact ⟨Nat.le_refl _, by assumption, fun _ le _ => le⟩
    · refine ⟨by omega, ih.2.1, ?_⟩
      intro r hr hp
      have ne : r ≠ k+1 := by intro e; subst r; contradiction
      exact ih.2.2 r (by omega) hp

def raw (m F : Counts) (r : Nat) := (r : Int) - 1 - m r + F r

/-- For r at or beyond the tagged truth, the actual count consists
    of the tagged truth, N other truths, m-D gates and the fillers. -/
def count (m F D N : Counts) (first cap K r : Nat) :=
  1 + N r + m r - D r + fill (raw m F) first cap K r

theorem necessary (m F D N : Counts) {first cap K r : Nat}
    (hr : first ≤ r) (hk : r ≤ K) (hc : cap ≤ K)
    (feasible : (r : Int) ≤ count m F D N first cap K r) :
    D r ≤ F r + N r := by
  have := neverAbove (raw m F) hr hk hc
  unfold count at feasible
  unfold raw at *
  omega

theorem sufficient (m F D N : Counts) {first cap K r : Nat}
    (hr : first ≤ r) (h : r ≤ cap) (hc : cap ≤ K)
    (safe : ∀ s, r ≤ s → s ≤ K → raw m F r ≤ raw m F s)
    (ok : D r ≤ F r + N r) :
    (r : Int) ≤ count m F D N first cap K r := by
  rw [count, unchanged (raw m F) hr h hc safe, raw]
  omega

/-- No monotonicity of D or F, or feasibility of intervening ranks,
    is needed to bound the final crossing. -/
theorem lastCrossing (m F D N p : Counts) {first cap K a u : Nat}
    (zero : 0 ≤ p 0) (start : first ≤ a) (ha : a ≤ cap) (hc : cap ≤ K)
    (counts : ∀ r, a ≤ r → r ≤ K → p r = count m F D N first cap K r)
    (safe : ∀ s, a ≤ s → s ≤ K → raw m F a ≤ raw m F s)
    (ok : D a ≤ F a + N a)
    (far : ∀ r, a ≤ r → r ≤ K → u < r → F r + N r < D r) :
    a ≤ last p K ∧ last p K ≤ u := by
  have top := stepUp p zero K
  have low : a ≤ last p K := top.2.2 a (by omega) (by
    rw [counts a (by omega) (by omega)]
    exact sufficient m F D N start ha hc safe ok)
  have pass := top.2.1
  rw [counts _ low top.1] at pass
  have test := necessary m F D N (by omega : first ≤ last p K) top.1 hc pass
  by_cases q : u < last p K
  · have := far _ low top.1 q; omega
  · exact ⟨low, by omega⟩

/-- Operating on integer ticks. `u` is the highest threshold minus
    the observed score. A tie counts as a failure. -/
def failures (s : Int) : Int → Nat → Int
  | _, 0 => 0
  | u, n+1 => (if 0 ≤ u then 1 else 0) + failures s (u-s) n

theorem aboveGrid (s : Int) (hs : 0 < s) (n : Nat) (u : Int) (hu : u < 0) :
    failures s u n = 0 := by
  induction n generalizing u with
  | zero => rfl
  | succ n ih =>
    rw [failures, ite_eq_right (by omega), ih (u-s) (by omega), Int.zero_add]

theorem grid (s : Int) (hs : 0 < s) (n : Nat) (u : Int)
    (lo : 0 ≤ u) (hi : u ≤ (n : Int)*s) :
    u ≤ s * failures s u (n+1) ∧ s * failures s u (n+1) ≤ u + s := by
  induction n generalizing u with
  | zero =>
    simp [failures, lo]
    simp at hi
    omega
  | succ n ih =>
    rw [failures, ite_eq_left lo, Int.mul_add, Int.mul_one]
    by_cases a : u < s
    · rw [aboveGrid s hs _ (u-s) (by omega), Int.mul_zero]
      omega
    simp only [Int.natCast_add, Int.natCast_one, Int.add_mul, Int.one_mul] at hi
    have := ih (u-s) (by omega) (by omega)
    omega

def total (f : Nat → Int) : Nat → Int
  | 0 => 0
  | d+1 => total f d + f d

theorem gridSum (s : Int) (hs : 0 < s) (n d : Nat) (u : Nat → Int)
    (bound : ∀ i, i < d → 0 ≤ u i ∧ u i ≤ (n : Int)*s) :
    let D := total (fun i => failures s (u i) (n+1)) d
    total u d ≤ s*D ∧ s*D ≤ total u d + (d : Int)*s := by
  induction d with
  | zero => simp [total]
  | succ d ih =>
    have r := ih (fun i hi => bound i (by omega))
    have p := bound d (by omega)
    have f := grid s hs n (u d) p.1 p.2
    dsimp only at r
    simp only [total, Int.mul_add, Int.natCast_add, Int.natCast_one, Int.add_mul, Int.one_mul]
    omega

/-- X is the aggregate threshold-minus-score distance, Y its value
    at the candidate rank, W is the step times the number of copies. -/
theorem firstMargin (s D F X Y W : Int) (hs : 0 < s) (hw : 0 ≤ W)
    (upper : s * D ≤ X + W) (near : X - Y ≤ W)
    (floorHi : Y + 4*W < s*(F+1)) : D ≤ F := by
  by_cases h : F < D
  · have := Int.mul_le_mul_of_nonneg_left (by omega : F+1 ≤ D) (by omega : 0 ≤ s)
    omega
  · omega

theorem crossingMargin (s D F N X Y W : Int) (hs : 0 < s)
    (lower : X ≤ s * D) (floorLo : s*F ≤ Y+4*W) (few : s*N ≤ W)
    (feasible : D ≤ F + N) : X-Y ≤ 5*W := by
  have z := Int.mul_le_mul_of_nonneg_left feasible (by omega : 0 ≤ s)
  rw [Int.mul_add] at z
  omega

/-- Every value is copied a times, and fillers do not pass any rank.
    The larger count function is monotone and takes only multiples of a.
    At a*j it equals a times the old count at j. -/
theorem copyRank (p q : Counts) (a k K : Nat) (ha : 0 < a) (room : a*k ≤ K)
    (p0 : 0 ≤ p 0) (q0 : 0 ≤ q 0)
    (mono : ∀ i j, i ≤ j → j ≤ K → q i ≤ q j)
    (groups : ∀ r, r ≤ K → ∃ j, j ≤ k ∧ q r = ((a*j : Nat) : Int))
    (matchAt : ∀ j, j ≤ k → q (a*j) = (a : Int) * p j) :
    last q K = a * last p k := by
  have small := stepUp p p0 k
  have big := stepUp q q0 K
  have pos : (0:Int) < a := by omega
  apply Nat.le_antisymm
  · obtain ⟨j, hj, eq⟩ := groups _ big.1
    have upper : last q K ≤ a*j := by
      have := big.2.1
      omega
    have atj := mono _ _ upper (Nat.le_trans (Nat.mul_le_mul_left a hj) room)
    rw [eq, matchAt j hj, Int.natCast_mul] at atj
    have ok : (j : Int) ≤ p j := Int.le_of_mul_le_mul_left atj pos
    exact Nat.le_trans upper (Nat.mul_le_mul_left a (small.2.2 j hj ok))
  · apply big.2.2
    · exact Nat.le_trans (Nat.mul_le_mul_left a small.1) room
    rw [matchAt _ small.1, Int.natCast_mul]
    exact Int.mul_le_mul_of_nonneg_left small.2.1 (by omega)

theorem copyFDP (a r v : Nat) (ha : 0 < a) (hv : v ≤ r) :
    (a*v) * max 1 r = v * max 1 (a*r) := by
  by_cases h : r = 0
  · have : v = 0 := by omega
    simp [this]
  have t := Nat.mul_pos ha (by omega : 0 < r)
  rw [Nat.max_eq_right (by omega : 1 ≤ r), Nat.max_eq_right (by omega : 1 ≤ a*r)]
  simp only [Nat.mul_assoc, Nat.mul_left_comm]

/-- Within the chosen phase the number of active gates is constant
    and the capacity drops by at most one per step. Beyond this phase
    the raw filler demand has a separate lower bound. -/
theorem safeAt (m F : Counts) {a stop K : Nat}
    (within : ∀ i, a ≤ i → i < stop → m (i+1) = m i ∧ F i ≤ F (i+1) + 1)
    (later : ∀ i, stop < i → i ≤ K → raw m F a ≤ raw m F i) :
    ∀ i, a ≤ i → i ≤ K → raw m F a ≤ raw m F i := by
  intro i
  induction i with
  | zero =>
    intro h _
    have : a = 0 := by omega
    rw [this]
    exact Int.le_refl _
  | succ i ih =>
    intro lo hi
    by_cases after : stop < i+1
    · exact later _ after hi
    by_cases start : a = i+1
    · rw [start]; exact Int.le_refl _
    have b := within i (by omega) (by omega)
    have c := ih (by omega) (by omega)
    unfold raw at c ⊢
    omega

/-- Combining the two margin tests with the step-up rule. The integer
    scales for later ranks may differ from the scale at the entry rank. -/
theorem phaseBound (m F D N p : Counts) {first cap K a u stop : Nat}
    (zero : 0 ≤ p 0) (start : first ≤ a) (ha : a ≤ cap) (hc : cap ≤ K)
    (counts : ∀ r, a ≤ r → r ≤ K → p r = count m F D N first cap K r)
    (within : ∀ i, a ≤ i → i < stop → m (i+1) = m i ∧ F i ≤ F (i+1) + 1)
    (later : ∀ i, stop < i → i ≤ K → raw m F a ≤ raw m F i)
    (others : 0 ≤ N a)
    (entry : ∃ s X Y W : Int, 0 < s ∧ 0 ≤ W ∧ s*D a ≤ X+W ∧
      X-Y ≤ W ∧ Y+4*W < s*(F a+1))
    (far : ∀ r, a ≤ r → r ≤ K → u < r →
      ∃ s X Y W : Int, 0 < s ∧ X ≤ s*D r ∧ s*F r ≤ Y+4*W ∧
        s*N r ≤ W ∧ 5*W < X-Y) :
    a ≤ last p K ∧ last p K ≤ u := by
  apply lastCrossing m F D N p zero start ha hc counts (safeAt m F within later)
  · obtain ⟨s,X,Y,W,hs,hw,hD,ht,hF⟩ := entry
    have := firstMargin s _ _ X Y W hs hw hD ht hF
    omega
  · intro r lo hi past
    obtain ⟨s,X,Y,W,hs,hD,hF,hN,hgap⟩ := far r lo hi past
    by_cases e : D r ≤ F r + N r
    · have := crossingMargin s _ _ _ X Y W hs hD hF hN e
      omega
    · omega

#print axioms suffixSpec
#print axioms neverAbove
#print axioms unchanged
#print axioms increasing
#print axioms constants
#print axioms stepUp
#print axioms necessary
#print axioms sufficient
#print axioms lastCrossing
#print axioms grid
#print axioms gridSum
#print axioms firstMargin
#print axioms crossingMargin
#print axioms copyRank
#print axioms copyFDP
#print axioms safeAt
#print axioms phaseBound
end BH.Phase

