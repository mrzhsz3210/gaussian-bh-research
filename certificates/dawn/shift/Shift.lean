import BH

namespace BH.Shift

/-- Algebraic identity behind the nonnegative Gaussian mixture.
    Here x and y stand for exp(u) and exp(-u). -/
theorem square {α : Type} [Lean.Grind.CommRing α] (x y : α) (h : x*y=1) :
    x*x+y*y-8*x-8*y+18=(x+y-4)*(x+y-4) := by grind

theorem positiveKernel {α : Type} [Lean.Grind.CommRing α]
    [LE α] [LT α] [Std.IsLinearOrder α] [Std.LawfulOrderLT α] [Lean.Grind.OrderedRing α]
    (x y : α) (h : x*y=1) :
    0 ≤ x*x+y*y-8*x-8*y+18 := by
  rw [square x y h]
  generalize x+y-4 = z
  have h0 : 0 ≤ z^2 := Lean.Grind.OrderedRing.sq_nonneg
  have he : z^2 = z*z := by grind
  rwa [he] at h0

/-- If the alternative first passes at b and the last rank is r, then
    exactly r - 1{b ≤ r} nulls pass that threshold. -/
theorem lastCount (p : List Nat) (b k r : Nat)
    (hk : p.length+1 ≤ k) (hr : r = rank k (b :: p)) :
    count r p = r - (if b ≤ r then 1 else 0) := by
  have h := rank_equal_count k (b :: p) hk
  rw [← hr, count] at h
  omega

theorem atLeastTwo (p : List Nat) (r : Nat) (hr : 2 ≤ r) :
    count r (1 :: p) = count r (2 :: p) := by
  simp [count,hr,show 1 ≤ r from by omega]

/-- Gating at 1 or 2 gives the same FDP, including a sole alternative rejection. -/
theorem mergeGate (p : List Nat) (k d : Nat) (hk : p.length+1 ≤ k) :
    let x := rank k (1 :: p)
    let y := rank k (2 :: p)
    scaled d x (count x p) = scaled d y (count y p) := by
  intro x y
  have hxy : y ≤ x := by
    apply rank_max _ (rank_le _ _)
    have hy : y ≤ count y (2 :: p) := rank_hits _ _
    change y ≤ count y (1 :: p)
    rw [count] at hy ⊢
    split <;> split at hy <;> omega
  by_cases h : 2 ≤ x
  · have hx : x ≤ count x (1 :: p) := rank_hits _ _
    rw [atLeastTwo p x h] at hx
    have eq := Nat.le_antisymm (rank_max _ (rank_le k (1 :: p)) hx) hxy
    change x = y at eq
    rw [eq]
  · have t := lastCount p 1 k x hk rfl
    have zero : count x p = 0 := by split at t <;> omega
    have zero' : count y p = 0 := Nat.eq_zero_of_le_zero (zero ▸ count_mono hxy p)
    simp [zero,zero',scaled]

/-- The fine list includes arbitrary padding above the last threshold.
    Its counts are multiples of r, and at r*j they are r times the coarse
    counts. These are the only structural assumptions needed to lift BH. -/
theorem liftRank (p fine : List Nat) (k K r : Nat)
    (hpos : 0 < r) (hlen : fine.length ≤ K) (fit : r*k ≤ K)
    (divisible : ∀ i, i ≤ K → ∃ j, j ≤ k ∧ count i fine = r*j)
    (coarse : ∀ j, j ≤ k → count (r*j) fine = r*count j p) :
    rank K fine = r * rank k p := by
  apply Nat.le_antisymm
  · obtain ⟨j,hj,e⟩ := divisible (rank K fine) (rank_le _ _)
    have eq := (rank_equal_count K fine hlen).symm.trans e
    have hj' := coarse j hj
    rw [← eq] at hj'
    have step : r*j ≤ r*count j p := Nat.le_of_eq (e.symm.trans hj')
    rw [eq]
    exact Nat.mul_le_mul_left r (rank_max p hj (Nat.le_of_mul_le_mul_left step hpos))
  · have h := rank_le k p
    apply rank_max fine (Nat.le_trans (Nat.mul_le_mul_left r h) fit)
    rw [coarse _ h]
    exact Nat.mul_le_mul_left r (rank_hits _ _)

theorem padBound (r d : Nat) (hr : 1 ≤ r) (hd : d < 20) :
    20*r ≤ 20*r+d ∧ 20*r+d ≤ 39*r := by omega

theorem finiteGap : 1000351 < 1000600 ∧ 27*26/2=351 ∧ 17^2+336=25^2 := by decide

end BH.Shift

#print axioms BH.Shift.positiveKernel
#print axioms BH.Shift.lastCount
#print axioms BH.Shift.mergeGate
#print axioms BH.Shift.liftRank
#print axioms BH.Shift.padBound
#print axioms BH.Shift.finiteGap


