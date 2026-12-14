import Init

/-! BH on bins: a value b is below the kth critical value iff b ≤ k.
    The bin 0 is allowed for forced rejections. The tests need no independence.
    No additional axioms or native_decide are used. -/

namespace BH

def count (r : Nat) : List Nat → Nat
  | [] => 0
  | b :: bs => (if b ≤ r then 1 else 0) + count r bs

def rank : Nat → List Nat → Nat
  | 0, _ => 0
  | k+1, p => if k+1 ≤ count (k+1) p then k+1 else rank k p

theorem count_mono {i j : Nat} (h : i ≤ j) (p : List Nat) :
    count i p ≤ count j p := by
  induction p with
  | nil => simp [count]
  | cons b bs ih =>
    simp only [count]
    split <;> split <;> omega

theorem count_length (r : Nat) (p : List Nat) : count r p ≤ p.length := by
  induction p with
  | nil => simp [count]
  | cons b bs ih => simp only [count, List.length_cons]; split <;> omega

theorem rank_le (K : Nat) (p : List Nat) : rank K p ≤ K := by
  induction K with
  | zero => simp [rank]
  | succ k ih => rw [rank]; split <;> omega

theorem rank_hits (K : Nat) (p : List Nat) : rank K p ≤ count (rank K p) p := by
  induction K with
  | zero => simp [rank]
  | succ k ih => rw [rank]; split <;> assumption

theorem rank_max (p : List Nat) {r K : Nat} (hr : r ≤ K) (hit : r ≤ count r p) :
    r ≤ rank K p := by
  induction K with
  | zero => omega
  | succ k ih =>
    rw [rank]
    split
    · omega
    · by_cases he : r = k+1
      · subst r; omega
      · exact ih (by omega)

theorem rank_equal_count (K : Nat) (p : List Nat) (hp : p.length ≤ K) :
    count (rank K p) p = rank K p := by
  have hi := count_length (rank K p) p
  have lo := rank_hits K p
  have top := rank_max p (Nat.le_trans hi hp) (count_mono lo p)
  exact Nat.le_antisymm top lo

theorem lower_rank (k x : Nat) (p : List Nat) :
    rank k (x :: p) ≤ rank k (0 :: p) := by
  apply rank_max _ (rank_le _ _)
  have hit := rank_hits k (x :: p)
  generalize rank k (x :: p) = r at *
  simp only [count] at *
  split at hit <;> simp <;> omega

/-- Putting one coordinate at 0 and restoring it at or below the last threshold
    preserves the last crossing. -/
theorem restore (k x : Nat) (p : List Nat) (hx : x ≤ rank k (0 :: p)) :
    rank k (x :: p) = rank k (0 :: p) := by
  have hit := rank_hits k (0 :: p)
  apply Nat.le_antisymm (lower_rank k x p)
  apply rank_max _ (rank_le _ _)
  simpa only [count, Nat.zero_le, hx, ite_true] using hit

theorem leave_one_out (k x : Nat) (p : List Nat) :
    x ≤ rank k (x :: p) ↔ x ≤ rank k (0 :: p) := by
  constructor
  · exact fun h => Nat.le_trans h (lower_rank k x p)
  · intro h
    rw [restore k x p h]
    exact h

/-- Integer form of the FDP numerator over a common denominator d.
    Zero-indexed forced ranks never contribute when no crossing occurs. -/
def scaled (d r v : Nat) : Nat := d * v / r

end BH

#print axioms BH.rank_equal_count
#print axioms BH.restore
#print axioms BH.leave_one_out

