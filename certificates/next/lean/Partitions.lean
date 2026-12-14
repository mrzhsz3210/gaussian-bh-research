import Init
namespace BH.Partitions

def num (a : Nat) := (a+1)^((a+1)^2)
def den (a : Nat) := a^(a*(a+1)) * 2^(4*a)

/-- The logarithm of the left/right ratio is the maximal gain of one
    a-block against singleton blocks minus its internal loss. -/
theorem small : ∀ i j : Fin 14,
    let K := i.val+2
    let a := j.val+2
    a ≤ K → num a ^ (K-a) < den a ^ (K-a) * 2^(2*a*(a-1)) := by
  decide +kernel

theorem change : num 3 ^ 13 > den 3 ^ 13 * 2^12 := by
  decide +kernel

theorem bigger (n : Nat) : num 3 ^ (13+n) > den 3 ^ (13+n) * 2^12 := by
  induction n with
  | zero => exact change
  | succ n ih =>
    rw [← Nat.add_assoc, Nat.pow_succ, Nat.pow_succ, Nat.mul_right_comm (den 3 ^ _) (den 3)]
    have d : 0 < den 3 := by decide
    exact Nat.lt_of_lt_of_le (Nat.mul_lt_mul_of_pos_right ih d)
      (Nat.mul_le_mul_left _ (show den 3 ≤ num 3 by decide))
end BH.Partitions
#print axioms BH.Partitions.small
#print axioms BH.Partitions.change
#print axioms BH.Partitions.bigger
