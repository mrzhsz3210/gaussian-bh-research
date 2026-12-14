import BH

/-! Bin 0 is allowed. The comparison holds for a class of arbitrary size in
    a BH system with any total number of tests. -/
namespace BH.Contraction

theorem append (r : Nat) (p t : List Nat) :
    count r (p ++ t) = count r p + count r t := by
  induction p with
  | nil => simp [count]
  | cons a p ih => simp [count, ih, Nat.add_assoc]

def yes (K : Nat) (p : List Nat) : Nat := if 0 < rank K p then 1 else 0

def successes (K m : Nat) (p : List Nat) : List Nat → Nat
  | [] => 0
  | x :: xs => yes K (List.replicate m x ++ p) + successes K m p xs

theorem copies (r m x : Nat) :
    count r (List.replicate m x) = if x ≤ r then m else 0 := by
  induction m with
  | zero => simp [count]
  | succ m ih =>
    rw [List.replicate_succ, count, ih]
    split <;> omega

theorem lower (K m r : Nat) (p xs : List Nat)
    (hr : 0 < r) (hk : r ≤ K) (ha : r ≤ m + count r p) :
    count r xs ≤ successes K m p xs := by
  induction xs with
  | nil => simp [count]
  | cons x xs ih =>
    rw [count,successes]
    apply Nat.add_le_add _ ih
    split
    · rename_i hx
      have h := rank_max (List.replicate m x ++ p) hk (by
        rw [append,copies,ite_eq_left hx]; exact ha)
      simp [yes, Nat.lt_of_lt_of_le hr h]
    · exact Nat.zero_le _

theorem external (K m r : Nat) (p xs : List Nat)
    (hr : 0 < r) (hk : r ≤ K) (ha : r ≤ count r p) :
    xs.length ≤ successes K m p xs := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    have h := rank_max (List.replicate m x ++ p) hk (by rw [append]; omega)
    simp only [List.length_cons,successes,yes,ite_eq_left (Nat.lt_of_lt_of_le hr h)]
    omega

def cost (r : Nat) (xs : List Nat) :=
  count r xs * (xs.length - count (r+1) xs)

def bonus (K : Nat) (xs p : List Nat) :=
  if count K p = 0 then count xs.length xs * (xs.length - count xs.length xs) else 0

theorem failures (K r : Nat) (xs p : List Nat)
    (hk : xs.length + p.length ≤ K) (hr : 0 < r)
    (hit : r ≤ count r (xs ++ p)) :
    xs.length ≤ successes K xs.length p xs + cost r xs := by
  rw [append] at hit
  have h := count_length r xs
  have j := count_length r p
  by_cases e : count r xs = 0
  · have f := external K xs.length r p xs hr (by omega) (by omega)
    omega
  by_cases b : count r xs = xs.length
  · have f := lower K xs.length r p xs hr (by omega) (by omega)
    omega
  have inc := count_mono (show r ≤ r+1 by omega) p
  have f := lower K xs.length (r+1) p xs (by omega) (by omega) (by omega)
  have g : xs.length - count (r+1) xs ≤ cost r xs := by
    unfold cost
    exact Nat.le_mul_of_pos_left _ (by omega)
  omega

theorem bonus_initial (K : Nat) (xs p : List Nat)
    (hk : xs.length + p.length ≤ K) (hc : 2 ≤ xs.length) :
    bonus K xs p ≤ (xs.length-1)*successes K xs.length p xs := by
  unfold bonus
  split
  · have f := lower K xs.length xs.length p xs (by omega) (by omega) (by omega)
    by_cases a : count xs.length xs = 0
    · simp [a]
    rw [Nat.mul_comm]
    exact Nat.mul_le_mul (by omega) f
  · exact Nat.zero_le _

theorem bonus_late (K r : Nat) (xs p : List Nat)
    (hk : xs.length + p.length ≤ K) (hc : 2 ≤ xs.length)
    (hr : 0 < r) (hit : r ≤ count r (xs ++ p)) :
    bonus K xs p ≤ (xs.length-1)*cost r xs := by
  unfold bonus
  split
  · rename_i h
    rw [append] at hit
    have a := count_length r xs
    have b := count_length r p
    have h0 := count_mono (show r ≤ K by omega) p
    have g := count_mono (show r ≤ xs.length by omega) xs
    have q := count_length xs.length xs
    by_cases t : count xs.length xs = xs.length
    · simp [t]
    have u := count_mono (show r+1 ≤ xs.length by omega) xs
    have v : xs.length - count xs.length xs ≤ cost r xs := by
      unfold cost
      apply Nat.le_trans _ (Nat.le_mul_of_pos_left _ (show 0 < count r xs by omega))
      omega
    exact Nat.mul_le_mul (by omega) v
  · exact Nat.zero_le _

/-- Deterministic contraction. The two losses are charged to the final rank. -/
theorem comparison (K : Nat) (xs p : List Nat)
    (hk : xs.length + p.length ≤ K) (hc : 2 ≤ xs.length) :
    (xs.length-1)*(xs.length*yes K (xs ++ p)) + bonus K xs p ≤
      (xs.length-1)*(successes K xs.length p xs + 2*cost (rank K (xs ++ p)) xs) := by
  unfold yes
  split
  · rename_i h
    rw [Nat.mul_one,Nat.two_mul,← Nat.add_assoc,Nat.mul_add (xs.length-1)
        (successes _ _ _ _ + cost _ _) (cost _ _)]
    exact Nat.add_le_add
      (Nat.mul_le_mul_left _ (failures K _ xs p hk h (rank_hits _ _)))
      (bonus_late K _ xs p hk hc h (rank_hits _ _))
  · rw [Nat.mul_zero,Nat.mul_zero,Nat.zero_add]
    exact Nat.le_trans (bonus_initial K xs p hk hc)
      (Nat.mul_le_mul_left _ (Nat.le_add_right _ _))

#print axioms append
#print axioms copies
#print axioms lower
#print axioms external
#print axioms failures
#print axioms bonus_initial
#print axioms bonus_late
#print axioms comparison
end BH.Contraction
