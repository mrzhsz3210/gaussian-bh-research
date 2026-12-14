import BH

namespace BH.Layers

theorem count_append (l : Nat) (a b : List Nat) :
    count l (a ++ b) = count l a + count l b := by
  induction a with
  | nil => simp [count]
  | cons x xs ih => simp [count, ih, Nat.add_assoc]

theorem count_copies (l n b : Nat) :
    count l (List.replicate n b) = if b ≤ l then n else 0 := by
  induction n with
  | zero => simp [count]
  | succ k ih =>
    simp only [List.replicate_succ, count, ih]
    split <;> omega

/-- Each layer has r alternatives, r-1 of them available regardless of the
    active block. The remaining one is available precisely through layer j. -/
def layers (n r j K : Nat) : Nat → List Nat
  | 0 => []
  | m+1 =>
    let t := n + (m+1)*r
    ((if m+1 ≤ j then t else K+1) :: List.replicate (r-1) t) ++ layers n r j K m

theorem size (n r j K m : Nat) (hr : 0 < r) :
    (layers n r j K m).length = m*r := by
  induction m with
  | zero => simp [layers]
  | succ m ih =>
    rw [layers]
    simp only [List.length_append, List.length_cons, List.length_replicate, ih, Nat.succ_mul]
    omega

theorem enough (n r j K : Nat) (hr : 0 < r) {m : Nat} (hm : j ≤ m) :
    j*r ≤ count (n+j*r) (layers n r j K m) := by
  induction m with
  | zero => simp [Nat.eq_zero_of_le_zero hm]
  | succ m ih =>
    rw [layers, count_append]
    by_cases h : j ≤ m
    · exact Nat.le_trans (ih h) (Nat.le_add_left _ _)
    · have e : j = m+1 := by omega
      subst j
      have all : ∀ p, p ≤ m → count (n+(m+1)*r) (layers n r (m+1) K p) = p*r := by
        intro p hp
        induction p with
        | zero => simp [layers,count]
        | succ p ip =>
          have a : p+1 ≤ m+1 := by omega
          have t := Nat.add_le_add_left (Nat.mul_le_mul_right r a) n
          rw [layers, count_append]
          simp only [count, ite_eq_left a, ite_eq_left t, count_copies, ip (by omega)]
          rw [Nat.succ_mul p]
          omega
      simp only [count, Nat.le_refl, ite_true, count_copies, all m (Nat.le_refl _)]
      rw [Nat.succ_mul]
      omega

theorem no_jump (n r j K l : Nat) (hr : 0 < r) (hl : l ≤ K)
    (hj : n+j*r < l) (m : Nat) :
    n + count l (layers n r j K m) < l := by
  induction m with
  | zero => simp [layers,count]; omega
  | succ m ih =>
    by_cases goal : n+(m+1)*r ≤ l
    · by_cases e : m+1 ≤ j
      · have t := Nat.mul_le_mul_right r e
        have u := count_length l (layers n r j K (m+1))
        rw [size _ _ _ _ _ hr] at u
        omega
      · have u := count_length l (layers n r j K m)
        rw [size _ _ _ _ _ hr] at u
        have big : ¬ K+1 ≤ l := by omega
        rw [layers, count_append]
        simp only [count, ite_eq_right e, ite_eq_right big, count_copies, ite_eq_left goal]
        rw [Nat.succ_mul] at goal
        omega
    · rw [layers, count_append]
      have big : ¬ K+1 ≤ l := by omega
      simp only [count, count_copies, ite_eq_right goal]
      split <;> omega

/-- The exact last crossing for arbitrary dimension, any number of blocks and
    any number of helper layers. o denotes the number of inactive true entries. -/
theorem block_rank (K n r m j b o : Nat) (hr : 0 < r) (hm : j ≤ m)
    (hb : b ≤ n+j*r) (hK : n+m*r ≤ K) :
    let P := List.replicate n b ++ List.replicate o (K+1) ++ layers n r j K m
    rank K P = n+j*r := by
  intro P
  have lo : n+j*r ≤ rank K P := by
    apply rank_max
    · have h := Nat.mul_le_mul_right r hm
      omega
    · have h := enough n r j K hr hm
      unfold P
      rw [count_append,count_append,count_copies,ite_eq_left hb]
      omega
  have hi := rank_le K P
  have hit := rank_hits K P
  apply Classical.byContradiction
  intro e
  have bad := no_jump n r j K (rank K P) hr hi (by omega) m
  let l := rank K P
  have a : count l P ≤ n + count l (layers n r j K m) := by
    have big : ¬ K+1 ≤ l := by unfold l; omega
    unfold P
    rw [count_append,count_append,count_copies,count_copies,ite_eq_right big]
    split <;> omega
  exact Nat.not_lt_of_ge (Nat.le_trans hit a) bad

end BH.Layers
#print axioms BH.Layers.block_rank
namespace BH.Layers

/-- Number of true rejections for a single block within its active range. -/
theorem active (K n r m j b o : Nat) (hr : 0 < r) (hm : j ≤ m)
    (hb : b ≤ n+j*r) (hK : n+m*r ≤ K) :
    let T := List.replicate n b ++ List.replicate o (K+1)
    count (rank K (T ++ layers n r j K m)) T = n := by
  intro T
  have top : ¬ K+1 ≤ n+j*r := by
    have a := Nat.mul_le_mul_right r hm
    omega
  have eq : rank K (T ++ layers n r j K m) = n+j*r := by
    unfold T

    exact block_rank K n r m j b o hr hm hb hK
  rw [eq]
  unfold T
  rw [count_append,count_copies,count_copies,ite_eq_left hb,ite_eq_right top,Nat.add_zero]

/-- Beyond the last layer even all helpers together cannot reject a true bin. -/
theorem inactive (K n r m j b o : Nat) (hr : 0 < r) (hb : n+m*r < b) :
    let T := List.replicate n b ++ List.replicate o (K+1)
    count (rank K (T ++ layers n r j K m)) T = 0 := by
  intro T
  let P := T ++ layers n r j K m
  have hi := rank_le K P
  have hit := rank_hits K P
  have top : ¬ K+1 ≤ rank K P := by omega
  have cap := count_length (rank K P) (layers n r j K m)
  rw [size _ _ _ _ _ hr] at cap
  have bound : count (rank K P) P = count (rank K P) T + count (rank K P) (layers n r j K m) :=
    count_append _ _ _
  change count (rank K P) T = 0
  generalize rank K P = l at *
  rw [bound] at hit
  clear bound
  unfold T at hit ⊢
  rw [count_append,count_copies,count_copies,ite_eq_right top] at hit ⊢
  split at hit <;> split <;> omega
end BH.Layers
#print axioms BH.Layers.active
#print axioms BH.Layers.inactive


