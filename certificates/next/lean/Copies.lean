import Layers

namespace BH.Copies

/-- Bin and number of copies. All copy counts are positive. -/
def copies : List (Nat × Nat) → List Nat
  | [] => []
  | (p,x) :: ps => List.replicate x p ++ copies ps

def bins (ps : List (Nat × Nat)) := ps.map Prod.fst

theorem at_least (ps : List (Nat × Nat)) (r : Nat)
    (positive : ∀ item ∈ ps, 1 ≤ item.2) :
    count r (bins ps) ≤ count r (copies ps) := by
  induction ps with
  | nil => simp [copies,bins]
  | cons hd ps ih =>
    obtain ⟨p,x⟩ := hd
    have pos : 1 ≤ x := positive (p,x) (by simp)
    have h := ih (fun item h => positive item (by simp [h]))
    change (if p ≤ r then 1 else 0) + count r (bins ps) ≤ _
    rw [copies,BH.Layers.count_append]
    cases x with
    | zero => omega
    | succ x => rw [List.replicate_succ,count]; omega

/-- If one of the k rejected true bins has multiplicity at least b+1,
    the original crossing k+b remains feasible in the all-null copy list. -/
theorem crossing (ps : List (Nat × Nat)) (k b : Nat)
    (positive : ∀ item ∈ ps, 1 ≤ item.2)
    (many : k ≤ count (k+b) (bins ps))
    (witness : ∃ item ∈ ps, item.1 ≤ k+b ∧ b+1 ≤ item.2) :
    k+b ≤ rank (copies ps).length (copies ps) := by
  have gain : count (k+b) (bins ps) + b ≤ count (k+b) (copies ps) := by
    clear many
    induction ps with
    | nil => simp at witness
    | cons hd ps ih =>
      obtain ⟨p,x⟩ := hd
      have pos : 1 ≤ x := positive (p,x) (by simp)
      have tail : ∀ item ∈ ps, 1 ≤ item.2 := fun item h => positive item (by simp [h])
      change (if p ≤ k+b then 1 else 0) + count (k+b) (bins ps) + b ≤ _
      rw [copies,BH.Layers.count_append]
      obtain ⟨item,mem,low,big⟩ := witness
      rcases List.mem_cons.mp mem with e | mem
      · subst item
        have h := at_least ps (k+b) tail
        have hp : p ≤ k+b := low
        rw [BH.Layers.count_copies,ite_eq_left hp,ite_eq_left hp]
        simp only at big
        omega
      · have h := ih tail ⟨item,mem,low,big⟩
        cases x with
        | zero => omega
        | succ x => rw [List.replicate_succ,count]; omega
  have enough : k+b ≤ count (k+b) (copies ps) := by omega
  exact rank_max _ (Nat.le_trans enough (count_length _ _)) enough

/-- Integer form of 1 - (b/(b+1))^k ≥ k/(b+k). -/
theorem probability (b k : Nat) : (b+k)*b^k ≤ b*(b+1)^k := by
  induction k with
  | zero => simp
  | succ k ih =>
    have t := Nat.mul_le_mul_right b ih
    have u := Nat.mul_le_mul_left b (Nat.pow_le_pow_left (Nat.le_succ b) k)
    rw [Nat.pow_succ, Nat.pow_succ, ← Nat.add_assoc, Nat.add_mul, Nat.one_mul,
        ← Nat.mul_assoc, ← Nat.mul_assoc b, Nat.mul_add _ b 1, Nat.mul_one, Nat.mul_comm (b^k)]
    exact Nat.add_le_add t u

end BH.Copies
#print axioms BH.Copies.crossing
#print axioms BH.Copies.probability

