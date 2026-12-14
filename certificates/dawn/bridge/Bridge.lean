import Contraction

/-! The deterministic part of the two-sided finite examples.
The threshold bin g is shared by m signals. L is the rank cutoff. -/
namespace BH.Bridge
open Contraction

def all (m : Nat) (p : List Nat) : List Nat := List.replicate m 0 ++ p
def gated (m g : Nat) (p : List Nat) : List Nat := List.replicate m g ++ p

theorem on_count (m r : Nat) (p : List Nat) :
    count r (all m p) = m + count r p := by
  simp [all,append,copies]

theorem g_count (m r g : Nat) (p : List Nat) :
    count r (gated m g p) = (if g ≤ r then m else 0) + count r p := by
  rw [gated,append,copies]

theorem range (L m g : Nat) (p : List Nat) :
    rank L p ≤ rank L (gated m g p) ∧ rank L (gated m g p) ≤ rank L (all m p) := by
  constructor
  · apply rank_max _ (rank_le _ _)
    rw [g_count]
    exact Nat.le_trans (rank_hits _ _) (Nat.le_add_left _ _)
  · apply rank_max _ (rank_le _ _)
    have hit := rank_hits L (gated m g p)
    rw [g_count] at hit
    rw [on_count]
    split at hit <;> omega

theorem switch (L m g : Nat) (p : List Nat) :
    rank L (gated m g p) =
      if g ≤ rank L (all m p) then rank L (all m p) else rank L p := by
  have h := range L m g p
  split
  · rename_i hg
    apply Nat.le_antisymm h.2
    apply rank_max _ (rank_le _ _)
    have hit := rank_hits L (all m p)
    rw [on_count] at hit
    rw [g_count,ite_eq_left hg]
    exact hit
  · rename_i hg
    apply Nat.le_antisymm _ h.1
    apply rank_max _ (rank_le _ _)
    have hit := rank_hits L (gated m g p)
    rw [g_count,ite_eq_right (by omega : ¬g ≤ rank L (gated m g p)),Nat.zero_add] at hit
    exact hit

theorem exact_at_cap (L : Nat) (p : List Nat) (ok : count L p ≤ L) :
    count (rank L p) p = rank L p := by
  have top := Nat.le_trans (count_mono (rank_le L p) p) ok
  exact Nat.le_antisymm (rank_max p top (count_mono (rank_hits L p) p)) (rank_hits L p)

theorem at_least (m L : Nat) (p : List Nat) (h : m ≤ L) :
    m ≤ rank L (all m p) := by
  apply rank_max _ h
  rw [on_count]
  omega

theorem capped_truth (L m : Nat) (p : List Nat) (ok : m + count L p ≤ L) :
    m + count (rank L (all m p)) p = rank L (all m p) := by
  rw [← on_count]
  exact exact_at_cap L _ (by rwa [on_count])

theorem no_signal (L m g : Nat) (p : List Nat)
    (ok : m + count L p ≤ L) (hg : rank L (all m p) < g) :
    count (rank L (gated m g p)) p = rank L (gated m g p) := by
  rw [switch,ite_eq_right (by omega : ¬g ≤ rank L (all m p))]
  exact exact_at_cap L p (by omega)

theorem cap_stable (L K : Nat) (p : List Nat)
    (le : L ≤ K) (hit : rank K p ≤ L) : rank L p = rank K p := by
  apply Nat.le_antisymm
  · exact rank_max p (Nat.le_trans (rank_le _ _) le) (rank_hits L p)
  · exact rank_max p hit (rank_hits K p)

theorem below_cut (K L m g : Nat) (p : List Nat)
    (size : m + p.length ≤ K) (le : L ≤ K) (hit : rank K (all m p) ≤ L) :
    m + count L p ≤ L ∧ rank L (gated m g p) = rank K (gated m g p) := by
  refine ⟨?_, cap_stable L K _ le (Nat.le_trans (range K m g p).2 hit)⟩
  by_cases ok : m + count L p ≤ L
  · exact ok
  have h1 : L ≤ rank K (all m p) := rank_max _ le (by rw [on_count]; omega)
  have h := rank_equal_count K (all m p) (by simpa [all] using size)
  rw [Nat.le_antisymm hit h1,on_count] at h
  omega

theorem above_cut (K L m : Nat) (p : List Nat)
    (size : m + p.length ≤ K) (hit : L < rank K (all m p)) :
    ∃ j, L < j ∧ j ≤ K ∧ m + count j p = j := by
  refine ⟨rank K (all m p),hit,rank_le _ _,?_⟩
  rw [← on_count]
  exact rank_equal_count K _ (by simpa [all] using size)

end BH.Bridge

#print axioms BH.Bridge.range
#print axioms BH.Bridge.switch
#print axioms BH.Bridge.exact_at_cap
#print axioms BH.Bridge.at_least
#print axioms BH.Bridge.capped_truth
#print axioms BH.Bridge.no_signal
#print axioms BH.Bridge.cap_stable
#print axioms BH.Bridge.below_cut
#print axioms BH.Bridge.above_cut

