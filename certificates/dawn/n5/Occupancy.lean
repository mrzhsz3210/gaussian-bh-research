import Init

/- Order statistics behind the occupancy bound in ranked.md.
   Labels are 0,...,n-1. The scores are the ranks of distinct real margins.
   An eligible label j has enough strictly smaller witnesses. -/
namespace BH.Occupancy

def tally (n : Nat) (p : Nat → Bool) : Nat :=
  match n with
  | 0 => 0
  | m+1 => tally m p + if p m then 1 else 0

theorem least (n : Nat) (p : Nat → Bool) (score : Nat → Nat)
    (h : 0 < tally n p) :
    ∃ j, j < n ∧ p j = true ∧ ∀ k, k < n → p k = true → score j ≤ score k := by
  induction n with
  | zero => simp [tally] at h
  | succ n ih =>
    rw [tally] at h
    by_cases e : 0 < tally n p
    · obtain ⟨j, hj, pj, low⟩ := ih e
      by_cases smaller : p n = true ∧ score n < score j
      · refine ⟨n, by omega, smaller.1, ?_⟩
        intro k hk pk
        by_cases he : k = n
        · subst k; omega
        · exact Nat.le_trans (Nat.le_of_lt smaller.2) (low k (by omega) pk)
      · refine ⟨j, by omega, pj, ?_⟩
        intro k hk pk
        by_cases he : k = n
        · subst k
          exact Nat.le_of_not_gt (fun g => smaller ⟨pk,g⟩)
        · exact low k (by omega) pk
    · have pn : p n = true := by split at h <;> simp_all
      refine ⟨n, by omega, pn, ?_⟩
      intro k hk pk
      by_cases he : k = n
      · subst k; omega
      · exfalso
        suffices ∀ m, k < m → 0 < tally m p from e (this n (by omega))
        intro m
        induction m with
        | zero => omega
        | succ m hi =>
          intro km
          rw [tally]
          by_cases eq : k = m
          · subst m; simp [pk]
          · have := hi (by omega)
            omega

theorem disjoint (n : Nat) (p q : Nat → Bool)
    (h : ∀ k, k < n → p k = true → q k = true → False) :
    tally n p + tally n q ≤ n := by
  induction n with
  | zero => simp [tally]
  | succ n ih =>
    have prev := ih (fun k a b c => h k (by omega) b c)
    have last := h n (by omega)
    rw [tally,tally]
    split <;> split <;> first | omega | exact False.elim (last (by assumption) (by assumption))

theorem occupancy (n c : Nat) (p : Nat → Bool) (score : Nat → Nat)
    (witness : Nat → Nat → Bool)
    (size : ∀ j, j < n → p j = true → n ≤ c + tally n (witness j))
    (order : ∀ j k, j < n → k < n → p j = true →
      witness j k = true → score k < score j) :
    tally n p ≤ c := by
  by_cases hp : 0 < tally n p
  · obtain ⟨j,hj,pj,low⟩ := least n p score hp
    have bound := size j hj pj
    have e := disjoint n p (witness j) (by
      intro k hk pk wk
      exact Nat.not_lt_of_ge (low k hk pk) (order j k hj hk pj wk))
    omega
  · omega

theorem prices (c d upper small strong weak : Nat)
    (h : small ≤ upper) (hs : strong ≤ d) (hc : strong + weak ≤ c) :
    strong * upper + weak * small ≤ min c d * upper + (c-d) * small := by
  obtain ⟨a,ha⟩ := Nat.exists_eq_add_of_le h
  have m : strong ≤ min c d := by omega
  have eq : c = min c d + (c-d) := by omega
  have x := Nat.mul_le_mul_right small hc
  have y := Nat.mul_le_mul_right a m
  conv at x => rhs; rw [eq]
  simp only [Nat.add_mul] at x
  rw [ha,Nat.mul_add,Nat.mul_add]
  omega

#print axioms least
#print axioms disjoint
#print axioms occupancy
#print axioms prices

end BH.Occupancy
