import Init

/-! Section 2 of normal.md, the one-hit property of all BH ranks along
    the expanding ray. Tests are pairs (score at centre, slope). Constant
    scores of any height are allowed for fixed alternatives. -/
namespace BH.Ray
open Lean.Grind Std
variable {A : Type} [CommRing A] [LE A] [LT A] [IsLinearOrder A]
  [LawfulOrderLT A] [OrderedRing A] [DecidableLE A]

omit [DecidableLE A] in
theorem keep (b d t u z : A) (ht : 0 < t) (hu : t ≤ u)
    (hc : b ≤ z ∨ d = 0) (hit : z ≤ b+t*d) : z ≤ b+u*d := by
  rcases hc with l|e
  · have nonneg : 0 ≤ d := by
      apply Classical.byContradiction
      intro h
      have f := OrderedRing.mul_neg_of_pos_of_neg ht (show d < 0 by grind)
      grind
    have f := OrderedRing.mul_nonneg (show 0 ≤ u-t by grind) nonneg
    have g : (u-t)*d = u*d - t*d := by grind
    grind
  · subst d
    grind

def hits (z : Nat → A) (t : A) (k : Nat) : List (A × A) → Nat
  | [] => 0
  | (b,d) :: p => (if z k ≤ b+t*d then 1 else 0) + hits z t k p

def last (z : Nat → A) (t : A) (p : List (A × A)) : Nat → Nat
  | 0 => 0
  | k+1 => if k+1 ≤ hits z t (k+1) p then k+1 else last z t p k

theorem count_mono (z : Nat → A) (t u : A) (k : Nat) (p : List (A × A))
    (ht : 0 < t) (hu : t ≤ u)
    (hc : ∀ x ∈ p, x.1 ≤ z k ∨ x.2 = 0) :
    hits z t k p ≤ hits z u k p := by
  induction p with
  | nil => simp [hits]
  | cons x xs ih =>
    rcases x with ⟨b,d⟩
    have h := ih fun x hx => hc x (List.mem_cons_of_mem _ hx)
    rw [hits,hits]
    apply Nat.add_le_add _ h
    have c := hc (b,d) (by simp)
    by_cases a : z k ≤ b+t*d
    · have e := keep b d t u (z k) ht hu c a
      simp [a,e]
    · simp [a]

omit [LT A] [IsLinearOrder A] [LawfulOrderLT A] [OrderedRing A] in
theorem maximal (z : Nat → A) (t : A) (p : List (A × A)) (K : Nat) :
    last z t p K ≤ K ∧ last z t p K ≤ hits z t (last z t p K) p ∧
    ∀ j, j ≤ K → j ≤ hits z t j p → j ≤ last z t p K := by
  induction K with
  | zero => simp [last]
  | succ k ih =>
    rw [last]
    split
    · exact ⟨Nat.le_refl _, by assumption, fun _ hj _ => hj⟩
    · refine ⟨by omega, ih.2.1, ?_⟩
      intro j hj hp
      have ne : j ≠ k+1 := by intro h; subst j; contradiction
      exact ih.2.2 j (by omega) hp

/-- No assumptions on the high thresholds beyond T are needed. -/
theorem one_hit (z f : Nat → A) (p : List (A × A)) (K T : Nat)
    (ray : ∀ i j, 1 ≤ i → i < j → j ≤ T → 0 < f j ∧ f j ≤ f i)
    (centre : ∀ k, 1 ≤ k → k ≤ T → ∀ x ∈ p, x.1 ≤ z k ∨ x.2 = 0)
    (i j : Nat) (lo : 1 ≤ i) (lt : i < j) (hi : j ≤ T)
    (a : last z (f i) p K = i) (b : last z (f j) p K = j) : False := by
  have A1 := maximal z (f i) p K
  have A2 := maximal z (f j) p K
  rw [a] at A1
  rw [b] at A2
  obtain ⟨ht,hu⟩ := ray i j lo lt hi
  have h := count_mono z (f j) (f i) j p ht hu (centre j (by omega) hi)
  have x := A1.2.2 j A2.1 (Nat.le_trans A2.2.1 h)
  omega

#print axioms keep
#print axioms count_mono
#print axioms maximal
#print axioms one_hit
end BH.Ray
