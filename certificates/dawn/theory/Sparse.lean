import BH
import Records

namespace BH.Sparse
open BH

/-- Sum over 1,...,t. -/
def sigma (f : Nat → Nat) : Nat → Nat
  | 0 => 0
  | t+1 => sigma f t + f (t+1)

theorem sigmaMono (p q : Nat → Nat) (t : Nat)
    (h : ∀ k, 1 ≤ k → k ≤ t → p k ≤ q k) :
    sigma p t ≤ sigma q t := by
  induction t with
  | zero => simp [sigma]
  | succ m ih =>
    have z := ih (fun k a b => h k a (by omega))
    have w := h (m+1) (by omega) (by omega)
    simp only [sigma]
    omega

theorem sigmaStrict (p q : Nat → Nat) (t j : Nat)
    (h : ∀ k, 1 ≤ k → k ≤ t → p k ≤ q k)
    (lo : 1 ≤ j) (hi : j ≤ t) (up : p j < q j) :
    sigma p t < sigma q t := by
  induction t with
  | zero => omega
  | succ m ih =>
    have hm : ∀ k, 1 ≤ k → k ≤ m → p k ≤ q k := fun k a b => h k a (by omega)
    have w := h (m+1) (by omega) (by omega)
    simp only [sigma]
    by_cases e : j = m+1
    · have t0 := sigmaMono p q m hm
      subst j
      omega
    · have t0 := ih hm (by omega)
      omega

/-- A weakly increasing counter, strictly increasing on pairs
    of selected indices, bounds their number. -/
theorem distinctCost (f : Nat → Nat) (take : Nat → Bool) (t : Nat)
    (mon : ∀ i j, 1 ≤ i → i ≤ j → j ≤ t → f i ≤ f j)
    (sep : ∀ i j, 1 ≤ i → i < j → j ≤ t → take i = true → take j = true →
      f i < f j) :
    sigma (fun i => if take i then 1 else 0) t ≤ f t - f 1 +
      (if (sigma (fun i => if take i then 1 else 0) t = 0) then 0 else 1) := by
  let c := fun i => if take i then 1 else 0
  have aux : ∀ m, m ≤ t → sigma c m = 0 ∨
      ∃ i, 1 ≤ i ∧ i ≤ m ∧ take i = true ∧ sigma c m + f 1 ≤ f i + 1 := by
    intro m
    induction m with
    | zero => intro; left; rfl
    | succ m ih =>
      intro mt
      have h := ih (by omega)
      rw [sigma]
      by_cases b : take (m+1) = true
      · have eq : c (m+1) = 1 := by simp [c,b]
        right
        refine ⟨m+1,by omega,by omega,b,?_⟩
        rcases h with z | ⟨i,lo,hi,a,v⟩
        · have z0 := mon 1 (m+1) (by omega) (by omega) mt
          omega
        · have z0 := sep i (m+1) lo (by omega) mt a b
          omega
      · have eq : c (m+1) = 0 := by simp [c,b]
        rw [eq, Nat.add_zero]
        rcases h with z | ⟨i,lo,hi,a,v⟩
        · exact Or.inl z
        · exact Or.inr ⟨i,lo,by omega,a,v⟩
  change sigma c t ≤ f t - f 1 + (if sigma c t = 0 then 0 else 1)
  rcases aux t (by omega) with z | ⟨i,lo,hi,a,v⟩
  · omega
  · have z0 := mon i t lo hi (by omega)
    split <;> omega

/-- The conditional samples use their full BH ranks. At small critical
    values the passing count splits into a decreasing and an increasing
    part as the sample index increases. No assumption on ranks above t. -/
theorem smallHits (K t : Nat) (p : Nat → List Nat) (keep : Nat → Bool)
    (good bad : Nat → Nat → Nat)
    (counts : ∀ i k, 1 ≤ i → i ≤ t → 1 ≤ k → k ≤ t →
      count k (p i) = good i k + bad i k)
    (directions : ∀ i j k, 1 ≤ i → i ≤ j → j ≤ t → 1 ≤ k → k ≤ t →
      good j k ≤ good i k ∧ bad i k ≤ bad j k)
    (actual : ∀ i, 1 ≤ i → i ≤ t → keep i = true → rank K (p i) = i) :
    sigma (fun i => if keep i then 1 else 0) t ≤ sigma (bad t) t - sigma (bad 1) t +
      (if (sigma (fun i => if keep i then 1 else 0) t = 0) then 0 else 1) := by
  apply distinctCost (fun i => sigma (bad i) t) keep t
  · intro i j lo le hi
    exact sigmaMono _ _ _ (fun k a b => (directions i j k lo le hi a b).2)
  · intro i j lo lt hi x y
    have ri := actual i lo (by omega) x
    have rj := actual j (by omega) hi y
    have hj := rank_hits K (p j)
    have jk := rank_le K (p j)
    rw [rj] at hj jk
    have fail : count j (p i) < j := by
      apply Nat.lt_of_not_ge
      intro h
      have z := rank_max (p i) jk (by omega)
      omega
    have m := (directions i j j lo (by omega) hi (by omega) hi).1
    have ci := counts i j lo (by omega) (by omega) hi
    have cj := counts j j (by omega) hi (by omega) hi
    apply sigmaStrict (bad i) (bad j) t j
    · intro k a b
      exact (directions i j k lo (by omega) hi a b).2
    · omega
    · omega
    · omega

open Lean.Grind Std BH.Records
variable {A : Type} [IntModule A] [LE A] [LT A] [IsLinearOrder A] [LawfulOrderLT A]
  [OrderedAdd A]

/-- A final conditional sample not crossing some heights can be
    appended to the record list. Its cost is charged to the final fall. -/
theorem joined (len endpoint past budget : Nat → A) (a b u cost : A) (n : Nat)
    (first : endpoint 0 = a)
    (hit : ∀ i, i < n → len i ≤ endpoint (i+1) - past i)
    (loss : ∀ i, i < n → endpoint i - past i ≤ budget (i+1) - budget i)
    (last : endpoint n + u ≤ b + cost) :
    total len n + u ≤ b - a + (budget n - budget 0) + cost := by
  have h := heights len endpoint past budget a (endpoint n) n first (by grind) hit loss
  grind

end BH.Sparse
#print axioms BH.Sparse.sigmaMono
#print axioms BH.Sparse.sigmaStrict
#print axioms BH.Sparse.distinctCost
#print axioms BH.Sparse.smallHits
#print axioms BH.Sparse.joined


