import BH
namespace BH.Four

/-- Work in twelfths. u,v,w,x count the true bins up to 1,2,3,4 at
    the larger endpoint. a is the alternative bin at the actual level. -/
def oracle (u v w x : Nat) : Nat :=
  if 1 ≤ u ∨ 2 ≤ v ∨ 3 ≤ w then 12
  else if 3 ≤ x then 9 else if 2 ≤ w then 8 else if 1 ≤ v then 6 else 0

def single (u v w x a : Nat) : Nat :=
  if w = 1 ∧ x ≤ 2 ∧ ((u = 1 ∧ a ≤ 2) ∨ (u = 0 ∧ v = 1 ∧ 2 < a)) then 6 else 0

def double (u v w x a : Nat) : Nat :=
  if x = 2 ∧ v = 2 ∧ a ≤ 3 then 4
  else if x = 2 ∧ w = 2 ∧ v ≤ 1 ∧ u = 0 ∧ 3 < a then 8 else 0

/-- A deterministic inequality. The two count inequalities mv1, mv2 express
    the overlap 2r ≤ 3h of the two grids. No distribution assumption. -/
theorem loss (S T : List Nat) (a : Nat)
    (sz : S.length = 3) (tz : T.length = 3)
    (dom : ∀ k, k ≤ 4 → count k T ≤ count k S)
    (mv1 : count 1 S ≤ count 2 T) (mv2 : count 2 S ≤ count 3 T) :
    let r := rank 4 (a :: T)
    let u := count 1 S
    let v := count 2 S
    let w := count 3 S
    let x := count 4 S
    scaled 12 r (count r T) + single u v w x a + double u v w x a ≤ oracle u v w x := by
  dsimp only
  have sz4 := count_length 4 S
  have t4 := count_length 4 T
  have s12 := count_mono (show 1 ≤ 2 by decide) S
  have s23 := count_mono (show 2 ≤ 3 by decide) S
  have s34 := count_mono (show 3 ≤ 4 by decide) S
  have h1 := dom 1 (by decide)
  have h2 := dom 2 (by decide)
  have h3 := dom 3 (by decide)
  have h4 := dom 4 (by decide)
  have mx := rank_le 4 (a :: T)
  have rc := rank_equal_count 4 (a :: T) (by simp [tz])
  have j2 := rank_max (a :: T) (show 2 ≤ 4 by decide)
  have j3 := rank_max (a :: T) (show 3 ≤ 4 by decide)
  generalize rank 4 (a :: T) = r at *
  have cross2 : count 2 T ≥ 1 → a ≤ 2 → 2 ≤ r := by
    intro h ha
    apply j2
    simp [count,ha]
    omega
  have cross3 : count 3 T ≥ 2 → a ≤ 3 → 3 ≤ r := by
    intro h ha
    apply j3
    simp [count,ha]
    omega
  have actual : (r = 0 ∧ scaled 12 r (count r T) = 0) ∨
      (r = 1 ∧ ((1 ≤ count 1 T ∧ scaled 12 r (count r T) = 12) ∨
       (a ≤ 1 ∧ scaled 12 r (count r T) = 0))) ∨
      (r = 2 ∧ ((2 ≤ count 2 T ∧ scaled 12 r (count r T) = 12) ∨
       (a ≤ 2 ∧ 1 ≤ count 2 T ∧ scaled 12 r (count r T) = 6))) ∨
      (r = 3 ∧ ((3 ≤ count 3 T ∧ scaled 12 r (count r T) = 12) ∨
       (a ≤ 3 ∧ 2 ≤ count 3 T ∧ scaled 12 r (count r T) = 8))) ∨
      (r = 4 ∧ a ≤ 4 ∧ 3 ≤ count 4 T ∧ scaled 12 r (count r T) = 9) := by
    simp only [count] at rc
    have cases : r = 0 ∨ r = 1 ∨ r = 2 ∨ r = 3 ∨ r = 4 := by omega
    rcases cases with h|h|h|h|h <;> subst r <;> unfold scaled <;>
      split at rc <;> simp [Nat.div_zero] <;> omega
  generalize scaled 12 r (count r T) = f at *
  have basic : f ≤ oracle (count 1 S) (count 2 S) (count 3 S) (count 4 S) := by
    unfold oracle
    repeat' first | split | omega
  unfold single double
  split
  · split
    · omega
    · split
      · omega
      · unfold oracle; repeat' first | split | omega
  · split
    · unfold oracle; split <;> omega
    · split
      · unfold oracle; repeat' first | split | omega
      · simpa using basic

theorem exact_scale (r v : Nat) (h : 1 ≤ r) (k : r ≤ 4) :
    scaled 12 r v * r = 12 * v := by
  have hr : r = 1 ∨ r = 2 ∨ r = 3 ∨ r = 4 := by omega
  rcases hr with h|h|h|h <;> subst r <;> unfold scaled <;> omega
end BH.Four
#print axioms BH.Four.exact_scale
#print axioms BH.Four.loss


