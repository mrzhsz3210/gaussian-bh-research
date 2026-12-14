import Init

/- The metric labels are ceilings of 100 times the normalized disagreement.
   The shortest edge is 12. The others are 13,14,23,24,34 in this order. -/
namespace BH5

def pair (lo hi lower : Nat) (a b c d e f : Nat) : Prop :=
  lo ≤ a ∧ a ≤ hi ∧ lo ≤ f ∧
  lower ≤ b ∧ lower ≤ c ∧ lower ≤ d ∧ lower ≤ e

def covered (a b c d e f : Nat) : Prop :=
  (a ≤ 50 ∧ b ≤ 50 ∧ d ≤ 50) ∨
  (a ≤ 50 ∧ c ≤ 50 ∧ e ≤ 50) ∨
  (60 ≤ a ∧ 60 ≤ b ∧ 60 ≤ c ∧ 60 ≤ d ∧ 60 ≤ e ∧ 60 ≤ f) ∨
  (pair 0 15 35 a b c d e f ∧ f ≤ 60) ∨
  (pair 0 15 35 a b c d e f ∧ 60 ≤ f) ∨
  pair 15 25 25 a b c d e f ∨
  pair 25 35 25 a b c d e f ∨
  pair 35 47 35 a b c d e f ∨
  pair 47 60 47 a b c d e f

theorem cover (a b c d e f : Nat)
    (mins : a ≤ b ∧ a ≤ c ∧ a ≤ d ∧ a ≤ e ∧ a ≤ f)
    (tri : b ≤ a + d ∧ d ≤ a + b ∧ c ≤ a + e ∧ e ≤ a + c) :
    covered a b c d e f := by
  by_cases hu : a ≤ 50 ∧ b ≤ 50 ∧ d ≤ 50
  · exact .inl hu
  apply Or.inr
  by_cases hv : a ≤ 50 ∧ c ≤ 50 ∧ e ≤ 50
  · exact .inl hv
  apply Or.inr
  by_cases hf : 60 ≤ a
  · exact .inl (by omega)
  apply Or.inr
  by_cases ha : a ≤ 15
  · have H : pair 0 15 35 a b c d e f := by unfold pair; omega
    by_cases hs : f ≤ 60
    · exact .inl ⟨H, hs⟩
    · exact .inr (.inl ⟨H, by omega⟩)
  apply Or.inr
  apply Or.inr
  by_cases hb : a ≤ 25
  · exact .inl (by unfold pair; omega)
  apply Or.inr
  by_cases hc : a ≤ 35
  · exact .inl (by unfold pair; omega)
  apply Or.inr
  by_cases hd : a ≤ 47
  · exact .inl (by unfold pair; omega)
  exact .inr (by unfold pair; omega)

/-- Travel on a directed graph. The numerical budget is paid only on reverse steps. -/
inductive Walk {V : Type} (edge : V → V → Prop) (cost : V → V → Int) :
    V → V → Int → Prop
  | nil (v : V) : Walk edge cost v v 0
  | forward {x y z : V} {c : Int} : edge x y → Walk edge cost y z c →
      Walk edge cost x z c
  | reverse {x y z : V} {c : Int} : edge y x → Walk edge cost y z c →
      Walk edge cost x z (cost y x + c)

theorem path_bound {V : Type} (edge : V → V → Prop)
    (cost : V → V → Int) (u : V → Int)
    (valid : ∀ x y, edge x y → 0 ≤ u x - u y ∧ u x - u y ≤ cost x y)
    {x y : V} {c : Int} (path : Walk edge cost x y c) :
    u y - u x ≤ c := by
  induction path with
  | nil => omega
  | forward h _ ih => have := valid _ _ h; omega
  | reverse h _ ih => have := valid _ _ h; omega

/-- Four transitions of a five-bin conditional coupling.
    No joint law across different anchors is required. -/
theorem telescope {V : Type} (edge : V → V → Prop)
    (cost : Nat → V → V → Int) (u : Nat → V → Int)
    (ok : ∀ k x y, edge x y →
      0 ≤ u k x - u k y ∧ u k x - u k y ≤ cost k x y)
    (x : Nat → V) (c : Nat → Int)
    (moves : ∀ k, k < 4 → Walk edge (cost k) (x k) (x (k+1)) (c k)) :
    -u 0 (x 0) + (u 0 (x 1) - u 1 (x 1)) + (u 1 (x 2) - u 2 (x 2)) +
    (u 2 (x 3) - u 3 (x 3)) + u 3 (x 4) ≤ c 0 + c 1 + c 2 + c 3 := by
  have a := path_bound edge _ _ (ok 0) (moves 0 (by decide))
  have b := path_bound edge _ _ (ok 1) (moves 1 (by decide))
  have d := path_bound edge _ _ (ok 2) (moves 2 (by decide))
  have e := path_bound edge _ _ (ok 3) (moves 3 (by decide))
  simp only [Nat.reduceAdd] at a b d e
  omega

/-- Unnormalised mass on one negative-correlation crossing. -/
theorem crossing (p q r : Nat) (forwardImpossible : q = 0)
    (left : Nat) (right : Nat) (l : left = p + q) (h : right = p + r) :
    left ≤ right ∧ right - left = r := by
  omega

/-- The triangle inequality for a directed disagreement measured with integer weights. -/
theorem disagreement (x y z : Bool) (n : Nat) :
    (if x && !z then n else 0) ≤
    (if x && !y then n else 0) + (if y && !z then n else 0) := by
  cases x <;> cases y <;> cases z <;> simp

#print axioms cover
#print axioms path_bound
#print axioms telescope
#print axioms crossing
#print axioms disagreement
end BH5



