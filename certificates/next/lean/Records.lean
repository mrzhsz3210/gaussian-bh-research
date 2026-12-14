import Init

namespace BH.Records
open Lean.Grind Std

variable {A : Type} [IntModule A] [LE A] [LT A] [IsLinearOrder A] [LawfulOrderLT A]
  [OrderedAdd A] [DecidableLE A]

def clip (a b x : A) := if x ≤ a then a else if b ≤ x then b else x
def cap (b x : A) := if x ≤ b then x else b

/-- A fall of the clipped total is bounded by the loss of its decreasing
    part capped at the upper endpoint. -/
theorem fall (a b P Q x y : A) (ab : a ≤ b) (nonneg : 0 ≤ P)
    (up : P ≤ Q) (down : y ≤ x) :
    clip a b (P + x) - clip a b (Q + y) ≤ cap b x - cap b y := by
  unfold clip cap
  grind

def total (f : Nat → A) : Nat → A
  | 0 => 0
  | n+1 => total f n + f n

omit [DecidableLE A] in
/-- List just the indices where the first-hit height set has positive length.
    At step i, endpt i is the previous clipped score (initially a),
    past i is that score re-evaluated in the new sample, and budget i
    is the cumulative upper bound on downward drift. -/
theorem heights (len endpt past budget : Nat → A) (a b : A) (n : Nat)
    (first : endpt 0 = a)
    (last : endpt n ≤ b)
    (hit : ∀ i, i < n → len i ≤ endpt (i+1) - past i)
    (loss : ∀ i, i < n → endpt i - past i ≤ budget (i+1) - budget i) :
    total len n ≤ b - a + (budget n - budget 0) := by
  have bound : ∀ k, k ≤ n → total len k ≤ endpt k - a + (budget k - budget 0) := by
    intro k
    induction k with
    | zero => simp only [total]; grind
    | succ k ih =>
      intro ok
      have h := hit k ok
      have g := loss k ok
      have s := ih (Nat.le_of_succ_le ok)
      rw [total]
      grind
  have h := bound n (Nat.le_refl n)
  grind

end BH.Records
#print axioms BH.Records.fall
#print axioms BH.Records.heights

