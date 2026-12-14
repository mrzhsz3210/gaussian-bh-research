import BH

namespace BH.Critical

def ind (x k : Nat) := if x ≤ k then 1 else 0
def g2 (x : Nat) := ind x 2 + ind x 4

set_option maxRecDepth 16384
set_option maxHeartbeats 5000000

/-- Equation (1) in seven.md, after multiplication by 6 * max(1,R).
    Bin 9 distinguishes the fast branch of A from the rest of bin 8. -/
theorem seven : ∀ i : Fin 9, ∀ j k : Fin 8,
    let u := i.val + 1
    let v := j.val + 1
    let w := k.val + 1
    let p := [u,u,v,v,w]
    let a := if u = 9 then 2 else if u ≤ 2 then 8 else 4
    let b := if v ≤ 2 then 8 else 4
    let r := rank 7 (a :: b :: p)
    let pairs := ind u 7 * ind v 7 + ind u 7 * ind w 7 + ind v 7 * ind w 7
    let base := 3 * (g2 u + g2 v) + if u = 9 then 3 * ind w 2 else 6 * ind w 1
    let cost := 12 * pairs + if u = 9 then 2 * ind v 2 else 0
    let lhs := 6 * count r p + max 1 r * cost
    let rhs := max 1 r * base
    rhs ≤ lhs ∧ (pairs = 0 → lhs = rhs) := by
  decide +kernel

/-- The two pointwise comparisons in Section 3 of six_boundary.md, scaled
    by 24 * max(1,R). The other two truths are both in bin 7. -/
theorem six : ∀ i : Fin 6, ∀ j k : Fin 7, ∀ l : Fin 4,
    let x := i.val + 1
    let y := j.val + 1
    let a := k.val + 1
    let b := l.val + 1
    let p := [x,y,7,7]
    let r := rank 6 (a :: b :: p)
    let base := max 1 r * (6 * (g2 x + g2 y))
    let fdp := 24 * count r p
    let d := (if (x ≤ 2 ↔ y ≤ 2) then 0 else 1) +
             (if (x ≤ 2 ↔ 4 < a) then 0 else 1)
    let cost := if x ≤ 2 ∧ b ≤ 3 then 8 else 0
    x ≤ y + 1 → y ≤ x + 1 → (3 < x → a ≤ 4) →
    (d = 0 → fdp + max 1 r * cost ≤ base) ∧
    (¬(2 < x ∧ x ≤ 4 ∧ 2 < y ∧ y ≤ 4 ∧ 4 < a ∧ b ≤ 3) →
      fdp + max 1 r * d ≤ base) := by
  decide +kernel

end BH.Critical
#print axioms BH.Critical.seven
#print axioms BH.Critical.six
