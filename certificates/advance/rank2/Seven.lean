import BH

namespace BH.Seven

def ind (u i : Nat) : Nat := if u ≤ i then 1 else 0
def box (u v i j : Nat) : Nat := ind u i * ind v j

def two (u : Nat) : Nat := 30*(ind u 2 + ind u 4)

def positive (u v w : Nat) : Nat :=
  two u + two v + (if u = 9 then 30*ind w 2 else 60*ind w 1) +
  4*box u v 2 2 + 40*box u v 6 6 + 36*box u w 5 5

def negative (u v w : Nat) : Nat :=
  (if u = 9 then 20*ind v 2 else 0) +
  12*(box u v 2 5 + box u v 5 2) + 10*(box u v 2 6 + box u v 6 2) +
  30*(box u v 4 6 + box u v 6 4) +
  15*box u w 2 4 + 6*box u w 2 5 + 30*box u w 4 5 + 60*box u w 5 1

set_option maxRecDepth 16384
set_option maxHeartbeats 5000000

/-- The extra bin u=9 is the fast branch. Each inequality is multiplied by
    60 * max(r,1), so no rounding or division by zero can occur. -/
theorem expansion : ∀ i : Fin 9, ∀ j k : Fin 8,
    let u := i.val + 1
    let v := j.val + 1
    let w := k.val + 1
    let p := [u,u,v,v,w]
    let a := if u = 9 then 2 else if u ≤ 2 then 8 else 4
    let b := if v ≤ 2 then 8 else 4
    let r := rank 7 (a :: b :: p)
    let x := 60 * count r p + max r 1 * negative u v w
    let y := max r 1 * positive u v w
    let e := max r 1 * (75 * box v w 7 7)
    x ≤ y + e ∧ y ≤ x + e := by
  decide +kernel

end BH.Seven
#print axioms BH.Seven.expansion
