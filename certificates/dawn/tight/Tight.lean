import BH

/-! BH ranks use bins 1 through 5 here. Bin 5 never passes. -/
namespace BH.Tight

def price (i : Nat) : Nat :=
  if i ≤ 3 then 8 else if i = 4 then 6 else 0

def debit (i j : Nat) : Nat :=
  if min i j = 4 ∧ max i j = 5 then 3 else 0

def far (i j : Nat) : Nat :=
  if min i j + 2 ≤ max i j then 24 else 0

set_option maxHeartbeats 5000000
set_option maxRecDepth 16384

theorem close : ∀ a b c d : Fin 5,
    let i := a.val + 1
    let j := b.val + 1
    let k := c.val + 1
    let r := rank 4 [i,j,k,d.val+1]
    24 * count r [i,j,k] + (debit i j + debit i k + debit j k) * max 1 r ≤
    (price i + price j + price k + far i j + far i k + far j k) * max 1 r := by
  decide +kernel

def diag (i j : Nat) : Nat :=
  if i ≤ 3 then (if j ≤ 4 then 3 else 4)
  else if i = 4 ∧ j ≤ 4 then 3 else 0

theorem copies : ∀ a d : Fin 5,
    let i := a.val + 1
    let j := d.val + 1
    let r := rank 4 [i,i,i,j]
    4 * count r [i,i,i] = diag i j * max 1 r := by
  decide +kernel

theorem single : ∀ a b c d : Fin 5,
    let i := a.val + 1
    let r := rank 4 [i,b.val+1,c.val+1,d.val+1]
    i * count r [i] ≤ r := by
  decide +kernel

def fee (i : Nat) : Nat :=
  if i = 1 then 6 else if i = 2 then 3 else if i = 3 then 2 else 0

def refund (i j : Nat) : Nat :=
  if min i j = 3 ∧ max i j = 4 then 1 else if min i j = 4 ∧ max i j = 4 then 3 else 0

theorem two : ∀ a b c d : Fin 5,
    let i := a.val + 1
    let j := b.val + 1
    let r := rank 4 [i,j,c.val+1,d.val+1]
    6 * count r [i,j] + (if i = 1 ∧ j = 1 then 6 else 0) * max 1 r ≤
      (fee i + fee j + refund i j) * max 1 r := by
  decide +kernel

def pair (l u v x y z : Nat) : Prop :=
  l ≤ x ∧ x ≤ u ∧ v ≤ y ∧ v ≤ z

/-- Exact rational distances in hundredths, with a common denominator n. -/
theorem cover (x y z n : Nat) (order : x ≤ y ∧ y ≤ z) (tri : z ≤ x+y) :
    z ≤ 2*n ∨ (2*n ≤ z ∧ z ≤ 48*n) ∨ 60*n ≤ x ∨
    pair 0 (6*n) (42*n) x y z ∨
    pair (6*n) (15*n) (33*n) x y z ∨
    pair (15*n) (30*n) (18*n) x y z ∨
    pair (30*n) (44*n) (30*n) x y z ∨
    pair (44*n) (60*n) (44*n) x y z := by
  unfold pair
  omega

/-- Three changes of an integer potential, after coupling the four bins. -/
theorem transfer (a b c d e f p q r : Int)
    (x : b-a ≤ p) (y : d-c ≤ q) (z : f-e ≤ r) :
    -a + (b-c) + (d-e) + f ≤ p+q+r := by
  omega

#print axioms close
#print axioms copies
#print axioms single
#print axioms two
#print axioms cover
#print axioms transfer
end BH.Tight
