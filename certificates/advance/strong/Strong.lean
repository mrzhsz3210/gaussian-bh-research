import BH

namespace BH.Strong

/-- Sum over k distinct indices in increasing order, preserving repeated bins. -/
def subsets (k : Nat) (xs : List Nat) (f : List Nat → Int) : Int :=
  match k, xs with
  | 0, _ => f []
  | _ + 1, [] => 0
  | j + 1, x :: rest =>
    subsets j rest (fun s => f (x :: s)) + subsets (j + 1) rest f

def allBelow (t : Nat) (s : List Nat) : Int := if count t s = s.length then 1 else 0

def pair (s : List Nat) : Int :=
  allBelow 2 s * (1 - Int.ofNat (count 1 s))

def triple (s : List Nat) : Int :=
  allBelow 3 s * (1 - Int.ofNat (count 1 s) - subsets 2 s pair)

def lower (s : List Nat) : Int :=
  Int.ofNat (count 1 s) + subsets 2 s pair + subsets 3 s triple -
    3 * subsets 4 s (allBelow 3)

set_option maxRecDepth 16384
set_option maxHeartbeats 5000000

/-- All five bins range from 1 through 6.  A positive BH rank is precisely
    the all-null rejection event.  Only the finite inequality is asserted. -/
theorem pointwise : ∀ a b c d e : Fin 6,
    let s := [a.val + 1, b.val + 1, c.val + 1, d.val + 1, e.val + 1]
    lower s ≤ (if 0 < rank 5 s then 1 else 0 : Int) := by
  decide +kernel

end BH.Strong

#print axioms BH.Strong.pointwise

