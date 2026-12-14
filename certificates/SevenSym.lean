import BH

namespace BH.SymmetricSeven

/- Bins 9 and 10 both describe a pair beyond c. Its signal first
   passes at rank two in bin 9, or already at rank one in bin 10.
   The extra bin covers the regular perturbation in the proof. -/
def indicator (n r : Nat) : Nat := if n ≤ r then 1 else 0

def signal (i : Nat) : Nat :=
  if i ≤ 2 then 8 else if i ≤ 8 then 4 else if i = 9 then 2 else 1

-- The loss table shifted by two, including its zero exterior.
def row (k a b c d e f : Nat) : Nat :=
  if k = 1 then a else if k = 2 then b else if k = 3 then c else
  if k = 4 then d else if k = 5 then e else if k = 6 then f else 2

def padded (i k : Nat) : Nat :=
  if i ≤ 2 then row k 152 52 32 32 12 12
  else if i ≤ 4 then row k 110 50 0 0 0 2
  else if i = 5 then row k 60 0 0 0 0 2
  else if i = 6 then row k 72 12 12 12 12 12
  else if i = 7 then row k 77 17 17 17 2 2
  else 2

def plus (i j : Nat) : Nat :=
  60 * (indicator i 2 + indicator i 4 + indicator j 2 + indicator j 4)
  + 8 * indicator i 2 * indicator j 2 + 80 * indicator i 6 * indicator j 6

def minus (i j : Nat) : Nat :=
  let c := fun (r s : Nat) => indicator i r * indicator j s
  24 * (c 2 5 + c 5 2) + 20 * (c 2 6 + c 6 2)
  + 60 * (c 4 6 + c 6 4)
  + (if 9 ≤ i then 40 * indicator j 2 else 0)
  + (if 9 ≤ j then 40 * indicator i 2 else 0)

def singleton (i j k : Nat) : Nat :=
  if 9 ≤ i ∧ 9 ≤ j then 40 * indicator k 3
  else if 9 ≤ i ∨ 9 ≤ j then 60 * indicator k 2
  else 120 * indicator k 1

set_option maxRecDepth 16384
set_option maxHeartbeats 10000000

/-- Check (2), including the exact inactive formula, in all 800 cases.
    All charges are scaled by 120 and the inequality is multiplied
    by max(R,1) before the check. -/
theorem price_bound : ∀ x y : Fin 10, ∀ z : Fin 8,
    let i := x.val + 1
    let j := y.val + 1
    let k := z.val + 1
    let p := [i, i, j, j, k]
    let r := rank 7 (signal i :: signal j :: p)
    let lhs := 120 * count r p + max r 1 * (minus i j + padded i k + padded j k)
    let rhs := max r 1 * (plus i j + singleton i j k + 4)
    rhs ≤ lhs ∧ (k ≠ 8 ∨ rhs = lhs) := by
  decide +kernel

end BH.SymmetricSeven
#print axioms BH.SymmetricSeven.price_bound
