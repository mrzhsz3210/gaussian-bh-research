import Four

namespace BH.Low

/-- Integer payoffs in units of 1/24. -/
def h (p : List Nat) : Int :=
  Int.ofNat (2 * Four.oracle (count 1 p) (count 2 p) (count 3 p) (count 4 p))

def w (i j : Nat) : Int :=
  let row : List Int := match i with
  | 1 => [24,21,23,24,24]
  | 2 => [21,18,13,12,11]
  | 3 => [23,13,8,4,0]
  | 4 => [24,12,4,0,-8]
  | _ => [24,11,0,-8,-16]
  row[j-1]?.getD 0

def v (i j : Nat) : Int :=
  let row : List Int := match i with
  | 1 => [0,0,0,0,0]
  | 2 => [3,3,3,3,3]
  | 3 => [8,8,8,5,4]
  | 4 => [12,9,9,9,0]
  | _ => [20,14,8,8,8]
  row[j-1]?.getD 0

def near (i : Nat) : Int := if i ≤ 3 then 8 else if i = 4 then 6 else 0

def cross (i j : Nat) : Int :=
  match min i j, max i j with
  | 1,4 => 2 | 1,5 => 8 | 2,4 => 1 | 2,5 => 4 | _,_ => 0

def direct (i j : Nat) : Int :=
  match min i j, max i j with
  | 1,4 => 6 | 2,4 => 3 | 3,4 => 9 | 4,4 => 9 | _,_ => 0

def pivot (i j k : Nat) : Int :=
  if k ≠ 4 then 0 else
  match min i j, max i j with
  | 1,4 => 6 | 2,4 => 3 | 3,4 => 9 | 4,4 => 6 | 2,3 => 2 | 3,3 => 2 | _,_ => 0

def correction (i j k : Nat) (di : Nat) : Int :=
  if di = 1 ∧ i = 1 then
    if max j k ≤ 3 then 12 else if j = 4 ∧ k = 4 then -12 else 0
  else 0

def directed (i j : Nat) : Int := if i = 1 ∧ j ≤ 2 then 12 else 0
def fee (i j di n : Nat) : Int :=
  if n = 0 then directed i j + directed j i
  else if n = 1 then (if di = 1 then directed j i else directed i j)
  else 0

set_option maxHeartbeats 4000000
set_option maxRecDepth 16384

theorem boundaries : ∀ a b c : Fin 5,
    let i := a.val+1
    let j := b.val+1
    let k := c.val+1
    h [i,j,k] ≤ w i j + v i k + v j k ∧
    h [i,j,k] ≤ near i + near j + near k + cross i j + cross j k + cross i k := by
  decide +kernel

def residualBound (i j k di dj dk : Nat) : Prop :=
  let n := di+dj+dk
  let r := h [i,j,k] + h [i] + h [j] + h [k] - h [i,j] - h [i,k] - h [j,k]
    - correction i j k di - correction j i k dj - correction k i j dk
  let x := direct i j
  let y := direct i k
  let z := direct j k
  let f := min (fee i j di n) (min (fee i k di n) (fee j k dj n))
  r ≤ f + min (x+y+z-max x (max y z)) (pivot i j k + pivot i k j + pivot j k i)

theorem residual : ∀ a b c : Fin 5, ∀ u v₀ w₀ : Fin 2,
    residualBound (a.val+1) (b.val+1) (c.val+1) u.val v₀.val w₀.val := by
  unfold residualBound
  decide +kernel

end BH.Low
#print axioms BH.Low.boundaries
#print axioms BH.Low.residual
