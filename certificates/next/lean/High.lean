import Four

namespace BH.High
open BH.Four

/-- q in [4/7,2/3]. The ten cells and their reflections in 1/2. -/
def lowBin (i : Nat) : Nat :=
  if i < 1 then 1 else if i < 2 then 2 else if i < 4 then 3 else if i < 7 then 4 else 5

def payoff (i j k : Nat) : Nat :=
  let p := [lowBin i, lowBin j, lowBin k]
  oracle (count 1 p) (count 2 p) (count 3 p) (count 4 p)

def wTop (i j : Nat) : Nat :=
  let row := match i with
  | 0 => [600,752,1122,896,1199,901,1204,978,1348,1500]
  | 1 => [752,904,674,448,451,451,754,528,898,1348]
  | 2 => [1122,674,1044,818,225,225,750,78,528,978]
  | 3 => [896,448,818,1050,900,900,900,750,754,1204]
  | _ => [1199,451,225,900,900,900,900,225,451,901]
  row[j]?.getD 0

def w (i j : Nat) : Nat := if i < 5 then wTop i j else wTop (9-i) (9-j)

set_option maxRecDepth 8192
set_option maxHeartbeats 3000000

theorem majorant : ∀ a b c : Fin 10,
    let i := a.val
    let j := b.val
    let k := c.val
    150 * (payoff i j k + payoff (9-i) (9-j) (9-k)) ≤ w i j + w i k + w j k := by
  decide +kernel

theorem symmetric : ∀ a b : Fin 10, w a.val b.val = w b.val a.val := by
  decide +kernel

end BH.High
#print axioms BH.High.majorant
#print axioms BH.High.symmetric
