import BH

/-! Discrete part of the 664 price rows. The four inputs to bill are
zero-based bins. For a split row, a,b are the pair and c is the singleton.
A nonpositive gate means using D3 with 1000 μ = -gate. -/
namespace BH.Price

structure Table where
  weight : List (List Int)
  potential : List (List Int)
  slopes : List (List Int)

structure Row where
  left : Table
  right : Table
  split : Bool
  gate : Int
  nu : Int
  nu' : Int

def idx (split : Bool) (a b d : Nat) : Nat :=
  if split then 2 * (5*a+b)+d
  else
    let i := min a b
    2 * (5*i - i*(i+1)/2 + max a b)+d

def hit (w : List Int) (offset b : Nat) : Int :=
  (if b ≤ 0 then w.getD offset 0 else 0) +
  (if b ≤ 1 then w.getD (offset+1) 0 else 0) +
  (if b ≤ 2 then w.getD (offset+2) 0 else 0) +
  (if b ≤ 3 then w.getD (offset+3) 0 else 0)

def score (t : Table) (split : Bool) (i a b d : Nat) : Int :=
  if i ≥ 4 then 0 else
  let w := t.weight.getD i []
  let u := idx split a b d
  let p := fun k => (t.potential.getD k []).getD u 0
  w.getD 0 0 + hit w 1 a + hit w (if split then 5 else 1) b +
    (if d = 1 then w.getD (if split then 9 else 5) 0 else 0) +
    (if i > 0 then p (i-1) else 0) - (if i < 3 then p i else 0)

def bill (r : Row) (a b c l : Nat) : Int :=
  let d := if (if r.gate ≤ 0 then 2 else 1) < l then 1 else 0
  let pay := if d = 1 ∧ min (min a b) c < 4 then r.nu + r.nu' else 0
  let fee := if r.gate ≤ 0 ∧ l > 1 then
      (if c = 0 then 300000 else if c = 1 then -300000 else 0) +
      (if c = 0 ∧ l > 2 then r.gate * 600 else 0)
    else 0
  score r.left r.split a b c d + score r.left r.split b a c d +
    score r.right false c a b d + pay + fee

def holds (r : Row) : Prop := ∀ a b c l : Fin 5,
  let truths := [a.val+1,b.val+1,c.val+1]
  let j := rank 4 ((l.val+1) :: truths)
  (600000 : Int) * (count j truths : Int) ≤
    (max 1 j : Nat) * bill r a.val b.val c.val l.val

instance (r : Row) : Decidable (holds r) := by unfold holds; infer_instance

def within (x y u : Int) : Prop := 0 ≤ x-y ∧ x-y ≤ u

instance (x y u : Int) : Decidable (within x y u) := by unfold within; infer_instance

def edges (t : Table) (split : Bool) : Prop := ∀ k : Fin 3, ∀ a b : Fin 5,
    ∀ d : Fin 2,
    let p := fun i j l => (t.potential.getD k.val []).getD (idx split i j l) 0
    let lim := fun i => (t.slopes.getD k.val []).getD i 0
    let x := p a.val b.val d.val
    (a.val < 4 → within x (p (a.val+1) b.val d.val) (lim a.val)) ∧
    (b.val < 4 → within x (p a.val (b.val+1) d.val)
                           (lim (b.val + (if split then 4 else 0)))) ∧
    (d.val = 1 → within x (p a.val b.val 0) (lim (if split then 8 else 4)))

instance (t : Table) (split : Bool) : Decidable (edges t split) := by
  unfold edges
  infer_instance

def certified (r : Row) : Prop := holds r ∧ edges r.left r.split ∧
    edges r.right false ∧ 0 ≤ r.nu ∧ 0 ≤ r.nu' ∧ r.gate ≤ 1 ∧
    (r.split = false → r.right = r.left ∧ r.nu' = 0 ∧ r.gate = 1)

deriving instance DecidableEq for Table

instance (r : Row) : Decidable (certified r) := by unfold certified; infer_instance

end BH.Price
