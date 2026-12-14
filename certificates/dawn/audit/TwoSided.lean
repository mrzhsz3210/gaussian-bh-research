import Init

/- Discrete parts of the two-sided four-test argument.
   Bin.val is the number of failed thresholds. A tie counts as passing.
   Bin 0 includes the forced p-value zero. Bin 4 includes p-value one. -/
namespace TwoSided

abbrev Bin := Fin 5
def hit (x : Bin) (k : Nat) := if x.val < k then 1 else 0
def count (xs : List Bin) (k : Nat) := (xs.map (fun x => hit x k)).sum

def last (xs : List Bin) : Nat → Nat
  | 0 => 0
  | k+1 => if k+1 ≤ count xs (k+1) then k+1 else last xs k

theorem maximal (xs : List Bin) (n : Nat) :
    last xs n ≤ n ∧ last xs n ≤ count xs (last xs n) ∧
    ∀ j, j ≤ n → j ≤ count xs j → j ≤ last xs n := by
  induction n with
  | zero => simp [last]
  | succ k ih =>
    rw [last]
    split
    · exact ⟨Nat.le_refl _, by assumption, fun _ hj _ => hj⟩
    · refine ⟨by omega, ih.2.1, ?_⟩
      intro j hj hp
      have ne : j ≠ k+1 := by intro h; subst j; contradiction
      exact ih.2.2 j (by omega) hp

def rank (xs : List Bin) := last xs 4
def yes (xs : List Bin) := if rank xs = 0 then 0 else 1
set_option maxRecDepth 16384
set_option maxHeartbeats 8000000

theorem force : ∀ x y z t : Bin,
    let k := rank [x,y,z,t]
    let l := rank [0,y,z,t]
    count [x,y,z,t] k = k ∧ (x.val < k ↔ x.val < l) ∧
    (x.val < l → k = l) := by decide +kernel

/- p = m/d. The integral of g_p(k) from zero to m/d is primitive/(12d).
   A jump (l,m) changes to rank l at m/d in order of decreasing p. -/
def primitive (d k m : Nat) : Int := min (12*d) ((12/k)*m)
def share (d k m : Nat) : List (Nat × Nat) → Int
  | [] => primitive d k m
  | (l,p) :: js => primitive d k m - primitive d k p + share d l p js
def balance (d k : Nat) : List (Nat × Nat) → Int
  | [] => 0
  | (l,p) :: js => primitive d k p - primitive d l p + balance d l js

theorem telescope (d k m : Nat) (js : List (Nat × Nat)) :
    share d k m js + balance d k js = primitive d k m := by
  induction js generalizing k m with
  | nil => simp [share, balance]
  | cons j js ih =>
    rcases j with ⟨l,p⟩
    rw [share, balance]
    have := ih l p
    omega

theorem path (d k : Nat) (js : List (Nat × Nat)) (hk : 1 ≤ k) (ht : k ≤ 4) :
    share d k (4*d) js + balance d k js = 12 * (d : Int) := by
  rw [telescope]
  have e : k = 1 ∨ k = 2 ∨ k = 3 ∨ k = 4 := by omega
  rcases e with rfl|rfl|rfl|rfl <;> simp [primitive] <;> omega

/- Lower and upper endpoint numerators a,b enclose the crossing m.
   The two hypotheses on cost are precisely the two applicable prices in (3). -/
theorem entry (d k l a m b cost : Nat) (hk : 1 ≤ k) (hkl : k < l) (hl : l ≤ 4)
    (lo : a ≤ m) (hi : m ≤ b)
    (left : k * cost ≤ 3 * a) (right : (l-1) * cost + (12/l) * b ≤ 12*d) :
    ((l-k) * cost : Nat) ≤ primitive d k m - primitive d l m := by
  have pairs : (k = 1 ∧ l = 2) ∨ (k = 1 ∧ l = 3) ∨ (k = 1 ∧ l = 4) ∨
      (k = 2 ∧ l = 3) ∨ (k = 2 ∧ l = 4) ∨ (k = 3 ∧ l = 4) := by omega
  rcases pairs with ⟨rfl,rfl⟩|⟨rfl,rfl⟩|⟨rfl,rfl⟩|⟨rfl,rfl⟩|⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;>
    simp [primitive] at right ⊢ <;> omega

/- A single raw upward crossing. Index j encodes threshold j+2. -/
def before (j : Fin 3) : Bin := ⟨j.val+2, by omega⟩
def after (j : Fin 3) : Bin := ⟨j.val+1, by omega⟩

theorem crossing : ∀ (j : Fin 3) (y z : Bin),
    let l := j.val+2
    let k := rank [0,before j,y,z]
    let m := rank [0,after j,y,z]
    (k = m ∨ (k < m ∧ m = l)) ∧
    (l = 2 → k = m → 2 ≤ hit y 3 + hit z 3 + hit y 4 + hit z 4) ∧
    (l = 3 → k < m → 1 ≤ hit y 3 + hit z 3) ∧
    (l = 4 → k < m → 2 ≤ hit y 4 + hit z 4) ∧
    (k ≤ y.val → y.val < m → k+1 ≤ y.val) ∧
    ((before j).val ≥ k → (after j).val < m → k+1 ≤ (before j).val)
    := by decide +kernel

/- One cluster and its complement. The number of ordered (i,j) for a
   threshold pair l,m is count xs l * (#xs - count xs m), l ≤ m. -/
abbrev contract (xs ys : List Bin) :=
  let c := xs.length
  let copies := (xs.map fun x => yes (List.replicate c x ++ ys)).sum
  let A := if count ys 4 = 0 then count xs c * (c - count xs c) else 0
  let B := ([1,2,3].map fun l => count xs l * (c - count xs (l+1))).sum
  (c-1) * (c * yes (xs ++ ys)) + A ≤ (c-1) * (copies + 2 * B)

theorem pair : ∀ x y z t : Bin, contract [x,y] [z,t] := by decide +kernel
theorem trio : ∀ x y z t : Bin, contract [x,y,z] [t] := by decide +kernel
theorem four : ∀ x y z t : Bin, contract [x,y,z,t] [] := by decide +kernel

/- The doubled coordinate can be the anchor, the moving partner, or the third. -/
abbrev jump (a b c : Nat) (j : Fin 3) (z : Bin) :=
  let l := j.val+2
  let f := fun v => rank (List.replicate a 0 ++ List.replicate b v ++ List.replicate c z)
  let s := f (before j)
  let t := f (after j)
  if l = a+b ∧ z.val = 4 then s = a ∧ t = a+b
  else if l = 4 ∧ z.val < 4 then s = (if z.val < a+c then a+c else a) ∧ t = 4
  else s = t

theorem repeated : ∀ (j : Fin 3) (z : Bin),
    jump 2 1 1 j z ∧ jump 1 2 1 j z ∧ jump 1 1 2 j z := by decide +kernel

/- Mixed models. The shell charge is one third of the indicator.
   Clear all denominators by multiplying by three times the rank. -/
theorem twoNulls : ∀ x y a b : Bin,
    let k := rank [x,y,a,b]
    let v := hit x k + hit y k
    let reps := yes [x,y,y,y] + yes [x,x,y,y] + yes [x,x,x,y]
    let shell := if 2 ≤ x.val ∧ x.val < 4 ∧ 2 ≤ y.val ∧ y.val < 4 then 1 else 0
    3 * v + max 1 k * shell ≤ max 1 k * reps := by decide +kernel

theorem oneSignal : ∀ x y a : Bin,
    let k := rank [0,x,y,a]
    k = rank [0,x,y,4] ∨ k = rank [0,x,y,0] := by decide +kernel

#print axioms maximal
#print axioms force
#print axioms telescope
#print axioms path
#print axioms entry
#print axioms crossing
#print axioms pair
#print axioms trio
#print axioms four
#print axioms repeated
#print axioms twoNulls
#print axioms oneSignal
end TwoSided
