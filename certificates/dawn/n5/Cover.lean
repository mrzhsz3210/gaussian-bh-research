import Init

/- Angular distances are in units of π/32. Natural-number distances here
   are floors. The triangle inequality gives d₁₃ ≤ d₁₂ + d₂₃ + 1.
   Hypotheses about choosing and ordering the vertices are explicit. -/
namespace BH6.N5

def inner (a b c : Nat) : Prop :=
  (a < 4 ∧ b < 4 ∧ c < 4) ∨
  ((a < 2 ∧ (b < 4 ∨ c < 4)) ∨ (b < 2 ∧ (a < 4 ∨ c < 4)) ∨
    (c < 2 ∧ (a < 4 ∨ b < 4)))

/-- First three vertices form a chain with two short edges.
    u is the minimum distance from the other two to this chain. -/
theorem shortChain (a b c u v : Nat) (ha : a < 2) (hb : b < 2)
    (ht : c ≤ a + b + 1) :
    u < 2 ∨ (a < 2 ∧ b < 2 ∧ c < 4 ∧ (v < 2 ∨ (2 ≤ u ∧ 2 ≤ v))) := by
  omega

/-- Star with three spokes a,b,c and opposite edges d=ab,e=bc,f=ac. -/
theorem star (a b c d e f : Nat) (ha : a < 2) (hb : b < 2) (hc : c < 2)
    (hd : d ≤ a + b + 1) (he : e ≤ b + c + 1) (hf : f ≤ a + c + 1) :
    (a < 2 ∧ b < 2 ∧ c < 2 ∧ d < 4 ∧ e < 4 ∧ f < 6) ∧
    inner a b d ∧ inner b c e ∧ inner a c f ∧ inner d e f := by
  unfold inner
  omega

/-- Path with successive edges a,b,c, diagonals d,e and end distance f. -/
theorem path (a b c d e f : Nat) (ha : a < 2) (hb : b < 2) (hc : c < 2)
    (hd : d ≤ a + b + 1) (he : e ≤ b + c + 1) (hf : f ≤ a + e + 1) :
    (a < 2 ∧ b < 2 ∧ c < 2 ∧ d < 4 ∧ e < 4 ∧ f < 6) ∧
    inner a b d ∧ inner b c e ∧ inner a e f ∧ inner d c f := by
  unfold inner
  omega

/-- a is the shortest edge. b and v are the smallest and second
    smallest edges on the remaining three vertices. u is the shortest
    cross edge. No adjacent edges can both be short. -/
theorem matching (a b u v : Nat) (ha : a ≤ b) (hu : a ≤ u) (hv : b ≤ v)
    (nc : ¬(a < 2 ∧ u < 2)) (nr : ¬(b < 2 ∧ v < 2)) :
    5 ≤ a ∨ (a < 5 ∧ 4 ≤ b ∧ 2 ≤ u ∧ a ≤ u) ∨
    (a < 4 ∧ b < 4 ∧ 2 ≤ u ∧ 2 ≤ v) := by
  omega

/-- After sorting the edges of an inner triangle. -/
theorem keepInner (a b c : Nat) (h₁ : a ≤ b) (h : inner a b c) :
    c < 4 ∨ (a < 2 ∧ b < 4) := by
  unfold inner at h
  omega

/-- Upper range of the extra charge for the six edges of Q. -/
theorem chargeQ (a b c d e f x y z : Nat)
    (ha : a ≤ x) (hb : b ≤ x) (hc : c ≤ x)
    (hd : d ≤ y) (he : e ≤ y) (hf : f ≤ z) :
    a+b+c+d+e+f ≤ 3*x+2*y+z := by omega

/- x,y are ceilings of 100 c₂ and 100 c₃. Each disjunct identifies
   an actual row in the order used in the proof. -/
theorem gatesM (x y : Nat) :
    (3 < y ∧ y ≤ 10) ∨ (10 < y ∧ y ≤ 95) ∨ 95 < y ∨ x ≤ 3 ∨
    (y ≤ 3 ∧ 3 < x ∧ x ≤ 95) ∨ (y ≤ 3 ∧ 95 < x) := by omega

theorem gatesT (b x y : Nat) :
    x ≤ 10 ∨ (4 ≤ b ∧ 10 < x ∧ x ≤ 95) ∨ (4 ≤ b ∧ 95 < x) ∨
    (b < 4 ∧ y ≤ 95) ∨ (b < 4 ∧ 95 < y) := by omega

theorem gatesP (a x : Nat) :
    x ≤ 3 ∨ (a < 1 ∧ 95 < x) ∨ (1 ≤ a ∧ 95 < x) ∨
    (a < 1 ∧ 3 < x ∧ x ≤ 95) ∨ (1 ≤ a ∧ 3 < x ∧ x ≤ 95) := by omega

/- Interior of the angular triangle at mesh n. The inequalities
   immediately imply that clipping the third midpoint stays in its cell. -/
theorem clipping (a b d n : Nat) (h : a ≤ b) (hn : b < n)
    (left : b ≤ a + d + 1) (right : d ≤ a + b + 1)
    (perim : a + b + d < 2*n) :
    let l := b-a
    let r := min (a+b+1) (2*n-1-a-b)
    let mid := max (2*l) (min (2*d+1) (2*r))
    2*d ≤ mid ∧ mid ≤ 2*d+2 ∧ 2*l ≤ mid ∧ mid ≤ 2*r ∧
    (b ≤ d → mid = 2*d ∨ mid = 2*d+1) := by
  dsimp
  omega

#print axioms shortChain
#print axioms star
#print axioms path
#print axioms matching
#print axioms keepInner
#print axioms chargeQ
#print axioms gatesM
#print axioms gatesT
#print axioms gatesP
#print axioms clipping
end BH6.N5
