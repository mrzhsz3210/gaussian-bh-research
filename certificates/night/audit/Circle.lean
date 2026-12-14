import Init
/- A direction is one of 24 equally spaced rays.  One labelled point is
   on ray 0. Six others lie in the closed sectors [x_i, x_i + 1].
   This file certifies the finite covering statement. -/
namespace BH.Circle
structure Six where
  a : Nat
  b : Nat
  c : Nat
  d : Nat
  e : Nat
  f : Nat

def sub (x y : Six) : Prop :=
  x.a ≤ y.a ∧ x.b ≤ y.b ∧ x.c ≤ y.c ∧ x.d ≤ y.d ∧ x.e ≤ y.e ∧ x.f ≤ y.f

def sorted (x : Six) : Prop :=
  x.a ≤ x.b ∧ x.b ≤ x.c ∧ x.c ≤ x.d ∧ x.d ≤ x.e ∧ x.e ≤ x.f

def hit (k t l h : Nat) : Nat :=
  if 12 ≤ t ∨ (k ≤ l+t ∧ h ≤ k+t) ∨
     (k+24 ≤ l+t ∧ h ≤ k+24+t) ∨ (k ≤ l+24+t ∧ h+24 ≤ k+t)
  then 1 else 0

theorem hitMono {l h v w : Nat} (a : l ≤ v) (b : w ≤ h) (k t : Nat) :
    hit k t l h ≤ hit k t v w := by
  unfold hit
  split <;> split <;> omega

def count (k t : Nat) (l h : Six) : Nat :=
  hit k t 0 0 + hit k t l.a (h.a+1) + hit k t l.b (h.b+1) +
  hit k t l.c (h.c+1) + hit k t l.d (h.d+1) +
  hit k t l.e (h.e+1) + hit k t l.f (h.f+1)

theorem countMono {l h x : Six} (a : sub l x) (b : sub x h) (k t : Nat) :
    count k t l h ≤ count k t x x := by
  obtain ⟨a₁,a₂,a₃,a₄,a₅,a₆⟩ := a
  obtain ⟨b₁,b₂,b₃,b₄,b₅,b₆⟩ := b
  unfold count
  have h₁ := hitMono a₁ (Nat.succ_le_succ b₁) k t
  have h₂ := hitMono a₂ (Nat.succ_le_succ b₂) k t
  have h₃ := hitMono a₃ (Nat.succ_le_succ b₃) k t
  have h₄ := hitMono a₄ (Nat.succ_le_succ b₄) k t
  have h₅ := hitMono a₅ (Nat.succ_le_succ b₅) k t
  have h₆ := hitMono a₆ (Nat.succ_le_succ b₆) k t
  exact Nat.add_le_add (Nat.add_le_add (Nat.add_le_add (Nat.add_le_add (Nat.add_le_add (Nat.add_le_add (Nat.le_refl _) h₁) h₂) h₃) h₄) h₅) h₆

inductive Index where | a | b | c | d | e | f
def cut (j : Index) (x : Six) : Nat :=
  match j with
  | .a => x.a | .b => x.b | .c => x.c | .d => x.d | .e => x.e | .f => x.f

def left (j : Index) (m : Nat) (h : Six) : Six :=
  let a := min h.a m
  let b := min h.b m
  let c := min h.c m
  let d := min h.d m
  let e := min h.e m
  let f := min h.f m
  match j with
  | .a => ⟨a,h.b,h.c,h.d,h.e,h.f⟩
  | .b => ⟨a,b,h.c,h.d,h.e,h.f⟩
  | .c => ⟨a,b,c,h.d,h.e,h.f⟩
  | .d => ⟨a,b,c,d,h.e,h.f⟩
  | .e => ⟨a,b,c,d,e,h.f⟩
  | .f => ⟨a,b,c,d,e,f⟩

def right (j : Index) (m : Nat) (l : Six) : Six :=
  let a := max l.a (m+1)
  let b := max l.b (m+1)
  let c := max l.c (m+1)
  let d := max l.d (m+1)
  let e := max l.e (m+1)
  let f := max l.f (m+1)
  match j with
  | .a => ⟨a,b,c,d,e,f⟩
  | .b => ⟨l.a,b,c,d,e,f⟩
  | .c => ⟨l.a,l.b,c,d,e,f⟩
  | .d => ⟨l.a,l.b,l.c,d,e,f⟩
  | .e => ⟨l.a,l.b,l.c,l.d,e,f⟩
  | .f => ⟨l.a,l.b,l.c,l.d,l.e,f⟩

def good (k r : Nat) (l h : Six) : Bool :=
  decide (k < 24 ∧ r ≤ 3 ∧ 1 ≤ count k r l h ∧ 2 ≤ count k 4 l h ∧
    3 ≤ count k 6 l h ∧ 4 ≤ count k 7 l h ∧ 5 ≤ count k (12-r) l h)

inductive Tree where
  | leaf : Nat → Nat → Tree
  | fork : Index → Nat → Tree → Tree → Tree
def check : Tree → Six → Six → Bool
  | .leaf k r, l, h => good k r l h
  | .fork j m p q, l, h => check p l (left j m h) && check q (right j m l) h

def target (x : Six) : Prop := ∃ k r : Nat, k < 24 ∧ r ≤ 3 ∧
  1 ≤ count k r x x ∧ 2 ≤ count k 4 x x ∧ 3 ≤ count k 6 x x ∧
  4 ≤ count k 7 x x ∧ 5 ≤ count k (12-r) x x

theorem sound {x : Six} (sx : sorted x) (t : Tree) {l h : Six}
    (a : sub l x) (b : sub x h) (u : check t l h = true) : target x := by
  induction t generalizing l h with
  | leaf k r =>
    simp only [check, good, decide_eq_true_eq] at u
    have u₀ := countMono a b k r
    have u₁ := countMono a b k 4
    have u₂ := countMono a b k 6
    have u₃ := countMono a b k 7
    have u₄ := countMono a b k (12-r)
    exact ⟨k,r,by omega⟩
  | fork j m p q hp hq =>
    simp only [check, Bool.and_eq_true] at u
    by_cases e : cut j x ≤ m
    · refine hp a ?_ u.1
      cases j <;> simp only [sub, left, cut, sorted] at * <;> omega
    · refine hq ?_ b u.2
      cases j <;> simp only [sub, right, cut, sorted] at * <;> omega

def low : Six := ⟨0,0,0,0,0,0⟩
def high : Six := ⟨23,23,23,23,23,23⟩
def tree : Tree := (.fork .f 11
(.fork .f 5
(.leaf 2 2)
(.fork .e 5
(.leaf 2 2)
(.fork .d 5
(.leaf 2 2)
(.fork .c 5
(.leaf 2 2)
(.leaf 9 3)))))
(.fork .e 11
(.fork .f 17
(.fork .e 5
(.leaf 2 2)
(.fork .d 5
(.leaf 2 2)
(.fork .c 5
(.leaf 2 2)
(.fork .b 5
(.fork .f 14
(.leaf 9 3)
(.fork .e 8
(.leaf 2 2)
(.fork .d 8
(.leaf 2 2)
(.fork .c 8
(.leaf 2 2)
(.fork .b 2
(.fork .f 16
(.leaf 10 2)
(.leaf 0 0))
(.leaf 9 3))))))
(.leaf 9 3)))))
(.fork .e 5
(.leaf 2 2)
(.fork .d 5
(.leaf 2 2)
(.fork .c 5
(.leaf 2 2)
(.fork .b 5
(.fork .f 20
(.fork .e 8
(.leaf 2 2)
(.fork .d 8
(.leaf 2 2)
(.fork .c 8
(.leaf 2 2)
(.fork .b 2
(.leaf 0 0)
(.leaf 9 3)))))
(.leaf 0 0))
(.leaf 9 3))))))
(.fork .d 11
(.fork .f 17
(.fork .d 5
(.leaf 2 2)
(.fork .c 5
(.leaf 2 2)
(.fork .b 5
(.fork .f 14
(.leaf 9 3)
(.fork .e 14
(.fork .d 8
(.leaf 2 2)
(.fork .c 8
(.leaf 2 2)
(.leaf 14 2)))
(.fork .d 8
(.leaf 2 2)
(.fork .c 8
(.leaf 2 2)
(.leaf 15 3)))))
(.fork .a 5
(.fork .f 14
(.leaf 9 3)
(.fork .e 14
(.leaf 9 3)
(.fork .d 8
(.leaf 3 3)
(.fork .c 8
(.leaf 3 3)
(.leaf 11 2)))))
(.leaf 9 3)))))
(.fork .e 17
(.fork .d 5
(.leaf 2 2)
(.fork .c 5
(.leaf 2 2)
(.fork .b 5
(.fork .f 20
(.fork .e 14
(.fork .d 8
(.leaf 2 2)
(.fork .c 8
(.leaf 2 2)
(.fork .b 2
(.leaf 0 0)
(.leaf 9 3))))
(.fork .d 8
(.leaf 2 2)
(.fork .c 8
(.leaf 2 2)
(.fork .b 2
(.leaf 0 0)
(.fork .a 2
(.leaf 0 0)
(.leaf 5 2))))))
(.leaf 0 0))
(.fork .a 5
(.fork .f 20
(.fork .e 14
(.leaf 9 3)
(.fork .d 8
(.leaf 3 3)
(.fork .c 8
(.leaf 3 3)
(.leaf 11 2))))
(.fork .e 14
(.leaf 9 3)
(.fork .d 8
(.leaf 2 2)
(.fork .c 8
(.leaf 2 2)
(.fork .b 8
(.leaf 2 2)
(.fork .a 2
(.fork .f 22
(.fork .e 16
(.leaf 10 2)
(.leaf 0 0))
(.fork .e 16
(.leaf 10 2)
(.leaf 0 0)))
(.leaf 9 3)))))))
(.leaf 9 3)))))
(.fork .d 5
(.leaf 2 2)
(.fork .c 5
(.leaf 2 2)
(.fork .b 5
(.fork .f 20
(.fork .d 8
(.leaf 2 2)
(.fork .c 8
(.leaf 2 2)
(.fork .b 2
(.leaf 0 0)
(.fork .a 2
(.leaf 0 0)
(.leaf 5 2)))))
(.leaf 0 0))
(.fork .a 5
(.fork .f 20
(.fork .d 8
(.leaf 3 3)
(.fork .c 8
(.leaf 3 3)
(.fork .b 8
(.fork .a 2
(.leaf 0 0)
(.leaf 5 2))
(.fork .a 2
(.leaf 0 0)
(.leaf 9 3)))))
(.leaf 0 0))
(.leaf 9 3)))))))
(.fork .c 11
(.fork .f 17
(.fork .c 5
(.fork .f 14
(.fork .c 2
(.leaf 0 0)
(.fork .b 2
(.leaf 0 0)
(.leaf 5 2)))
(.fork .e 14
(.fork .c 2
(.leaf 0 0)
(.fork .b 2
(.leaf 0 0)
(.leaf 5 2)))
(.fork .d 14
(.fork .c 2
(.leaf 0 0)
(.fork .b 2
(.leaf 0 0)
(.leaf 5 2)))
(.fork .c 2
(.leaf 0 0)
(.fork .b 2
(.leaf 0 0)
(.fork .a 2
(.leaf 0 0)
(.fork .f 16
(.fork .c 4
(.leaf 1 1)
(.leaf 6 1))
(.leaf 2 2))))))))
(.fork .b 5
(.fork .f 14
(.fork .c 8
(.fork .b 2
(.fork .f 13
(.leaf 13 1)
(.fork .e 13
(.leaf 13 1)
(.fork .d 13
(.leaf 13 1)
(.fork .c 7
(.leaf 1 1)
(.leaf 14 1)))))
(.leaf 5 2))
(.leaf 14 2))
(.fork .e 14
(.fork .c 8
(.fork .b 2
(.fork .f 16
(.fork .e 13
(.leaf 13 1)
(.leaf 17 2))
(.leaf 0 0))
(.leaf 5 2))
(.leaf 14 2))
(.fork .d 14
(.fork .c 8
(.fork .b 2
(.leaf 17 2)
(.leaf 5 2))
(.leaf 14 2))
(.fork .c 8
(.fork .b 2
(.leaf 17 2)
(.fork .a 2
(.leaf 17 2)
(.fork .f 16
(.leaf 7 2)
(.leaf 2 2))))
(.leaf 15 3)))))
(.fork .a 5
(.fork .f 14
(.leaf 9 3)
(.fork .e 14
(.leaf 9 3)
(.fork .d 14
(.fork .c 8
(.leaf 6 3)
(.leaf 11 2))
(.fork .c 8
(.fork .a 2
(.leaf 17 2)
(.fork .f 16
(.leaf 7 2)
(.leaf 17 1)))
(.leaf 15 3)))))
(.fork .f 14
(.leaf 9 3)
(.fork .e 14
(.leaf 9 3)
(.fork .d 14
(.leaf 9 3)
(.fork .c 8
(.fork .f 16
(.leaf 7 2)
(.leaf 17 1))
(.leaf 15 3))))))))
(.fork .e 17
(.fork .c 5
(.leaf 2 2)
(.fork .b 5
(.fork .f 20
(.fork .e 14
(.fork .c 8
(.leaf 2 2)
(.leaf 14 2))
(.fork .d 14
(.fork .c 8
(.leaf 2 2)
(.leaf 14 2))
(.leaf 20 2)))
(.leaf 0 0))
(.fork .a 5
(.fork .f 20
(.fork .e 14
(.leaf 9 3)
(.fork .d 14
(.fork .c 8
(.leaf 3 3)
(.leaf 11 2))
(.leaf 20 2)))
(.fork .e 14
(.leaf 9 3)
(.fork .d 14
(.fork .c 8
(.leaf 2 2)
(.fork .b 8
(.leaf 2 2)
(.leaf 14 2)))
(.leaf 21 3))))
(.fork .f 20
(.fork .e 14
(.leaf 9 3)
(.fork .d 14
(.leaf 9 3)
(.fork .c 8
(.fork .f 19
(.fork .e 16
(.leaf 7 2)
(.leaf 17 1))
(.fork .e 16
(.leaf 7 2)
(.leaf 17 1)))
(.leaf 15 3))))
(.fork .e 14
(.leaf 9 3)
(.fork .d 14
(.leaf 9 3)
(.fork .c 8
(.leaf 6 3)
(.leaf 18 3))))))))
(.fork .d 17
(.fork .c 5
(.leaf 2 2)
(.fork .b 5
(.fork .f 20
(.fork .d 14
(.fork .c 8
(.leaf 2 2)
(.leaf 18 3))
(.leaf 20 2))
(.leaf 0 0))
(.fork .a 5
(.fork .f 20
(.fork .d 14
(.fork .c 8
(.leaf 3 3)
(.leaf 18 3))
(.leaf 20 2))
(.leaf 0 0))
(.fork .f 20
(.fork .d 14
(.leaf 9 3)
(.fork .c 8
(.fork .f 19
(.fork .d 16
(.leaf 7 2)
(.leaf 17 1))
(.fork .e 19
(.fork .d 16
(.leaf 7 2)
(.leaf 0 0))
(.fork .d 16
(.leaf 7 2)
(.leaf 0 0))))
(.leaf 17 2)))
(.fork .e 20
(.fork .d 14
(.leaf 9 3)
(.fork .c 8
(.leaf 6 3)
(.leaf 18 3)))
(.fork .d 14
(.leaf 9 3)
(.fork .c 8
(.leaf 6 3)
(.fork .b 8
(.leaf 6 3)
(.fork .a 8
(.fork .f 22
(.leaf 22 1)
(.leaf 2 2))
(.fork .f 22
(.fork .d 16
(.leaf 10 2)
(.leaf 0 0))
(.fork .e 22
(.fork .d 16
(.leaf 10 2)
(.leaf 0 0))
(.fork .d 16
(.leaf 10 2)
(.leaf 0 0)))))))))))))
(.fork .c 5
(.leaf 2 2)
(.fork .b 5
(.leaf 21 3)
(.fork .a 5
(.leaf 21 3)
(.fork .f 20
(.fork .c 8
(.fork .f 19
(.fork .c 7
(.leaf 22 2)
(.leaf 17 3))
(.leaf 0 0))
(.leaf 18 3))
(.leaf 0 0))))))))
(.fork .b 11
(.fork .f 17
(.leaf 15 3)
(.fork .e 17
(.fork .b 5
(.fork .f 20
(.leaf 15 3)
(.leaf 0 0))
(.fork .a 5
(.fork .f 20
(.leaf 15 3)
(.fork .e 14
(.fork .b 8
(.fork .a 2
(.fork .f 22
(.leaf 13 2)
(.fork .e 13
(.leaf 13 1)
(.leaf 21 3)))
(.leaf 12 3))
(.leaf 14 2))
(.fork .d 14
(.fork .b 8
(.fork .a 2
(.leaf 21 3)
(.leaf 12 3))
(.leaf 14 2))
(.leaf 17 2))))
(.fork .f 20
(.leaf 15 3)
(.fork .e 14
(.leaf 9 3)
(.fork .d 14
(.leaf 9 3)
(.leaf 17 2))))))
(.fork .d 17
(.fork .b 5
(.fork .f 20
(.leaf 15 3)
(.leaf 0 0))
(.fork .a 5
(.fork .f 20
(.leaf 15 3)
(.leaf 0 0))
(.fork .f 20
(.leaf 15 3)
(.fork .e 20
(.fork .d 14
(.leaf 9 3)
(.leaf 17 2))
(.fork .d 14
(.leaf 9 3)
(.leaf 21 3))))))
(.leaf 21 3))))
(.fork .a 11
(.fork .f 17
(.leaf 15 3)
(.fork .e 17
(.leaf 15 3)
(.fork .d 17
(.fork .a 5
(.fork .f 20
(.leaf 15 3)
(.leaf 0 0))
(.fork .f 20
(.leaf 15 3)
(.fork .e 20
(.leaf 15 3)
(.fork .d 14
(.fork .a 8
(.fork .f 22
(.leaf 13 2)
(.fork .e 22
(.leaf 13 2)
(.fork .d 13
(.leaf 13 1)
(.leaf 21 3))))
(.leaf 14 2))
(.leaf 21 3)))))
(.leaf 21 3))))
(.fork .f 17
(.leaf 15 3)
(.fork .e 17
(.leaf 15 3)
(.fork .d 17
(.leaf 15 3)
(.leaf 21 3))))))))))
set_option maxHeartbeats 4000000
set_option maxRecDepth 8192
theorem witness : check tree low high = true := by decide +kernel
theorem sevenDirections (x : Six) (s : sorted x) (h : x.f < 24) : target x := by
  apply sound s tree _ _ witness
  · simp only [low, sub]; omega
  · simp only [high, sub, sorted] at *; omega
#print axioms witness
#print axioms sound
#print axioms sevenDirections
end BH.Circle

