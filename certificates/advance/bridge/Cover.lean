import Init

namespace BH.Cover

/- Edge labels (12,13,14,23,24,34) = (a,b,c,d,e,f).
   A label is the ceiling of the angle in units of pi / 32.
   The endpoints of a shortest edge have already been named 1 and 2. -/
def small (a b c d e f : Nat) : Prop :=
  (b ≤ 5 ∧ d ≤ 5) ∨ (c ≤ 5 ∧ e ≤ 5) ∨
  f ≤ 5 ∨ (b ≤ 5 ∧ e ≤ 5) ∨ (c ≤ 5 ∧ d ≤ 5) ∨
  (a ≤ 2 ∧ 5 < f ∧ 3 < b ∧ 3 < c ∧ 3 < d ∧ 3 < e ∧ (5 < b ∨ 5 < d) ∧ (5 < c ∨ 5 < e)) ∨
  (2 < a ∧ 5 < b ∧ 5 < c ∧ 5 < d ∧ 5 < e ∧ 5 < f) ∨
  (2 < a ∧ (b ≤ 5 ∨ c ≤ 5) ∧ 5 < d ∧ 5 < e ∧ 5 < f) ∨
  (2 < a ∧ (d ≤ 5 ∨ e ≤ 5) ∧ 5 < b ∧ 5 < c ∧ 5 < f)

theorem small_cover (a b c d e f : Nat) (ha : a ≤ 4)
    (t₁ : b ≤ a + d) (t₂ : d ≤ a + b) (t₃ : c ≤ a + e) (t₄ : e ≤ a + c) :
    small a b c d e f := by
  unfold small
  omega

def large (a b c d e f : Nat) : Prop :=
  7 < a ∨
  (a ≤ 7 ∧ 7 < b ∧ 7 < c ∧ 7 < d ∧ 7 < e ∧ 7 < f) ∨
  (a ≤ 7 ∧ (b ≤ 7 ∨ c ≤ 7 ∨ f ≤ 7) ∧ (d ≤ 7 ∨ e ≤ 7 ∨ f ≤ 7)) ∨
  (a ≤ 7 ∧ (b ≤ 7 ∨ c ≤ 7) ∧ 7 < d ∧ 7 < e ∧ 7 < f) ∨
  (a ≤ 7 ∧ (d ≤ 7 ∨ e ≤ 7) ∧ 7 < b ∧ 7 < c ∧ 7 < f)

theorem large_cover (a b c d e f : Nat) : large a b c d e f := by
  unfold large
  omega

theorem cover (a b c d e f : Nat)
    (t₁ : b ≤ a + d) (t₂ : d ≤ a + b) (t₃ : c ≤ a + e) (t₄ : e ≤ a + c) :
    (a ≤ 4 ∧ small a b c d e f) ∨ (4 < a ∧ large a b c d e f) := by
  by_cases h : a ≤ 4
  · exact .inl ⟨h, small_cover a b c d e f h t₁ t₂ t₃ t₄⟩
  · exact .inr ⟨by omega, large_cover a b c d e f⟩

#print axioms small_cover
#print axioms large_cover
#print axioms cover
end BH.Cover
