import Init

/-! Structural lemmas in the six-test, four-null comparison.
    No probabilistic or numerical bound is assumed to be Lean-verified. -/

namespace BH.Four

section Geometry
variable {α : Type} [Lean.Grind.CommRing α]
    [LE α] [LT α] [Std.IsLinearOrder α] [Std.LawfulOrderLT α] [Lean.Grind.OrderedRing α]

/-- All angles here are multiplied by 128. These are the three regions
    already treated by the small-triangle argument. -/
def oldTriangle (a b c : α) : Prop :=
  (a ≤ 12 ∧ b ≤ 12 ∧ c ≤ 12) ∨
  (4 ≤ a ∧ 4 ≤ b ∧ 4 ≤ c ∧ a ≤ 15 ∧ b ≤ 15 ∧ c ≤ 15) ∨
  (6 ≤ a ∧ 6 ≤ b ∧ 6 ≤ c ∧ a ≤ 16 ∧ b ≤ 16 ∧ c ≤ 16)

theorem otherSides (a b c : α) (h : a ≤ b ∧ a ≤ c)
    (tri : b ≤ a+c ∧ c ≤ a+b) (outside : ¬oldTriangle a b c) :
    8 ≤ b ∧ 8 ≤ c ∧ (12 ≤ b ∨ 12 ≤ c) := by
  unfold oldTriangle at outside
  by_cases h₀ : a ≤ 4
  · grind
  by_cases h₁ : a ≤ 6
  · grind
  by_cases h₂ : a ≤ 8
  · grind
  grind

/-- Shortest edge a = 12. Edges b,c join its ends to vertex 3,
    d,e to vertex 4, and f = 34 is opposite to a. -/
theorem cover (a b c d e f : α)
    (mins : a ≤ b ∧ a ≤ c ∧ a ≤ d ∧ a ≤ e ∧ a ≤ f)
    (tri : b ≤ a+c ∧ c ≤ a+b ∧ d ≤ a+e ∧ e ≤ a+d) :
    (16 ≤ a ∧ 16 ≤ b ∧ 16 ≤ c ∧ 16 ≤ d ∧ 16 ≤ e ∧ 16 ≤ f) ∨
    (a ≤ 16 ∧ f ≤ 16) ∨ oldTriangle a b c ∨ oldTriangle a d e ∨
    (a ≤ 16 ∧ 16 ≤ f ∧ 8 ≤ b ∧ 8 ≤ c ∧ 8 ≤ d ∧ 8 ≤ e ∧
      (12 ≤ b ∨ 12 ≤ c) ∧ (12 ≤ d ∨ 12 ≤ e)) := by
  by_cases ha : 16 ≤ a
  · exact .inl (by grind)
  apply Or.inr
  by_cases hf : f ≤ 16
  · exact .inl (by grind)
  apply Or.inr
  by_cases h₁ : oldTriangle a b c
  · exact .inl h₁
  apply Or.inr
  by_cases h₂ : oldTriangle a d e
  · exact .inl h₂
  apply Or.inr
  have hb := otherSides a b c (by grind) (by grind) h₁
  have hd := otherSides a d e (by grind) (by grind) h₂
  grind

/-- Both average comparisons share the following final inequality.
    The premises represent respectively the pointwise bound in expectation,
    the coupling, the true triples, the gates and the Gram lower bound. -/
theorem combine (fdp truePart gatePart anchor reverseTrue reverseGate transfer gram U V : α)
    (h₁ : fdp ≤ truePart + gatePart + anchor)
    (h₂ : anchor ≤ reverseTrue + reverseGate)
    (h₃ : truePart + reverseTrue - transfer < U)
    (h₄ : gatePart + reverseGate + transfer + gram < V)
    (h₅ : 0 ≤ gram) : fdp < U + V := by grind

theorem leftComparison (F G U N δ span : α)
    (h₁ : 5*F ≤ 5*U + 11*δ) (h₂ : 20*N ≤ 20*G + 21*δ)
    (h₃ : δ ≤ span) (h₄ : 4*U + 13*span < 4*N) : F < G := by grind

theorem rightComparison (F G U N δ span : α)
    (h₁ : F ≤ U + 8*δ) (h₂ : 4*N + 3*δ ≤ 4*G)
    (h₃ : δ ≤ span) (h₄ : 4*U + 29*span < 4*N) : F < G := by grind
end Geometry

section Algebra
variable {α : Type} [Lean.Grind.CommRing α]

/-- One coordinate of the weighted residual vectors.
    Summing these identities in an orthonormal basis gives twice the
    sum of the six Gram terms as three times a squared norm. -/
def gram2 (x y : α) := x*x + y*y + 6*x*y

theorem sixEdges (a b c d : α) :
    gram2 a b + gram2 a c + gram2 a d + gram2 b c + gram2 b d + gram2 c d
      = 3 * (a+b+c+d)^2 := by
  unfold gram2
  grind

/-- Coefficient transformation for the reverse crossings, with C₀ = 0. -/
theorem crossing (u v w x y a b c d e f : α) :
    u*(b-2*a) + v*(c-2*b+a) + w*(d-2*c+b) + x*(e-2*d+c) + y*(f-2*e+d) =
    (v-2*u)*a + (u+w-2*v)*b + (v+x-2*w)*c +
    (w+y-2*x)*d + (x-2*y)*e + y*f := by grind

theorem widePrices (a b c d e f : α) :
    (a+b+c) + (a+d+e) + (b+d+f) + (c+e+f) = 2*(a+b+c+d+e+f) := by grind

/-- The four triangular prices are multiplied by two to avoid fractions.
    The P-terms cancel the six gate prices. The J-terms cancel internally. -/
theorem pairedPrices (a b c d e f j k l m : α) :
    (a+b+c-j-k) + (a+d+e-l-m) + (b+d+f+j+l) + (c+e+f+k+m) =
    2*(a+b+c+d+e+f) := by grind

/-- Four times the cost from the two averages of pairs of triples.
    Uppercase letters represent the reverse directions of cross-edges. -/
theorem pairedCosts (a b c d e f B C D E : α) :
    (a+b+c) + (a+d+e) + (B+D+f) + (C+E+f) =
    2*(a+f) + (b+B) + (c+C) + (d+D) + (e+E) := by grind

/-- After the two ranks for one alternative have been combined, the
    within-pair Q values at each vertex are -2 times the cross-edge values. -/
theorem qCancellation (a b c d : α) :
    (-2*a-2*b) + (-2*c-2*d) + (a+c) + (a+d) + (b+c) + (b+d) = 0 := by grind
end Algebra

theorem margin :
    180509 * 1000000000 + 3900 * 3600000 < 50145340 * 3600000 ∧
    180509 * 1000000000 + 3915 * 3600000 < 50145340 * 3600000 := by decide

#print axioms cover
#print axioms combine
#print axioms leftComparison
#print axioms rightComparison
#print axioms sixEdges
#print axioms crossing
#print axioms widePrices
#print axioms pairedPrices
#print axioms pairedCosts
#print axioms qCancellation
#print axioms margin
end BH.Four
