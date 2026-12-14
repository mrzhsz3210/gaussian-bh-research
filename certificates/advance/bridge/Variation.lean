import BH

namespace BH.Variation

private theorem count_append (r : Nat) (p q : List Nat) :
    count r (p ++ q) = count r p + count r q := by
  induction p with
  | nil => simp [count]
  | cons b p ih => simp only [List.cons_append, count, ih, Nat.add_assoc]

/-- At an effective rank k, changing the tagged bin makes it pass at k. -/
theorem enter (K x y : Nat) (p : List Nat)
    (h : rank K (x :: p) < rank K (y :: p)) :
    y ≤ rank K (y :: p) ∧ rank K (y :: p) < x := by
  have hy := rank_hits K (y :: p)
  have hx : count (rank K (y :: p)) (x :: p) < rank K (y :: p) := by
    apply Nat.lt_of_not_ge
    intro hi
    exact Nat.not_le_of_lt h (rank_max _ (rank_le K (y :: p)) hi)
  generalize rank K (y :: p) = k at *
  simp only [count] at hx hy
  split at hx <;> split at hy <;> omega

/-- For two effective ranks, p and q are the ordinary neighbours and e and f
    the exceptional ones.  At the larger test rank more exceptional bins pass.
    The comparison on p,q is supplied by the Gaussian residual coupling. -/
theorem order (K k l x y : Nat) (p q e f : List Nat)
    (rk : rank K (x :: (p ++ e)) = k)
    (rl : rank K (y :: (q ++ f)) = l)
    (h : k < l) (hx : x ≤ k)
    (mon : count l q ≤ count l p) : count k e < count l f := by
  have top := rank_le K (y :: (q ++ f))
  have hit := rank_hits K (y :: (q ++ f))
  rw [rl] at top hit
  have miss : count l (x :: (p ++ e)) < l := by
    apply Nat.lt_of_not_ge
    intro hl
    have := rank_max _ top hl
    omega
  have grow := count_mono (Nat.le_of_lt h) e
  simp only [count, count_append] at hit miss
  split at hit <;> split at miss <;> omega

/-- Number of effective ranks when their exceptional counts lie in [a,b]. -/
theorem slots (xs : List Nat) (f : Nat → Nat) (a b : Nat)
    (sorted : xs.Pairwise (· < ·))
    (inc : ∀ i ∈ xs, ∀ j ∈ xs, i < j → f i < f j)
    (ran : ∀ i ∈ xs, a ≤ f i ∧ f i ≤ b) :
    xs.length ≤ b + 1 - a := by
  induction xs generalizing a with
  | nil => simp
  | cons i xs ih =>
    rw [List.pairwise_cons] at sorted
    obtain ⟨lo,hi⟩ := ran i (by simp)
    have shorter := ih (f i + 1) sorted.2
      (fun j hj k hk => inc j (List.mem_cons_of_mem i hj) k (List.mem_cons_of_mem i hk))
      (fun j hj => ⟨inc i (by simp) j (List.mem_cons_of_mem i hj) (sorted.1 j hj),
        (ran j (List.mem_cons_of_mem i hj)).2⟩)
    simp only [List.length_cons]
    omega

/-- The chord bounding the gain for n truths, m alternatives, N negative
    neighbours and M of these passing the last threshold. -/
theorem chord (n m N M : Nat) (h : M ≤ N) (t : N ≤ n) :
    (M+m+1)*(n-N+M) ≤ (m+1)*(n-N)+(n+m+1)*M := by
  have hm := Nat.mul_le_mul_left M (show n-N+M ≤ n by omega)
  rw [show M+m+1 = M+(m+1) by omega, Nat.add_mul M, Nat.mul_add (m+1),
      show n+m+1 = n+(m+1) by omega, Nat.add_mul n, Nat.mul_comm n M]
  omega

end BH.Variation

#print axioms BH.Variation.enter
#print axioms BH.Variation.order
#print axioms BH.Variation.slots
#print axioms BH.Variation.chord

