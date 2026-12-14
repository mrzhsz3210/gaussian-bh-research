import Init

/- A dimension-free, finite, pathwise lemma for the two bounds in cone.md.
   Row k is the realization with the anchor set to khU. For each rank l,
   pay only for new companion hits before and including row l. -/
namespace BH.Conditional

def sum1 (n : Nat) (f : Nat → Int) : Int :=
  match n with
  | 0 => 0
  | m+1 => sum1 m f + f (m+1)

def flag (k r : Nat) : Int := if k ≤ r then 1 else 0

def exactHit (r : Nat → Nat) (k : Nat) : Int :=
  if r k = k then 1 else 0

def gain (r : Nat → Nat) (k : Nat) : Int :=
  flag (k+1) (r (k+1)) - flag (k+1) (r k)

theorem step (r : Nat → Nat) (n : Nat) :
    exactHit r n + flag (n+1) (r n) = flag n (r n) := by
  unfold exactHit flag
  split <;> split <;> split <;> omega

theorem telescope (r : Nat → Nat) (n : Nat) :
    sum1 (n+1) (exactHit r) + flag (n+2) (r (n+1)) =
      flag 1 (r 1) + sum1 n (gain r) := by
  induction n with
  | zero =>
    simpa [sum1] using step r 1
  | succ n ih =>
    change (sum1 (n+1) (exactHit r) + exactHit r (n+2)) + flag (n+3) (r (n+2)) =
      flag 1 (r 1) + (sum1 n (gain r) + gain r (n+1))
    have e : exactHit r (n+2) + flag (n+3) (r (n+2)) =
        flag (n+2) (r (n+2)) := step r (n+2)
    have g : gain r (n+1) = flag (n+2) (r (n+2)) -
        flag (n+2) (r (n+1)) := rfl
    omega

theorem total (r : Nat → Nat) (n : Nat) (h : 1 ≤ r 1)
    (b : r (n+1) ≤ n+1) :
    sum1 (n+1) (exactHit r) = 1 + sum1 n (gain r) := by
  have e := telescope r n
  have he : ¬n+2 ≤ r (n+1) := by omega
  simpa [flag, h, he] using e

theorem sum_bound (f g : Nat → Int) (n : Nat)
    (h : ∀ j, 1 ≤ j → j ≤ n → f j ≤ g j) :
    sum1 n f ≤ sum1 n g := by
  induction n with
  | zero => simp [sum1]
  | succ n ih =>
    rw [sum1, sum1]
    have hh := h (n+1) (by omega) (by omega)
    have hprev := ih (fun j a b => h j a (by omega))
    omega

theorem sum_strict (f g : Nat → Int) (n l : Nat) (a : 1 ≤ l) (b : l ≤ n)
    (h : ∀ j, 1 ≤ j → j ≤ n → f j ≤ g j) (s : f l < g l) :
    sum1 n f < sum1 n g := by
  induction n with
  | zero => omega
  | succ n ih =>
    have hprev : ∀ j, 1 ≤ j → j ≤ n → f j ≤ g j :=
      fun j u v => h j u (by omega)
    have hh := h (n+1) (by omega) (by omega)
    rw [sum1, sum1]
    by_cases eq : l = n+1
    · subst l
      have ht := sum_bound f g n hprev
      omega
    · have ht := ih (by omega) hprev
      omega

/- count k l is the number passing rank l in row k. The forced anchor
   contributes one at every positive l. -/
def last (count : Nat → Nat → Nat) (k : Nat) : Nat → Nat
  | 0 => 0
  | l+1 => if l+1 ≤ count k (l+1) then l+1 else last count k l

theorem maximal (count : Nat → Nat → Nat) (k n : Nat) :
    last count k n ≤ n ∧ last count k n ≤ count k (last count k n) ∧
    ∀ l, l ≤ n → l ≤ count k l → l ≤ last count k n := by
  induction n with
  | zero => simp [last]
  | succ n ih =>
    rw [last]
    split
    · exact ⟨Nat.le_refl _, by assumption, fun _ h _ => h⟩
    · refine ⟨by omega, ih.2.1, ?_⟩
      intro l h g
      have e : l ≠ n+1 := by intro t; subst l; contradiction
      exact ih.2.2 l (by omega) g

def rank (count : Nat → Nat → Nat) (n k : Nat) := last count k n

def invoice (n : Nat) (p : Nat → Nat → Int) (k : Nat) : Int :=
  sum1 n (fun l => p (min k l) l)

/- A nondecreasing price p k l covers increases in the passing count.
   A gain in the maximum rank requires an actual new hit at some l≥k+1. -/
theorem gain_bound (count : Nat → Nat → Nat) (p : Nat → Nat → Int) (n k : Nat)
    (mono : ∀ l, 1 ≤ l → l ≤ n → k < l → p k l ≤ p (k+1) l)
    (charge : ∀ l, 1 ≤ l → l ≤ n → k < l → count k l < count (k+1) l →
      p k l < p (k+1) l) :
    gain (rank count n) k ≤ invoice n p (k+1) - invoice n p k := by
  let f := fun j l => p (min j l) l
  have h : ∀ l, 1 ≤ l → l ≤ n → f k l ≤ f (k+1) l := by
    intro l a b
    by_cases h0 : k < l
    · simpa [f, Nat.min_eq_left (show k ≤ l by omega),
        Nat.min_eq_left (show k+1 ≤ l by omega)] using mono l a b h0
    · simp [f, Nat.min_eq_right (show l ≤ k by omega),
        Nat.min_eq_right (show l ≤ k+1 by omega)]
  have hbasic := sum_bound (f k) (f (k+1)) n h
  change gain (rank count n) k ≤ sum1 n (f (k+1)) - sum1 n (f k)
  unfold gain flag rank
  split
  · rename_i hl
    split
    · omega
    · rename_i hprev
      let l := last count (k+1) n
      have hkl : k < l := hl
      obtain ⟨b, hit, _⟩ := maximal count (k+1) n
      have hn : l ≤ n := b
      have lose : count k l < l := by
        apply Nat.lt_of_not_ge
        intro nh
        have := (maximal count k n).2.2 l hn (by omega)
        omega
      have inc : count k l < count (k+1) l := Nat.lt_of_lt_of_le lose hit
      have hs : f k l < f (k+1) l := by
        simpa [f, Nat.min_eq_left (show k ≤ l by omega),
          Nat.min_eq_left (show k+1 ≤ l by omega)] using charge l (by omega) hn hkl inc
      have := sum_strict (f k) (f (k+1)) n l (by omega) hn h hs
      omega
  · split <;> omega

theorem telescoping_bound (r : Nat → Nat) (price : Nat → Int) (n : Nat)
    (h : ∀ k, 1 ≤ k → k ≤ n → gain r k ≤ price (k+1) - price k) :
    sum1 n (gain r) ≤ price (n+1) - price 1 := by
  induction n with
  | zero => simp [sum1]
  | succ n ih =>
    have a := ih (fun k u v => h k u (by omega))
    have b := h (n+1) (by omega) (by omega)
    rw [sum1]
    omega

theorem path (count : Nat → Nat → Nat) (p : Nat → Nat → Int) (n : Nat)
    (forced : 1 ≤ count 1 1)
    (mono : ∀ k l, 1 ≤ k → k < l → l ≤ n+1 → p k l ≤ p (k+1) l)
    (charge : ∀ k l, 1 ≤ k → k < l → l ≤ n+1 → count k l < count (k+1) l →
      p k l < p (k+1) l) :
    sum1 (n+1) (exactHit (rank count (n+1))) ≤
      1 + (invoice (n+1) p (n+1) - invoice (n+1) p 1) := by
  have h := (maximal count 1 (n+1)).2.2 1 (by omega) forced
  have b := (maximal count (n+1) (n+1)).1
  rw [total (rank count (n+1)) n h b]
  have e := telescoping_bound (rank count (n+1)) (invoice (n+1) p) n
      (fun k hk _ => gain_bound count p (n+1) k
        (fun l _ hn hl => mono k l hk hl hn)
        (fun l _ hn hl => charge k l hk hl hn))
  omega

#print axioms step
#print axioms telescope
#print axioms total
#print axioms sum_bound
#print axioms sum_strict
#print axioms maximal
#print axioms gain_bound
#print axioms telescoping_bound
#print axioms path

end BH.Conditional

