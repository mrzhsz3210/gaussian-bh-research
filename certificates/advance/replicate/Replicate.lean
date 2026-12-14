import BH

namespace BH.Replicate

/-- The selected coordinate has K-2m copies, the others m each. -/
def replica (K m a b c : Nat) : List Nat :=
  List.replicate (K - 2*m) a ++ List.replicate m b ++ List.replicate m c

def win (K m a b c : Nat) : Nat :=
  if 0 < rank K (replica K m a b c) then 1 else 0

theorem length_replica (K m a b c : Nat) (hm : 3*m ≤ K) :
    (replica K m a b c).length = K := by
  simp [replica]
  omega

/-- The all-null FDP in the replicated experiment is exactly the crossing indicator. -/
theorem all_null (K m a b c : Nat) (hm : 3*m ≤ K) :
    let v := replica K m a b c
    let r := rank K v
    count r v = max r 1 * win K m a b c := by
  simp only [win,rank_equal_count K (replica K m a b c)
    (Nat.le_of_eq (length_replica K m a b c hm))]
  split <;> simp <;> omega

theorem append_count (r : Nat) (xs ys : List Nat) :
    count r (xs ++ ys) = count r xs + count r ys := by
  induction xs with
  | nil => simp [count]
  | cons a xs ih => simp [count, ih, Nat.add_assoc]

theorem repeat_count (r a n : Nat) :
    count r (List.replicate n a) = if a ≤ r then n else 0 := by
  induction n with
  | zero => simp [count]
  | succ n ih =>
    rw [List.replicate_succ, count, ih]
    split <;> omega

theorem copy_count (r K m a b c : Nat) (hm : 3*m ≤ K) :
    count r (replica K m a b c) =
      m * count r [a,b,c] + (if a ≤ r then K-3*m else 0) := by
  simp only [replica, append_count, repeat_count, count, Nat.mul_add]
  by_cases ha : a ≤ r <;> by_cases hb : b ≤ r <;> by_cases hc : c ≤ r <;>
    simp [ha,hb,hc] <;> omega

def mark (r n : Nat) : Nat := if 0 < r ∧ r ≤ n then 1 else 0

def votes (K m r j : Nat) : Nat :=
  j * mark r (m*j + (K - 3*m)) + (3-j) * mark r (m*j)

theorem quota (K r j : Nat) (hk : 7 ≤ K) (hj : j ≤ 3)
    (hr : j ≤ r) (ha : r ≤ j + (K-3)) :
    12*j ≤ max r 1 * (3*votes K 1 r j + votes K 2 r j) := by
  have t : j = 0 ∨ j = 1 ∨ j = 2 ∨ j = 3 := by omega
  rcases t with h|h|h|h <;> subst j <;> simp only [votes, mark] <;>
    (repeat' split) <;> omega

theorem cycle_count (r a b c : Nat) :
    count r [b,c,a] = count r [a,b,c] := by
  simp only [count]
  omega

theorem one_win (K m r j a b c : Nat) (hm : 3*m ≤ K) (hr : r ≤ K)
    (hj : count r [a,b,c] = j) :
    (if a ≤ r then mark r (m*j + (K - 3*m)) else mark r (m*j)) ≤ win K m a b c := by
  have h : mark r (count r (replica K m a b c)) ≤ win K m a b c := by
    unfold mark win
    split
    · rename_i hit
      have u := rank_max _ hr hit.2
      split <;> omega
    · omega
  rw [copy_count r K m a b c hm, hj] at h
  split <;> rename_i ha <;> simpa [ha] using h

theorem all_three (K m r j a b c : Nat) (hm : 3*m ≤ K) (hr : r ≤ K)
    (hj : count r [a,b,c] = j) :
    votes K m r j ≤ win K m a b c + win K m b c a + win K m c a b := by
  have A := one_win K m r j a b c hm hr hj
  have hb := (cycle_count r a b c).trans hj
  have B := one_win K m r j b c a hm hr hb
  have C := one_win K m r j c a b hm hr ((cycle_count r b c a).trans hb)
  apply Nat.le_trans _ (Nat.add_le_add (Nat.add_le_add A B) C)
  unfold votes
  generalize mark r (m*j + (K - 3*m)) = u
  generalize mark r (m*j) = v
  subst j
  simp only [count]
  by_cases ax : a ≤ r <;> by_cases bx : b ≤ r <;> by_cases cx : c ≤ r <;>
    simp [ax,bx,cx] <;> omega

/-- The last crossing is computed from three true bins and the remaining bins.
    No statistical assumption on the remaining bins is needed. -/
structure Sample (K : Nat) where
  a : Nat
  b : Nat
  c : Nat
  rest : List Nat
  size : rest.length + 3 = K

def rejections {K : Nat} (s : Sample K) :=
  rank K ([s.a,s.b,s.c] ++ s.rest)

def numerator {K : Nat} (s : Sample K) :=
  count (rejections s) [s.a,s.b,s.c]

def divisor {K : Nat} (s : Sample K) := max (rejections s) 1

def tally {A : Type} [Add A] (a b c x y z : A) :=
  let h := a + b + c
  h + h + h + (x + y + z)

def lottery {K : Nat} (s : Sample K) : Nat :=
  tally (win K 1 s.a s.b s.c) (win K 1 s.b s.c s.a) (win K 1 s.c s.a s.b)
        (win K 2 s.a s.b s.c) (win K 2 s.b s.c s.a) (win K 2 s.c s.a s.b)

theorem pointwise {K : Nat} (hk : 7 ≤ K) (s : Sample K) :
    12 * numerator s ≤ divisor s * lottery s := by
  let r := rejections s
  let j := numerator s
  have sz := s.size
  have eqn : j + count r s.rest = r := by
    unfold j numerator
    rw [← append_count]
    apply rank_equal_count
    simp
    omega
  have hj : j ≤ 3 := count_length _ [s.a,s.b,s.c]
  have hr : r ≤ K := rank_le _ _
  have hc := count_length r s.rest
  have Q := quota K r j hk hj (by omega) (by omega)
  have W := all_three K 1 r j s.a s.b s.c (by omega) hr rfl
  have V := all_three K 2 r j s.a s.b s.c (by omega) hr rfl
  apply Nat.le_trans Q
  apply Nat.mul_le_mul_left
  simp only [lottery,tally]
  omega

def first {K : Nat} (m : Nat) (s : Sample K) : Nat :=
  divisor s * win K m s.a s.b s.c

def second {K : Nat} (m : Nat) (s : Sample K) : Nat :=
  divisor s * win K m s.b s.c s.a

def third {K : Nat} (m : Nat) (s : Sample K) : Nat :=
  divisor s * win K m s.c s.a s.b

theorem tally_pointwise {K : Nat} (hk : 7 ≤ K) (s : Sample K) :
    tally (numerator s) (numerator s) (numerator s)
          (numerator s) (numerator s) (numerator s) ≤
    tally (first 1 s) (second 1 s) (third 1 s) (first 2 s) (second 2 s) (third 2 s) := by
  have step := pointwise hk s
  simp only [first,second,third,lottery,tally,Nat.mul_add] at *
  omega

section Average

variable {A : Type} [Add A] {K : Nat}

/-- E applied to a natural-valued numerator f stands for the expected value
    of f(s) / divisor(s). Its positivity and additivity are explicit inputs. -/
theorem push_tally (E : (Sample K → Nat) → A)
    (sumE : ∀ f g : Sample K → Nat, E (fun s => f s + g s) = E f + E g)
    (a b c x y z : Sample K → Nat) :
    E (fun s => tally (a s) (b s) (c s) (x s) (y s) (z s)) =
        tally (E a) (E b) (E c) (E x) (E y) (E z) := by
  simp only [tally, sumE]

variable [LE A]

theorem averaged (hk : 7 ≤ K) (E : (Sample K → Nat) → A)
    (sumE : ∀ f g : Sample K → Nat, E (fun s => f s + g s) = E f + E g)
    (monoE : ∀ f g : Sample K → Nat, (∀ s, f s ≤ g s) → E f ≤ E g) :
    tally (E numerator) (E numerator) (E numerator) (E numerator) (E numerator) (E numerator)
      ≤ tally (E (first 1)) (E (second 1)) (E (third 1))
              (E (first 2)) (E (second 2)) (E (third 2)) := by
  rw [← push_tally E sumE, ← push_tally E sumE]
  exact monoE _ _ (tally_pointwise hk)

theorem global_bound (hk : 7 ≤ K) (E : (Sample K → Nat) → A)
    (sumE : ∀ f g : Sample K → Nat, E (fun s => f s + g s) = E f + E g)
    (monoE : ∀ f g : Sample K → Nat, (∀ s, f s ≤ g s) → E f ≤ E g)
    (trans : ∀ {a b c : A}, a ≤ b → b ≤ c → a ≤ c)
    (addmono : ∀ {a b c d : A}, a ≤ b → c ≤ d → a+c ≤ b+d)
    (cancel : ∀ {a b : A}, tally a a a a a a ≤ tally b b b b b b → a ≤ b)
    (S : A) (cap : ∀ m, m = 1 ∨ m = 2 →
      E (first m) ≤ S ∧ E (second m) ≤ S ∧ E (third m) ≤ S) :
    E numerator ≤ S := by
  obtain ⟨a,b,c⟩ := cap 1 (Or.inl rfl)
  obtain ⟨x,y,z⟩ := cap 2 (Or.inr rfl)
  have hi := addmono (addmono a b) c
  have lo := addmono (addmono x y) z
  exact cancel (trans (averaged hk E sumE monoE) (addmono (addmono (addmono hi hi) hi) lo))

end Average

section Finite

variable {K : Nat}

def weighted : List (Sample K × Nat) → (Sample K → Nat) → Nat
  | [], _ => 0
  | (s,w) :: rest, f => w * f s + weighted rest f

theorem weighted_add (xs : List (Sample K × Nat)) (f g : Sample K → Nat) :
    weighted xs (fun s => f s + g s) = weighted xs f + weighted xs g := by
  induction xs with
  | nil => simp [weighted]
  | cons p ps ih =>
    obtain ⟨s,w⟩ := p
    simp only [weighted, Nat.mul_add, ih]
    omega

theorem weighted_mono (xs : List (Sample K × Nat)) (f g : Sample K → Nat)
    (h : ∀ s, f s ≤ g s) : weighted xs f ≤ weighted xs g := by
  induction xs with
  | nil => simp [weighted]
  | cons p ps ih =>
    obtain ⟨s,w⟩ := p
    exact Nat.add_le_add (Nat.mul_le_mul_left w (h s)) ih

/-- Natural sample weights after absorbing the divisor into each weight. -/
theorem finite_bound (hk : 7 ≤ K) (xs : List (Sample K × Nat)) (S : Nat)
    (cap : ∀ m, m = 1 ∨ m = 2 →
      weighted xs (first m) ≤ S ∧ weighted xs (second m) ≤ S ∧ weighted xs (third m) ≤ S) :
    weighted xs numerator ≤ S := by
  apply global_bound hk (weighted xs) (weighted_add xs) (weighted_mono xs)
    Nat.le_trans Nat.add_le_add _ S cap
  intro a b h
  simp only [tally] at h
  omega

end Finite

end BH.Replicate

#print axioms BH.Replicate.length_replica
#print axioms BH.Replicate.all_null
#print axioms BH.Replicate.quota
#print axioms BH.Replicate.all_three
#print axioms BH.Replicate.pointwise
#print axioms BH.Replicate.averaged
#print axioms BH.Replicate.global_bound


#print axioms BH.Replicate.finite_bound

