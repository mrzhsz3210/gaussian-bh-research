import Init

/- Arbitrary-dimensional path lemma on the grid t = i/m.
   W r = D/r, hence both the integral and all costs use scale m*D. -/
namespace BH.Jumps
open Classical
noncomputable section

def S (f : Nat → Nat) : Nat → Nat
  | 0 => 0
  | n+1 => S f n + f (n+1)

theorem Sle {f g : Nat → Nat} {n : Nat}
    (h : ∀ i, 1 ≤ i → i ≤ n → f i ≤ g i) : S f n ≤ S g n := by
  induction n with
  | zero => simp [S]
  | succ n ih =>
    exact Nat.add_le_add (ih fun i a b => h i a (by omega)) (h _ (by omega) (by omega))

theorem Sdiff {f g : Nat → Nat} {n j : Nat} (a : 1 ≤ j) (b : j ≤ n)
    (h : ∀ i, i ≠ j → f i = g i) : S f n + g j = S g n + f j := by
  induction n with
  | zero => omega
  | succ n ih =>
    simp only [S]
    by_cases e : j = n+1
    · have q : S f n = S g n :=
        Nat.le_antisymm (Sle fun i _ p => Nat.le_of_eq (h i (by omega)))
          (Sle fun i _ p => Nat.le_of_eq (h i (by omega)).symm)
      subst j; omega
    · have t := ih (by omega)
      have r := h (n+1) (by omega)
      omega

theorem cut {f : Nat → Nat} {H T : Nat} (a : T ≤ H)
    (h : ∀ i, T < i → i ≤ H → f i = 0) : S f H = S f T := by
  induction H with
  | zero => simp [show T = 0 by omega]
  | succ n ih =>
    by_cases e : T = n+1
    · rw [e]
    · rw [S, h _ (by omega) (by omega), Nat.add_zero]
      exact ih (by omega) fun i l r => h i l (by omega)

theorem extend {f : Nat → Nat} {T H : Nat} (a : T ≤ H) : S f T ≤ S f H := by
  induction H with
  | zero => simp [show T = 0 by omega]
  | succ n ih =>
    by_cases e : T = n+1
    · simp [e]
    · rw [S]
      have := ih (by omega)
      omega

theorem cap {f g : Nat → Nat} {N w c B : Nat} (h : ∀ i, 1 ≤ i → i ≤ N →
    f i ≤ g i ∨ (f i ≤ g i + w ∧ B ≤ (i-1)*w+c)) :
    S f N ≤ S g N + (N*w+c-B) := by
  induction N with
  | zero => simp [S]
  | succ n ih =>
    have a := ih fun i l r => h i l (by omega)
    have b := h (n+1) (by omega) (by omega)
    simp only [S, Nat.succ_mul, Nat.add_sub_cancel] at *
    omega

theorem two {f : Nat → Nat} {N U w D : Nat}
    (a : ∀ i, 1 ≤ i → i ≤ N → f i ≤ D)
    (b : ∀ i, U < i → i ≤ N → f i ≤ w) :
    S f N ≤ min U N * D + (N-U)*w := by
  induction N with
  | zero => simp [S]
  | succ n ih =>
    have v := ih (fun i l r => a i l (by omega)) (fun i l r => b i l (by omega))
    rw [S]
    by_cases e : n+1 ≤ U
    · have t := a (n+1) (by omega) (by omega)
      rw [Nat.min_eq_right (by omega), Nat.sub_eq_zero_of_le (by omega),
          Nat.zero_mul] at v
      rw [Nat.min_eq_right e, Nat.succ_mul]
      omega
    · have t := b (n+1) (by omega) (by omega)
      rw [Nat.min_eq_left (by omega)] at v
      rw [Nat.min_eq_left (by omega), show n+1-U=n-U+1 by omega, Nat.succ_mul]
      omega

def last (P : Nat → Prop) : Nat → Nat
  | 0 => 0
  | n+1 => if P (n+1) then n+1 else last P n

theorem last_ok (P : Nat → Prop) (n : Nat) :
    last P n ≤ n ∧ (last P n = 0 ∨ P (last P n)) ∧
    ∀ i, i ≤ n → P i → i ≤ last P n := by
  induction n with
  | zero => simp [last]
  | succ n ih =>
    rw [last]
    split
    · exact ⟨by omega, Or.inr (by assumption), fun _ h _ => h⟩
    · refine ⟨by omega, ih.2.1, ?_⟩
      intro i a b
      have ne : i ≠ n+1 := by intro e; subst i; contradiction
      exact ih.2.2 i (by omega) b

/- The forced anchor and all falling companions are in `fall`.
   The n rising companions enter rank r after row u j r.
   The budget inequality only needs the upper bound for each rank.
   It holds when fee j = m*D times the largest tent value. -/
structure Data where
  K : Nat
  n : Nat
  m : Nat
  D : Nat
  W : Nat → Nat
  fee : Nat → Nat
  fall : Nat → Nat → Nat
  u : Nat → Nat → Nat
  rows : 1 ≤ m
  ranks : 1 ≤ K
  anchor : ∀ i, 1 ≤ fall i 1
  dec : ∀ i t r, i ≤ t → fall t r ≤ fall i r
  nested : ∀ j l r, l ≤ r → u j r ≤ u j l
  den : ∀ r, 1 ≤ r → r ≤ K → (m*r)*W r = m*D
  weights : ∀ r l, 1 ≤ r → r ≤ l → l ≤ K → W l ≤ W r
  unit : W 1 = D
  budget : ∀ j r, 1 ≤ j → j ≤ n → 1 ≤ r → r ≤ K →
    min m (u j r)*D ≤ fee j + u j r * W r

/- A mask controls late entries only. Turning a coordinate off
   preserves all ranks that the coordinate has entered by t = 1. -/
abbrev Mask := Nat → Bool
def noneOn : Mask := fun _ => false
def allOn : Mask := fun _ => true
def drop (A : Mask) (j : Nat) : Mask := fun i => if i=j then false else A i

variable (p : Data)

def active (A : Mask) (i r j : Nat) : Prop :=
  p.u j r < i ∧ (p.u j r ≤ p.m ∨ A j = true)
def count (A : Mask) (i r : Nat) :=
  p.fall i r + S (fun j => if active p A i r j then 1 else 0) p.n
def rank (A : Mask) (i : Nat) := last (fun r => r ≤ count p A i r) p.K
def row (A : Mask) (i : Nat) :=
  if i ≤ p.m * rank p A i then p.W (rank p A i) else 0
def value (A : Mask) := S (row p A) (p.m*p.K)

theorem rank_ok (A : Mask) (i : Nat) :
    1 ≤ rank p A i ∧ rank p A i ≤ p.K ∧ rank p A i ≤ count p A i (rank p A i) ∧
    ∀ r, r ≤ p.K → r ≤ count p A i r → r ≤ rank p A i := by
  obtain ⟨b,c,e⟩ := last_ok (fun r => r ≤ count p A i r) p.K
  have a := e 1 p.ranks (by unfold count; have := p.anchor i; omega)
  exact ⟨a,b,c.resolve_left (by omega),e⟩

theorem feasible (A B : Mask) (i t r : Nat) (e : i ≤ t)
    (z : rank p A t = r)
    (h : ∀ j, 1 ≤ j → j ≤ p.n → active p A t r j → active p B i r j) :
    r ≤ rank p B i := by
  subst r
  obtain ⟨_,b,c,_⟩ := rank_ok p A t
  refine (rank_ok p B i).2.2.2 _ b (Nat.le_trans c (Nat.add_le_add (p.dec i t _ e) ?_))
  apply Sle
  intro j a d
  have := h j a d
  split <;> split <;> first | omega | grind

theorem floorRank (A : Mask) (i : Nat) : rank p noneOn i ≤ rank p A i := by
  apply feasible p noneOn A i i _ (by omega) rfl
  simp [active,noneOn]
  grind

structure End (A : Mask) (T r : Nat) : Prop where
  start : p.m ≤ T
  inside : T ≤ p.m*p.K
  accept : T ≤ p.m*r
  atEnd : rank p A T = r
  final : ∀ i, i ≤ p.m*p.K → i ≤ p.m * rank p A i → i ≤ T

theorem terminal (A : Mask) : ∃ T r, End p A T r := by
  let P := fun i => i ≤ p.m * rank p A i
  let T := last P (p.m*p.K)
  obtain ⟨b,c,e⟩ := last_ok P (p.m*p.K)
  have a := e p.m (Nat.le_mul_of_pos_right p.m p.ranks)
    (Nat.le_mul_of_pos_right p.m (rank_ok p A p.m).1)
  exact ⟨T,_,a,b,c.resolve_left (by have := p.rows; omega),rfl,e⟩

theorem truncate {A T r} (h : End p A T r) : value p A = S (row p A) T := by
  apply cut h.inside
  intro i a b
  exact ite_eq_right (fun c => Nat.not_lt.mpr (h.final i b c) a)

structure Pick (A : Mask) (T r j U : Nat) : Prop where
  top : U < T
  source : (j=0 ∧ U=0) ∨
    (1 ≤ j ∧ j ≤ p.n ∧ active p A T r j ∧ U=p.u j r)
  highest : ∀ z, 1 ≤ z → z ≤ p.n → active p A T r z → p.u z r ≤ U

/- Select a companion entering last at the terminal rank.
   Index zero is a sentinel when there is no positive entrance time. -/
theorem choose {A T r} (h : End p A T r) : ∃ j U, Pick p A T r j U := by
  let P := fun v => ∃ j, 1 ≤ j ∧ j ≤ p.n ∧ active p A T r j ∧ v=p.u j r
  let U := last P T
  obtain ⟨_,c,e⟩ := last_ok P T
  have high : ∀ z, 1 ≤ z → z ≤ p.n → active p A T r z → p.u z r ≤ U := by
    intro z a b d
    exact e _ (Nat.le_of_lt d.1) ⟨z,a,b,d,rfl⟩
  rcases c with z | ⟨j,a,b,d,l⟩
  · have act : 0 < T := Nat.lt_of_lt_of_le p.rows h.start
    exact ⟨0,U,by unfold U; omega,Or.inl ⟨rfl,z⟩,high⟩
  · exact ⟨j,U,by unfold U; rw [l]; exact d.1,Or.inr ⟨a,b,d,l⟩,high⟩

theorem high_rank {A T r j U} (h : End p A T r) (w : Pick p A T r j U)
    {i} (a : U < i) (b : i ≤ T) : r ≤ rank p A i := by
  apply feasible p A A i T r b h.atEnd
  exact fun z l s d => ⟨Nat.lt_of_le_of_lt (w.highest z l s d) a,d.2⟩

theorem brank {A T r} (h : End p A T r) : 1 ≤ r ∧ r ≤ p.K := by
  rw [← h.atEnd]
  exact ⟨(rank_ok p A T).1,(rank_ok p A T).2.1⟩

theorem initial {T r} (h : End p noneOn T r) {i} (b : i ≤ T) :
    i ≤ p.m * rank p noneOn i := by
  by_cases s : i ≤ p.m
  · exact Nat.le_trans s (Nat.le_mul_of_pos_right p.m (rank_ok p noneOn i).1)
  · have e : r ≤ rank p noneOn i := by
      apply feasible p noneOn noneOn i T r b h.atEnd
      simp [active,noneOn]
      grind
    exact Nat.le_trans b (Nat.le_trans h.accept (Nat.mul_le_mul_left p.m e))

theorem baseline {T r j U} (h : End p noneOn T r) (w : Pick p noneOn T r j U) :
    value p noneOn ≤ T*p.W r + (if j=0 then 0 else p.fee j) := by
  obtain ⟨a,b⟩ := brank p h
  have f : ∀ i, 1 ≤ i → i ≤ T → row p noneOn i ≤ p.D := by
    intro i _ d
    obtain ⟨l,s,_⟩ := rank_ok p noneOn i
    rw [row,ite_eq_left (initial p h d),← p.unit]
    exact p.weights 1 _ (by omega) l s
  have g : ∀ i, U < i → i ≤ T → row p noneOn i ≤ p.W r := by
    intro i l s
    rw [row,ite_eq_left (initial p h s)]
    exact p.weights _ _ a (high_rank p h w l s) (rank_ok p noneOn i).2.1
  have t := two f g
  have v := w.top
  rw [Nat.min_eq_left (by omega), Nat.sub_mul] at t
  have zz := Nat.mul_le_mul_right (p.W r) (Nat.le_of_lt v)
  rw [truncate p h]
  rcases w.source with ⟨hj,hu⟩ | ⟨l,s,c,d⟩
  · subst j U
    simp at t ⊢
    exact t
  · have z := p.budget j r l s a b
    have g' : p.u j r ≤ p.m := by simpa [noneOn] using c.2
    rw [Nat.min_eq_right g',←d] at z
    rw [ite_eq_right (show j≠0 by omega)]
    omega


theorem useful {A B : Mask} {i} (smaller : rank p B i ≤ rank p A i) (e : row p B i < row p A i) :
    i ≤ p.m * rank p A i ∧ p.m * rank p B i < i ∧ rank p B i < rank p A i := by
  have a := (rank_ok p B i).1
  have b := (rank_ok p A i).2.1
  have h : rank p B i ≤ rank p A i → p.W (rank p A i) ≤ p.W (rank p B i) :=
    fun d => p.weights _ _ a d b
  have m : rank p A i ≤ rank p B i →
      p.m * rank p A i ≤ p.m * rank p B i := Nat.mul_le_mul_left _
  unfold row at e
  split at e <;> split at e <;> omega

theorem dropped {A i j} (e : rank p (drop A j) i < rank p A i) :
    p.m < p.u j (rank p A i) ∧ p.u j (rank p A i) < i := by
  apply Classical.byContradiction
  intro bad
  apply Nat.not_le.mpr e
  apply feasible p A (drop A j) i i _ (by omega) rfl
  intro z _ _ d
  by_cases g : z=j
  · subst z
    exact ⟨d.1,Or.inl (by have := d.1; omega)⟩
  · simpa [active,drop,g] using d

/- Pointwise losses after one deletion have bounded height and
   can only occur sufficiently late and after all baseline acceptances. -/
theorem loss {t b T r j U A} (h : End p A T r) (w : Pick p A T r j U)
    (base : End p noneOn t b)
    (a : 1 ≤ j) (d : j ≤ p.n) (z : U=p.u j r)
    {i} (v : i ≤ T) (e : row p (drop A j) i < row p A i) :
    row p A i ≤ p.W r ∧ p.m*p.D ≤ (i-1)*p.W r + p.fee j ∧ t ≤ i-1 := by
  have smaller : rank p (drop A j) i ≤ rank p A i := by
    apply feasible p (drop A j) A i i _ (by omega) rfl
    simp [active,drop]
    grind
  obtain ⟨_,m,g⟩ := useful p smaller e
  obtain ⟨s,l⟩ := dropped p g
  have e1 : r ≤ rank p A i := by
    by_cases q : U < i
    · exact high_rank p h w q v
    · have temp : rank p A i ≤ r → p.u j r ≤ p.u j (rank p A i) :=
        p.nested j _ _
      omega
  obtain ⟨a1,b1,_⟩ := rank_ok p A i
  have e2 := p.weights _ _ (brank p h).1 e1 b1
  have cost := p.budget j _ a d a1 b1
  rw [Nat.min_eq_left (by omega)] at cost
  have diff := Nat.mul_le_mul (show p.u j (rank p A i) ≤ i-1 by omega) e2
  refine ⟨by unfold row; split <;> omega, by omega, ?_⟩
  by_cases hi : i ≤ t
  · have z1 := initial p base hi
    have z2 := Nat.mul_le_mul_left p.m (floorRank p (drop A j) i)
    omega
  · omega

theorem step {t b T r A} (base : End p noneOn t b)
    (h : End p A T r) (hi : t < T)
    (credit : Nat → Nat)
    (good : ∀ j r, 1 ≤ j → j ≤ p.n → p.m < p.u j r → 1 ≤ r → r ≤ p.K →
       p.fee j ≤ credit j ∨ p.m*p.D ≤ t*p.W r + credit j) :
    ∃ j, 1 ≤ j ∧ j ≤ p.n ∧ A j=true ∧ value p A ≤ value p (drop A j) + credit j := by
  obtain ⟨j,U,w⟩ := choose p h
  have late : p.m < U := by
    apply Nat.lt_of_not_ge
    intro bad
    have ab : r ≤ rank p noneOn T := by
      apply feasible p A noneOn T T r (by omega) h.atEnd
      intro z l s d
      exact ⟨d.1,Or.inl (Nat.le_trans (w.highest z l s d) bad)⟩
    have fin := base.final T h.inside (Nat.le_trans h.accept (Nat.mul_le_mul_left p.m ab))
    omega
  rcases w.source with ⟨_,e0⟩ | ⟨a,d,c,z⟩
  · omega
  · have activej : A j=true := c.2.resolve_left (by omega)
    refine ⟨j,a,d,activej,?_⟩
    have rpos := (brank p h).1
    have rle := (brank p h).2
    have bound := good j r a d (by omega) rpos rle
    have sum : S (row p A) T ≤ S (row p (drop A j)) T +
        (T*p.W r + credit j - p.m*p.D) := by
      apply cap
      intro i _ v
      by_cases e : row p (drop A j) i < row p A i
      · obtain ⟨e1,e2,e3⟩ := loss p h w base a d z v e
        have m := Nat.mul_le_mul_right (p.W r) e3
        right; omega
      · left; omega
    have m := Nat.mul_le_mul_right (p.W r) h.accept
    rw [p.den r rpos rle] at m
    have more := extend (f:=row p (drop A j)) h.inside
    rw [truncate p h, value]
    omega

def wallet (A : Mask) (f : Nat → Nat) (j : Nat) := if A j then f j else 0

theorem debit {A : Mask} (f : Nat → Nat) {j} (a : 1 ≤ j) (d : j ≤ p.n) (c : A j=true) :
    S (wallet (drop A j) f) p.n + f j = S (wallet A f) p.n := by
  have e := Sdiff (f:=wallet (drop A j) f) (g:=wallet A f) a d
    (fun i h => by simp [wallet,drop,h])
  simpa [wallet,drop,c] using e

/- Each recursive call turns off one mask bit. The exceptional fee
   in the baseline can be replaced by unused baseline capacity. -/
theorem total {t b} (base : End p noneOn t b)
    (credit : Nat → Nat)
    (good : ∀ j r, 1 ≤ j → j ≤ p.n → p.m < p.u j r → 1 ≤ r → r ≤ p.K →
       p.fee j ≤ credit j ∨ p.m*p.D ≤ t*p.W r + credit j)
    (A : Mask) : value p A ≤ value p noneOn + S (wallet A credit) p.n := by
  obtain ⟨T,r,h⟩ := terminal p A
  by_cases hi : t < T
  · obtain ⟨j,a,d,c,v⟩ := step p base h hi credit good
    have funds := debit p credit a d c
    have prev := total base credit good (drop A j)
    omega
  · have noGain : value p A ≤ value p noneOn := by
      unfold value
      apply Sle
      intro i _ l
      by_cases e : row p noneOn i < row p A i
      · obtain ⟨s,z,_⟩ := useful p (floorRank p A i) e
        have endrow := h.final i l s
        have baseHit := initial p base (by omega : i ≤ t)
        omega
      · omega
    omega
termination_by S (wallet A (fun _ => 1)) p.n
decreasing_by
  have less := debit p (fun _ => 1) a d c
  omega

theorem walletFull (f : Nat → Nat) : wallet allOn f = f := by
  funext i
  simp [wallet,allOn]

theorem path : value p allOn ≤ p.m*p.D + S p.fee p.n := by
  obtain ⟨t,b,h⟩ := terminal p noneOn
  obtain ⟨j,U,w⟩ := choose p h
  have st := baseline p h w
  have den := Nat.mul_le_mul_right (p.W b) h.accept
  rw [p.den b (brank p h).1 (brank p h).2] at den
  rcases w.source with ⟨hj,_⟩ | ⟨l,s,c,_⟩
  · have pay := total p h p.fee (fun _ _ _ _ _ _ _ => Or.inl (by omega)) allOn
    rw [walletFull] at pay
    simp [hj] at st
    omega
  · let credit := fun z => if z=j then p.m*p.D-t*p.W b else p.fee z
    have sub := Sdiff (f:=credit) (g:=p.fee) l s (fun i e => by simp [credit,e])
    have pay : value p allOn ≤ value p noneOn + S credit p.n := by
      suffices g : ∀ z r, 1 ≤ z → z ≤ p.n → p.m < p.u z r → 1 ≤ r → r ≤ p.K →
          p.fee z ≤ credit z ∨ p.m*p.D ≤ t*p.W r + credit z by
        simpa [walletFull] using total p h credit g allOn
      intro z r _ _ late pos _
      by_cases same : z=j
      · subst z
        have u : p.u j b ≤ p.m := by simpa [noneOn] using c.2
        have rb : r ≤ b := by
          by_cases q : b ≤ r
          · have := p.nested j b r q
            omega
          · omega
        have comp := Nat.mul_le_mul_left t (p.weights r b pos rb (brank p h).2)
        right
        simp [credit]
        omega
      · left; simp [credit,same]
    rw [show credit j=p.m*p.D-t*p.W b by simp [credit]] at sub
    rw [ite_eq_right (show j≠0 by omega)] at st
    omega

#print axioms baseline
#print axioms step
#print axioms total
#print axioms path
end
end BH.Jumps

