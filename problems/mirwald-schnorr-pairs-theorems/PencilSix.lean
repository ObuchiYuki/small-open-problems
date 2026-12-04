import Std

namespace PencilSix

abbrev W := BitVec 6

/-- The mod-two dot product, with the six parity bits written explicitly. -/
def dot (a x : W) : Bool :=
  let z := a &&& x
  z.getLsbD 0 ^^ z.getLsbD 1 ^^ z.getLsbD 2 ^^
    z.getLsbD 3 ^^ z.getLsbD 4 ^^ z.getLsbD 5

theorem dot_add (a x y : W) : dot a (x ^^^ y) = Bool.xor (dot a x) (dot a y) := by
  simp only [dot, BitVec.getLsbD_and, BitVec.getLsbD_xor, Bool.and_xor_distrib_left]
  letI : Std.Commutative Bool.xor := ⟨Bool.xor_comm⟩
  ac_rfl

private abbrev Four := Bool × Bool × Bool × Bool

private def allFour : List Four :=
  [false, true].flatMap fun a =>
  [false, true].flatMap fun b =>
  [false, true].flatMap fun c =>
  [false, true].map fun d => (a, b, c, d)

private theorem mem_allFour (x : Four) : x ∈ allFour := by
  rcases x with ⟨a, b, c, d⟩
  cases a <;> cases b <;> cases c <;> cases d <;> decide

/-- A seventeen-element domain cannot inject into the sixteen Boolean tuples. -/
private theorem collide (f : Fin 17 → Four) : ∃ i j, i ≠ j ∧ f i = f j := by
  classical
  apply Classical.byContradiction
  intro h
  have hinj (i j : Fin 17) (he : f i = f j) : i = j := by
    by_cases hij : i = j
    · exact hij
    · exact False.elim (h ⟨i, j, hij, he⟩)
  have hn : (List.ofFn f).Nodup := by
    rw [List.nodup_iff_pairwise_ne, List.pairwise_iff_getElem]
    intro i j hi hj hij heq
    rw [List.getElem_ofFn, List.getElem_ofFn] at heq
    have e := hinj _ _ heq
    exact (Nat.ne_of_lt hij) (congrArg Fin.val e)
  have hle := hn.length_le_of_subset (l₂ := allFour) (fun {_} _ => mem_allFour _)
  have hl : allFour.length = 16 := by decide
  rw [List.length_ofFn, hl] at hle
  omega

private def input (i : Fin 17) : W := BitVec.ofNat 6 i.val

private theorem input_injective {i j : Fin 17} (h : input i = input j) : i = j := by
  have h' := congrArg BitVec.toNat h
  change i.val % 64 = j.val % 64 at h'
  exact Fin.ext (by
    rw [Nat.mod_eq_of_lt (by omega : i.val < 64),
      Nat.mod_eq_of_lt (by omega : j.val < 64)] at h'
    exact h')

private theorem dot_xor_of_eq (a x y : W) (h : dot a x = dot a y) :
    dot a (x ^^^ y) = false := by
  rw [dot_add, h]
  cases dot a y <;> rfl

theorem commonKernel (a b c d : W) :
    ∃ u : W, u ≠ 0 ∧ dot a u = false ∧ dot b u = false ∧
      dot c u = false ∧ dot d u = false := by
  let f (i : Fin 17) : Four := (dot a (input i), dot b (input i), dot c (input i), dot d (input i))
  obtain ⟨i, j, hne, heq⟩ := collide f
  refine ⟨input i ^^^ input j, ?_, ?_, ?_, ?_, ?_⟩
  · exact fun h => hne (input_injective (BitVec.xor_eq_zero_iff.mp h))
  · exact dot_xor_of_eq _ _ _ (congrArg (fun p : Four => p.1) heq)
  · exact dot_xor_of_eq _ _ _ (congrArg (fun p : Four => p.2.1) heq)
  · exact dot_xor_of_eq _ _ _ (congrArg (fun p : Four => p.2.2.1) heq)
  · exact dot_xor_of_eq _ _ _ (congrArg (fun p : Four => p.2.2.2) heq)

end PencilSix

namespace PencilSix
private theorem shuffle (a b c d : Bool) : ((a ^^ b) ^^ (c ^^ d)) = ((a ^^ c) ^^ (b ^^ d)) := by decide +revert
private theorem zipSix (a b c d e f p q r s t u : Bool) :
    ((a ^^ b ^^ c ^^ d ^^ e ^^ f) ^^ (p ^^ q ^^ r ^^ s ^^ t ^^ u)) =
    ((a ^^ p) ^^ (b ^^ q) ^^ (c ^^ r) ^^ (d ^^ s) ^^ (e ^^ t) ^^ (f ^^ u)) := by
  rw [shuffle (a ^^ b ^^ c ^^ d ^^ e) f (p ^^ q ^^ r ^^ s ^^ t) u,
      shuffle (a ^^ b ^^ c ^^ d) e (p ^^ q ^^ r ^^ s) t,
      shuffle (a ^^ b ^^ c) d (p ^^ q ^^ r) s, shuffle (a ^^ b) c (p ^^ q) r, shuffle a b p q]
abbrev Mask := BitVec 4
abbrev Gate := W × W
abbrev Bank := Fin 4 → Gate

def prod (g : Gate) (x : W) : Bool := dot g.1 x && dot g.2 x
def select4 (m : Mask) (v : Fin 4 → Bool) : Bool :=
  (m.getLsbD 0 && v 0) ^^ (m.getLsbD 1 && v 1) ^^ (m.getLsbD 2 && v 2) ^^ (m.getLsbD 3 && v 3)
def output (g : Bank) (m : Mask) (a : W) (b : Bool) (x : W) : Bool :=
  select4 m (fun i => prod (g i) x) ^^ dot a x ^^ b

def P (x : W) : Bool := (x.getLsbD 0 && x.getLsbD 3) ^^ (x.getLsbD 1 && x.getLsbD 4) ^^ (x.getLsbD 2 && x.getLsbD 5)
def Q (x : W) : Bool := (x.getLsbD 0 && x.getLsbD 5) ^^ (x.getLsbD 1 && x.getLsbD 3) ^^ (x.getLsbD 1 && x.getLsbD 5) ^^ (x.getLsbD 2 && x.getLsbD 4)

def Light (m : Mask) : Prop := ∃ i j : Fin 4, ∀ k : Fin 4, m.getLsbD k.val = true → k = i ∨ k = j
instance (m : Mask) : Decidable (Light m) := by unfold Light; infer_instance
theorem someLight : ∀ m n : Mask, Light m ∨ Light n ∨ Light (m ^^^ n) := by decide +kernel

def HasDirection (f : W → Bool) : Prop := ∃ u : W, u ≠ 0 ∧ ∃ b : Bool, ∀ x : W, (f (x ^^^ u) ^^ f x) = b
instance (f : W → Bool) : Decidable (HasDirection f) := by unfold HasDirection; infer_instance
theorem directions : ¬ HasDirection P ∧ ¬ HasDirection Q ∧ ¬ HasDirection (fun x => P x ^^ Q x) := by decide +kernel

private theorem select_congr (m : Mask) (v w : Fin 4 → Bool)
    (h : ∀ k : Fin 4, m.getLsbD k.val = true → v k = w k) : select4 m v = select4 m w := by
  have h' (k : Fin 4) : (m.getLsbD k.val && v k) = (m.getLsbD k.val && w k) := by
    cases e : m.getLsbD k.val <;> simp [e, h k]
  unfold select4
  rw [show (m.getLsbD 0 && v 0) = _ from h' 0, show (m.getLsbD 1 && v 1) = _ from h' 1,
      show (m.getLsbD 2 && v 2) = _ from h' 2, show (m.getLsbD 3 && v 3) = _ from h' 3]
  rfl

private theorem stable (g : Gate) (u x : W) (h : dot g.1 u = false) (k : dot g.2 u = false) : prod g (x ^^^ u) = prod g x := by simp [prod, dot_add, h, k]

theorem lightDirection (g : Bank) (m : Mask) (a : W) (b : Bool) (h : Light m) : HasDirection (output g m a b) := by
  obtain ⟨i,j,hij⟩ := h
  obtain ⟨u,hu,ha,hb,hc,hd⟩ := commonKernel (g i).1 (g i).2 (g j).1 (g j).2
  refine ⟨u,hu,dot a u,?_⟩
  intro x
  have hs := select_congr m (fun k => prod (g k) (x ^^^ u)) (fun k => prod (g k) x) (by
    intro k hk
    rcases hij k hk with h | h <;> subst k
    · exact stable _ _ _ ha hb
    · exact stable _ _ _ hc hd)
  unfold output
  rw [hs,dot_add]
  generalize select4 m (fun k => prod (g k) x) = v
  generalize dot a x = t
  generalize dot a u = s
  cases v <;> cases t <;> cases s <;> cases b <;> rfl

private theorem dot_comm (a b : W) : dot a b = dot b a := by simp only [dot, BitVec.and_comm a b]
private theorem add_outputs (g : Bank) (m n : Mask) (a c : W) (b d : Bool) (x : W) :
    (output g m a b x ^^ output g n c d x) = output g (m ^^^ n) (a ^^^ c) (b ^^ d) x := by
  simp only [output, dot_comm (a ^^^ c) x, dot_add, dot_comm x a, dot_comm x c, select4]
  simp only [BitVec.getLsbD_xor, Bool.and_xor_distrib_right]
  exact zipSix _ _ _ _ _ _ _ _ _ _ _ _

/-- Four slots also include every smaller circuit: unused slots have zero output coefficients. -/
theorem noFour (g : Bank) (m n : Mask) (a c : W) (b d : Bool) :
    ¬ ((∀ x, output g m a b x = P x) ∧ (∀ x, output g n c d x = Q x)) := by
  rintro ⟨hp,hq⟩
  rcases someLight m n with h | h | h
  · exact directions.1 (by simpa only [HasDirection, hp] using lightDirection g m a b h)
  · exact directions.2.1 (by simpa only [HasDirection, hq] using lightDirection g n c d h)
  · have he (x : W) := (add_outputs g m n a c b d x).symm
    simp only [hp,hq] at he
    exact directions.2.2 (by simpa only [HasDirection, he] using lightDirection g _ (a ^^^ c) (b ^^ d) h)

/-- One shared bank of five products, with fixed XOR wiring to both outputs. -/
theorem fiveSuffice : ∃ g₁ g₂ g₃ g₄ g₅ : Gate, ∀ x : W,
    (prod g₁ x ^^ prod g₂ x ^^ prod g₃ x) = P x ∧
    (prod g₁ x ^^ prod g₄ x ^^ prod g₅ x) = Q x := by
  refine ⟨(1,8),(2,16),(4,32),(3,40),(4,16),?_⟩
  decide +kernel
#print axioms noFour
#print axioms fiveSuffice
end PencilSix
