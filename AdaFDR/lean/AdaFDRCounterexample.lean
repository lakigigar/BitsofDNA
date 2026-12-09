import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.MeasureTheory.Constructions.Pi
import Mathlib.MeasureTheory.Integral.Bochner.Set
import Mathlib.MeasureTheory.Measure.Lebesgue.Basic
import Mathlib.Probability.Distributions.Uniform
import Mathlib.Tactic

/-!
# Counterexample to AdaFDR's Theorem 1

The null p-values have their claimed product-uniform law and the covariates
are deterministic. Each alternative p-value encodes a mask identifying the
null p-values below 1/2, together with a small positive threshold. Both
training folds can read this information from their own observations.

For each n > 0 there are N = 4n hypotheses, n nulls and 3n alternatives.
The covariate dimension is N. The nominal level is 1/4 and the
minimum-discovery fraction is 1/32. The learner maximizes the displayed
training objective and resolves ties using the decoded information at
held-out covariates. This models Algorithm 1's optimization step with
equation (7) as the rescaling rule.

See Zhang, Xia and Zou (2019), doi:10.1038/s41467-019-11247-0, Methods.
-/

noncomputable section

open MeasureTheory Set
open scoped ENNReal BigOperators Classical

namespace AdaFDR

abbrev Index (n : ℕ) := Fin n ⊕ Fin (3 * n)
abbrev Sample (n : ℕ) := Fin n → ℝ
abbrev Mask (n : ℕ) := Fin n → Bool
abbrev Key (n : ℕ) := Mask n × Set.Ioo (0 : ℝ) (1 / 8)

variable {n : ℕ} {u : Sample n}

def isNull : Index n → Bool
  | .inl _ => true
  | .inr _ => false

def mask (u : Sample n) : Mask n := fun i => decide (u i < 1 / 2)

def supported (u : Sample n) : Prop := ∀ i, u i ∈ Ioo (0 : ℝ) 1

def margin (u : Sample n) : ℝ :=
  Finset.univ.inf' ⟨none, Finset.mem_univ _⟩
    (fun i : Option (Fin n) => i.elim (1 / 16) (fun j => (1 - u j) / 2))

theorem margin_pos (hu : supported u) : 0 < margin u := by
  apply (Finset.lt_inf'_iff _).2
  intro i _
  cases i with
  | none => norm_num
  | some i => simpa using sub_pos.mpr (hu i).2

theorem margin_le (u : Sample n) : margin u ≤ 1 / 16 :=
  Finset.inf'_le _ (Finset.mem_univ (none : Option (Fin n)))

theorem margin_le_gap (u : Sample n) (i : Fin n) : margin u ≤ (1 - u i) / 2 :=
  Finset.inf'_le _ (Finset.mem_univ (some i))

def code (b : Mask n) : ℕ := (Fintype.equivFin (Mask n) b).val

theorem code_lt (b : Mask n) : code b < Fintype.card (Mask n) :=
  (Fintype.equivFin (Mask n) b).isLt

/-- The integer part records the mask and the fractional part the margin.
The affine transformation keeps alternative p-values in [5/8, 3/4). -/
def encode (n : ℕ) (b : Mask n) (r : ℝ) : ℝ :=
  5 / 8 + ((code b : ℝ) + r) / (8 * ((Fintype.card (Mask n) : ℝ) + 1))

def encodeKey (k : Key n) : ℝ := encode n k.1 k.2

theorem encodeKey_injective (n : ℕ) : Function.Injective (@encodeKey n) := by
  intro a b hab
  have he : (code a.1 : ℝ) + a.2 = (code b.1 : ℝ) + b.2 := by
    unfold encodeKey encode at hab
    apply (div_left_inj' (by positivity : (8 * ((Fintype.card (Mask n) : ℝ) + 1)) ≠ 0)).mp
    linarith
  have ha := a.2.property
  have hb := b.2.property
  have hc : code a.1 = code b.1 := by
    rcases lt_trichotomy (code a.1) (code b.1) with h | h | h
    · have ht : (code a.1 : ℝ) + 1 ≤ (code b.1 : ℝ) := by
        exact_mod_cast Nat.succ_le_of_lt h
      exfalso
      linarith [ha.2, hb.1]
    · exact h
    · have ht : (code b.1 : ℝ) + 1 ≤ (code a.1 : ℝ) := by
        exact_mod_cast Nat.succ_le_of_lt h
      exfalso
      linarith [ha.1, hb.2]
  have hm : a.1 = b.1 := (Fintype.equivFin (Mask n)).injective (Fin.ext hc)
  have hr : (a.2 : ℝ) = b.2 := by rw [hc] at he; linarith
  exact Prod.ext hm (Subtype.ext hr)

def key (u : Sample n) (hu : supported u) : Key n :=
  (mask u, ⟨margin u, margin_pos hu, lt_of_le_of_lt (margin_le u) (by norm_num)⟩)

def pValue (u : Sample n) : Index n → ℝ
  | .inl i => u i
  | .inr _ => encode n (mask u) (margin u)

theorem alt_bounds (hu : supported u) :
    5 / 8 ≤ encode n (mask u) (margin u) ∧ encode n (mask u) (margin u) < 3 / 4 := by
  unfold encode
  have hc : (code (mask u) : ℝ) < Fintype.card (Mask n) := by exact_mod_cast code_lt (mask u)
  constructor
  · have hr := margin_pos hu
    linarith [div_nonneg (show 0 ≤ (code (mask u) : ℝ) + margin u by positivity)
      (show 0 ≤ 8 * ((Fintype.card (Mask n) : ℝ) + 1) by positivity)]
  · have ht : ((code (mask u) : ℝ) + margin u) / (8 * ((Fintype.card (Mask n) : ℝ) + 1)) < 1 / 8 := by
      apply (div_lt_iff₀ (by positivity)).2
      linarith [margin_le u]
    linarith

def alternatives (s : Finset (Index n)) := s.filter (fun i => isNull i = false)

def decodeShape (training : Finset (Index n)) (p : Index n → ℝ) (i : Index n) : ℝ :=
  if h : (alternatives training).Nonempty then
    let a := p (h.choose)
    if hk : ∃ k : Key n, encodeKey k = a then
      let k := Classical.choose hk
      match i with
      | .inl j => if k.1 j then 1 / 2 else k.2
      | .inr _ => k.2
    else 1 / 16
  else 1 / 16

theorem decodeShape_eq (hu : supported u) (h : (alternatives training).Nonempty) :
    decodeShape training (pValue u) i =
      if (match i with | .inl j => mask u j | .inr _ => false) then 1 / 2 else margin u := by
  classical
  have ha : pValue u (h.choose) = encodeKey (key u hu) := by
    have hh := (Finset.mem_filter.mp h.choose_spec).2
    cases he : h.choose with
    | inl j => simp [he, isNull] at hh
    | inr j => rfl
  simp only [decodeShape, dif_pos h, ha]
  split
  · rename_i hk
    have he := encodeKey_injective n (Classical.choose_spec hk)
    rw [he]
    cases i <;> rfl
  · rename_i hk
    exact (hk ⟨key u hu, rfl⟩).elim

def covariate (i : Index n) (j : Index n) : ℝ := if j = i then 1 else 0

theorem representable (t : Index n → ℝ) (ht : ∀ i, 0 < t i) :
    ∃ a : Index n → ℝ, ∀ i, t i = Real.exp (∑ j, a j * covariate i j) := by
  refine ⟨fun j => Real.log (t j), fun i => ?_⟩
  simp [covariate, mul_ite, Real.exp_log (ht i)]

/-- Equation (2) with five Gaussian terms, each centered at zero with identity
diagonal precision and the same log weight. On these covariates their sum is constant. -/
theorem representable_with_five_bumps (hn : 0 < n)
    (t : Index n → ℝ) (ht : ∀ i, 0 < t i) :
    ∃ (a : Index n → ℝ) (w : ℝ), ∀ i,
      t i = Real.exp (∑ j, a j * covariate i j) +
        ∑ _k : Fin 5, Real.exp (w - ∑ j, (covariate i j) ^ 2) := by
  let hs : (Finset.univ : Finset (Index n)).Nonempty :=
    ⟨Sum.inl ⟨0, hn⟩, Finset.mem_univ _⟩
  let r := Finset.univ.inf' hs t / 2
  have hr : 0 < r := half_pos ((Finset.lt_inf'_iff _).mpr fun i _ => ht i)
  have hrt (i : Index n) : r < t i := by
    have hb : Finset.univ.inf' hs t ≤ t i := Finset.inf'_le t (Finset.mem_univ i)
    change 0 < Finset.univ.inf' hs t / 2 at hr
    dsimp only [r]
    linarith
  refine ⟨fun i => Real.log (t i - r), 1 + Real.log (r / 5), fun i => ?_⟩
  have hcov : ∑ j, (covariate i j) ^ 2 = 1 := by
    simp [covariate, apply_ite (fun x : ℝ => x ^ 2)]
  have hlin : ∑ j, Real.log (t j - r) * covariate i j = Real.log (t i - r) := by
    simp [covariate, mul_ite]
  simp only [hlin, hcov, add_sub_cancel_left, Real.exp_log (sub_pos.mpr (hrt i)),
    Real.exp_log (show 0 < r / 5 by positivity), Finset.sum_const, Finset.card_univ,
    Fintype.card_fin, nsmul_eq_mul]
  ring

def discoveries (s : Finset (Index n)) (p t : Index n → ℝ) (g : ℝ) :=
  s.filter (fun i => p i ≤ g * t i)

def mirrors (s : Finset (Index n)) (p t : Index n → ℝ) (g : ℝ) :=
  s.filter (fun i => 1 - g * t i ≤ p i)

/-- The training objective in equations (3) and (5), with the mirror ratio
written without division and with the paper's denominator convention. -/
def trainFeasible (s : Finset (Index n)) (p t : Index n → ℝ) : Prop :=
  (∀ i, 0 < t i) ∧
    ((mirrors s p t 1).card : ℝ) ≤ (1 / 4) * (max (discoveries s p t 1).card 1 : ℕ)

def trainCount (s : Finset (Index n)) (p t : Index n → ℝ) :=
  (discoveries s p t 1).card

def Optimal (s : Finset (Index n)) (p t : Index n → ℝ) : Prop :=
  trainFeasible s p t ∧
    ∀ v, trainFeasible s p v → trainCount s p v ≤ trainCount s p t

theorem exists_optimal (s : Finset (Index n)) (p : Index n → ℝ)
    (hp : ∀ i ∈ s, p i ∈ Ioo (0 : ℝ) 1) : ∃ t, Optimal s p t := by
  classical
  let scores := (Finset.range (s.card + 1)).filter
    (fun k => ∃ t, trainFeasible s p t ∧ trainCount s p t = k)
  have he : scores.Nonempty := by
    let t i := if i ∈ s then min (p i) (1 - p i) / 2 else (1 / 16 : ℝ)
    have ht (i : Index n) (hi : i ∈ s) : t i < 1 - p i := by
      simp only [t, if_pos hi]
      linarith [min_le_right (p i) (1 - p i), (hp i hi).2]
    have hmir : mirrors s p t 1 = ∅ := by
      apply Finset.eq_empty_iff_forall_notMem.mpr
      intro i hi
      obtain ⟨his, him⟩ := Finset.mem_filter.mp hi
      rw [one_mul] at him
      linarith [ht i his]
    have hf : trainFeasible s p t := by
      refine ⟨fun i => ?_, ?_⟩
      · by_cases hi : i ∈ s
        · simp only [t, if_pos hi]
          exact half_pos (lt_min (hp i hi).1 (sub_pos.mpr (hp i hi).2))
        · norm_num [t, hi]
      · rw [hmir, Finset.card_empty, Nat.cast_zero]
        positivity
    refine ⟨trainCount s p t, Finset.mem_filter.mpr ⟨?_, t, hf, rfl⟩⟩
    exact Finset.mem_range.mpr (Nat.lt_succ_of_le (Finset.card_le_card (Finset.filter_subset _ _)))
  obtain ⟨k, hk, hmax⟩ := Finset.exists_max_image scores id he
  obtain ⟨t, ht, ht'⟩ := (Finset.mem_filter.mp hk).2
  refine ⟨t, ht, fun v hv => ?_⟩
  rw [ht']
  exact hmax (trainCount s p v) (Finset.mem_filter.mpr
    ⟨Finset.mem_range.mpr (Nat.lt_succ_of_le (Finset.card_le_card (Finset.filter_subset _ _))),
      v, hv, rfl⟩)

theorem decodeShape_pos (s : Finset (Index n)) (p : Index n → ℝ) (i : Index n) :
    0 < decodeShape s p i := by
  by_cases h : (alternatives s).Nonempty
  · by_cases hk : ∃ k : Key n, encodeKey k = p h.choose
    · simp only [decodeShape, dif_pos h, dif_pos hk]
      have hr : 0 < ((Classical.choose hk).2 : ℝ) := (Classical.choose hk).2.property.1
      cases i with
      | inl j =>
        change 0 < (if (Classical.choose hk).1 j then 1 / 2 else ((Classical.choose hk).2 : ℝ))
        split
        · norm_num
        · exact hr
      | inr j => exact hr
    · simp only [decodeShape, dif_pos h, dif_neg hk]
      norm_num
  · simp only [decodeShape, dif_neg h]
    norm_num

/-- Tie-break among training optima by assigning the decoded shape at held-out
covariates. Each covariate is distinct, so these assignments preserve the objective. -/
def fit (s : Finset (Index n)) (p : Index n → ℝ) (i : Index n) : ℝ :=
  if h : i ∈ s ∧ ∃ t, Optimal s p t then
    Classical.choose h.2 i
  else
    decodeShape s p i

def observed (s : Finset (Index n)) (p : Index n → ℝ) (i : Index n) : ℝ :=
  if i ∈ s then p i else 0

def learn (s : Finset (Index n)) (p : Index n → ℝ) : Index n → ℝ :=
  fit s (observed s p)

theorem learn_only_uses_training (s : Finset (Index n)) (p q : Index n → ℝ)
    (hpq : ∀ i ∈ s, p i = q i) :
    learn s p = learn s q := by
  have h : observed s p = observed s q := by
    funext i
    by_cases hi : i ∈ s <;> simp [observed, hi, hpq]
  rw [learn, learn, h]

theorem decodeShape_observed (s : Finset (Index n)) (p : Index n → ℝ) (i : Index n) :
    decodeShape s (observed s p) i = decodeShape s p i := by
  unfold decodeShape
  split
  · rename_i h
    have hi := (Finset.mem_filter.mp h.choose_spec).1
    simp only [observed, if_pos hi]
  · rfl

theorem optimal_observed (s : Finset (Index n)) (p t : Index n → ℝ) :
    Optimal s (observed s p) t ↔ Optimal s p t := by
  have hd (v : Index n → ℝ) : discoveries s (observed s p) v 1 = discoveries s p v 1 := by
    ext i
    simp only [discoveries, Finset.mem_filter]
    exact and_congr_right fun hi => by simp [observed, hi]
  have hm (v : Index n → ℝ) : mirrors s (observed s p) v 1 = mirrors s p v 1 := by
    ext i
    simp only [mirrors, Finset.mem_filter]
    exact and_congr_right fun hi => by simp [observed, hi]
  simp only [Optimal, trainFeasible, trainCount, hd, hm]

theorem fit_optimal (s : Finset (Index n)) (p : Index n → ℝ)
    (hp : ∀ i ∈ s, p i ∈ Ioo (0 : ℝ) 1) : Optimal s p (fit s p) := by
  classical
  have he := exists_optimal s p hp
  obtain ⟨hf, hmax⟩ := Classical.choose_spec he
  have ht (i : Index n) (hi : i ∈ s) : fit s p i = Classical.choose he i := by
    simp [fit, hi, he]
  have hd : discoveries s p (fit s p) 1 = discoveries s p (Classical.choose he) 1 := by
    ext i
    simp only [discoveries, Finset.mem_filter]
    exact and_congr_right fun hi => by rw [ht i hi]
  have hm : mirrors s p (fit s p) 1 = mirrors s p (Classical.choose he) 1 := by
    ext i
    simp only [mirrors, Finset.mem_filter]
    exact and_congr_right fun hi => by rw [ht i hi]
  refine ⟨⟨fun i => ?_, ?_⟩, fun v hv => ?_⟩
  · by_cases hi : i ∈ s
    · rw [ht i hi]
      exact hf.1 i
    · simpa [fit, hi] using decodeShape_pos s p i
  · rw [hd, hm]
    exact hf.2
  · unfold trainCount at *
    rw [hd]
    exact hmax v hv

theorem learn_optimal (s : Finset (Index n)) (p : Index n → ℝ)
    (hp : ∀ i ∈ s, p i ∈ Ioo (0 : ℝ) 1) : Optimal s p (learn s p) := by
  apply (optimal_observed s p _).mp
  exact fit_optimal s (observed s p) fun i hi => by simpa [observed, hi] using hp i hi

/-- Equation (7), with α = 1/4 and c₀N = (1/32)(4n) = n/8. -/
def feasible (s : Finset (Index n)) (p t : Index n → ℝ) : Set ℝ :=
  {g | 0 ≤ g ∧
       ((mirrors s p t g).card : ℝ) ≤ (1 / 4) * (max (discoveries s p t g).card 1 : ℕ) ∧
       (n : ℝ) / 8 ≤ (discoveries s p t g).card}

def scale (s : Finset (Index n)) (p t : Index n → ℝ) : ℝ :=
  sSup (feasible s p t ∪ {0})

abbrev Split (n : ℕ) := {s : Finset (Index n) // s.card = 2 * n}

def rejections (u : Sample n) (s : Finset (Index n)) :=
  let t := learn sᶜ (pValue u)
  discoveries s (pValue u) t (scale s (pValue u) t)

def overall (u : Sample n) (s : Split n) :=
  rejections u s.val ∪ rejections u s.valᶜ

def fdp (u : Sample n) (s : Split n) : ℝ :=
  ((overall u s).filter (fun i => isNull i = true)).card /
    (max (overall u s).card 1 : ℕ)

def good (u : Sample n) : Finset (Index n) :=
  Finset.univ.filter (fun i => match i with | .inl j => u j < 1 / 2 | .inr _ => False)

theorem card_complement {s : Finset (Index n)} (hs : s.card = 2 * n) :
    sᶜ.card = 2 * n := by
  rw [Finset.card_compl, Fintype.card_sum]
  simp only [Fintype.card_fin]
  omega

theorem alt_card {s : Finset (Index n)} (hs : s.card = 2 * n) :
    n ≤ (alternatives s).card := by
  classical
  have he := Finset.card_filter_add_card_filter_not (s := s) (p := fun i => isNull i = false)
  have hle : (s.filter (fun i => ¬ isNull i = false)).card ≤ n := by
    calc
      _ ≤ (Finset.univ.image (Sum.inl : Fin n → Index n)).card := by
        apply Finset.card_le_card
        intro i hi
        have h := (Finset.mem_filter.mp hi).2
        cases i with
        | inl j => exact Finset.mem_image.mpr ⟨j, Finset.mem_univ _, rfl⟩
        | inr j => simp [isNull] at h
      _ = n := by simp [Finset.card_image_of_injective _ Sum.inl_injective]
  unfold alternatives
  omega

theorem learn_test_eq (hu : supported u) (hn : 0 < n)
    {s : Finset (Index n)} (hs : s.card = 2 * n) (hi : i ∈ s) :
    learn sᶜ (pValue u) i =
      if (match i with | .inl j => mask u j | .inr _ => false) then 1 / 2 else margin u :=
  by
    simpa [learn, fit, hi, decodeShape_observed] using
      (decodeShape_eq (i := i) hu
        (Finset.card_pos.mp (hn.trans_le (alt_card (card_complement hs)))))

/-- Before an alternative can be rejected, all alternatives in its fold
already count as mirrors. They occupy at least half the fold. -/
theorem upper_bound (hu : supported u) (hn : 0 < n)
    {s : Finset (Index n)} (hs : s.card = 2 * n) :
    ∀ g ∈ feasible s (pValue u) (learn sᶜ (pValue u)) ∪ {0},
      g ≤ (1 - encode n (mask u) (margin u)) / margin u := by
  classical
  intro g hg
  have hr := margin_pos hu
  have ha := alt_bounds hu
  rcases hg with hf | hz
  · by_contra! h
    have hprod : 1 - encode n (mask u) (margin u) < g * margin u := (div_lt_iff₀ hr).mp h
    have hmir : alternatives s ⊆ mirrors s (pValue u) (learn sᶜ (pValue u)) g := by
      intro i hi
      have hh := Finset.mem_filter.mp hi
      apply Finset.mem_filter.mpr
      refine ⟨hh.1, ?_⟩
      cases i with
      | inl j => simp [isNull] at hh
      | inr j =>
        rw [learn_test_eq hu hn hs hh.1]
        simp only [Bool.false_eq_true, if_false, pValue]
        linarith
    have hm := (alt_card hs).trans (Finset.card_le_card hmir)
    have hd : max (discoveries s (pValue u) (learn sᶜ (pValue u)) g).card 1 ≤ 2 * n := by
      apply max_le
      · exact (Finset.card_le_card (Finset.filter_subset _ _)).trans_eq hs
      · omega
    have hmr : (n : ℝ) ≤ (mirrors s (pValue u) (learn sᶜ (pValue u)) g).card := by exact_mod_cast hm
    have hdr : (max (discoveries s (pValue u) (learn sᶜ (pValue u)) g).card 1 : ℝ) ≤ 2 * n := by
      exact_mod_cast hd
    have hnr : (0 : ℝ) < n := by exact_mod_cast hn
    have hf' := hf.2.1
    push_cast at hf'
    linarith
  · have he : g = 0 := hz
    rw [he]
    exact div_nonneg (by linarith [ha.2]) hr.le

theorem no_alternatives (hu : supported u) (hn : 0 < n)
    {s : Finset (Index n)} (hs : s.card = 2 * n) :
    ∀ i ∈ rejections u s, isNull i = true := by
  intro i hi
  cases i with
  | inl j => rfl
  | inr j =>
    have hh := (Finset.mem_filter.mp hi).2
    rw [learn_test_eq hu hn hs (Finset.mem_filter.mp hi).1] at hh
    simp only [Bool.false_eq_true, if_false, pValue] at hh
    have hsup : scale s (pValue u) (learn sᶜ (pValue u)) ≤
        (1 - encode n (mask u) (margin u)) / margin u :=
      csSup_le ⟨0, Or.inr rfl⟩ (upper_bound hu hn hs)
    have hprod := (le_div_iff₀ (margin_pos hu)).mp hsup
    have ha := (alt_bounds hu).1
    exfalso
    linarith

/-- At scale one the good nulls are rejected and the mirror count is zero. -/
theorem scale_one_feasible (hu : supported u) (hn : 0 < n)
    {s : Finset (Index n)} (hs : s.card = 2 * n) (hg : (n : ℝ) / 8 ≤ (s ∩ good u).card) :
    1 ∈ feasible s (pValue u) (learn sᶜ (pValue u)) := by
  classical
  have hgood : s ∩ good u ⊆ discoveries s (pValue u) (learn sᶜ (pValue u)) 1 := by
    intro i hi
    obtain ⟨hs', hh⟩ := Finset.mem_inter.mp hi
    apply Finset.mem_filter.mpr
    refine ⟨hs', ?_⟩
    rw [learn_test_eq hu hn hs hs']
    cases i with
    | inl j =>
      have hh' : u j < 1 / 2 := (Finset.mem_filter.mp hh).2
      have hb : mask u j = true := decide_eq_true hh'
      simpa only [pValue, hb, if_true, one_mul] using hh'.le
    | inr j => exact ((Finset.mem_filter.mp hh).2 : False).elim
  have hmir : mirrors s (pValue u) (learn sᶜ (pValue u)) 1 = ∅ := by
    apply Finset.eq_empty_iff_forall_notMem.mpr
    intro i hi
    have hh := (Finset.mem_filter.mp hi).2
    rw [learn_test_eq hu hn hs (Finset.mem_filter.mp hi).1, one_mul] at hh
    cases i with
    | inl j =>
      change 1 - (if mask u j then 1 / 2 else margin u) ≤ u j at hh
      by_cases hj : u j < 1 / 2
      · have hb : mask u j = true := decide_eq_true hj
        simp only [hb, if_true] at hh
        linarith
      · have hb : mask u j = false := decide_eq_false hj
        simp only [hb, Bool.false_eq_true, if_false] at hh
        linarith [margin_le_gap u j, (hu j).2]
    | inr j =>
      change 1 - margin u ≤ encode n (mask u) (margin u) at hh
      linarith [margin_le u, (alt_bounds hu).2]
  refine ⟨by norm_num, ?_, hg.trans ?_⟩
  · rw [hmir, Finset.card_empty, Nat.cast_zero]
    positivity
  · exact_mod_cast Finset.card_le_card hgood

theorem fold_nonempty (hu : supported u) (hn : 0 < n)
    {s : Finset (Index n)} (hs : s.card = 2 * n) (hg : (n : ℝ) / 8 ≤ (s ∩ good u).card) :
    (rejections u s).Nonempty := by
  have hf := scale_one_feasible hu hn hs hg
  have hscale : 1 ≤ scale s (pValue u) (learn sᶜ (pValue u)) :=
    le_csSup ⟨_, upper_bound hu hn hs⟩ (Or.inl hf)
  have hsub : discoveries s (pValue u) (learn sᶜ (pValue u)) 1 ⊆ rejections u s := by
    intro i hi
    have hh := Finset.mem_filter.mp hi
    refine Finset.mem_filter.mpr ⟨hh.1, hh.2.trans (mul_le_mul_of_nonneg_right hscale ?_)⟩
    rw [learn_test_eq hu hn hs hh.1]
    cases i <;> simp only
    · split
      · norm_num
      · exact (margin_pos hu).le
    · exact (margin_pos hu).le
  have hnr : (0 : ℝ) < n := by exact_mod_cast hn
  have hc := hf.2.2
  have hpos : 0 < (discoveries s (pValue u) (learn sᶜ (pValue u)) 1).card := by
    exact_mod_cast (show (0 : ℝ) < (discoveries s (pValue u) (learn sᶜ (pValue u)) 1).card by linarith)
  exact (Finset.card_pos.mp hpos).mono hsub

theorem fdp_eq_one (hu : supported u) (hn : 0 < n) (s : Split n)
    (hg : (n : ℝ) / 4 ≤ (good u).card) : fdp u s = 1 := by
  classical
  have hs := s.property
  have hc := card_complement hs
  have hadd : (s.val ∩ good u).card + (s.valᶜ ∩ good u).card = (good u).card := by
    have h₁ : (good u).filter (fun i => i ∈ s.val) = s.val ∩ good u := by
      ext i
      simp [and_comm]
    have h₂ : (good u).filter (fun i => i ∉ s.val) = s.valᶜ ∩ good u := by
      ext i
      simp [and_comm]
    rw [← h₁, ← h₂]
    exact Finset.card_filter_add_card_filter_not _
  have hsum : ((s.val ∩ good u).card : ℝ) + ((s.valᶜ ∩ good u).card : ℝ) = (good u).card := by
    exact_mod_cast hadd
  have hn' : (overall u s).Nonempty := by
    by_cases h : (n : ℝ) / 8 ≤ (s.val ∩ good u).card
    · exact (fold_nonempty hu hn hs h).mono Finset.subset_union_left
    · have h' : (n : ℝ) / 8 ≤ (s.valᶜ ∩ good u).card := by linarith
      exact (fold_nonempty hu hn hc h').mono Finset.subset_union_right
  have hh : (overall u s).filter (fun i => isNull i = true) = overall u s := by
    apply Finset.filter_eq_self.mpr
    intro i hi
    rcases Finset.mem_union.mp hi with h | h
    · exact no_alternatives hu hn hs i h
    · exact no_alternatives hu hn hc i h
  have hh' := Finset.card_pos.mpr hn'
  unfold fdp
  rw [hh, max_eq_left (by omega : 1 ≤ (overall u s).card)]
  exact div_self (by exact_mod_cast hh'.ne')


theorem pValue_in_unit (hu : supported u) (i : Index n) : pValue u i ∈ Ioo (0 : ℝ) 1 := by
  cases i with
  | inl j => exact hu j
  | inr j =>
    change 0 < encode n (mask u) (margin u) ∧ encode n (mask u) (margin u) < 1
    exact ⟨by linarith [(alt_bounds hu).1], by linarith [(alt_bounds hu).2]⟩

theorem measurable_pValue : Measurable (@pValue n) := by
  have hm : Measurable (@margin n) := by
    have he (u : Sample n) : margin u =
        ⨅ i : Option (Fin n), i.elim (1 / 16) (fun j => (1 - u j) / 2) :=
      Finset.inf'_univ_eq_ciInf _
    rw [show (@margin n) = _ from funext he]
    apply Measurable.iInf
    intro i
    cases i with
    | none => exact measurable_const
    | some i => exact (measurable_const.sub (measurable_pi_apply i)).div_const _
  have hmask (b : Mask n) : MeasurableSet (mask ⁻¹' {b}) := by
    have hb : mask ⁻¹' {b} =
        ⋂ i : Fin n, {u | mask u i = b i} := by
      ext u
      simp only [mem_preimage, mem_singleton_iff, mem_iInter, mem_setOf_eq]
      exact funext_iff
    rw [hb]
    apply MeasurableSet.iInter
    intro i
    cases hi : b i
    · change MeasurableSet {u : Sample n | decide (u i < 1 / 2) = false}
      simpa only [decide_eq_false_iff_not] using
        ((measurable_pi_apply i) measurableSet_Iio : MeasurableSet {u : Sample n | u i < 1 / 2}).compl
    · change MeasurableSet {u : Sample n | decide (u i < 1 / 2) = true}
      simpa only [decide_eq_true_eq] using
        ((measurable_pi_apply i) measurableSet_Iio : MeasurableSet {u : Sample n | u i < 1 / 2})
  have hcode : Measurable fun u : Sample n => code (mask u) := by
    apply measurable_to_countable'
    intro k
    rw [show (fun u : Sample n => code (mask u)) ⁻¹' {k} =
      ⋃ b : {b : Mask n // code b = k}, mask ⁻¹' {b.val} by
        ext u
        simp only [mem_preimage, mem_singleton_iff, mem_iUnion, Subtype.exists]
        constructor
        · exact fun h => ⟨mask u, h, rfl⟩
        · rintro ⟨b, hb, rfl⟩
          exact hb]
    exact MeasurableSet.iUnion fun b => hmask b.val
  apply measurable_pi_lambda
  intro i
  cases i with
  | inl i => exact measurable_pi_apply i
  | inr i =>
    exact measurable_const.add ((((measurable_of_countable (fun k : ℕ => (k : ℝ))).comp hcode).add hm).div_const _)

/-- Normalized Lebesgue measure on the unit interval. Endpoints have zero mass. -/
def uniform : Measure ℝ := volume.restrict (Ioo 0 1)

instance : IsProbabilityMeasure uniform := ⟨by
  rw [uniform, Measure.restrict_apply MeasurableSet.univ, Set.univ_inter, Real.volume_Ioo]
  norm_num⟩

def sampleLaw (n : ℕ) : Measure (Sample n) := Measure.pi (fun _ => uniform)

instance : IsProbabilityMeasure (sampleLaw n) := by
  unfold sampleLaw
  infer_instance

/-- The joint law of the null p-values, also after conditioning on the fixed covariates. -/
theorem null_joint_law :
    Measure.map (fun (u : Sample n) (i : Fin n) => pValue u (.inl i)) (sampleLaw n) =
      Measure.pi (fun _ => uniform) :=
  Measure.map_id

theorem supported_ae : ∀ᵐ u ∂sampleLaw n, supported u := by
  apply ae_all_iff.mpr
  intro i
  apply ae_iff.mpr
  change sampleLaw n (Function.eval i ⁻¹' (Ioo (0 : ℝ) 1)ᶜ) = 0
  rw [sampleLaw, (measurePreserving_eval (fun _ : Fin n => uniform) i).measure_preimage
    measurableSet_Ioo.compl.nullMeasurableSet, uniform,
    Measure.restrict_apply measurableSet_Ioo.compl, compl_inter_self, measure_empty]

/-- The data and training rule meet the distribution and optimization
requirements. The null law is conditional on a deterministic covariate array. -/
theorem data_and_training (hn : 0 < n) :
    Measurable (@pValue n) ∧
      Measure.map (fun (u : Sample n) (i : Fin n) => pValue u (.inl i)) (sampleLaw n) =
        Measure.pi (fun _ => uniform) ∧
      ∀ᵐ u ∂sampleLaw n,
        (∀ i, pValue u i ∈ Ioo (0 : ℝ) 1) ∧
        ∀ s : Finset (Index n),
          Optimal s (pValue u) (learn s (pValue u)) ∧
          ∃ (a : Index n → ℝ) (w : ℝ), ∀ i,
            learn s (pValue u) i = Real.exp (∑ j, a j * covariate i j) +
              ∑ _k : Fin 5, Real.exp (w - ∑ j, (covariate i j) ^ 2) := by
  refine ⟨measurable_pValue, null_joint_law, supported_ae.mono fun u hu => ?_⟩
  refine ⟨pValue_in_unit hu, fun s => ?_⟩
  have h := learn_optimal s (pValue u) fun i _ => pValue_in_unit hu i
  exact ⟨h, representable_with_five_bumps hn _ h.1.1⟩

def lowSet (i : Fin n) : Set (Sample n) := {u | u i < 1 / 2}

theorem measurable_lowSet (i : Fin n) : MeasurableSet (lowSet i) :=
  (measurable_pi_apply i) measurableSet_Iio

theorem lowSet_mass (i : Fin n) : (sampleLaw n).real (lowSet i) = 1 / 2 := by
  unfold Measure.real
  change (sampleLaw n (Function.eval i ⁻¹' Iio (1 / 2 : ℝ))).toReal = _
  rw [sampleLaw, (measurePreserving_eval (fun _ : Fin n => uniform) i).measure_preimage
    measurableSet_Iio.nullMeasurableSet, uniform, Measure.restrict_apply measurableSet_Iio]
  have h : Iio (1 / 2 : ℝ) ∩ Ioo 0 1 = Ioo 0 (1 / 2) := by
    ext x
    simp only [mem_inter_iff, mem_Iio, mem_Ioo]
    constructor
    · rintro ⟨ha, hb, _⟩
      exact ⟨hb, ha⟩
    · rintro ⟨ha, hb⟩
      exact ⟨hb, ha, by linarith⟩
  rw [h, Real.volume_Ioo, ENNReal.toReal_ofReal (by norm_num)]
  norm_num

def countGood (u : Sample n) : ℝ := ∑ i, (lowSet i).indicator (fun _ => (1 : ℝ)) u

theorem countGood_eq (u : Sample n) : countGood u = (good u).card := by
  classical
  have h : good u = (Finset.univ.filter (fun i : Fin n => u i < 1 / 2)).map
      ⟨Sum.inl, Sum.inl_injective⟩ := by
    ext i
    cases i <;> simp [good]
  rw [h, Finset.card_map]
  rw [Finset.card_eq_sum_ones, Nat.cast_sum, Finset.sum_filter]
  unfold countGood
  apply Finset.sum_congr rfl
  intro i _
  simp [lowSet, Set.indicator]

theorem integrable_countGood : Integrable (@countGood n) (sampleLaw n) :=
  integrable_finsetSum _ fun i _ => (integrable_const _).indicator (measurable_lowSet i)

theorem expected_countGood : ∫ u, countGood u ∂sampleLaw n = (n : ℝ) / 2 := by
  unfold countGood
  rw [integral_finsetSum _ (fun i _ => (integrable_const _).indicator (measurable_lowSet i))]
  simp_rw [integral_indicator_const (1 : ℝ) (measurable_lowSet _), lowSet_mass, smul_eq_mul, mul_one]
  simp [div_eq_mul_inv]

def manyGood (n : ℕ) : Set (Sample n) := {u | (n : ℝ) / 4 ≤ countGood u}

theorem manyGood_measurable : MeasurableSet (manyGood n) := by
  have h : Measurable (@countGood n) := by
    unfold countGood
    exact Finset.measurable_sum _ fun i _ => measurable_const.indicator (measurable_lowSet i)
  exact h measurableSet_Ici

/-- The mean good count is n/2. Bounding the count by n above n/4
and by n/4 elsewhere gives the advertised probability lower bound. -/
theorem manyGood_mass (hn : 0 < n) : (1 / 4 : ℝ) ≤ (sampleLaw n).real (manyGood n) := by
  have hle : countGood ≤ fun u : Sample n =>
      (n : ℝ) / 4 + (manyGood n).indicator (fun _ => (n : ℝ)) u := by
    intro u
    change countGood u ≤ (n : ℝ) / 4 + (manyGood n).indicator (fun _ => (n : ℝ)) u
    by_cases h : u ∈ manyGood n
    · rw [Set.indicator_of_mem h, countGood_eq]
      have hc : (good u).card ≤ n := by
        calc
          _ ≤ (Finset.univ.image (Sum.inl : Fin n → Index n)).card := by
            apply Finset.card_le_card
            intro i hi
            cases i with
            | inl j => exact Finset.mem_image.mpr ⟨j, Finset.mem_univ _, rfl⟩
            | inr j => exact ((Finset.mem_filter.mp hi).2 : False).elim
          _ = n := by simp [Finset.card_image_of_injective _ Sum.inl_injective]
      have hc' : ((good u).card : ℝ) ≤ n := by exact_mod_cast hc
      linarith
    · rw [Set.indicator_of_notMem h]
      exact (not_le.mp h).le.trans (by simp)
  have hi : Integrable ((manyGood n).indicator (fun _ => (n : ℝ))) (sampleLaw n) :=
    (integrable_const _).indicator manyGood_measurable
  have h := integral_mono integrable_countGood ((integrable_const ((n : ℝ) / 4)).add hi) hle
  have hnr : (0 : ℝ) < n := by exact_mod_cast hn
  change (∫ u, countGood u ∂sampleLaw n) ≤
    ∫ u, ((n : ℝ) / 4 + (manyGood n).indicator (fun _ => (n : ℝ)) u) ∂sampleLaw n at h
  rw [expected_countGood, integral_add (integrable_const _) hi, integral_const,
    integral_indicator_const _ manyGood_measurable] at h
  simp only [probReal_univ, smul_eq_mul] at h
  apply le_of_mul_le_mul_right _ hnr
  nlinarith

def witness (n : ℕ) : Set (Sample n) := manyGood n ∩ {u | supported u}

theorem witness_measurable : MeasurableSet (witness n) := by
  apply manyGood_measurable.inter
  have hs : {u : Sample n | supported u} = ⋂ i : Fin n, Function.eval i ⁻¹' Ioo (0 : ℝ) 1 := by
    ext u
    simp [supported]
  rw [hs]
  exact MeasurableSet.iInter fun i => (measurable_pi_apply i) measurableSet_Ioo

theorem witness_mass (hn : 0 < n) : (1 / 4 : ℝ) ≤ (sampleLaw n).real (witness n) := by
  unfold witness Measure.real
  have h : sampleLaw n {u : Sample n | supported u}ᶜ = 0 := ae_iff.mp supported_ae
  rw [measure_inter_conull h]
  exact manyGood_mass hn

/-- One event of probability at least 1/4 forces FDP=1 for every balanced split.
In particular, the event works for a uniform random split independent of the data. -/
theorem counterexample (hn : 0 < n) :
    ∃ E : Set (Sample n), MeasurableSet E ∧ (1 / 4 : ℝ) ≤ (sampleLaw n).real E ∧
      ∀ u ∈ E, ∀ s : Split n, fdp u s = 1 := by
  refine ⟨witness n, witness_measurable, witness_mass hn, ?_⟩
  intro u hu s
  have hg : (n : ℝ) / 4 ≤ countGood u := hu.1
  rw [countGood_eq] at hg
  exact fdp_eq_one hu.2 hn s hg

instance : MeasurableSpace (Split n) := ⊤

instance : Nonempty (Split n) := by
  let e : Fin (2 * n) ↪ Index n :=
    ⟨fun j => Sum.inr ⟨j.val, by omega⟩, fun i j h =>
      Fin.ext (congrArg (fun k : Fin (3 * n) => k.val) (Sum.inr.inj h))⟩
  exact ⟨⟨Finset.univ.map e, by simp⟩⟩

/-- The uniform split in Algorithm 1. -/
def uniformSplit (n : ℕ) : Measure (Split n) :=
  (PMF.uniformOfFintype (Split n)).toMeasure

instance : IsProbabilityMeasure (uniformSplit n) := by
  unfold uniformSplit
  infer_instance

/-- The failure event contains a measurable rectangle of mass at least 1/4. -/
theorem failure_probability (hn : 0 < n) (ε : ℝ) (hε : ε < 3)
    (ν : Measure (Split n)) [IsProbabilityMeasure ν] :
    (1 / 4 : ℝ) ≤ ((sampleLaw n).prod ν).real
      {x : Sample n × Split n | (1 + ε) * (1 / 4) < fdp x.1 x.2} := by
  obtain ⟨E, _, hm, hE⟩ := counterexample hn
  have hsub : E ×ˢ (Set.univ : Set (Split n)) ⊆
      {x : Sample n × Split n | (1 + ε) * (1 / 4) < fdp x.1 x.2} := by
    rintro ⟨u, s⟩ h
    change (1 + ε) * (1 / 4 : ℝ) < fdp u s
    rw [hE u h.1 s]
    linarith
  calc
    (1 / 4 : ℝ) ≤ (sampleLaw n).real E := hm
    _ = ((sampleLaw n).prod ν).real (E ×ˢ (Set.univ : Set (Split n))) := by
      simp [Measure.real, Measure.prod_prod]
    _ ≤ _ := measureReal_mono hsub

open Filter Topology in
/-- At α = 1/4 and δ = 1/8, the failure probability eventually exceeds δ for
every vanishing slack, including the rate in Theorem 1 with N = 4n. -/
theorem violates_theorem_one (ε : ℕ → ℝ) (hε : Tendsto ε atTop (𝓝 0)) :
    ∀ᶠ n in atTop, ∀ (ν : Measure (Split n)) [IsProbabilityMeasure ν],
      (1 / 8 : ℝ) < ((sampleLaw n).prod ν).real
        {x : Sample n × Split n | (1 + ε n) * (1 / 4) < fdp x.1 x.2} := by
  filter_upwards [eventually_gt_atTop (0 : ℕ), hε.eventually_lt_const (show (0 : ℝ) < 3 by norm_num)]
    with n hn hsmall ν hν
  exact (by norm_num : (1 / 8 : ℝ) < 1 / 4).trans_le (failure_probability hn _ hsmall ν)

open Filter Topology in
/-- The asserted eventual probability bound fails for the paper's uniform random split. -/
theorem theorem_one_false :
    ¬ ∃ ε : ℕ → ℝ, Tendsto ε atTop (𝓝 0) ∧
      ∀ᶠ n in atTop, ((sampleLaw n).prod (uniformSplit n)).real
        {x : Sample n × Split n | (1 + ε n) * (1 / 4) < fdp x.1 x.2} ≤ 1 / 8 := by
  rintro ⟨ε, hε, h⟩
  have he := (violates_theorem_one ε hε).and h
  obtain ⟨n, hn⟩ := he.exists
  exact (not_lt_of_ge hn.2) (hn.1 (uniformSplit n))

#print axioms data_and_training
#print axioms theorem_one_false

end AdaFDR
