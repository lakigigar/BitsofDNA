import AdaFDRCounterexample.Split

/-!
# Linked-pair counterexample to AdaFDR Theorem 1

Each independent locus supplies a null p-value `U` and an alternative p-value `g U`.
The covariate is a single categorical locus label. The learner gives a testing
hypothesis shape 1 if its training-fold partner has p-value below 0.05, and a
small positive shape otherwise. The alternative transformation maps the lower
half of null p-values to values below 0.05 and satisfies `g u ≤ max u 0`.

The refutation uses Eq. (7) and a uniform independent half split, at nominal
level 0.10, with or without the threshold cap. It allows a Gaussian location
pair by choosing the shift so the mean alternative statistic has p-value 0.05.
-/

open MeasureTheory ProbabilityTheory Set
open scoped ENNReal

noncomputable section

namespace AdaFDR.LinkedPairs

abbrev Hyp (m : ℕ) := Fin m ⊕ Fin m

/-- Both members of a pair have the same locus label. -/
def cov (m : ℕ) : Hyp m → ℕ := Sum.elim Fin.val Fin.val

variable (g : ℝ → ℝ)

/-- The null and alternative share the same underlying uniform variable. -/
def pv (m : ℕ) (u : Fin m → ℝ) : Hyp m → ℝ := Sum.elim u (g ∘ u)

def eta (m : ℕ) : ℝ := 1 / (1000 * ((m : ℝ) + 1))

lemma eta_pos (m : ℕ) : 0 < eta m := by unfold eta; positivity

lemma eta_lt_one (m : ℕ) : eta m < 1 := by
  unfold eta
  rw [div_lt_one (by positivity)]
  have : (0 : ℝ) ≤ m := m.cast_nonneg
  linarith

open Classical in
/-- The threshold learner. -/
def learner (m : ℕ) (M : Multiset (ℕ × ℝ)) (c : ℕ) : ℝ :=
  if ∃ q : ℝ, (c, q) ∈ M ∧ q < 1 / 20 then 1 else eta m

abbrev Sp (m : ℕ) := (Fin m → ℝ) × Finset (Hyp m)

def μ1 (m : ℕ) : Measure (Fin m → ℝ) := Measure.pi fun _ => unif01

def μ (m : ℕ) : Measure (Sp m) := (μ1 m).prod (unifHalves (Hyp m))

instance (m : ℕ) : IsProbabilityMeasure (μ1 m) := by unfold μ1; infer_instance

instance (m : ℕ) : IsProbabilityMeasure (μ m) := by unfold μ; infer_instance

lemma measurable_pv (hg : Measurable g) (m : ℕ) : Measurable (pv g m) := by
  refine measurable_pi_lambda _ (fun i => ?_)
  rcases i with i | i
  · exact measurable_pi_apply i
  · exact hg.comp (measurable_pi_apply i)

lemma card_hyp (m : ℕ) : Fintype.card (Hyp m) = 2 * m := by
  simp [Hyp, Fintype.card_sum, two_mul]

def setupOf (hg : Measurable g) (m : ℕ) : Setup where
  ι0 := Fin m
  ι1 := Fin m
  Ω := Sp m
  P := μ m
  x := cov m
  p := fun ω => pv g m ω.1
  S := fun ω => ω.2
  learner := learner m
  learner_pos := by
    intro M c
    unfold learner
    split_ifs
    · exact one_pos
    · exact eta_pos m
  p_meas := (measurable_pv g hg m).comp measurable_fst
  S_meas := measurable_snd
  null_iid_unif := by
    have : (fun ω : Sp m => fun i : Fin m => pv g m ω.1 (Sum.inl i)) = Prod.fst := by
      funext ω i; rfl
    rw [this, μ, Measure.map_fst_prod, measure_univ, one_smul]
    rfl
  split_law := by
    have h1 : (μ m).map (fun ω : Sp m => pv g m ω.1) = (μ1 m).map (pv g m) := by
      rw [show (fun ω : Sp m => pv g m ω.1) = pv g m ∘ Prod.fst from rfl,
        ← Measure.map_map (measurable_pv g hg m) measurable_fst, μ, Measure.map_fst_prod,
        measure_univ, one_smul]
    have h2 : (μ m).map (fun ω : Sp m => (ω.2, pv g m ω.1))
        = (unifHalves (Hyp m)).prod ((μ1 m).map (pv g m)) := by
      rw [show (fun ω : Sp m => (ω.2, pv g m ω.1)) = Prod.map id (pv g m) ∘ Prod.swap from rfl,
        ← Measure.map_map (measurable_id.prodMap (measurable_pv g hg m)) measurable_swap, μ,
        Measure.prod_swap, ← Measure.map_prod_map _ _ measurable_id (measurable_pv g hg m),
        Measure.map_id]
    show (μ m).map (fun ω : Sp m => (ω.2, pv g m ω.1))
      = (unifHalves (Hyp m)).prod ((μ m).map (fun ω : Sp m => pv g m ω.1))
    rw [h1, h2]

def setup (hg : Measurable g) (k : ℕ) : Setup := setupOf g hg (2 * (k + 1))

lemma setup_N (hg : Measurable g) (k : ℕ) : (setup g hg k).N = 4 * (k + 1) := by
  show Fintype.card (Hyp (2 * (k + 1))) = _
  rw [card_hyp]; ring

lemma setup_strictMono (hg : Measurable g) : StrictMono fun k => (setup g hg k).N := by
  intro a b h
  simp only [setup_N g hg]
  omega

variable {m : ℕ}

lemma mem_trainData {x : Hyp m → ℕ} {p : Hyp m → ℝ} {T : Finset (Hyp m)} {c : ℕ} {q : ℝ} :
    (c, q) ∈ trainData x p T ↔ ∃ j ∈ T, x j = c ∧ p j = q := by
  simp [trainData, Multiset.mem_map, Prod.mk.injEq]

lemma learner_cases (M : Multiset (ℕ × ℝ)) (c : ℕ) :
    learner m M c = 1 ∨ learner m M c = eta m := by
  unfold learner; split_ifs <;> simp

lemma shape_le_one (u : Fin m → ℝ) (T : Finset (Hyp m)) (i : Hyp m) :
    shape (learner m) (cov m) (pv g m u) T i ≤ 1 := by
  unfold shape
  rcases learner_cases (m := m) (trainData (cov m) (pv g m u) Tᶜ) (cov m i) with h | h <;>
    rw [h]
  exact (eta_lt_one m).le

lemma shape_eq_one_iff (u : Fin m → ℝ) (T : Finset (Hyp m)) (i : Hyp m) :
    shape (learner m) (cov m) (pv g m u) T i = 1 ↔
      ∃ j ∈ Tᶜ, cov m j = cov m i ∧ pv g m u j < 1 / 20 := by
  unfold shape learner
  split_ifs with h
  · simp only [true_iff]
    obtain ⟨q, hq, hq5⟩ := h
    obtain ⟨j, hj, hx, hp⟩ := mem_trainData.1 hq
    exact ⟨j, hj, hx, hp ▸ hq5⟩
  · simp only [(eta_lt_one m).ne, false_iff]
    rintro ⟨j, hj, hx, hp⟩
    exact h ⟨pv g m u j, mem_trainData.2 ⟨j, hj, hx, rfl⟩, hp⟩

section Events

variable (m : ℕ)

/-- `i`'s null and linked alternative are in different folds. -/
def sep (i : Fin m) (T : Finset (Hyp m)) : Prop :=
  ((Sum.inl i : Hyp m) ∈ T ↔ (Sum.inr i : Hyp m) ∉ T)

def B (i : Fin m) : Set (Sp m) := {u | u i < 1 / 2} ×ˢ {T | sep m i T}

open Classical in
def V (ω : Sp m) : ℕ := (Finset.univ.filter fun i => ω ∈ B m i).card

def E1 : Set (Sp m) := {ω | 6 * m ≤ 25 * V m ω}

def E2 : Set (Sp m) := {ω | (∀ i, ω.1 i < 1 - eta m / 2) ∧ ω.2 ∈ halves (Hyp m)}

lemma measurableSet_B (i : Fin m) : MeasurableSet (B m i) :=
  (measurableSet_lt (measurable_pi_apply i) measurable_const).prod (MeasurableSet.of_discrete)

lemma V_eq_sum (ω : Sp m) : (V m ω : ℝ≥0∞) = ∑ i, (B m i).indicator 1 ω := by
  classical
  simp only [V, Finset.card_filter, Nat.cast_sum, Nat.cast_ite, Nat.cast_one, Nat.cast_zero,
    Set.indicator_apply, Pi.one_apply]

lemma measurable_V : Measurable fun ω => (V m ω : ℝ≥0∞) := by
  rw [show (fun ω => (V m ω : ℝ≥0∞)) = fun ω => ∑ i, (B m i).indicator 1 ω from
    funext (V_eq_sum m)]
  exact Finset.measurable_sum _ fun i _ => measurable_one.indicator (measurableSet_B m i)

lemma measurableSet_E1 : MeasurableSet (E1 m) := by
  have : E1 m = {ω | 6 * ((m : ℕ) : ℝ≥0∞) ≤ 25 * (V m ω : ℝ≥0∞)} := by
    ext ω
    simp only [E1, Set.mem_setOf_eq]
    constructor
    · intro h; exact_mod_cast h
    · intro h; exact_mod_cast h
  rw [this]
  exact measurableSet_le measurable_const (measurable_const.mul (measurable_V m))

lemma unif01_Iio : unif01 (Iio (1 / 2)) = ENNReal.ofReal (1 / 2) := by
  rw [unif01, Measure.restrict_apply measurableSet_Iio]
  have : Iio (1 / 2 : ℝ) ∩ Icc 0 1 = Ico 0 (1 / 2) := by
    ext y
    simp only [mem_inter_iff, mem_Iio, mem_Icc, mem_Ico]
    constructor
    · rintro ⟨h1, h2, _⟩; exact ⟨h2, h1⟩
    · rintro ⟨h1, h2⟩; exact ⟨h2, h1, by linarith⟩
  rw [this, Real.volume_Ico]; norm_num

lemma unif01_Ici {c : ℝ} (h0 : 0 ≤ c) : unif01 (Ici c) = ENNReal.ofReal (1 - c) := by
  rw [unif01, Measure.restrict_apply measurableSet_Ici]
  have : Ici c ∩ Icc 0 1 = Icc c 1 := by
    ext y
    simp only [mem_inter_iff, mem_Ici, mem_Icc]
    constructor
    · rintro ⟨h, _, h'⟩; exact ⟨h, h'⟩
    · rintro ⟨h, h'⟩; exact ⟨h, by linarith, h'⟩
  rw [this, Real.volume_Icc]

lemma μ1_coord (i : Fin m) {s : Set ℝ} (hs : MeasurableSet s) :
    μ1 m ((fun u => u i) ⁻¹' s) = unif01 s :=
  (measurePreserving_eval (fun _ : Fin m => unif01) i).measure_preimage hs.nullMeasurableSet

lemma μ_B_ge (k : ℕ) (hm : m = 2 * (k + 1)) (i : Fin m) :
    ENNReal.ofReal (1 / 4) ≤ μ m (B m i) := by
  rw [B, μ, Measure.prod_prod]
  have h1 : μ1 m {u | u i < 1 / 2} = ENNReal.ofReal (1 / 2) := by
    change μ1 m ((fun u => u i) ⁻¹' Iio (1 / 2)) = _
    rw [μ1_coord m i measurableSet_Iio, unif01_Iio]
  have h2 : ENNReal.ofReal (1 / 2) ≤ unifHalves (Hyp m) {T | sep m i T} := by
    rw [ENNReal.ofReal_div_of_pos (by norm_num : (0 : ℝ) < 2), ENNReal.ofReal_one,
      ENNReal.ofReal_ofNat, one_div]
    exact unifHalves_split_ge (by simp) (r := 2 * k) (by rw [card_hyp]; omega)
  rw [h1]
  calc _ = ENNReal.ofReal (1 / 2) * ENNReal.ofReal (1 / 2) := by
           rw [← ENNReal.ofReal_mul (by norm_num)]
           norm_num
    _ ≤ _ := by gcongr

/-- Reverse Markov: the expected selected-null count is at least `m/4`. -/
lemma μ_E1_ge (k : ℕ) (hm : m = 2 * (k + 1)) : ENNReal.ofReal (1 / 100) ≤ μ m (E1 m) := by
  have hmpos : (m : ℝ≥0∞) ≠ 0 := by rw [hm]; exact_mod_cast (by omega : 2 * (k + 1) ≠ 0)
  have hmtop : (m : ℝ≥0∞) ≠ ⊤ := ENNReal.natCast_ne_top m
  have hE : (m : ℝ≥0∞) * ENNReal.ofReal (1 / 4) ≤ ∫⁻ ω, (V m ω : ℝ≥0∞) ∂μ m := by
    rw [show (fun ω => (V m ω : ℝ≥0∞)) = fun ω => ∑ i, (B m i).indicator 1 ω from
      funext (V_eq_sum m),
      lintegral_finsetSum _ fun i _ => measurable_one.indicator (measurableSet_B m i)]
    simp_rw [lintegral_indicator_one (measurableSet_B m _)]
    calc (m : ℝ≥0∞) * ENNReal.ofReal (1 / 4) = ∑ _i : Fin m, (ENNReal.ofReal (1 / 4) : ℝ≥0∞) := by simp
      _ ≤ _ := Finset.sum_le_sum fun i _ => μ_B_ge m k hm i
  have hpt : ∀ ω, 100 * (V m ω : ℝ≥0∞) ≤ (100 * m : ℝ≥0∞) * (E1 m).indicator 1 ω + 24 * m := by
    intro ω
    have hVm : V m ω ≤ m := by
      classical
      unfold V
      exact le_trans (Finset.card_filter_le _ _) (by simp)
    by_cases h : ω ∈ E1 m
    · rw [Set.indicator_of_mem h, Pi.one_apply, mul_one]
      calc 100 * (V m ω : ℝ≥0∞) ≤ 100 * m := by gcongr
        _ ≤ _ := le_self_add
    · rw [Set.indicator_of_notMem h, mul_zero, zero_add]
      simp only [E1, Set.mem_setOf_eq, not_le] at h
      exact_mod_cast (by omega : 100 * V m ω ≤ 24 * m)
  have hint : 100 * ∫⁻ ω, (V m ω : ℝ≥0∞) ∂μ m ≤ 100 * m * μ m (E1 m) + 24 * m := by
    rw [← lintegral_const_mul _ (measurable_V m)]
    calc ∫⁻ ω, 100 * (V m ω : ℝ≥0∞) ∂μ m
        ≤ ∫⁻ ω, ((100 * m : ℝ≥0∞) * (E1 m).indicator 1 ω + 24 * m) ∂μ m := lintegral_mono hpt
      _ = 100 * m * μ m (E1 m) + 24 * m := by
        rw [lintegral_add_right _ measurable_const, lintegral_const_mul _
          (measurable_one.indicator (measurableSet_E1 m)), lintegral_indicator_one
          (measurableSet_E1 m), lintegral_const, measure_univ, mul_one]
  have h2 : (m : ℝ≥0∞) + 24 * m ≤ 100 * m * μ m (E1 m) + 24 * m := by
    calc (m : ℝ≥0∞) + 24 * m = 100 * ((m : ℝ≥0∞) * ENNReal.ofReal (1 / 4)) := by
          rw [← one_add_mul, mul_left_comm]
          rw [← ENNReal.ofReal_ofNat 100, ← ENNReal.ofReal_mul (by norm_num)]
          norm_num
          exact mul_comm _ _
      _ ≤ 100 * ∫⁻ ω, (V m ω : ℝ≥0∞) ∂μ m := by gcongr
      _ ≤ _ := hint
  have h3 : (m : ℝ≥0∞) * 1 ≤ m * (100 * μ m (E1 m)) := by
    rw [mul_one, ← mul_assoc, mul_comm (m : ℝ≥0∞) 100]
    exact (ENNReal.add_le_add_iff_right (by finiteness)).1 h2
  have h4 : 1 ≤ 100 * μ m (E1 m) := (ENNReal.mul_le_mul_iff_right hmpos hmtop).1 h3
  rw [ENNReal.ofReal_div_of_pos (by norm_num : (0 : ℝ) < 100), ENNReal.ofReal_one,
    ENNReal.ofReal_ofNat, one_div]
  exact (ENNReal.inv_le_iff_le_mul (fun _ => by simp) (fun h => by simp at h)).2 h4

lemma μ_E2c_le :
    μ m (E2 m)ᶜ ≤ ENNReal.ofReal (1 / 2000) := by
  have hc0 : 0 ≤ 1 - eta m / 2 := by have := eta_lt_one m; linarith
  have hsub : (E2 m)ᶜ ⊆ (⋃ i : Fin m, {ω : Sp m | 1 - eta m / 2 ≤ ω.1 i}) ∪
      {ω : Sp m | ω.2 ∉ halves (Hyp m)} := by
    intro ω hω
    simp only [E2, Set.mem_compl_iff, Set.mem_setOf_eq, not_and_or, not_forall, not_lt] at hω
    rcases hω with ⟨i, hi⟩ | h
    · exact Or.inl (Set.mem_iUnion.2 ⟨i, hi⟩)
    · exact Or.inr h
  have hcoord : ∀ i : Fin m, μ m {ω : Sp m | 1 - eta m / 2 ≤ ω.1 i}
      = ENNReal.ofReal (eta m / 2) := by
    intro i
    have : {ω : Sp m | 1 - eta m / 2 ≤ ω.1 i} = ((fun u => u i) ⁻¹' Ici (1 - eta m / 2)) ×ˢ univ := by
      ext ω; simp
    rw [this, μ, Measure.prod_prod, measure_univ, mul_one, μ1_coord m i measurableSet_Ici,
      unif01_Ici hc0]
    congr 1; ring
  have hsplit : μ m {ω : Sp m | ω.2 ∉ halves (Hyp m)} = 0 := by
    have : {ω : Sp m | ω.2 ∉ halves (Hyp m)} = univ ×ˢ (↑(halves (Hyp m)) : Set (Finset (Hyp m)))ᶜ := by
      ext ω; simp
    rw [this, μ, Measure.prod_prod, unifHalves, uniformOn, cond_apply (MeasurableSet.of_discrete)]
    simp
  calc μ m (E2 m)ᶜ ≤ μ m ((⋃ i : Fin m, {ω : Sp m | 1 - eta m / 2 ≤ ω.1 i}) ∪
        {ω : Sp m | ω.2 ∉ halves (Hyp m)}) := measure_mono hsub
    _ ≤ ∑ i : Fin m, μ m {ω : Sp m | 1 - eta m / 2 ≤ ω.1 i} + 0 := by
        rw [← hsplit]
        exact (measure_union_le _ _).trans (by gcongr; exact measure_iUnion_fintype_le _ _)
    _ = ENNReal.ofReal (m * (eta m / 2)) := by
        simp only [hcoord, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul,
          add_zero]
        rw [ENNReal.ofReal_mul (by positivity), ENNReal.ofReal_natCast]
    _ ≤ ENNReal.ofReal (1 / 2000) := by
        apply ENNReal.ofReal_le_ofReal
        unfold eta
        have hm0 : (0 : ℝ) ≤ m := m.cast_nonneg
        rw [show (m : ℝ) * (1 / (1000 * ((m : ℝ) + 1)) / 2) = m / (2000 * (m + 1)) by
          field_simp; ring]
        rw [div_le_div_iff₀ (by positivity) (by norm_num)]
        nlinarith

end Events


section Deterministic

variable (htrigger : ∀ a, g a < 1 / 20 ↔ a < 1 / 2)
variable (hdom : ∀ a, g a ≤ max a 0)
include htrigger hdom

lemma selected_small (u : Fin m → ℝ) (T : Finset (Hyp m)) (i : Hyp m)
    (hi : i ∈ T) (ht : shape (learner m) (cov m) (pv g m u) T i = 1) :
    pv g m u i < 1 / 2 := by
  obtain ⟨j, hj, hc, hp⟩ := (shape_eq_one_iff g u T i).1 ht
  have hji : j ≠ i := fun h => Finset.mem_compl.1 hj (h ▸ hi)
  rcases i with i | i <;> rcases j with j | j
  · exact (hji (congrArg Sum.inl (Fin.ext hc))).elim
  · have e : j = i := Fin.ext hc
    subst j
    exact (htrigger (u i)).1 hp
  · have e : j = i := Fin.ext hc
    subst j
    exact (hdom (u i)).trans_lt (max_lt (by change u i < 1 / 20 at hp; linarith)
      (by norm_num))
  · exact (hji (congrArg Sum.inr (Fin.ext hc))).elim

omit htrigger hdom in
open Classical in
/-- The nulls whose partners reveal small p-values in this testing fold. -/
def selectedNulls (u : Fin m → ℝ) (T : Finset (Hyp m)) : Finset (Fin m) :=
  Finset.univ.filter fun i => u i < 1 / 2 ∧ (Sum.inl i : Hyp m) ∈ T ∧
    (Sum.inr i : Hyp m) ∉ T

omit hdom in
lemma selectedNull_shape (u : Fin m → ℝ) (T : Finset (Hyp m)) {i : Fin m}
    (hi : i ∈ selectedNulls u T) :
    shape (learner m) (cov m) (pv g m u) T (Sum.inl i) = 1 := by
  simp only [selectedNulls, Finset.mem_filter, Finset.mem_univ, true_and] at hi
  exact (shape_eq_one_iff g u T _).2
    ⟨Sum.inr i, Finset.mem_compl.2 hi.2.2, rfl, (htrigger _).2 hi.1⟩

lemma half_admissible (u : Fin m → ℝ) (T : Finset (Hyp m))
    (hu : ∀ i, u i < 1 - eta m / 2) (c0N : ℝ) (cap : Bool)
    (hc : c0N ≤ (selectedNulls u T).card) :
    Admissible (1 / 10) c0N cap (pv g m u) (shape (learner m) (cov m) (pv g m u) T) T
      (1 / 2) := by
  classical
  have hd : (selectedNulls u T).card ≤
      Dcount (pv g m u) (shape (learner m) (cov m) (pv g m u) T) T (1 / 2) := by
    rw [← Finset.card_image_of_injective _ (f := fun i => (Sum.inl i : Hyp m)) Sum.inl_injective]
    apply Finset.card_le_card
    rintro _ hj
    obtain ⟨i, hi, rfl⟩ := Finset.mem_image.1 hj
    have hs := selectedNull_shape g htrigger u T hi
    simp only [selectedNulls, Finset.mem_filter, Finset.mem_univ, true_and] at hi
    exact Finset.mem_filter.2 ⟨hi.2.1, by rw [hs, mul_one]; exact hi.1.le⟩
  have hm : Mcount (pv g m u) (shape (learner m) (cov m) (pv g m u) T) T (1 / 2) = 0 := by
    apply Finset.card_eq_zero.2
    apply Finset.eq_empty_iff_forall_notMem.2
    intro i hi
    obtain ⟨hiT, hiMirror⟩ := Finset.mem_filter.1 hi
    rcases learner_cases (m := m) (trainData (cov m) (pv g m u) Tᶜ) (cov m i) with ht | ht
    · have hsmall := selected_small g htrigger hdom u T i hiT ht
      change 1 - (1 / 2) * shape (learner m) (cov m) (pv g m u) T i ≤ pv g m u i at hiMirror
      rw [show shape (learner m) (cov m) (pv g m u) T i = 1 from ht] at hiMirror
      linarith
    · change 1 - (1 / 2) * shape (learner m) (cov m) (pv g m u) T i ≤ pv g m u i at hiMirror
      rw [show shape (learner m) (cov m) (pv g m u) T i = eta m from ht] at hiMirror
      rcases i with i | i
      · change _ ≤ u i at hiMirror
        linarith [hu i]
      · change _ ≤ g (u i) at hiMirror
        have htop : (0 : ℝ) < 1 - eta m / 2 := by linarith [eta_lt_one m]
        linarith [(hdom (u i)).trans_lt (max_lt (hu i) htop)]
  refine ⟨by norm_num, ?_, hc.trans (by exact_mod_cast hd), fun _ i _ => ?_⟩
  · rw [hm, Nat.cast_zero]
    positivity
  · linarith [shape_le_one g u T i]

omit htrigger hdom in
lemma selectedNulls_partition (ω : Sp m) :
    V m ω = (selectedNulls ω.1 ω.2).card + (selectedNulls ω.1 ω.2ᶜ).card := by
  classical
  have h : (Finset.univ.filter fun i => ω ∈ B m i) =
      selectedNulls ω.1 ω.2 ∪ selectedNulls ω.1 ω.2ᶜ := by
    ext i
    simp only [B, Set.mem_prod, Set.mem_setOf_eq, sep, selectedNulls, Finset.mem_filter,
      Finset.mem_univ, true_and, Finset.mem_union, Finset.mem_compl]
    tauto
  unfold V
  rw [h, Finset.card_union_of_disjoint]
  rw [Finset.disjoint_left]
  intro i h₁ h₂
  simp only [selectedNulls, Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_compl] at h₁ h₂
  exact h₂.2.1 h₁.2.1

lemma fdp_ge (m : ℕ) (hm : 0 < m) (ω : Sp m) (h1 : ω ∈ E1 m)
    (h2 : ω ∈ E2 m) (c0N : ℝ) (cap : Bool) (hc : c0N ≤ 3 * m / 25) :
    (3 : ℝ) / 28 ≤ fdp (rejections (1 / 10) c0N cap (learner m) (cov m) (pv g m ω.1) ω.2) := by
  classical
  obtain ⟨hu, _⟩ := h2
  have hcount : 6 * m ≤ 25 * V m ω := h1
  rw [selectedNulls_partition] at hcount
  obtain ⟨T, hT, hbig⟩ : ∃ T, (T = ω.2 ∨ T = ω.2ᶜ) ∧
      3 * m ≤ 25 * (selectedNulls ω.1 T).card := by
    by_cases h : 3 * m ≤ 25 * (selectedNulls ω.1 ω.2).card
    · exact ⟨_, Or.inl rfl, h⟩
    · exact ⟨_, Or.inr rfl, by omega⟩
  have hbig' : (3 : ℝ) * m ≤ 25 * (selectedNulls ω.1 T).card := by exact_mod_cast hbig
  have ha := half_admissible g htrigger hdom ω.1 T hu c0N cap (by linarith)
  let R := rejections (1 / 10) c0N cap (learner m) (cov m) (pv g m ω.1) ω.2
  have hsub : ((selectedNulls ω.1 T).image (fun i => (Sum.inl i : Hyp m))) ⊆
      R.filter fun i => i.isLeft = true := by
    intro _ hj
    obtain ⟨i, hi, rfl⟩ := Finset.mem_image.1 hj
    have hs := selectedNull_shape g htrigger ω.1 T hi
    simp only [selectedNulls, Finset.mem_filter, Finset.mem_univ, true_and] at hi
    have hj : (Sum.inl i : Hyp m) ∈
        foldRejections (1 / 10) c0N cap (learner m) (cov m) (pv g m ω.1) T :=
      Finset.mem_filter.2 ⟨hi.2.1, hi.2.1, fun b _ hb => by
        rw [hs, mul_one]
        exact hi.1.le.trans (hb _ ha)⟩
    refine Finset.mem_filter.2 ⟨?_, rfl⟩
    rcases hT with rfl | rfl
    · exact Finset.mem_union_left _ hj
    · exact Finset.mem_union_right _ hj
  let V := (R.filter fun i => i.isLeft = true).card
  let A := (R.filter fun i => ¬ i.isLeft = true).card
  have hV : (selectedNulls ω.1 T).card ≤ V := by
    rw [← Finset.card_image_of_injective _ (f := fun i => (Sum.inl i : Hyp m)) Sum.inl_injective]
    exact Finset.card_le_card hsub
  have hA : A ≤ m := by
    calc A ≤ ((Finset.univ : Finset (Fin m)).image (fun i => (Sum.inr i : Hyp m))).card := by
           apply Finset.card_le_card
           intro j hj
           rcases j with j | j
           · simp at hj
           · simp
      _ ≤ _ := by simpa using
        (Finset.card_image_le (s := (Finset.univ : Finset (Fin m)))
          (f := fun i => (Sum.inr i : Hyp m)))
  have hR : V + A = R.card := Finset.card_filter_add_card_filter_not _
  have hnonempty : 1 ≤ R.card := by omega
  have hRpos : (0 : ℝ) < R.card := by exact_mod_cast (by omega : 0 < R.card)
  have hVr : (3 : ℝ) * m ≤ 25 * V :=
    hbig'.trans (by gcongr)
  have hAr : (A : ℝ) ≤ m := by exact_mod_cast hA
  change (3 : ℝ) / 28 ≤ (V : ℝ) / max (R.card : ℝ) 1
  rw [max_eq_left (by exact_mod_cast hnonempty), le_div_iff₀ hRpos, ← hR]
  push_cast
  linarith

end Deterministic

lemma threshold_lt (C : ℝ) (k : ℕ) (hk : 1000000 * C ^ 2 ≤ k) :
    (1 + C * Real.sqrt (Real.log (1 / (1 / 200)) / (1 / 10 * ((4 * (k + 1) : ℕ) : ℝ))))
      * (1 / 10) < 3 / 28 := by
  set X := Real.log (1 / (1 / 200)) / (1 / 10 * ((4 * (k + 1) : ℕ) : ℝ)) with hX
  have hk1 : (0 : ℝ) < k + 1 := by positivity
  have hlog : Real.log (1 / (1 / 200)) ≤ 199 := by
    have := Real.log_le_sub_one_of_pos (show (0 : ℝ) < 1 / (1 / 200) by norm_num)
    norm_num at this ⊢; linarith
  have hlog0 : 0 ≤ Real.log (1 / (1 / 200)) := Real.log_nonneg (by norm_num)
  have hX0 : 0 ≤ X := by rw [hX]; positivity
  have hXle : X ≤ 500 / (k + 1) := by
    rw [hX, div_le_div_iff₀ (by push_cast; positivity) hk1]
    push_cast; nlinarith
  have hCX : C ^ 2 * X ≤ (1 / 20) ^ 2 := by
    calc C ^ 2 * X ≤ C ^ 2 * (500 / (k + 1)) := by gcongr
      _ = 500 * C ^ 2 / (k + 1) := by ring
      _ ≤ (1 / 20) ^ 2 := by
        rw [div_le_iff₀ hk1]
        nlinarith
  have hε : C * Real.sqrt X ≤ 1 / 20 := by
    calc C * Real.sqrt X ≤ |C| * Real.sqrt X := by
          gcongr; exact le_abs_self C
      _ = Real.sqrt (C ^ 2 * X) := by
          rw [Real.sqrt_mul (sq_nonneg C), Real.sqrt_sq_eq_abs]
      _ ≤ 1 / 20 := by
        exact (Real.sqrt_le_sqrt hCX).trans_eq (Real.sqrt_sq (by norm_num))
  linarith


/-- Finite-size lower bound for the linked-pair family, at the paper's 10% nominal level. -/
theorem failure_probability (hg : Measurable g)
    (htrigger : ∀ a, g a < 1 / 20 ↔ a < 1 / 2) (hdom : ∀ a, g a ≤ max a 0)
    (k : ℕ) (c0 : ℝ) (hc0 : c0 ≤ 3 / 50) (cap : Bool) :
    ENNReal.ofReal (19 / 2000) ≤
      (setup g hg k).P {ω | 3 / 28 ≤ (setup g hg k).FDP (1 / 10) c0 cap ω} := by
  let m := 2 * (k + 1)
  have hm : 0 < m := by dsimp [m]; omega
  have hc : c0 * ((setup g hg k).N : ℝ) ≤ 3 * m / 25 := by
    rw [setup_N]
    dsimp [m]
    push_cast
    nlinarith
  have hsub : E1 m ∩ E2 m ⊆ {ω | 3 / 28 ≤ (setup g hg k).FDP (1 / 10) c0 cap ω} :=
    fun ω h => fdp_ge g htrigger hdom m hm ω h.1 h.2 _ cap hc
  have hpart : E1 m ⊆ (E1 m ∩ E2 m) ∪ (E2 m)ᶜ := by
    intro ω h
    by_cases h' : ω ∈ E2 m
    · exact Or.inl ⟨h, h'⟩
    · exact Or.inr h'
  have h1 := μ_E1_ge m k rfl
  have h2 := μ_E2c_le m
  have hbound := (h1.trans (measure_mono hpart)).trans
    ((measure_union_le _ _).trans (add_le_add_right h2 _))
  have ht : ENNReal.ofReal (19 / 2000) + ENNReal.ofReal (1 / 2000) = ENNReal.ofReal (1 / 100) := by
    rw [← ENNReal.ofReal_add (by norm_num) (by norm_num)]
    norm_num
  rw [← ht] at hbound
  exact ((ENNReal.add_le_add_iff_right (by finiteness)).1 hbound).trans (measure_mono hsub)

/-- Refute the claimed bound for every measurable member of this linked-pair family. -/
theorem theorem1_false_for (hg : Measurable g)
    (htrigger : ∀ a, g a < 1 / 20 ↔ a < 1 / 2) (hdom : ∀ a, g a ≤ max a 0)
    (cap : Bool) : ¬ Theorem1Claim cap := by
  intro h
  obtain ⟨cstar, hcs, hc⟩ := h (1 / 10) (1 / 200) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (setup g hg) (setup_strictMono g hg)
  set c0 : ℝ := min (cstar / 2) (3 / 50)
  have hc0pos : 0 < c0 := lt_min (by linarith) (by norm_num)
  have hc0lt : c0 < cstar := lt_of_le_of_lt (min_le_left _ _) (by linarith)
  obtain ⟨C, k0, hk⟩ := hc c0 hc0pos hc0lt
  let k := max k0 (Nat.ceil (1000000 * C ^ 2))
  have hkC : 1000000 * C ^ 2 ≤ k :=
    (Nat.le_ceil _).trans (by exact_mod_cast le_max_right k0 _)
  have hP := hk k (le_max_left _ _)
  let s := setup g hg k
  let thr := (1 + C * Real.sqrt (Real.log (1 / (1 / 200)) / (1 / 10 * (s.N : ℝ)))) * (1 / 10)
  have hthr : thr < 3 / 28 := by
    dsimp only [thr, s]
    rw [setup_N]
    exact threshold_lt C k hkC
  let e : Set s.Ω := {ω | s.FDP (1 / 10) c0 cap ω ≤ thr}
  -- The explicit good event suffices, without requiring measurability of the supremum.
  let m := 2 * (k + 1)
  have hm : 0 < m := by dsimp [m]; omega
  have hc' : c0 * (s.N : ℝ) ≤ 3 * m / 25 := by
    dsimp only [s, m]
    rw [setup_N]
    push_cast
    have hc0 : c0 ≤ 3 / 50 := min_le_right _ _
    nlinarith
  have hsub : e ⊆ (E1 m ∩ E2 m)ᶜ := by
    intro ω hω hgood
    have hlow := fdp_ge g htrigger hdom m hm ω hgood.1 hgood.2 _ cap hc'
    exact (not_le_of_gt hthr) (hlow.trans hω)
  have hbound : s.P e ≤ (1 - ENNReal.ofReal (1 / 100)) + ENNReal.ofReal (1 / 2000) := by
    calc _ ≤ μ m (E1 m ∩ E2 m)ᶜ := measure_mono hsub
      _ = μ m ((E1 m)ᶜ ∪ (E2 m)ᶜ) := by rw [Set.compl_inter]
      _ ≤ μ m (E1 m)ᶜ + μ m (E2 m)ᶜ := measure_union_le _ _
      _ ≤ _ := by
        rw [prob_compl_eq_one_sub (measurableSet_E1 m)]
        gcongr
        · exact μ_E1_ge m k rfl
        · exact μ_E2c_le m
  have hfin : (1 - ENNReal.ofReal (1 / 100)) + ENNReal.ofReal (1 / 2000) <
      ENNReal.ofReal (1 - 1 / 200) := by
    rw [← ENNReal.ofReal_one, ← ENNReal.ofReal_sub 1 (show (0 : ℝ) ≤ 1 / 100 by norm_num),
      ← ENNReal.ofReal_add (by norm_num) (by norm_num)]
    exact (ENNReal.ofReal_lt_ofReal_iff (by norm_num)).2 (by norm_num)
  exact (not_le_of_gt (hbound.trans_lt hfin)) hP

/-- An explicit alternative distribution witnesses the refutation. -/
theorem theorem1_false (cap : Bool) : ¬ Theorem1Claim cap := by
  apply theorem1_false_for (fun u => u / 10)
  · exact measurable_id.div_const 10
  · intro u
    constructor <;> intro h <;> linarith
  · intro u
    by_cases h : 0 ≤ u
    · rw [max_eq_left h]
      linarith
    · rw [max_eq_right (by linarith)]
      linarith

end AdaFDR.LinkedPairs
