import AdaFDRCounterexample.Statement

/-!
# The uniform half-split separates a fixed pair with probability ≥ 1/2
-/

open MeasureTheory ProbabilityTheory Finset
open scoped ENNReal

noncomputable section

namespace AdaFDR

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

lemma halves_nonempty : (halves ι).Nonempty := by
  unfold halves
  exact powersetCard_nonempty.mpr (by simpa using Nat.div_le_self _ 2)

instance : IsProbabilityMeasure unif01 :=
  ⟨by simp [unif01, Real.volume_Icc]⟩

instance : IsProbabilityMeasure (unifHalves ι) :=
  isProbabilityMeasure_uniformOn (Finset.finite_toSet _) (Finset.coe_nonempty.mpr halves_nonempty)

/-- Subsets of size `n` containing `a` but not `b` are counted by `choose (N-2) (n-1)`. -/
lemma card_aOnly {a b : ι} (hab : a ≠ b) {n : ℕ} (hn : 1 ≤ n) :
    ((univ.powersetCard n).filter fun T : Finset ι => a ∈ T ∧ b ∉ T).card
      = (Fintype.card ι - 2).choose (n - 1) := by
  set U : Finset ι := (univ.erase a).erase b with hU
  have haU : a ∉ U := by simp [hU]
  have hbU : b ∉ U := by simp [hU]
  have hUcard : U.card = Fintype.card ι - 2 := by
    rw [hU, card_erase_of_mem (by simp [Ne.symm hab]), card_erase_of_mem (mem_univ a), card_univ]
    omega
  rw [← hUcard, ← card_powersetCard]
  apply card_nbij' (fun T => T.erase a) (fun T => insert a T)
  · intro T hT
    change T ∈ (univ.powersetCard n).filter _ at hT
    change T.erase a ∈ U.powersetCard (n - 1)
    simp only [mem_filter, mem_powersetCard, subset_univ, true_and] at hT
    obtain ⟨hcard, haT, hbT⟩ := hT
    simp only [mem_powersetCard]
    refine ⟨?_, by rw [card_erase_of_mem haT, hcard]⟩
    intro y hy
    rw [mem_erase] at hy
    have hyb : y ≠ b := fun h => hbT (h ▸ hy.2)
    simp [hU, hy.1, hyb]
  · intro T hT
    change T ∈ U.powersetCard (n - 1) at hT
    change insert a T ∈ (univ.powersetCard n).filter _
    simp only [mem_powersetCard] at hT
    obtain ⟨hsub, hcard⟩ := hT
    have haT : a ∉ T := fun h => haU (hsub h)
    have hbT : b ∉ T := fun h => hbU (hsub h)
    simp only [mem_filter, mem_powersetCard, subset_univ, true_and, mem_insert, true_or]
    refine ⟨by rw [card_insert_of_notMem haT, hcard]; omega, ?_⟩
    rintro (h | h)
    · exact hab h.symm
    · exact hbT h
  · intro T hT
    change T ∈ (univ.powersetCard n).filter _ at hT
    simp only [mem_filter] at hT
    exact insert_erase hT.2.1
  · intro T hT
    change T ∈ U.powersetCard (n - 1) at hT
    simp only [mem_powersetCard] at hT
    exact erase_insert (fun h => haU (hT.1 h))

/-- Pascal twice plus unimodality: `C(2r+4, r+2) ≤ 4 C(2r+2, r+1)`. -/
lemma choose_central_le (r : ℕ) :
    (2 * r + 4).choose (r + 2) ≤ 4 * (2 * r + 2).choose (r + 1) := by
  have e : (2 * r + 4).choose (r + 2)
      = (2 * r + 2).choose r + 2 * (2 * r + 2).choose (r + 1) + (2 * r + 2).choose (r + 2) := by
    let a := 2 * r + 2
    have h : (a + 1 + 1).choose (r + 1 + 1) =
        (a.choose r + a.choose (r + 1)) + (a.choose (r + 1) + a.choose (r + 1 + 1)) := by
      exact (Nat.choose_succ_succ (a + 1) (r + 1)).trans
        (congrArg₂ (· + ·) (Nat.choose_succ_succ a r) (Nat.choose_succ_succ a (r + 1)))
    rw [show 2 * r + 4 = a + 1 + 1 by dsimp [a],
      show r + 2 = r + 1 + 1 by omega, h]
    change _ = a.choose r + 2 * a.choose (r + 1) + a.choose (r + 1 + 1)
    ring
  have hmid : (2 * r + 2) / 2 = r + 1 := by omega
  have h0 := Nat.choose_le_middle r (2 * r + 2)
  have h2 := Nat.choose_le_middle (r + 2) (2 * r + 2)
  rw [hmid] at h0 h2
  omega

/-- Counting form: at least half of all halves separate `a` and `b`. -/
lemma card_halves_le_two_mul_split {a b : ι} (hab : a ≠ b) {r : ℕ}
    (hN : Fintype.card ι = 2 * r + 4) :
    (halves ι).card ≤ 2 * ((halves ι).filter fun T => (a ∈ T ↔ b ∉ T)).card := by
  have hn : Fintype.card ι / 2 = r + 2 := by omega
  have hA := card_aOnly (ι := ι) hab (n := r + 2) (by omega)
  have hB := card_aOnly (ι := ι) (Ne.symm hab) (n := r + 2) (by omega)
  rw [hN, show 2 * r + 4 - 2 = 2 * r + 2 by omega, show r + 2 - 1 = r + 1 by omega] at hA hB
  have hdisj : Disjoint ((univ.powersetCard (r + 2)).filter fun T : Finset ι => a ∈ T ∧ b ∉ T)
      ((univ.powersetCard (r + 2)).filter fun T : Finset ι => b ∈ T ∧ a ∉ T) := by
    rw [disjoint_filter]
    intro T _ h1 h2
    exact h2.2 h1.1
  have hsub : ((univ.powersetCard (r + 2)).filter fun T : Finset ι => a ∈ T ∧ b ∉ T) ∪
      ((univ.powersetCard (r + 2)).filter fun T : Finset ι => b ∈ T ∧ a ∉ T) ⊆
      (halves ι).filter fun T => (a ∈ T ↔ b ∉ T) := by
    intro T hT
    simp only [mem_union, mem_filter] at hT
    simp only [halves, hn, mem_filter]
    rcases hT with ⟨h, h1, h2⟩ | ⟨h, h1, h2⟩
    · exact ⟨h, by tauto⟩
    · exact ⟨h, by tauto⟩
  have hle := card_le_card hsub
  rw [card_union_of_disjoint hdisj, hA, hB] at hle
  have hcard : (halves ι).card = (2 * r + 4).choose (r + 2) := by
    rw [halves, card_powersetCard, card_univ, hn, hN]
  have := choose_central_le r
  omega

/-- Probability form. -/
lemma unifHalves_split_ge {a b : ι} (hab : a ≠ b) {r : ℕ} (hN : Fintype.card ι = 2 * r + 4) :
    (2⁻¹ : ℝ≥0∞) ≤ unifHalves ι {T | (a ∈ T ↔ b ∉ T)} := by
  rw [unifHalves, uniformOn, cond_apply (MeasurableSet.of_discrete)]
  rw [mul_comm, ← div_eq_mul_inv]
  have hset : (halves ι : Set (Finset ι)) ∩ {T | (a ∈ T ↔ b ∉ T)}
      = ↑((halves ι).filter fun T => (a ∈ T ↔ b ∉ T)) := by
    ext T; simp
  rw [hset, Measure.count_apply_finset, Measure.count_apply_finset]
  have hpos : ((halves ι).card : ℝ≥0∞) ≠ 0 := by
    exact_mod_cast (Finset.card_pos.mpr halves_nonempty).ne'
  rw [ENNReal.le_div_iff_mul_le (Or.inl hpos) (Or.inl (ENNReal.natCast_ne_top _))]
  have h := card_halves_le_two_mul_split (ι := ι) hab hN
  calc 2⁻¹ * ((halves ι).card : ℝ≥0∞)
      ≤ 2⁻¹ * ((2 * ((halves ι).filter fun T => (a ∈ T ↔ b ∉ T)).card : ℕ) : ℝ≥0∞) := by
        gcongr
    _ = (((halves ι).filter fun T => (a ∈ T ↔ b ∉ T)).card : ℝ≥0∞) := by
        push_cast
        rw [← mul_assoc, ENNReal.inv_mul_cancel (by norm_num) (by norm_num), one_mul]

end AdaFDR
