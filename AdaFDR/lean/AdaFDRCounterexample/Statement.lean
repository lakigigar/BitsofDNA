import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.MeasureTheory.Constructions.Pi
import Mathlib.MeasureTheory.Integral.Lebesgue.Basic
import Mathlib.MeasureTheory.Measure.Lebesgue.Basic
import Mathlib.Probability.UniformOn
import Mathlib.Tactic

/-!
# Theorem 1 of Zhang, Xia & Zou (Nat. Commun. 2019, AdaFDR): the formal statement

Paper (Methods, "FDP control"):

  "we further require that for each fold, the best scale factor γ* should have a number of
   discoveries exceeding c₀N for some pre-specified small proportion c₀; failing to satisfy
   this condition will result in no rejection in this fold. ...
     γ* = sup {γ ≥ 0 : FDP̂_test(γ t*) ≤ α, D_test(γ t*) ≥ c₀N} ∪ {0}.        (7)
   Theorem 1 (FDP control). Assume that all null p-values Pᵢ ∈ H₀, conditional on the
   covariates, are independently and identically distributed (i.i.d.) following Unif[0,1].
   Then with probability at least 1-δ, AdaFDR with the modification (7) controls FDP at
   level (1+ε)α, where ε = O(√(log(1/δ)/(αN)))."

Supplementary Note 3.1 (proof): "the entire analysis is done while conditioning on the
hypotheses splitting, all covariates, the type of hypotheses, and the alternative p-values,
hence allowing arbitrary dependencies of them", and the threshold t* is only used as
"learned on fold 1 and applied on fold 2".  Accordingly the threshold below is an arbitrary
(positive) function of the training fold's (covariate, p-value) pairs, evaluated at the
testing hypothesis' covariate.

We formalise the *weakest* reasonable reading, so that refuting it refutes every stronger one:
* `ε = O(·)`: there exist `C` and `k₀` (allowed to depend on α, δ, c₀ and on the whole
  sequence of data-generating setups) such that the bound holds for all `k ≥ k₀`;
* "some pre-specified small c₀": the claim is only required for `c₀` below some threshold
  `c⋆ > 0`, which may also depend on α, δ and the setups.  (For large `c₀` the procedure
  rejects nothing, which is why `c₀` must be small.)
* setups only need to be given along a sequence with `N → ∞`;
* covariates are natural numbers (categories), a special case of the paper's covariates;
* the threshold of a testing hypothesis depends only on the training fold and its own
  covariate — a special case of a threshold learned on the training fold.

Discoveries and mirror counts are `D(t) = #{Pᵢ ≤ tᵢ}`, `M(t) = #{Pᵢ ≥ 1 - tᵢ}` over the
testing fold, the mirror estimate is `M/(D ∨ 1)`, and the rejections of the two folds are
united.  `cap = true` additionally imposes `γ tᵢ ≤ 1/2`, a repair that is *not* in the paper;
the counterexample covers both versions.
-/

open MeasureTheory ProbabilityTheory Set
open scoped ENNReal

noncomputable section

namespace AdaFDR

/-- Random splits carry the discrete σ-algebra. -/
instance instMeasurableSpaceFinset (ι : Type*) : MeasurableSpace (Finset ι) := ⊤

instance instDiscreteMeasurableSpaceFinset (ι : Type*) : DiscreteMeasurableSpace (Finset ι) :=
  ⟨fun _ => MeasurableSpace.measurableSet_top⟩

/-- The uniform distribution on `[0,1]`. -/
def unif01 : Measure ℝ := volume.restrict (Icc 0 1)

/-- Possible first folds: subsets of size `⌊N/2⌋`. -/
def halves (ι : Type*) [Fintype ι] [DecidableEq ι] : Finset (Finset ι) :=
  (Finset.univ : Finset ι).powersetCard (Fintype.card ι / 2)

/-- Law of the random split (Algorithm 1, step 1): uniform over halves. -/
def unifHalves (ι : Type*) [Fintype ι] [DecidableEq ι] : Measure (Finset ι) :=
  uniformOn (halves ι : Set (Finset ι))

/-! ## The procedure of Theorem 1 -/

section Procedure

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- The training data of fold `T`: its (covariate, p-value) pairs. -/
def trainData (x : ι → ℕ) (p : ι → ℝ) (T : Finset ι) : Multiset (ℕ × ℝ) :=
  T.val.map fun j => (x j, p j)

/-- Threshold shape on testing fold `T`, learned by `L` on the training fold `Tᶜ`. -/
def shape (L : Multiset (ℕ × ℝ) → ℕ → ℝ) (x : ι → ℕ) (p : ι → ℝ) (T : Finset ι) (i : ι) : ℝ :=
  L (trainData x p Tᶜ) (x i)

/-- `D(γ t)` on testing fold `T`. -/
def Dcount (p t : ι → ℝ) (T : Finset ι) (γ : ℝ) : ℕ :=
  (T.filter fun i => p i ≤ γ * t i).card

/-- `M(γ t)` on testing fold `T`. -/
def Mcount (p t : ι → ℝ) (T : Finset ι) (γ : ℝ) : ℕ :=
  (T.filter fun i => 1 - γ * t i ≤ p i).card

/-- The set in Eq. (7) (with the optional cap `γ tᵢ ≤ 1/2`). -/
def Admissible (α c0N : ℝ) (cap : Bool) (p t : ι → ℝ) (T : Finset ι) (γ : ℝ) : Prop :=
  0 ≤ γ ∧ (Mcount p t T γ : ℝ) ≤ α * max (Dcount p t T γ : ℝ) 1 ∧ c0N ≤ Dcount p t T γ ∧
    (cap = true → ∀ i ∈ T, γ * t i ≤ 1 / 2)

/-- `i` is rejected in testing fold `T`: `Pᵢ ≤ γ̂ tᵢ` with `γ̂ = sup (A ∪ {0})`, written as
"`Pᵢ ≤ b tᵢ` for every upper bound `b` of `A ∪ {0}`" so that an unbounded `A` (γ̂ = ∞)
rejects every hypothesis of the fold, as in the paper.  For bounded `A` and `tᵢ > 0` this is
exactly `Pᵢ ≤ (sSup (A ∪ {0})) tᵢ`. -/
def Rejected (α c0N : ℝ) (cap : Bool) (p t : ι → ℝ) (T : Finset ι) (i : ι) : Prop :=
  i ∈ T ∧ ∀ b : ℝ, 0 ≤ b → (∀ γ, Admissible α c0N cap p t T γ → γ ≤ b) → p i ≤ b * t i

open Classical in
/-- Rejections in testing fold `T`. -/
def foldRejections (α c0N : ℝ) (cap : Bool) (L : Multiset (ℕ × ℝ) → ℕ → ℝ) (x : ι → ℕ)
    (p : ι → ℝ) (T : Finset ι) : Finset ι :=
  T.filter fun i => Rejected α c0N cap p (shape L x p T) T i

/-- Union of the rejections of the two folds `S` and `Sᶜ`. -/
def rejections (α c0N : ℝ) (cap : Bool) (L : Multiset (ℕ × ℝ) → ℕ → ℝ) (x : ι → ℕ)
    (p : ι → ℝ) (S : Finset ι) : Finset ι :=
  foldRejections α c0N cap L x p S ∪ foldRejections α c0N cap L x p Sᶜ

end Procedure

/-- False discovery proportion; hypotheses are indexed by `ι0 ⊕ ι1`, nulls are `Sum.inl _`. -/
def fdp {ι0 ι1 : Type*} (R : Finset (ι0 ⊕ ι1)) : ℝ :=
  ((R.filter fun i => i.isLeft = true).card : ℝ) / max (R.card : ℝ) 1

/-! ## Data-generating setups allowed by Theorem 1 -/

/-- One multiple-testing problem satisfying the hypotheses of Theorem 1.
Hypotheses are `ι0 ⊕ ι1`; the nulls are `ι0`. -/
structure Setup : Type 1 where
  ι0 : Type
  ι1 : Type
  [fin0 : Fintype ι0]
  [fin1 : Fintype ι1]
  [dec0 : DecidableEq ι0]
  [dec1 : DecidableEq ι1]
  Ω : Type
  [mΩ : MeasurableSpace Ω]
  P : Measure Ω
  [prob : IsProbabilityMeasure P]
  /-- covariates (fixed) -/
  x : ι0 ⊕ ι1 → ℕ
  /-- p-values -/
  p : Ω → ι0 ⊕ ι1 → ℝ
  /-- the random first fold -/
  S : Ω → Finset (ι0 ⊕ ι1)
  /-- the threshold learner: training (covariate, p-value) pairs ↦ covariate ↦ threshold -/
  learner : Multiset (ℕ × ℝ) → ℕ → ℝ
  learner_pos : ∀ M c, 0 < learner M c
  p_meas : Measurable p
  S_meas : Measurable S
  /-- The null p-values are i.i.d. Unif[0,1] (covariates are fixed). -/
  null_iid_unif : P.map (fun ω (i : ι0) => p ω (Sum.inl i)) = Measure.pi fun _ => unif01
  /-- The split is uniform over halves and independent of the p-values. -/
  split_law : P.map (fun ω => (S ω, p ω)) = (unifHalves (ι0 ⊕ ι1)).prod (P.map p)

attribute [instance] Setup.fin0 Setup.fin1 Setup.dec0 Setup.dec1 Setup.mΩ Setup.prob

namespace Setup

variable (s : Setup)

/-- Number of hypotheses. -/
def N : ℕ := Fintype.card (s.ι0 ⊕ s.ι1)

/-- FDP of the Theorem 1 procedure at level `α` with discovery floor `c₀ N`. -/
def FDP (α c0 : ℝ) (cap : Bool) (ω : s.Ω) : ℝ :=
  fdp (rejections α (c0 * s.N) cap s.learner s.x (s.p ω) (s.S ω))

end Setup

/-- Theorem 1, weakest reading (see module docstring). -/
def Theorem1Claim (cap : Bool) : Prop :=
  ∀ α δ : ℝ, 0 < α → α < 1 → 0 < δ → δ < 1 →
  ∀ s : ℕ → Setup, StrictMono (fun k => (s k).N) →
  ∃ cstar : ℝ, 0 < cstar ∧ ∀ c0 : ℝ, 0 < c0 → c0 < cstar →
  ∃ C : ℝ, ∃ k0 : ℕ, ∀ k ≥ k0,
    ENNReal.ofReal (1 - δ) ≤ (s k).P {ω | (s k).FDP α c0 cap ω ≤
        (1 + C * Real.sqrt (Real.log (1 / δ) / (α * (s k).N))) * α}

end AdaFDR
