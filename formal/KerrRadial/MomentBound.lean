import KerrRadial.Basic
import Mathlib.Tactic.Linarith

/-!
Recover the first moment on [0,1] from the constant and higher moments.
The variable is s = t² on the symmetric rod. A bound on the functional
is assumed only for polynomials. The optimality witness is separate.
-/

noncomputable section

namespace KerrRadial

open Polynomial

/-- The shifted Chebyshev polynomial Tₙ(1 − 2X). -/
def rodChebyshev : ℕ → ℝ[X]
  | 0 => 1
  | 1 => 1 - C 2 * X
  | n + 2 => C 2 * rodChebyshev (n+1) - C 4 * (X * rodChebyshev (n+1)) - rodChebyshev n

theorem rodChebyshev_degree (n : ℕ) : (rodChebyshev n).natDegree ≤ n := by
  induction n using Nat.twoStepInduction with
  | zero => simp [rodChebyshev]
  | one =>
      rw [rodChebyshev]
      refine (natDegree_sub_le ..).trans (max_le (by simp) ?_)
      exact (natDegree_C_mul_le ..).trans (by simp)
  | more n h k =>
      rw [rodChebyshev]
      refine (natDegree_sub_le ..).trans (max_le ?_ (h.trans (by omega)))
      refine (natDegree_sub_le ..).trans
        (max_le ((natDegree_C_mul_le ..).trans (k.trans (by omega))) ?_)
      refine (natDegree_C_mul_le ..).trans (natDegree_mul_le.trans ?_)
      rw [natDegree_X]
      omega

theorem rodChebyshev_low_coefficients (n : ℕ) :
    (rodChebyshev n).coeff 0 = 1 ∧ (rodChebyshev n).coeff 1 = -2*(n:ℝ)^2 := by
  induction n using Nat.twoStepInduction with
  | zero => simp [rodChebyshev, coeff_one]
  | one => norm_num [rodChebyshev, coeff_sub, coeff_C_mul, coeff_one]
  | more n h k =>
      rw [rodChebyshev]
      simp only [coeff_sub, coeff_C_mul, coeff_X_mul_zero, coeff_X_mul, h.1, h.2, k.1, k.2]
      push_cast
      constructor <;> ring

theorem rodChebyshev_eval_step (n : ℕ) (s : ℝ) :
    (rodChebyshev (n+2)).eval s =
      2 * (1-2*s) * (rodChebyshev (n+1)).eval s - (rodChebyshev n).eval s := by
  rw [rodChebyshev]
  simp only [eval_sub, eval_mul, eval_C, eval_X]
  ring

theorem rodChebyshev_invariant (n : ℕ) (s : ℝ) :
    ((rodChebyshev (n+1)).eval s - (1-2*s)*(rodChebyshev n).eval s)^2 +
    (1-(1-2*s)^2)*((rodChebyshev n).eval s)^2 = 1-(1-2*s)^2 := by
  induction n with
  | zero => norm_num [rodChebyshev]
  | succ n ih =>
      rw [rodChebyshev_eval_step]
      conv_rhs => rw [← ih]
      ring

theorem rodChebyshev_bound (n : ℕ) {s : ℝ} (hs : s ∈ Set.Icc (0:ℝ) 1) :
    |(rodChebyshev n).eval s| ≤ 1 := by
  have ht : 0 ≤ 1-(1-2*s)^2 := by nlinarith [hs.1, hs.2]
  have hsq : ((rodChebyshev n).eval s)^2 ≤ 1 := by
    rcases ht.eq_or_lt with he | hp
    · have he' : (1-2*s)^2 = 1 := by linarith
      induction n with
      | zero => simp [rodChebyshev]
      | succ n ih =>
          have h := rodChebyshev_invariant n s
          rw [← he, zero_mul, add_zero, sq_eq_zero_iff, sub_eq_zero] at h
          rw [h, mul_pow, he', one_mul]
          exact ih
    · apply le_of_mul_le_mul_left _ hp
      rw [mul_one]
      exact (le_add_of_nonneg_left (sq_nonneg _)).trans (rodChebyshev_invariant n s).le
  exact abs_le.mpr ⟨by nlinarith, by nlinarith⟩

/-- Residual with unit linear coefficient when n > 0. -/
def rodResidual (n : ℕ) : ℝ[X] := C (-1 / (2*(n:ℝ)^2)) * rodChebyshev n

theorem rodResidual_linear {n : ℕ} (hn : 0 < n) :
    (rodResidual n).coeff 1 = 1 := by
  have h : (n:ℝ) ≠ 0 := by exact_mod_cast hn.ne'
  rw [rodResidual, coeff_C_mul, (rodChebyshev_low_coefficients n).2]
  field_simp

theorem rodResidual_derivative {n : ℕ} (hn : 0 < n) :
    HasDerivAt (fun s => (rodResidual n).eval s) 1 0 := by
  have h := (rodResidual n).hasDerivAt 0
  rw [← coeff_zero_eq_eval_zero, coeff_derivative, zero_add, rodResidual_linear hn] at h
  simpa using h

theorem rodResidual_bound (n : ℕ) {s : ℝ} (hs : s ∈ Set.Icc (0:ℝ) 1) :
    |(rodResidual n).eval s| ≤ 1 / (2*(n:ℝ)^2) := by
  rw [rodResidual, eval_mul, eval_C, abs_mul, abs_div, abs_neg, abs_one, abs_of_nonneg
    (by positivity : (0:ℝ) ≤ 2*(n:ℝ)^2)]
  simpa using mul_le_mul_of_nonneg_left (rodChebyshev_bound n hs)
    (show (0:ℝ) ≤ 1 / (2*(n:ℝ)^2) by positivity)

theorem rodEstimator_degree {n : ℕ} (hn : 0 < n) :
    (X - rodResidual n).natDegree ≤ n ∧ (X - rodResidual n).coeff 1 = 0 := by
  constructor
  · unfold rodResidual
    refine (natDegree_sub_le ..).trans (max_le ?_
      ((natDegree_C_mul_le ..).trans (rodChebyshev_degree n)))
    rw [natDegree_X]
    exact hn
  · rw [coeff_sub, coeff_X_one, rodResidual_linear hn, sub_self]

/-- A total variation bound on a signed rod measure gives this hypothesis
for its linear functional on polynomials in s. -/
def RodBound (L : ℝ[X] →ₗ[ℝ] ℝ) (M : ℝ) : Prop :=
  ∀ (p : ℝ[X]) (r : ℝ), (∀ s ∈ Set.Icc (0:ℝ) 1, |p.eval s| ≤ r) → |L p| ≤ M*r

/-- At positive order the estimator avoids the unknown linear moment,
as proved by `rodEstimator_degree` and `rodEstimator_eq`. -/
theorem rodMoment_error {L : ℝ[X] →ₗ[ℝ] ℝ} {M : ℝ} (hb : RodBound L M)
    (n : ℕ) :
    |L X - L (X - rodResidual n)| ≤ M / (2*(n:ℝ)^2) := by
  rw [map_sub, sub_sub_cancel]
  simpa only [← mul_div_assoc, mul_one] using hb (rodResidual n) _ (fun _ hs => rodResidual_bound n hs)

/-- Two functionals with identical data through n except at index one
have the same estimate of the missing moment. -/
theorem rodEstimator_eq {L K : ℝ[X] →ₗ[ℝ] ℝ} {n : ℕ} (hn : 0 < n)
    (he : ∀ i : ℕ, i ≤ n → i ≠ 1 → L (X^i) = K (X^i)) :
    L (X - rodResidual n) = K (X - rodResidual n) := by
  obtain ⟨hd, hc⟩ := rodEstimator_degree hn
  rw [as_sum_support_C_mul_X_pow (X - rodResidual n), map_sum, map_sum]
  refine Finset.sum_congr rfl ?_
  intro i hi
  have hi' : i ≠ 1 := by
    intro h
    exact (mem_support_iff.mp hi) (h.symm ▸ hc)
  rw [← smul_eq_C_mul, map_smul, map_smul, he i ((le_natDegree_of_mem_supp i hi).trans hd) hi']

theorem rodMissingMoment_bound {L : ℝ[X] →ₗ[ℝ] ℝ} {M : ℝ} (hb : RodBound L M)
    {n : ℕ} (hn : 0 < n) (hz : ∀ i : ℕ, i ≤ n → i ≠ 1 → L (X^i) = 0) :
    |L X| ≤ M / (2*(n:ℝ)^2) := by
  have he := rodEstimator_eq (L := L) (K := 0) hn (fun i hi hi' => hz i hi hi')
  have h := rodMoment_error hb n
  rw [he] at h
  simpa using h

/-- Apply this to the difference of two bounded functionals. Equality
of all the other moments fixes their first moments, with no angular cutoff. -/
theorem rodMissingMoment_unique {L : ℝ[X] →ₗ[ℝ] ℝ} {M : ℝ} (hb : RodBound L M)
    (hz : ∀ i : ℕ, i ≠ 1 → L (X^i) = 0) : L X = 0 := by
  by_contra h
  have hx : 0 < |L X| := abs_pos.mpr h
  obtain ⟨n, hn⟩ := exists_nat_gt (max 1 (M / |L X|))
  obtain ⟨hn₁, hn₂⟩ := max_lt_iff.mp hn
  have hn₀ : 0 < (n:ℝ) := by linarith
  have hn' : 0 < n := by exact_mod_cast hn₀
  have he := rodMissingMoment_bound hb hn' (fun i _ hi => hz i hi)
  rw [le_div_iff₀ (by positivity : 0 < 2*(n:ℝ)^2)] at he
  have hlarge := (div_lt_iff₀ hx).mp hn₂
  have hscale : (n:ℝ) ≤ 2*(n:ℝ)^2 := by nlinarith
  linarith [mul_le_mul_of_nonneg_left hscale hx.le]

/-- A pair of opposite witnesses forces error at least |L X| on one
of them for every estimator using only the allowed data. Constructing
the normalized witnesses is a separate interpolation argument. -/
theorem rodMoment_lower_bound {L : ℝ[X] →ₗ[ℝ] ℝ} {n : ℕ}
    (hz : ∀ i : ℕ, i ≤ n → i ≠ 1 → L (X^i) = 0)
    (estimate : (ℝ[X] →ₗ[ℝ] ℝ) → ℝ)
    (hdata : ∀ A B : ℝ[X] →ₗ[ℝ] ℝ,
      (∀ i : ℕ, i ≤ n → i ≠ 1 → A (X^i) = B (X^i)) → estimate A = estimate B) :
    |L X| ≤ max |L X - estimate L| |(-L) X - estimate (-L)| := by
  have h := hdata L (-L) (by
    intro i hi hi'
    simp [hz i hi hi'])
  rw [← h, LinearMap.neg_apply]
  let r := max |L X - estimate L| |-(L X) - estimate L|
  obtain ⟨h₁, h₂⟩ := abs_le.mp (show |L X - estimate L| ≤ r from le_max_left ..)
  obtain ⟨h₃, h₄⟩ := abs_le.mp (show |-(L X) - estimate L| ≤ r from le_max_right ..)
  change |L X| ≤ r
  exact abs_le.mpr ⟨by linarith, by linarith⟩

end KerrRadial
