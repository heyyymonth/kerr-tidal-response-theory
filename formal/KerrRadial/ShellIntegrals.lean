import Mathlib.LinearAlgebra.Lagrange
import Mathlib.MeasureTheory.Integral.IntervalIntegral.Basic
import Mathlib.Analysis.Calculus.Deriv.Polynomial
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp

/-!
A finite family of squared shell radii determines a polynomial density.
The Neumann representation connecting this integral to the exterior
Legendre modes is a separate input to the application.
-/

noncomputable section

namespace KerrRadial

open Polynomial MeasureTheory

private def shellWeight (S : Finset ℝ) (p : ℝ[X]) (a : ℝ) : ℝ :=
  p.eval a * ∏ b ∈ S.erase a, (b-a)⁻¹

private theorem shell_interpolate (S : Finset ℝ) (p : ℝ[X]) (hd : p.natDegree < S.card)
    (s : ℝ) (hs : ∀ a ∈ S, s < a) :
    (∑ a ∈ S, shellWeight S p a * (p.eval s / (a-s))) =
      p.eval s ^ 2 / ∏ a ∈ S, (a-s) := by
  have he := Lagrange.eq_interpolate (f := p) (s := S) (v := id)
    (Set.injOn_id _) ((degree_le_natDegree (p := p)).trans_lt (by exact_mod_cast hd))
  have hp := congrArg (Polynomial.eval s) he
  simp only [Lagrange.interpolate_apply, Lagrange.basis, Lagrange.basisDivisor, id_eq,
    eval_finset_sum, eval_prod, eval_mul, eval_C, eval_sub, eval_X] at hp
  apply (eq_div_iff (Finset.prod_pos fun a ha => sub_pos.mpr (hs a ha)).ne').mpr
  rw [Finset.sum_mul, sq]
  conv_rhs => lhs; rw [hp]
  rw [Finset.sum_mul]
  refine Finset.sum_congr rfl fun a ha => ?_
  rw [← Finset.mul_prod_erase S (fun b => b-s) ha]
  have hn := (sub_pos.mpr (hs a ha)).ne'
  have swap : ∀ b : ℝ, (a-b)⁻¹ * (s-b) = (b-a)⁻¹ * (b-s) := by
    intro b
    rw [← neg_sub b a, ← neg_sub b s, inv_neg, neg_mul_neg]
  simp_rw [swap]
  rw [Finset.prod_mul_distrib, shellWeight]
  rw [mul_assoc _ (_ / _), ← mul_assoc (_ / _), div_mul_cancel₀ _ hn]
  ring

/-- Squared radii a>1 are distinct because S is a finite set. A polynomial
of degree less than the number of shells is determined by these integrals. -/
theorem shell_integrals_injective (S : Finset ℝ) (p : ℝ[X])
    (hs : ∀ a ∈ S, 1 < a) (hd : p.natDegree < S.card)
    (h : ∀ a ∈ S, (∫ t in (0:ℝ)..1, p.eval (t^2) / (a-t^2)) = 0) :
    p = 0 := by
  have gap : ∀ t ∈ Set.Icc (0:ℝ) 1, ∀ a ∈ S, t^2 < a := by
    intro t ht a ha
    exact lt_of_le_of_lt (by nlinarith [ht.1, ht.2]) (hs a ha)
  let f := fun t : ℝ => p.eval (t^2)^2 / ∏ a ∈ S, (a-t^2)
  have den : ∀ t ∈ Set.Icc (0:ℝ) 1, 0 < ∏ a ∈ S, (a-t^2) := fun t ht =>
    Finset.prod_pos fun a ha => sub_pos.mpr (gap t ht a ha)
  have pc : Continuous (fun t : ℝ => p.eval (t^2)) :=
    (continuous_iff_continuousAt.mpr fun x => (p.hasDerivAt x).continuousAt).comp
      (continuous_id.pow 2)
  have fc : ContinuousOn f (Set.Icc (0:ℝ) 1) := by
    apply (pc.pow 2).continuousOn.div
    · exact (continuous_finset_prod _ fun a _ =>
        continuous_const.sub (continuous_id.pow 2)).continuousOn
    · exact fun t ht => (den t ht).ne'
  let g := fun a t : ℝ => shellWeight S p a * (p.eval (t^2) / (a-t^2))
  have gi : ∀ a ∈ S, IntervalIntegrable (g a) volume 0 1 := by
    intro a ha
    apply ContinuousOn.intervalIntegrable
    rw [Set.uIcc_of_le zero_le_one]
    exact continuousOn_const.mul (pc.continuousOn.div
      (continuous_const.sub (continuous_id.pow 2)).continuousOn
      (fun t ht => (sub_pos.mpr (gap t ht a ha)).ne'))
  have hf : (∫ t in (0:ℝ)..1, f t) = 0 := by
    calc
      _ = ∫ t in (0:ℝ)..1, ∑ a ∈ S, g a t := by
        apply intervalIntegral.integral_congr
        rw [Set.uIcc_of_le zero_le_one]
        exact fun t ht => (shell_interpolate S p hd (t^2) (gap t ht)).symm
      _ = 0 := by
        rw [intervalIntegral.integral_finset_sum gi]
        exact Finset.sum_eq_zero fun a ha => by
          simp only [g, intervalIntegral.integral_const_mul, h a ha, mul_zero]
  apply Polynomial.eq_of_infinite_eval_eq
  apply (Set.Icc_infinite (zero_lt_one : (0:ℝ) < 1)).mono
  intro x hx
  change p.eval x = Polynomial.eval x 0
  rw [eval_zero]
  apply Classical.byContradiction
  intro hne
  have hr : Real.sqrt x ∈ Set.Icc (0:ℝ) 1 :=
    ⟨Real.sqrt_nonneg _, Real.sqrt_le_one.mpr hx.2⟩
  have pos : 0 < f (Real.sqrt x) := by
    apply div_pos _ (den _ hr)
    rw [Real.sq_sqrt hx.1]
    exact sq_pos_of_ne_zero hne
  have hi := intervalIntegral.integral_pos zero_lt_one fc
    (fun t ht => div_nonneg (sq_nonneg _) (den _ (Set.Ioc_subset_Icc_self ht)).le)
    ⟨_, hr, pos⟩
  exact hi.ne' hf

end KerrRadial
