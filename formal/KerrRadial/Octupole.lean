import KerrRadial.Rational
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Tactic.Linarith

/-!
Quadrupolar radial variation from a unit octupolar correction, before
rescaling or changing frame. The projection from the mixed Ernst problem
is a separate calculation. The polynomials extend to the real line, so the
constant of the primitive can be fixed algebraically by evaluation at zero.
-/

noncomputable section

namespace KerrRadial

open Polynomial

def octupoleSolution : Fraction := ⟨20 * (63 * X^4 - 54 * X^2 + 70 * X - 17), 147⟩

/-- The source is specified independently of the proposed solution. -/
def octupoleSource : Fraction := ⟨40 * (63 * X^4 - 54 * X^2 - 20 * X + 15), 21⟩

def octupolePrimitive : Fraction := ⟨
  20 * X * (27 * X^6 - 45 * X^4 - 15 * X^3 + 33 * X^2 + 10 * X - 15), 21⟩

theorem octupoleSolution_hasDerivAt (x : ℝ) :
    HasDerivAt octupoleSolution.eval (octupoleSolution.diff.eval x) x := by
  apply octupoleSolution.hasDerivAt
  norm_num [octupoleSolution]

theorem octupoleSolution_second_hasDerivAt (x : ℝ) :
    HasDerivAt (deriv octupoleSolution.eval) (octupoleSolution.diff.diff.eval x) x := by
  have h : deriv octupoleSolution.eval = octupoleSolution.diff.eval :=
    funext fun t => (octupoleSolution_hasDerivAt t).deriv
  rw [h]
  apply octupoleSolution.diff.hasDerivAt
  norm_num [Fraction.diff, octupoleSolution]

theorem octupoleSolution_ode (x : ℝ) :
    p x * deriv (deriv octupoleSolution.eval) x + 2 * x * deriv octupoleSolution.eval x -
      6 * octupoleSolution.eval x = octupoleSource.eval x := by
  rw [(octupoleSolution_second_hasDerivAt x).deriv, (octupoleSolution_hasDerivAt x).deriv]
  simp [Fraction.eval, Fraction.diff, octupoleSolution, octupoleSource, p,
    derivative_pow, derivative_mul, derivative_sub, derivative_add]
  ring

theorem octupolePrimitive_hasDerivAt (x : ℝ) :
    HasDerivAt octupolePrimitive.eval (legendreP x * octupoleSource.eval x) x := by
  have h : octupolePrimitive.diff.eval x = legendreP x * octupoleSource.eval x := by
    simp [Fraction.eval, Fraction.diff, octupolePrimitive, octupoleSource, legendreP,
      derivative_pow, derivative_mul, derivative_sub, derivative_add]
    ring
  rw [← h]
  apply octupolePrimitive.hasDerivAt
  norm_num [octupolePrimitive]

theorem octupolePrimitive_zero : octupolePrimitive.eval 0 = 0 := by
  simp [Fraction.eval, octupolePrimitive]

/-- The hypotheses concern the extension to all real arguments. -/
theorem octupolePrimitive_unique (J : ℝ → ℝ)
    (hJ : ∀ x, HasDerivAt J (legendreP x * octupoleSource.eval x) x)
    (h0 : J 0 = 0) : J = octupolePrimitive.eval := by
  have hd : ∀ x, HasDerivAt (fun t => J t - octupolePrimitive.eval t) 0 x := by
    intro x
    simpa using (hJ x).sub (octupolePrimitive_hasDerivAt x)
  funext x
  have h := is_const_of_deriv_eq_zero (fun t => (hd t).differentiableAt)
    (fun t => (hd t).deriv) x 0
  simpa only [h0, octupolePrimitive_zero, sub_zero, sub_eq_zero] using h

theorem octupole_connection_identity (x : ℝ) :
    octupolePrimitive.eval x -
      fluxJet x (octupoleSolution.eval x) (deriv octupoleSolution.eval x) = -100 / 21 := by
  rw [(octupoleSolution_hasDerivAt x).deriv]
  simp [Fraction.eval, Fraction.diff, octupolePrimitive, octupoleSolution, fluxJet, p,
    legendreP, derivative_pow, derivative_mul, derivative_sub, derivative_add]
  ring

/-! Two reference prescriptions evaluated along a specified frame family.
The formulas are inputs here. Their gravitational derivation is separate. -/

def frameFinite (z : ℝ) : ℝ := 4 * (565488*z^2 - 295944*z - 164605) / 7640325

def frameLaurent (z : ℝ) : ℝ := 32 * (15708*z^2 - 9108*z - 1295) / 509355

theorem frameFinite_has_zero : ∃ z ∈ Set.Ioo (3/4 : ℝ) 1, frameFinite z = 0 := by
  have hc : Continuous frameFinite := by unfold frameFinite; fun_prop
  exact intermediate_value_Ioo (by norm_num : (3/4 : ℝ) ≤ 1) hc.continuousOn
    (by norm_num [Set.mem_Ioo, frameFinite] : (0 : ℝ) ∈ Set.Ioo (frameFinite (3/4)) (frameFinite 1))

theorem frameLaurent_has_zero : ∃ z ∈ Set.Ioo (0 : ℝ) (3/4), frameLaurent z = 0 := by
  have hc : Continuous frameLaurent := by unfold frameLaurent; fun_prop
  exact intermediate_value_Ioo (by norm_num : (0 : ℝ) ≤ 3/4) hc.continuousOn
    (by norm_num [Set.mem_Ioo, frameLaurent] : (0 : ℝ) ∈ Set.Ioo (frameLaurent 0) (frameLaurent (3/4)))

theorem frame_comparison_identity (z : ℝ) :
    frameFinite z - (3/10) * frameLaurent z = 4 * (31944*z - 117985) / 7640325 := by
  unfold frameFinite frameLaurent
  ring

theorem frame_comparison_negative (z : ℝ) (hz : z ∈ Set.Icc (0 : ℝ) 1) :
    frameFinite z - (3/10) * frameLaurent z < 0 := by
  rw [frame_comparison_identity]
  linarith only [hz.2]

theorem frame_no_common_zero (z : ℝ) (hz : z ∈ Set.Icc (0 : ℝ) 1) :
    ¬ (frameFinite z = 0 ∧ frameLaurent z = 0) := by
  rintro ⟨hf, hl⟩
  have h := frame_comparison_negative z hz
  simp [hf, hl] at h

end KerrRadial
