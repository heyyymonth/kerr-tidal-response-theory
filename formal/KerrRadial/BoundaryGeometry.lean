import Mathlib.Analysis.Calculus.Deriv.Polynomial
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
Polynomial identities used in the finite-spin metric reconstruction of the
odd boundary variation. These are algebraic facts about the displayed formulas.
They do not formalize the Ernst reconstruction, coordinate charts, tensor
smoothness, curvature interpretation, or physical matching.
-/

noncomputable section

namespace KerrBoundaryGeometry

def angularFactor (y : ℝ) : ℝ := 1 - y^2

def completionU (x y : ℝ) : ℝ :=
  -3 * (25*x*y^4 - 15*x*y^2 - 5*y^4 + 1)

def gammaVariation (x y : ℝ) : ℝ := (45/2) * x * (1 - y^4)

def meridionalK (x y : ℝ) : ℝ := 2 * gammaVariation x y - completionU x y

def crossQ (x y : ℝ) : ℝ :=
  -(15/8) * (x+1)^2 * (3*x-1) * angularFactor y * (5*y^2-1)

def azimuthalT (x y : ℝ) : ℝ := -(x+1)^2 * completionU x y - 4 * crossQ x y

def radialNumeratorXi (x y : ℝ) : ℝ :=
  3 * ((10*x^4 - 30*x^3 - 190*x^2 - 330*x + 60)*y^4 +
    (-15*x^4 + 15*x^3 + 165*x^2 + 285*x + 30)*y^2 +
    (15*x^4 + 61*x^3 + 115*x^2 + 151*x + 170))

theorem gammaVariation_north_axis (x : ℝ) : gammaVariation x 1 = 0 := by
  simp [gammaVariation]

theorem gammaVariation_south_axis (x : ℝ) : gammaVariation x (-1) = 0 := by
  norm_num [gammaVariation]

/-- The angular mismatch has the axis factor needed by the tensor argument. -/
theorem angular_mismatch_factorization (x y : ℝ) :
    azimuthalT x y - (x+1)^2 * meridionalK x y =
      (15/2) * (x+1)^2 * angularFactor y * (9*x*y^2 - 9*x - 5*y^2 + 1) := by
  unfold azimuthalT meridionalK crossQ gammaVariation completionU angularFactor
  ring

theorem angular_match_north_axis (x : ℝ) :
    azimuthalT x 1 = (x+1)^2 * meridionalK x 1 := by
  have h := angular_mismatch_factorization x 1
  simp only [angularFactor, one_pow, sub_self, mul_zero, zero_mul] at h
  linarith

theorem angular_match_south_axis (x : ℝ) :
    azimuthalT x (-1) = (x+1)^2 * meridionalK x (-1) := by
  have h := angular_mismatch_factorization x (-1)
  norm_num [angularFactor] at h
  linarith

/-- The horizon area-determinant variation is independent of angle. -/
theorem horizon_area_variation_constant (y : ℝ) :
    meridionalK 1 y + azimuthalT 1 y / 4 = 36 := by
  unfold azimuthalT meridionalK crossQ gammaVariation completionU angularFactor
  ring

/-- The corrected radial numerator has a factor x-1. -/
theorem radial_pole_factorization (x y : ℝ) :
    (x+1)^4 * meridionalK x y - 16 * completionU x y -
      8 * (x+1) * crossQ x y - 576 = (x-1) * radialNumeratorXi x y := by
  unfold radialNumeratorXi meridionalK crossQ gammaVariation completionU angularFactor
  ring

theorem regular_denominator_ne_zero (x : ℝ) (hx : 1 ≤ x) : (x+1)^3 ≠ 0 := by
  have hp : x+1 ≠ 0 := by linarith
  exact pow_ne_zero 3 hp

/-- Equality on the exterior to a rational expression with no horizon denominator. -/
theorem radial_pole_removed (x y : ℝ) (hx : 1 < x) :
    ((x+1)^4 * meridionalK x y - 16 * completionU x y -
      8 * (x+1) * crossQ x y - 576) / ((x-1)*(x+1)^3) =
        radialNumeratorXi x y / (x+1)^3 := by
  have hm : x-1 ≠ 0 := by linarith
  have hp : x+1 ≠ 0 := by linarith
  rw [radial_pole_factorization]
  field_simp
  ring

/-- A constant addition to U shifts the relative area-determinant variation. -/
theorem shifted_horizon_area_variation (y c : ℝ) :
    meridionalK 1 y - c + (azimuthalT 1 y - 4*c) / 4 = 36 - 2*c := by
  linarith only [horizon_area_variation_constant y]

/-- With the Kerr chart fixed, the horizon numerator selects a unique
constant within this family of completions. -/
theorem fixed_chart_horizon_zero_iff (y c : ℝ) :
    (1+1 : ℝ)^4 * (meridionalK 1 y - c) - 16 * (completionU 1 y + c) -
      8 * (1+1) * crossQ 1 y = 0 ↔ c = 18 := by
  constructor <;> intro h <;> linarith only [h, radial_pole_factorization 1 y]

/-- At that constant the full fixed-chart numerator is divisible by x-1. -/
theorem fixed_chart_radial_factorization (x y : ℝ) :
    (x+1)^4 * (meridionalK x y - 18) - 16 * (completionU x y + 18) -
      8 * (x+1) * crossQ x y =
        (x-1) * (radialNumeratorXi x y - 18 * (x+3) * ((x+1)^2 + 4)) := by
  linarith only [radial_pole_factorization x y]

end KerrBoundaryGeometry
