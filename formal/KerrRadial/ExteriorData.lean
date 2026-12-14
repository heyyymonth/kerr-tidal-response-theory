import KerrRadial.AxisMoments
import Mathlib.Tactic.Linarith

/-!
A surface and an axis comparison for a common-source difference. Inputs
are dimensionless. Surface integration, harmonicity and identification
with an auxiliary asymptotically flat family are separate arguments.
-/

noncomputable section

namespace KerrRadial

/-- The two spherical modes of H against the regular probe
3 r² P₂/2 − 1/2, with the integral divided by 4π.
h₂ is the quadrupole and u₀, u₂ are radial derivatives. -/
def sphericalPair (r h₂ u₀ u₂ : ℝ) : ℝ :=
  r^2 * (-u₀/2 + (3*r^2*u₂/2 - 3*r*h₂)/5)

/-- The constant test function has zero derivative, so h₀ itself
drops out. Higher spherical modes were removed by orthogonality. -/
theorem sphere_axis_comparison (r a₂ m₀ m₁ : ℝ) (hr : 0 < r) :
    5 * sphericalPair r (a₂*r^2 + m₁/r^3)
      (-m₀/r^2) (2*a₂*r - 3*m₁/r^4) = axisComparison m₀ m₁ := by
  unfold sphericalPair axisComparison
  field_simp [hr.ne']
  ring

/-- Linearization of the Ernst change of variable at a static background.
D is the difference of the reduced real fields, so the Ernst change is fD. -/
theorem auxiliary_ernst_derivative (x D : ℝ) (hx : 1 < x) :
    let f := (x-1)/(x+1)
    HasDerivAt (fun e : ℝ => (1 - f*(1 + e*D))/(1 + f*(1 + e*D)))
      (-(1 - 1/x^2)*D/2) 0 := by
  dsimp only
  have hx0 : 0 < x := by linarith
  have hx1 : 0 < x+1 := by linarith
  have hf : 0 < (x-1)/(x+1) := div_pos (sub_pos.mpr hx) hx1
  have hv := ((((hasDerivAt_id' (0 : ℝ)).mul_const D).const_add 1).const_mul ((x-1)/(x+1)))
  have hn : 1 + (x-1)/(x+1) * (1 + 0*D) ≠ 0 := by
    simp only [zero_mul, add_zero, mul_one]
    linarith
  convert ((hv.const_sub 1).div (hv.const_add 1) hn) using 1
  simp only [zero_mul, add_zero, mul_one, one_mul]
  have hpos : 1 + (x-1)/(x+1) ≠ 0 := by linarith
  field_simp [hpos, hx0.ne', hx1.ne']
  ring

/-- Coefficients of the transformed axis variable in units of the rod scale. -/
def auxiliaryMass (m₀ : ℝ) : ℝ := -m₀/2
def auxiliaryQuadrupole (m₀ m₁ : ℝ) : ℝ := (m₀ - m₁)/2

theorem auxiliary_axis_comparison (m₀ m₁ : ℝ) :
    axisComparison m₀ m₁ = 15*auxiliaryQuadrupole m₀ m₁ + 10*auxiliaryMass m₀ := by
  unfold axisComparison auxiliaryMass auxiliaryQuadrupole
  ring

/-- The reciprocal-axis variation q/x³ is realized by
q(2/x − 1/(x+1) − 1/(x−1)) before changing variables. -/
theorem three_point_axis (q x : ℝ) (hx : 1 < x) :
    -(1 - 1/x^2)*(q*(2/x - 1/(x+1) - 1/(x-1)))/2 = q/x^3 := by
  have hx0 : x ≠ 0 := by linarith
  have hx1 : x+1 ≠ 0 := by linarith
  have hx2 : x-1 ≠ 0 := by linarith
  field_simp
  ring

/-- A telescoping tail identity, given the sum of the higher transformed
coefficients. The last moment cannot be dropped just from this relation. -/
theorem auxiliary_tail_identity (m₀ m₁ mN tail : ℝ) (hs : 2*tail = m₁ - mN) :
    axisComparison m₀ m₁ = -5*auxiliaryMass m₀ - 15*tail - 15/2*mN := by
  unfold axisComparison auxiliaryMass
  linarith

end KerrRadial
