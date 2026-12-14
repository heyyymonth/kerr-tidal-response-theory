import KerrRadial.AxisMoments

/-!
Leading decay of the five exterior Legendre branches. Extract each power
from the expansion of the full logarithmic solution in AxisMoments.
-/

noncomputable section

namespace KerrRadial

open Filter
open scoped Topology

/-- If the polynomial through order eleven factors as tⁿ p(t), the
remainder still vanishes after multiplication by Lⁿ, where t = 1/L. -/
private theorem outer_leading_limit (k₀ k₂ k₄ k₆ k₈ : ℝ) (n : ℕ) (hn : n ≤ 11)
    (p : ℝ → ℝ) (hp : ContinuousAt p 0)
    (hpoly : ∀ t, axisPolynomial (axisMoments k₀ k₂ k₄ k₆ k₈) t = t^n * p t) :
    Tendsto (fun L : ℝ => L^n * axisTail k₀ k₂ k₄ k₆ k₈ L) atTop (𝓝 (p 0)) := by
  have ht : Tendsto (fun L : ℝ => L⁻¹) atTop (𝓝[>] 0) := tendsto_inv_atTop_nhdsGT_zero
  have ht' := ht.mono_right nhdsWithin_le_nhds
  have h := (hp.tendsto.comp ht').add
    ((ht'.pow (11-n)).mul ((axis_six_moments_limit k₀ k₂ k₄ k₆ k₈).comp ht))
  rw [mul_zero, add_zero] at h
  apply h.congr'
  filter_upwards [eventually_gt_atTop (0 : ℝ)] with L hL
  simp only [Function.comp_apply, one_div, inv_inv, hpoly]
  rw [show (L⁻¹)^11 = (L⁻¹)^n * (L⁻¹)^(11-n) by rw [← pow_add, Nat.add_sub_of_le hn]]
  field_simp
  ring

theorem outer_Q0_limit :
    Tendsto (fun L : ℝ => L * axisQ0 L) atTop (𝓝 1) := by
  have h := outer_leading_limit 1 0 0 0 0 1 (by decide)
    (fun t => 1 + t^2/3 + t^4/5 + t^6/7 + t^8/9 + t^10/11)
    (by fun_prop) (by intro t; dsimp [axisPolynomial, axisMoments]; ring)
  simpa [axisTail] using h

theorem outer_Q2_limit :
    Tendsto (fun L : ℝ => L^3 * legendreQ L) atTop (𝓝 (2/15)) := by
  have h := outer_leading_limit 0 1 0 0 0 3 (by decide)
    (fun t => 2/15 + 4*t^2/35 + 2*t^4/21 + 8*t^6/99 + 10*t^8/143)
    (by fun_prop) (by intro t; dsimp [axisPolynomial, axisMoments]; ring)
  simpa [axisTail] using h

theorem outer_Q4_limit :
    Tendsto (fun L : ℝ => L^5 * axisQ4 L) atTop (𝓝 (8/315)) := by
  have h := outer_leading_limit 0 0 1 0 0 5 (by decide)
    (fun t => 8/315 + 8*t^2/231 + 16*t^4/429 + 16*t^6/429)
    (by fun_prop) (by intro t; dsimp [axisPolynomial, axisMoments]; ring)
  simpa [axisTail] using h

theorem outer_Q6_limit :
    Tendsto (fun L : ℝ => L^7 * axisQ6 L) atTop (𝓝 (16/3003)) := by
  have h := outer_leading_limit 0 0 0 1 0 7 (by decide)
    (fun t => 16/3003 + 64*t^2/6435 + 32*t^4/2431)
    (by fun_prop) (by intro t; dsimp [axisPolynomial, axisMoments]; ring)
  simpa [axisTail] using h

theorem outer_Q8_limit :
    Tendsto (fun L : ℝ => L^9 * axisQ8 L) atTop (𝓝 (128/109395)) := by
  have h := outer_leading_limit 0 0 0 0 1 9 (by decide)
    (fun t => 128/109395 + 128*t^2/46189)
    (by fun_prop) (by intro t; dsimp [axisPolynomial, axisMoments]; ring)
  simpa [axisTail] using h

end KerrRadial
