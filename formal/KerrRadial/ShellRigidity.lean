import KerrRadial.OuterAsymptotics

/-!
Rigidity for a single exterior difference observed on all sufficiently
large shells. Each successive branch decays two powers faster, so no
nonzero constant combination can vanish on this family of shells.
-/

noncomputable section

namespace KerrRadial

open Filter
open scoped Topology

private theorem shell_leading_term {n : ℕ} {f g : ℝ → ℝ} {c d : ℝ} (k : ℝ)
    (hf : Tendsto (fun L => L^n * f L) atTop (𝓝 c))
    (hg : Tendsto (fun L => L^(n+2) * g L) atTop (𝓝 d)) :
    Tendsto (fun L => L^n * (k * f L + g L)) atTop (𝓝 (k*c)) := by
  have ht : Tendsto (fun L : ℝ => L⁻¹) atTop (𝓝 0) := tendsto_inv_atTop_zero
  have h := (hf.const_mul k).add ((ht.pow 2).mul hg)
  rw [zero_pow (by decide : 2 ≠ 0), zero_mul, add_zero] at h
  apply h.congr'
  filter_upwards [eventually_gt_atTop (0 : ℝ)] with L hL
  rw [pow_add]
  field_simp
  ring

private theorem shell_remove_leading {n : ℕ} {f g : ℝ → ℝ} {k c : ℝ}
    (h : Tendsto (fun L => L^n * (k * f L + g L)) atTop (𝓝 (k*c)))
    (hc : c ≠ 0) (he : ∀ᶠ L in atTop, k * f L + g L = 0) :
    k = 0 ∧ ∀ᶠ L in atTop, g L = 0 := by
  have hz : k*c = 0 := by
    apply tendsto_nhds_unique h
    apply tendsto_const_nhds.congr'
    filter_upwards [he] with L hL
    rw [hL, mul_zero]
  have hk := (mul_eq_zero.mp hz).resolve_right hc
  exact ⟨hk, by simpa [hk] using he⟩

/-- The five exterior branches are linearly independent near infinity. -/
theorem shell_independence (a₀ a₂ a₄ a₆ a₈ : ℝ)
    (he : ∀ᶠ L in atTop, a₀ * axisQ0 L + a₂ * legendreQ L +
      a₄ * axisQ4 L + a₆ * axisQ6 L + a₈ * axisQ8 L = 0) :
    a₀ = 0 ∧ a₂ = 0 ∧ a₄ = 0 ∧ a₆ = 0 ∧ a₈ = 0 := by
  have s₈ := shell_leading_term a₈ outer_Q8_limit (g := fun _ => 0) (d := 0)
    (by simp [tendsto_const_nhds])
  have s₆ := shell_leading_term a₆ outer_Q6_limit s₈
  have s₄ := shell_leading_term a₄ outer_Q4_limit s₆
  have s₂ := shell_leading_term a₂ outer_Q2_limit s₄
  have s₀ := shell_leading_term (n := 1) (f := axisQ0) (c := 1) a₀
    (by simpa only [pow_one] using outer_Q0_limit) s₂
  obtain ⟨h₀, e₂⟩ := shell_remove_leading s₀ (by norm_num) (by simpa [add_assoc] using he)
  obtain ⟨h₂, e₄⟩ := shell_remove_leading s₂ (by norm_num) e₂
  obtain ⟨h₄, e₆⟩ := shell_remove_leading s₄ (by norm_num) e₄
  obtain ⟨h₆, e₈⟩ := shell_remove_leading s₆ (by norm_num) e₆
  exact ⟨h₀, h₂, h₄, h₆, (shell_remove_leading s₈ (by norm_num) e₈).1⟩

/-- A common exterior field satisfying the angular profile relation on
every sufficiently large shell has no decaying modes in this five-mode class. -/
theorem shell_rigidity (k₀ k₂ k₄ k₆ k₈ : ℝ)
    (he : ∀ᶠ L in atTop, 68*k₀*axisQ0 L - 472*k₂*legendreQ L -
      52*k₄*axisQ4 L - 184*k₆*axisQ6 L + 221*k₈*axisQ8 L = 0) :
    k₀ = 0 ∧ k₂ = 0 ∧ k₄ = 0 ∧ k₆ = 0 ∧ k₈ = 0 := by
  have h := shell_independence (68*k₀) (-(472*k₂)) (-(52*k₄)) (-(184*k₆)) (221*k₈)
    (by simpa only [neg_mul, sub_eq_add_neg] using he)
  simpa only [neg_eq_zero, mul_eq_zero, show (68 : ℝ) ≠ 0 by norm_num,
    show (472 : ℝ) ≠ 0 by norm_num, show (52 : ℝ) ≠ 0 by norm_num,
    show (184 : ℝ) ≠ 0 by norm_num, show (221 : ℝ) ≠ 0 by norm_num, false_or] using h

end KerrRadial
