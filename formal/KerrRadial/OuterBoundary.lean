import KerrRadial.OuterAsymptotics

/-!
At a moving confocal boundary, the trace difference in mode j is
kⱼ(L) Qⱼ(L). The growing modes and source are fixed. The five linear
forms below record the two pole profiles in Legendre coordinates.
Their calculation from the source is external to this module.
-/

noncomputable section

namespace KerrRadial

open Filter Asymptotics
open scoped Topology

def outerD0 (u v : ℝ) : ℝ := (-768*u - 128*v)/11025

def outerD2 (u v : ℝ) : ℝ := (-512*u - 64*v)/24255

def outerD4 (u v : ℝ) : ℝ := (14528*u + 12288*v)/525525

def outerD6 (u v : ℝ) : ℝ := (5312*u - 832*v)/121275

def outerD8 (u v : ℝ) : ℝ := (4352*u - 512*v)/225225

theorem outer_profile_relation (u v : ℝ) :
    outerD2 u v = 3 * outerD6 u v - 221/28 * outerD8 u v := by
  unfold outerD2 outerD6 outerD8
  ring

/-- Allow one angular Laplacian on each profile. Its eigenvalue is −j(j+1). -/
theorem outer_angular_relation (u v r s : ℝ) :
    68 * outerD0 u v - 472 * outerD2 (u-6*r) (v-6*s) -
      52 * outerD4 (u-20*r) (v-20*s) - 184 * outerD6 (u-42*r) (v-42*s) +
      221 * outerD8 (u-72*r) (v-72*s) = 0 := by
  unfold outerD0 outerD2 outerD4 outerD6 outerD8
  ring

/-- Applying the angular Laplacian twice to the second profile permits an
isolated quadrupole.
The argument n is j(j+1). -/
theorem outer_quadrupole_witness :
    let u := fun n : ℝ => -64800 + 1320*n
    let v := fun n : ℝ => 388800 - 23070*n + 295*n^2
    outerD0 (u 0) (v 0) = 0 ∧ outerD2 (u 6) (v 6) = 512 ∧
      outerD4 (u 20) (v 20) = 0 ∧ outerD6 (u 42) (v 42) = 0 ∧
      outerD8 (u 72) (v 72) = 0 := by
  norm_num [outerD0, outerD2, outerD4, outerD6, outerD8]

theorem outer_Q2_eventually_ne : ∀ᶠ L in atTop, legendreQ L ≠ 0 := by
  filter_upwards [outer_Q2_limit.eventually_ne (by norm_num : (2:ℝ)/15 ≠ 0)] with L h
  exact right_ne_zero_of_mul h

/-- A mode with leading power 3+n+m gains at least n inverse powers
relative to the quadrupole. No limit of its amplitude is required. -/
theorem outer_mode_bound {Q k : ℝ → ℝ} {c : ℝ} (n m : ℕ)
    (hQ : Tendsto (fun L : ℝ => L^(3+n+m) * Q L) atTop (𝓝 c))
    (hk : k =O[atTop] (fun _ => (1 : ℝ))) :
    (fun L => k L * Q L / legendreQ L) =O[atTop] (fun L : ℝ => L⁻¹ ^ n) := by
  have hratio := hQ.div outer_Q2_limit (by norm_num)
  have hscaled := (hratio.mul ((tendsto_inv_atTop_zero (𝕜 := ℝ)).pow m)).isBigO_one ℝ
  have h := (hk.mul hscaled).mul (isBigO_refl (fun L : ℝ => L⁻¹ ^ n) atTop)
  apply h.congr'
  · filter_upwards [eventually_gt_atTop (0:ℝ), outer_Q2_eventually_ne] with L hL h₂
    simp only [pow_add, inv_pow]
    field_simp [hL.ne', h₂]
    ring
  · simp

/-- A constant linear dependence on the sixth and eighth trace rows. -/
theorem outer_two_bound {k₂ k₆ k₈ : ℝ → ℝ} (a b : ℝ)
    (h₆ : k₆ =O[atTop] (fun _ => (1 : ℝ))) (h₈ : k₈ =O[atTop] (fun _ => (1 : ℝ)))
    (htrace : ∀ᶠ L in atTop, k₂ L * legendreQ L =
      a * (k₆ L * axisQ6 L) + b * (k₈ L * axisQ8 L)) :
    k₂ =O[atTop] (fun L : ℝ => L⁻¹ ^ 4) := by
  have h := ((outer_mode_bound 4 0 outer_Q6_limit h₆).const_mul_left a).add
    ((outer_mode_bound 4 2 outer_Q8_limit h₈).const_mul_left b)
  apply h.congr' _ (EventuallyEq.refl _ _)
  filter_upwards [htrace, outer_Q2_eventually_ne] with L ht hn
  rw [← mul_div_assoc, ← mul_div_assoc, ← add_div, ← ht, mul_div_cancel_right₀ _ hn]

/-- A constant linear dependence on the fourth, sixth and eighth trace rows. -/
theorem outer_three_bound {k₂ k₄ k₆ k₈ : ℝ → ℝ} (a b c : ℝ)
    (h₄ : k₄ =O[atTop] (fun _ => (1 : ℝ))) (h₆ : k₆ =O[atTop] (fun _ => (1 : ℝ)))
    (h₈ : k₈ =O[atTop] (fun _ => (1 : ℝ)))
    (htrace : ∀ᶠ L in atTop, k₂ L * legendreQ L =
      a * (k₄ L * axisQ4 L) + b * (k₆ L * axisQ6 L) + c * (k₈ L * axisQ8 L)) :
    k₂ =O[atTop] (fun L : ℝ => L⁻¹ ^ 2) := by
  have h := (((outer_mode_bound 2 0 outer_Q4_limit h₄).const_mul_left a).add
    ((outer_mode_bound 2 2 outer_Q6_limit h₆).const_mul_left b)).add
    ((outer_mode_bound 2 4 outer_Q8_limit h₈).const_mul_left c)
  apply h.congr' _ (EventuallyEq.refl _ _)
  filter_upwards [htrace, outer_Q2_eventually_ne] with L ht hn
  rw [← mul_div_assoc, ← mul_div_assoc, ← mul_div_assoc, ← add_div, ← add_div, ← ht,
    mul_div_cancel_right₀ _ hn]

/-- Only the two higher amplitudes need to be bounded. -/
theorem outer_two_profile_selection {k₂ k₆ k₈ : ℝ → ℝ}
    (h₆ : k₆ =O[atTop] (fun _ => (1 : ℝ))) (h₈ : k₈ =O[atTop] (fun _ => (1 : ℝ)))
    (htrace : ∀ᶠ L in atTop, ∃ u v, k₂ L * legendreQ L = outerD2 u v ∧
      k₆ L * axisQ6 L = outerD6 u v ∧ k₈ L * axisQ8 L = outerD8 u v) :
    k₂ =O[atTop] (fun L : ℝ => L⁻¹ ^ 4) ∧ Tendsto k₂ atTop (𝓝 0) := by
  have h : k₂ =O[atTop] (fun L : ℝ => L⁻¹ ^ 4) := by
    refine outer_two_bound 3 (-221/28) h₆ h₈ ?_
    filter_upwards [htrace] with L ht
    obtain ⟨u,v,h₂',h₆',h₈'⟩ := ht
    rw [h₂', h₆', h₈', outer_profile_relation]
    ring
  exact ⟨h, h.trans_tendsto (by simpa using (tendsto_inv_atTop_zero (𝕜 := ℝ)).pow 4)⟩

/-- Exact monopole agreement suffices for the enlarged angular law. -/
theorem outer_angular_selection {k₂ k₄ k₆ k₈ : ℝ → ℝ}
    (h₄ : k₄ =O[atTop] (fun _ => (1 : ℝ))) (h₆ : k₆ =O[atTop] (fun _ => (1 : ℝ)))
    (h₈ : k₈ =O[atTop] (fun _ => (1 : ℝ)))
    (htrace : ∀ᶠ L in atTop, ∃ u v r s, outerD0 u v = 0 ∧
      k₂ L * legendreQ L = outerD2 (u-6*r) (v-6*s) ∧
      k₄ L * axisQ4 L = outerD4 (u-20*r) (v-20*s) ∧
      k₆ L * axisQ6 L = outerD6 (u-42*r) (v-42*s) ∧
      k₈ L * axisQ8 L = outerD8 (u-72*r) (v-72*s)) :
    k₂ =O[atTop] (fun L : ℝ => L⁻¹ ^ 2) ∧ Tendsto k₂ atTop (𝓝 0) := by
  have h : k₂ =O[atTop] (fun L : ℝ => L⁻¹ ^ 2) := by
    refine outer_three_bound (-52/472) (-184/472) (221/472) h₄ h₆ h₈ ?_
    filter_upwards [htrace] with L ht
    obtain ⟨u,v,r,s,h₀,h₂',h₄',h₆',h₈'⟩ := ht
    rw [h₂', h₄', h₆', h₈']
    linarith only [h₀, outer_angular_relation u v r s]
  exact ⟨h, h.trans_tendsto (by simpa using (tendsto_inv_atTop_zero (𝕜 := ℝ)).pow 2)⟩

end KerrRadial
