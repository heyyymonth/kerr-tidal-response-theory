import KerrRadial.LogBranch
import KerrRadial.Endpoint

/-!
When does equality of fluxes follow from boundary data?  The reference
and the actual solution are separate inputs.  There is no assumption that
an independently matched reference obeys the inner condition.
-/

noncomputable section
open Filter Topology

namespace KerrRadial

def HasFiniteRemainder (R : ℝ → ℝ) (h : ℝ) : Prop :=
  ∃ l : ℝ, Tendsto (fun x => R x - h / (x - 1)) (𝓝[>] 1) (𝓝 l)

/-- A finite right slope of the projected Ernst field, with boundary value h/2,
implies the pole-subtracted radial limit. We use only the exterior formula. -/
theorem finite_remainder_of_projected_slope {R : ℝ → ℝ} {h m : ℝ}
    (hs : Tendsto (fun x => ((x-1)/(x+1) * R x - h/2)/(x-1))
      (𝓝[>] 1) (𝓝 m)) : HasFiniteRemainder R h := by
  have hi : Tendsto (fun x : ℝ => x) (𝓝[>] 1) (𝓝 1) :=
    tendsto_id.mono_left nhdsWithin_le_nhds
  refine ⟨_, (((hi.add_const 1).mul hs).add_const (h/2)).congr' ?_⟩
  filter_upwards [self_mem_nhdsWithin] with x hx
  change 1 < x at hx
  have hp : x + 1 ≠ 0 := by linarith
  have hm : x - 1 ≠ 0 := by linarith
  field_simp [hp, hm]
  ring

variable {R R₁ T T₁ F : ℝ → ℝ}

/-- A same-source difference has a finite horizon limit exactly when the
radial fluxes agree at any chosen exterior point. -/
theorem finite_difference_iff_flux_eq (hR : SolvesRadial R R₁ F) (hT : SolvesRadial T T₁ F)
    {x : ℝ} (hx : 1 < x) :
    (∃ l : ℝ, Tendsto (fun y => R y - T y) (𝓝[>] 1) (𝓝 l)) ↔
      radialFlux T T₁ x = radialFlux R R₁ x := by
  obtain ⟨A, k, h⟩ := exterior_same_source_decomposition hR hT
  let g := fun y => A * legendreP y - k * (3*y/2)
  have hg : ContinuousAt g 1 := by
    unfold g legendreP
    fun_prop
  have heq : (fun y => R y - T y) =ᶠ[𝓝[>] (1 : ℝ)] (fun y => g y +
      k * legendreP y * (Real.log (y+1) - Real.log (y-1)) / 2) := by
    filter_upwards [self_mem_nhdsWithin] with y hy
    rw [(h y hy).1]
    unfold g legendreQ
    ring
  simp_rw [tendsto_congr' heq]
  rw [finite_remainder_positive_iff k (hg.tendsto.mono_left nhdsWithin_le_nhds),
      (h x hx).2, sub_eq_zero]

/-- Under one finite-remainder hypothesis, the second one is equivalent
to zero relative response, with the same forced pole on both sides. -/
theorem reference_selection_iff (hR : SolvesRadial R R₁ F) (hT : SolvesRadial T T₁ F)
    {h x : ℝ} (hactual : HasFiniteRemainder R h) (hx : 1 < x) :
    HasFiniteRemainder T h ↔ radialFlux T T₁ x - radialFlux R R₁ x = 0 := by
  obtain ⟨a, ha⟩ := hactual
  rw [sub_eq_zero, ← finite_difference_iff_flux_eq hR hT hx]
  constructor
  · rintro ⟨b, hb⟩
    exact ⟨a-b, by simpa only [sub_sub_sub_cancel_right] using ha.sub hb⟩
  · rintro ⟨b, hb⟩
    refine ⟨a-b, (ha.sub hb).congr' ?_⟩
    filter_upwards with y
    ring

end KerrRadial
