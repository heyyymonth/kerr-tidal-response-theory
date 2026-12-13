import KerrRadial.Basic
import Mathlib.Analysis.SpecialFunctions.Log.Basic

/-!
One-sided real endpoint tests after the forced poles are removed.
For negative arguments Lean's Real.log is the logarithm of the absolute
value. The left limit at −1 concerns the displayed real formula only.
-/

noncomputable section
open Filter Topology

namespace KerrRadial

/-- Recover the log difference by division, using the nonzero endpoint
value of the polynomial. A finite continuous remainder cannot hide it. -/
theorem finite_remainder_iff {l : Filter ℝ} {g : ℝ → ℝ} {a : ℝ} (k : ℝ)
    (hg : Tendsto g l (𝓝 a)) (hp : Tendsto legendreP l (𝓝 1))
    (hlog : ¬ ∃ c : ℝ, Tendsto (fun x => Real.log (x+1) - Real.log (x-1)) l (𝓝 c)) :
    (∃ b : ℝ, Tendsto (fun x => g x + k * legendreP x *
      (Real.log (x+1) - Real.log (x-1)) / 2) l (𝓝 b)) ↔ k = 0 := by
  constructor
  · rintro ⟨b, hb⟩
    by_contra hk
    apply hlog
    have hc := (hp.const_mul k).div_const 2
    have hn : k * 1 / 2 ≠ 0 := by simp [hk]
    refine ⟨(b-a)/(k*1/2), ((hb.sub hg).div hc hn).congr' ?_⟩
    filter_upwards [hc.eventually_ne hn] with x hx
    simp only [Pi.div_apply, Pi.sub_apply, add_sub_cancel_left]
    apply (div_eq_iff hx).mpr
    ring
  · rintro rfl
    exact ⟨a, by simpa using hg⟩

theorem finite_remainder_positive_iff {g : ℝ → ℝ} {a : ℝ} (k : ℝ)
    (hg : Tendsto g (𝓝[>] 1) (𝓝 a)) :
    (∃ b : ℝ, Tendsto (fun x => g x + k * legendreP x *
      (Real.log (x+1) - Real.log (x-1)) / 2) (𝓝[>] 1) (𝓝 b)) ↔ k = 0 := by
  apply finite_remainder_iff k hg
  · have hp : legendreP 1 = 1 := by norm_num [legendreP]
    simpa only [hp] using
      (legendreP_hasDerivAt 1).continuousAt.continuousWithinAt
        (s := Set.Ioi 1) |>.tendsto
  · rintro ⟨c, hc⟩
    have hi : Tendsto (fun x : ℝ => x) (𝓝[>] 1) (𝓝 1) :=
      tendsto_id.mono_left nhdsWithin_le_nhds
    have hz : Tendsto (fun x : ℝ => x - 1) (𝓝[>] 1) (𝓝[>] 0) := by
      refine tendsto_nhdsWithin_iff.mpr ⟨by simpa using hi.sub_const 1, ?_⟩
      filter_upwards [self_mem_nhdsWithin] with x hx
      change 1 < x at hx
      change 0 < x - 1
      exact sub_pos.mpr hx
    have hf := (hi.add_const 1).log (by norm_num)
    apply not_tendsto_nhds_of_tendsto_atBot (Real.tendsto_log_nhdsGT_zero.comp hz)
      (Real.log (1+1) - c)
    simpa [Function.comp_def] using hf.sub hc

theorem finite_remainder_negative_iff {g : ℝ → ℝ} {a : ℝ} (k : ℝ)
    (hg : Tendsto g (𝓝[<] (-1)) (𝓝 a)) :
    (∃ b : ℝ, Tendsto (fun x => g x + k * legendreP x *
      (Real.log (x+1) - Real.log (x-1)) / 2) (𝓝[<] (-1)) (𝓝 b)) ↔ k = 0 := by
  apply finite_remainder_iff k hg
  · have hp : legendreP (-1) = 1 := by norm_num [legendreP]
    simpa only [hp] using
      (legendreP_hasDerivAt (-1)).continuousAt.continuousWithinAt
        (s := Set.Iio (-1)) |>.tendsto
  · rintro ⟨c, hc⟩
    have hi : Tendsto (fun x : ℝ => x) (𝓝[<] (-1)) (𝓝 (-1)) :=
      tendsto_id.mono_left nhdsWithin_le_nhds
    have hz : Tendsto (fun x : ℝ => x + 1) (𝓝[<] (-1)) (𝓝[<] 0) := by
      refine tendsto_nhdsWithin_iff.mpr ⟨by simpa using hi.add_const 1, ?_⟩
      filter_upwards [self_mem_nhdsWithin] with x hx
      change x < -1 at hx
      change x + 1 < 0
      exact lt_neg_iff_add_neg.mp hx
    have hf := (hi.sub_const 1).log (by norm_num)
    apply not_tendsto_nhds_of_tendsto_atBot (Real.tendsto_log_nhdsLT_zero.comp hz)
      (c + Real.log (-1-1))
    simpa [Function.comp_def] using hc.add hf

end KerrRadial
