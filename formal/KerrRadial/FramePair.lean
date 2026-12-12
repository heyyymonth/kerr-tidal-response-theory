import KerrRadial.Octupole
import Mathlib.Data.Real.Sqrt

/-!
Raw projections for independent rigid rotations of the two applied amplitudes.
The gravitational derivation of these polynomials is separate. A common zero
of the two projections is a statement about the chosen time direction.
-/

noncomputable section

namespace KerrRadial

def pairFinite (u v : ℝ) : ℝ :=
  -18812/218295 - 128*u/2205 - 44*v/21 + 6*u*v

def pairLaurent (u v : ℝ) : ℝ :=
  -1184/14553 - 32*u/147 - 160*v/21 + 20*u*v

theorem pairFinite_on_line (z : ℝ) :
    pairFinite (4*z/3) (136*z/3675) = frameFinite z := by
  unfold pairFinite frameFinite
  ring

theorem pairLaurent_on_line (z : ℝ) :
    pairLaurent (4*z/3) (136*z/3675) = frameLaurent z := by
  unfold pairLaurent frameLaurent
  ring

theorem pair_comparison_identity (u v : ℝ) :
    pairFinite u v - (3/10) * pairLaurent u v =
      4 * (396*u + 10395*v - 3371) / 218295 := by
  unfold pairFinite pairLaurent
  ring

theorem pair_no_common_zero_below (u v : ℝ) (hu : u ≤ 4/3) (hv : v ≤ 136/3675) :
    ¬ (pairFinite u v = 0 ∧ pairLaurent u v = 0) := by
  rintro ⟨hf, hl⟩
  linarith only [pair_comparison_identity u v, hf, hl, hu, hv]

/-- Along the entire original line the comparison can vanish only at a
single parameter, which fails the finite-part equation. -/
theorem pair_no_common_zero_on_line (z : ℝ) :
    ¬ (pairFinite (4*z/3) (136*z/3675) = 0 ∧ pairLaurent (4*z/3) (136*z/3675) = 0) := by
  rw [pairFinite_on_line, pairLaurent_on_line]
  rintro ⟨hf, hl⟩
  have hz : z = 117985/31944 := by
    linarith only [frame_comparison_identity z, hf, hl]
  rw [hz] at hf
  norm_num [frameFinite] at hf

theorem pair_common_zero_iff (u v : ℝ) :
    (pairFinite u v = 0 ∧ pairLaurent u v = 0) ↔
      (u = (23861 - Real.sqrt 466391545)/5544 ∧ v = (23333 + Real.sqrt 466391545)/145530) ∨
      (u = (23861 + Real.sqrt 466391545)/5544 ∧ v = (23333 - Real.sqrt 466391545)/145530) := by
  have hs : (Real.sqrt 466391545)^2 = 466391545 := Real.sq_sqrt (by norm_num)
  constructor
  · rintro ⟨hf, hl⟩
    have hv : v = (3371 - 396*u)/10395 := by
      linarith only [pair_comparison_identity u v, hf, hl]
    rw [hv] at hl
    unfold pairLaurent at hl
    have h : (5544*u - 23861)^2 = (Real.sqrt 466391545)^2 := by
      linarith only [hs, hl]
    rcases sq_eq_sq_iff_eq_or_eq_neg.mp h with he | he
    · right
      constructor <;> linarith only [he, hv]
    · left
      constructor <;> linarith only [he, hv]
  · rintro (⟨rfl, rfl⟩ | ⟨rfl, rfl⟩) <;> constructor <;>
      simp only [pairFinite, pairLaurent] <;> linarith only [hs]

/-- Both pairs are positive. One component of each exceeds the corresponding
coefficient of the weighted frame, so neither is in the rectangle swept out
by scaling the two rotations independently from zero to that frame. -/
theorem pair_positive_common_zeros :
    ∃ u₁ v₁ u₂ v₂ : ℝ,
      (pairFinite u₁ v₁ = 0 ∧ pairLaurent u₁ v₁ = 0) ∧
      (pairFinite u₂ v₂ = 0 ∧ pairLaurent u₂ v₂ = 0) ∧
      0 < u₁ ∧ u₁ < 4/3 ∧ 4/3 < u₂ ∧ 0 < v₂ ∧ v₂ < 136/3675 ∧ 136/3675 < v₁ := by
  have hs : (Real.sqrt 466391545)^2 = 466391545 := Real.sq_sqrt (by norm_num)
  have hlo : 21596 < Real.sqrt 466391545 := by
    nlinarith only [Real.sqrt_nonneg 466391545, hs]
  have hhi : Real.sqrt 466391545 < 21597 := by nlinarith only [hs]
  refine ⟨(23861 - Real.sqrt 466391545)/5544, (23333 + Real.sqrt 466391545)/145530,
    (23861 + Real.sqrt 466391545)/5544, (23333 - Real.sqrt 466391545)/145530,
    (pair_common_zero_iff _ _).mpr (.inl ⟨rfl, rfl⟩),
    (pair_common_zero_iff _ _).mpr (.inr ⟨rfl, rfl⟩), ?_⟩
  exact ⟨by linarith, by linarith, by linarith, by linarith, by linarith, by linarith⟩

end KerrRadial
