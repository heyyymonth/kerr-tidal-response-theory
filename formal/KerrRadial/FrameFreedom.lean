import KerrRadial.Prescriptions

/-!
The coordinates are static, corrected spin squared, and the three source
increments from two independent rotations and their product. The linear map
to exterior source functions is a parameter. Its injectivity for the given
rational functions is checked separately.
-/

noncomputable section

namespace KerrRadial

abbrev FrameCoordinates := ℝ × ℝ × ℝ × ℝ × ℝ

/-- Polynomial quotient coefficients at degrees 6, 5, 3, 1 and 0.
The source projection and extraction of these rows are symbolic inputs. -/
def sourceSignature (s t u v w : ℝ) : FrameCoordinates :=
  (32*s/245 - 96*t/245,
   -64*t/735,
   6368*t/24255 - 32*u/245,
   -190688*t/218295 + 544*u/2205 + 32*v/9 - 16*w/3,
   23392*t/43659 + 704*u/2205 + 608*v/63 - 44*w/3)

theorem sourceSignature_injective (s t u v w a b c d e : ℝ)
    (h : sourceSignature s t u v w = sourceSignature a b c d e) :
    s = a ∧ t = b ∧ u = c ∧ v = d ∧ w = e := by
  simp only [sourceSignature, Prod.mk.injEq] at h
  obtain ⟨h₆, h₅, h₃, h₁, h₀⟩ := h
  refine ⟨?_, ?_, ?_, ?_, ?_⟩ <;> linarith

/-- A rotation changes the source by this vector. Its last entry is constrained. -/
def rotationSurface (p q : ℝ) : FrameCoordinates := (0, 0, p, q, p*q)

/-- Three points of the rotation surface span all three rotation coordinates. -/
theorem frame_functional_decomposition (ell : FrameCoordinates →ₗ[ℝ] ℝ)
    (v : FrameCoordinates) :
    ell v = v.1 * ell (1, 0, 0, 0, 0) + v.2.1 * ell (0, 1, 0, 0, 0)
      + (v.2.2.1 - v.2.2.2.2) * ell (rotationSurface 1 0)
      + (v.2.2.2.1 - v.2.2.2.2) * ell (rotationSurface 0 1)
      + v.2.2.2.2 * ell (rotationSurface 1 1) := by
  have hv : v = v.1 • (1, 0, 0, 0, 0) + v.2.1 • (0, 1, 0, 0, 0)
      + (v.2.2.1 - v.2.2.2.2) • rotationSurface 1 0
      + (v.2.2.2.1 - v.2.2.2.2) • rotationSurface 0 1
      + v.2.2.2.2 • rotationSurface 1 1 := by
    ext <;> simp [rotationSurface]
  simpa only [map_add, map_smul, smul_eq_mul] using congrArg ell hv

def frameSpinNormalization (c : ℝ) : FrameCoordinates →ₗ[ℝ] ℝ where
  toFun v := v.2.1 * c
  map_add' u v := by simp [add_mul]
  map_smul' r v := by simp [mul_assoc]

variable {source J K : FrameCoordinates →ₗ[ℝ] (ℝ → ℝ)}

/-- Static agreement and the same change along the rotation surface at one
exterior point leave exactly one scalar on the five source coordinates. -/
theorem frame_prescription_classification
    (hJ : IsPrimitivePrescription source J) (hK : IsPrimitivePrescription source K)
    (hstatic : K (1, 0, 0, 0, 0) 2 = J (1, 0, 0, 0, 0) 2)
    (hrot : ∀ p q, K (rotationSurface p q) 2 = J (rotationSurface p q) 2) :
    ∃! c : ℝ, ∀ v x, 1 < x → K v x = J v x + v.2.1 * c := by
  have hs : primitiveDifference J K (1, 0, 0, 0, 0) = 0 :=
    sub_eq_zero.mpr hstatic
  have hr : ∀ p q, primitiveDifference J K (rotationSurface p q) = 0 :=
    fun p q => sub_eq_zero.mpr (hrot p q)
  refine ⟨primitiveDifference J K (0, 1, 0, 0, 0), ?_, ?_⟩
  · intro v x hx
    rw [primitive_difference_on_exterior hJ hK v x hx,
      frame_functional_decomposition _ v]
    simp only [hs, hr, mul_zero, zero_add, add_zero]
  · intro c hc
    have h := hc (0, 1, 0, 0, 0) 2 (by norm_num)
    change c = K (0, 1, 0, 0, 0) 2 - J (0, 1, 0, 0, 0) 2
    simp only [one_mul] at h
    linarith

/-- Every scalar is realized starting from any valid prescription. The
static values and every rotation increment are unchanged at all points. -/
theorem frame_prescription_shift (hJ : IsPrimitivePrescription source J) (c : ℝ) :
    let K := shiftPrimitive J (frameSpinNormalization c)
    IsPrimitivePrescription source K ∧
    (∀ x, K (1, 0, 0, 0, 0) x = J (1, 0, 0, 0, 0) x) ∧
    (∀ p q x, K (rotationSurface p q) x = J (rotationSurface p q) x) ∧
    (∀ v x, K v x = J v x + v.2.1 * c) := by
  refine ⟨shiftPrimitive_isPrimitivePrescription hJ _, ?_, ?_, ?_⟩
  · intro x
    simp [shiftPrimitive, frameSpinNormalization]
  · intro p q x
    simp [shiftPrimitive, frameSpinNormalization, rotationSurface]
  · intro v x
    rfl

/-- Agreement at one additional exterior datum with nonzero corrected
spin coordinate fixes the prescription throughout the exterior. -/
theorem frame_spin_calibration_unique
    (hJ : IsPrimitivePrescription source J) (hK : IsPrimitivePrescription source K)
    (hstatic : K (1, 0, 0, 0, 0) 2 = J (1, 0, 0, 0, 0) 2)
    (hrot : ∀ p q, K (rotationSurface p q) 2 = J (rotationSurface p q) 2)
    (w : FrameCoordinates) (hw : w.2.1 ≠ 0)
    (x₀ : ℝ) (hx₀ : 1 < x₀) (hspin : K w x₀ = J w x₀)
    (v : FrameCoordinates) (x : ℝ) (hx : 1 < x) : K v x = J v x := by
  obtain ⟨c, hc, _⟩ := frame_prescription_classification hJ hK hstatic hrot
  have h := hc w x₀ hx₀
  have hzero : w.2.1 * c = 0 := by linarith
  have hc₀ := (mul_eq_zero.mp hzero).resolve_left hw
  simpa [hc₀] using hc v x hx

end KerrRadial
