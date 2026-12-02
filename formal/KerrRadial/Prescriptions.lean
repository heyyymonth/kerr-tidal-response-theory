import KerrRadial.Rational
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Tactic.Linarith

/-! Linear source-primitive prescriptions on the connected exterior `x > 1`.
These results classify additive normalization freedom. They do not choose a
response normalization, establish metric regularity, or perform physical matching.
-/

noncomputable section

namespace KerrRadial

/-- Zero derivative throughout the exterior gives equality between exterior points only. -/
theorem exterior_constant_of_hasDerivAt_zero (f : ℝ → ℝ)
    (hf : ∀ x, 1 < x → HasDerivAt f 0 x) {x y : ℝ}
    (hx : 1 < x) (hy : 1 < y) : f x = f y := by
  apply isOpen_Ioi.is_const_of_deriv_eq_zero isPreconnected_Ioi
    (fun z hz => (hf z hz).differentiableAt.differentiableWithinAt)
    (fun z hz => (hf z hz).deriv) hx hy

section General

variable {V : Type*} [AddCommGroup V] [Module ℝ V]

/-- A linear prescription whose derivative is the weighted source on the exterior. -/
def IsPrimitivePrescription (source J : V →ₗ[ℝ] (ℝ → ℝ)) : Prop :=
  ∀ v x, 1 < x → HasDerivAt (J v) (legendreP x * source v x) x

/-- The normalization difference is evaluated at the fixed exterior point `2`. -/
def primitiveDifference (J K : V →ₗ[ℝ] (ℝ → ℝ)) : V →ₗ[ℝ] ℝ where
  toFun v := K v 2 - J v 2
  map_add' u v := by simp; ring
  map_smul' r v := by simp; ring

/-- All normalization changes arise from a constant-valued linear functional. -/
theorem primitive_difference_on_exterior
    {source J K : V →ₗ[ℝ] (ℝ → ℝ)}
    (hJ : IsPrimitivePrescription source J) (hK : IsPrimitivePrescription source K)
    (v : V) (x : ℝ) (hx : 1 < x) :
    K v x = J v x + primitiveDifference J K v := by
  have h := exterior_constant_of_hasDerivAt_zero (fun t => K v t - J v t)
    (fun t ht => by simpa using (hK v t ht).sub (hJ v t ht)) hx (by norm_num : (1 : ℝ) < 2)
  dsimp only at h
  change K v x = J v x + (K v 2 - J v 2)
  linarith

/-- The difference functional is unique even though equality is only required on `x > 1`. -/
theorem primitive_prescription_classification
    {source J K : V →ₗ[ℝ] (ℝ → ℝ)}
    (hJ : IsPrimitivePrescription source J) (hK : IsPrimitivePrescription source K) :
    ∃! ell : V →ₗ[ℝ] ℝ, ∀ v x, 1 < x → K v x = J v x + ell v := by
  refine ⟨primitiveDifference J K, primitive_difference_on_exterior hJ hK, ?_⟩
  intro ell hell
  ext v
  have h := hell v 2 (by norm_num)
  change ell v = K v 2 - J v 2
  linarith

/-- Add a source-dependent constant without changing the derivative relation. -/
def shiftPrimitive (J : V →ₗ[ℝ] (ℝ → ℝ)) (ell : V →ₗ[ℝ] ℝ) :
    V →ₗ[ℝ] (ℝ → ℝ) where
  toFun v x := J v x + ell v
  map_add' u v := by ext x; simp; ring
  map_smul' r v := by ext x; simp; ring

theorem shiftPrimitive_isPrimitivePrescription
    {source J : V →ₗ[ℝ] (ℝ → ℝ)} (hJ : IsPrimitivePrescription source J)
    (ell : V →ₗ[ℝ] ℝ) : IsPrimitivePrescription source (shiftPrimitive J ell) := by
  intro v x hx
  exact (hJ v x hx).add_const (ell v)

theorem primitiveDifference_shift (J : V →ₗ[ℝ] (ℝ → ℝ)) (ell : V →ₗ[ℝ] ℝ) :
    primitiveDifference J (shiftPrimitive J ell) = ell := by
  ext v
  simp [primitiveDifference, shiftPrimitive]

/-- A connection computed from a primitive and a radial solution jet. -/
def prescribedConnection (J : V →ₗ[ℝ] (ℝ → ℝ)) (v : V)
    (R R₁ : ℝ → ℝ) (x : ℝ) : ℝ := J v x - fluxJet x (R x) (R₁ x)

theorem prescribedConnection_change
    {source J K : V →ₗ[ℝ] (ℝ → ℝ)}
    (hJ : IsPrimitivePrescription source J) (hK : IsPrimitivePrescription source K)
    (v : V) (R R₁ : ℝ → ℝ) (x : ℝ) (hx : 1 < x) :
    prescribedConnection K v R R₁ x =
      prescribedConnection J v R R₁ x + primitiveDifference J K v := by
  unfold prescribedConnection
  rw [primitive_difference_on_exterior hJ hK v x hx]
  ring

/-- Two same-source connections lose the primitive without any field equation assumption. -/
theorem prescribedConnection_same_source_difference
    (J : V →ₗ[ℝ] (ℝ → ℝ)) (v : V) (R R₁ S S₁ : ℝ → ℝ) (x : ℝ) :
    prescribedConnection J v R R₁ x - prescribedConnection J v S S₁ x =
      fluxJet x (S x) (S₁ x) - fluxJet x (R x) (R₁ x) := by
  unfold prescribedConnection
  ring

/-- Same-source connection differences agree for any two primitive prescriptions. -/
theorem prescribedConnection_same_source_invariant
    (J K : V →ₗ[ℝ] (ℝ → ℝ)) (v : V) (R R₁ S S₁ : ℝ → ℝ) (x : ℝ) :
    prescribedConnection J v R R₁ x - prescribedConnection J v S S₁ x =
      prescribedConnection K v R R₁ x - prescribedConnection K v S S₁ x := by
  rw [prescribedConnection_same_source_difference, prescribedConnection_same_source_difference]

/-- The connection is constant on the exterior if the actual derivative and ODE hypotheses hold. -/
theorem prescribedConnection_constant
    {source J : V →ₗ[ℝ] (ℝ → ℝ)} (hJ : IsPrimitivePrescription source J)
    (v : V) (R R₁ R₂ : ℝ → ℝ)
    (hR : ∀ x, 1 < x → HasDerivAt R (R₁ x) x)
    (hR₁ : ∀ x, 1 < x → HasDerivAt R₁ (R₂ x) x)
    (hODE : ∀ x, 1 < x → radialJet x (R x) (R₁ x) (R₂ x) = source v x)
    {x y : ℝ} (hx : 1 < x) (hy : 1 < y) :
    prescribedConnection J v R R₁ x = prescribedConnection J v R R₁ y := by
  apply exterior_constant_of_hasDerivAt_zero _ _ hx hy
  intro t ht
  exact connection_hasDerivAt_zero R R₁ (J v) t (R₂ t) (source v t)
    (hR t ht) (hR₁ t ht) (hJ v t ht) (hODE t ht)

end General

/-- Linear source coordinates for the static and spin-squared sources, not physical tidal amplitudes. -/
abbrev SourceAmplitudes := ℝ × ℝ

def amplitudeSource : SourceAmplitudes →ₗ[ℝ] (ℝ → ℝ) where
  toFun v x := v.1 * source0.eval x + v.2 * source2.eval x
  map_add' u v := by ext x; simp; ring
  map_smul' r v := by ext x; simp; ring

/-- Restrict the source map to its intended exterior domain. -/
def exteriorSource : SourceAmplitudes →ₗ[ℝ] (Set.Ioi (1 : ℝ) → ℝ) where
  toFun v x := amplitudeSource v x
  map_add' u v := by ext x; simp
  map_smul' r v := by ext x; simp

def amplitudePrimitive : SourceAmplitudes →ₗ[ℝ] (ℝ → ℝ) where
  toFun v x := v.1 * primitive0.eval x + v.2 * primitive2.eval x
  map_add' u v := by ext x; simp; ring
  map_smul' r v := by ext x; simp; ring

theorem amplitudePrimitive_isPrimitivePrescription :
    IsPrimitivePrescription amplitudeSource amplitudePrimitive := by
  intro v x hx
  have hm : x - 1 ≠ 0 := by linarith
  have hp : x + 1 ≠ 0 := by linarith
  convert ((primitive0_hasDerivAt x).const_mul v.1).add
    ((primitive2_hasDerivAt x hm hp).const_mul v.2) using 1
  dsimp [amplitudeSource]
  ring

theorem source0_eval_two : source0.eval 2 = 42368 / 6615 := by
  norm_num [source0, Fraction.eval]

theorem source0_eval_three : source0.eval 3 = 20864 / 245 := by
  norm_num [source0, Fraction.eval]

theorem source2_eval_two : source2.eval 2 = -17073088 / 654885 := by
  norm_num [source2, Fraction.eval]

theorem source2_eval_three : source2.eval 3 = -21914776 / 72765 := by
  norm_num [source2, Fraction.eval]

/-- Exact determinant of the two-source evaluation matrix at exterior points `2` and `3`. -/
theorem source_evaluation_determinant :
    source0.eval 2 * source2.eval 3 - source2.eval 2 * source0.eval 3 =
      140153494528 / 481340475 := by
  rw [source0_eval_two, source2_eval_three, source2_eval_two, source0_eval_three]
  norm_num

theorem source_evaluation_determinant_pos :
    0 < source0.eval 2 * source2.eval 3 - source2.eval 2 * source0.eval 3 := by
  rw [source_evaluation_determinant]
  norm_num

/-- Two exact exterior evaluations suffice to distinguish every source amplitude pair. -/
theorem exteriorSource_injective : Function.Injective exteriorSource := by
  intro u v h
  have h2 := congrFun h (⟨2, by norm_num⟩ : Set.Ioi (1 : ℝ))
  have h3 := congrFun h (⟨3, by norm_num⟩ : Set.Ioi (1 : ℝ))
  change u.1 * source0.eval 2 + u.2 * source2.eval 2 =
    v.1 * source0.eval 2 + v.2 * source2.eval 2 at h2
  change u.1 * source0.eval 3 + u.2 * source2.eval 3 =
    v.1 * source0.eval 3 + v.2 * source2.eval 3 at h3
  rw [source0_eval_two, source2_eval_two] at h2
  rw [source0_eval_three, source2_eval_three] at h3
  apply Prod.ext <;> linarith

/-- Every linear functional on the two-source coordinates is fixed by its two basis values. -/
theorem amplitude_functional_decomposition (ell : SourceAmplitudes →ₗ[ℝ] ℝ)
    (v : SourceAmplitudes) :
    ell v = v.1 * ell (1, 0) + v.2 * ell (0, 1) := by
  have hv : v = v.1 • (1, 0) + v.2 • (0, 1) := by ext <;> simp
  calc
    ell v = ell (v.1 • (1, 0) + v.2 • (0, 1)) := congrArg ell hv
    _ = v.1 * ell (1, 0) + v.2 * ell (0, 1) := by
      rw [map_add, map_smul, map_smul]
      rfl

/-- Static agreement removes exactly the first coordinate of the normalization freedom. -/
theorem static_calibration_functional (ell : SourceAmplitudes →ₗ[ℝ] ℝ)
    (hstatic : ell (1, 0) = 0) (v : SourceAmplitudes) :
    ell v = v.2 * ell (0, 1) := by
  rw [amplitude_functional_decomposition, hstatic, mul_zero, zero_add]

/-- An arbitrary remaining spin-squared normalization; no preferred value is selected. -/
def spinNormalization (c : ℝ) : SourceAmplitudes →ₗ[ℝ] ℝ where
  toFun v := v.2 * c
  map_add' u v := by simp; ring
  map_smul' r v := by simp; ring

theorem spinNormalization_static (c : ℝ) : spinNormalization c (1, 0) = 0 := by
  simp [spinNormalization]

theorem spinNormalization_spin (c : ℝ) : spinNormalization c (0, 1) = c := by
  simp [spinNormalization]

/-- After static calibration, every linear prescription differs by one unique scalar. -/
theorem static_calibrated_prescription_classification
    {J K : SourceAmplitudes →ₗ[ℝ] (ℝ → ℝ)}
    (hJ : IsPrimitivePrescription amplitudeSource J)
    (hK : IsPrimitivePrescription amplitudeSource K)
    (hstatic : K (1, 0) 2 = J (1, 0) 2) :
    ∃! c : ℝ, ∀ v x, 1 < x → K v x = J v x + v.2 * c := by
  have hell : primitiveDifference J K (1, 0) = 0 := by
    change K (1, 0) 2 - J (1, 0) 2 = 0
    rw [hstatic, sub_self]
  refine ⟨primitiveDifference J K (0, 1), ?_, ?_⟩
  · intro v x hx
    rw [primitive_difference_on_exterior hJ hK v x hx,
      static_calibration_functional _ hell v]
  · intro c hc
    have h := hc (0, 1) 2 (by norm_num)
    change c = K (0, 1) 2 - J (0, 1) 2
    simp only at h
    linarith

/-- Static agreement at `2` and one spin-squared normalization at any exterior point
determine the complete prescription on the exterior source space. -/
theorem static_and_spin_calibration_unique
    {J K : SourceAmplitudes →ₗ[ℝ] (ℝ → ℝ)}
    (hJ : IsPrimitivePrescription amplitudeSource J)
    (hK : IsPrimitivePrescription amplitudeSource K)
    (hstatic : K (1, 0) 2 = J (1, 0) 2)
    (x₀ : ℝ) (hx₀ : 1 < x₀) (hspin : K (0, 1) x₀ = J (0, 1) x₀)
    (v : SourceAmplitudes) (x : ℝ) (hx : 1 < x) : K v x = J v x := by
  obtain ⟨c, hc, _⟩ := static_calibrated_prescription_classification hJ hK hstatic
  have h := hc (0, 1) x₀ hx₀
  have hc₀ : c = 0 := by simp only at h; linarith
  simpa [hc₀] using hc v x hx

/-- Every scalar in the preceding classification is realized by a primitive prescription. -/
theorem static_calibrated_prescriptions_exist (c : ℝ) :
    IsPrimitivePrescription amplitudeSource
      (shiftPrimitive amplitudePrimitive (spinNormalization c)) ∧
    (∀ x, shiftPrimitive amplitudePrimitive (spinNormalization c) (1, 0) x =
      amplitudePrimitive (1, 0) x) ∧
    (∀ x, shiftPrimitive amplitudePrimitive (spinNormalization c) (0, 1) x =
      amplitudePrimitive (0, 1) x + c) := by
  refine ⟨shiftPrimitive_isPrimitivePrescription amplitudePrimitive_isPrimitivePrescription _, ?_, ?_⟩
  · intro x
    simp [shiftPrimitive, spinNormalization]
  · intro x
    simp [shiftPrimitive, spinNormalization]

end KerrRadial
