import KerrRadial.LogBranch

/-!
Axis data of the decaying exterior difference, in reference minus actual
order. The variable t = 1/x tends to zero from above. The finite expansion
in the five specified branches, and subtraction of growing terms, are
inputs. The real logarithm estimate gives the first six odd moments.
-/

noncomputable section

namespace KerrRadial

open Filter
open scoped Topology

def axisQ0 (x : ℝ) : ℝ := (Real.log (x+1) - Real.log (x-1))/2

def axisQ4 (x : ℝ) : ℝ :=
  ((35*x^4 - 30*x^2 + 3)/8)*axisQ0 x - (35*x^3/8 - 55*x/24)

def axisQ6 (x : ℝ) : ℝ :=
  ((231*x^6 - 315*x^4 + 105*x^2 - 5)/16)*axisQ0 x -
    (231*x^5/16 - 119*x^3/8 + 231*x/80)

def axisQ8 (x : ℝ) : ℝ :=
  ((6435*x^8 - 12012*x^6 + 6930*x^4 - 1260*x^2 + 35)/128)*axisQ0 x -
    (6435*x^7/128 - 9867*x^5/128 + 4213*x^3/128 - 15159*x/4480)

def axisTail (k₀ k₂ k₄ k₆ k₈ x : ℝ) : ℝ :=
  k₀*axisQ0 x + k₂*legendreQ x + k₄*axisQ4 x + k₆*axisQ6 x + k₈*axisQ8 x

def axisLogError (t : ℝ) : ℝ :=
  ((∑ i ∈ Finset.range 19, t ^ (i+1) / (i+1)) + Real.log (1-t)) / t^19

theorem axis_log_error_limit : Tendsto axisLogError (𝓝[≠] 0) (𝓝 0) := by
  have ht : Tendsto (fun t : ℝ => t) (𝓝[≠] 0) (𝓝 0) := tendsto_id.mono_left nhdsWithin_le_nhds
  have hbound : Tendsto (fun t : ℝ => |t|/(1-|t|)) (𝓝[≠] 0) (𝓝 0) := by
    simpa using ht.abs.div (tendsto_const_nhds (x := (1:ℝ)) |>.sub ht.abs) (by norm_num)
  refine squeeze_zero_norm' ?_ hbound
  filter_upwards [self_mem_nhdsWithin, ht.abs.eventually (gt_mem_nhds (by norm_num : |(0:ℝ)| < 1))]
    with t ht0 ht1
  change t ≠ 0 at ht0
  change |t| < 1 at ht1
  rw [Real.norm_eq_abs, axisLogError, abs_div, abs_pow, div_le_iff₀ (pow_pos (abs_pos.mpr ht0) 19)]
  convert Real.abs_log_sub_add_sum_range_le ht1 19 using 1
  ring

def axisOddSeries (t : ℝ) : ℝ :=
  t + t^3/3 + t^5/5 + t^7/7 + t^9/9 + t^11/11 + t^13/13 + t^15/15 + t^17/17 + t^19/19

def axisLogRemainder (t : ℝ) : ℝ :=
  (axisQ0 (1/t) - axisOddSeries t) / t^19

set_option maxHeartbeats 800000 in
theorem axis_log_remainder_limit : Tendsto axisLogRemainder (𝓝[>] 0) (𝓝 0) := by
  have ht : Tendsto (fun t : ℝ => t) (𝓝[>] 0) (𝓝 0) := tendsto_id.mono_left nhdsWithin_le_nhds
  have hpos : ∀ᶠ t : ℝ in 𝓝[>] 0, 0 < t := self_mem_nhdsWithin
  have hp : Tendsto (fun t : ℝ => t) (𝓝[>] 0) (𝓝[≠] 0) :=
    tendsto_nhdsWithin_iff.mpr ⟨ht, hpos.mono fun _ h => h.ne'⟩
  have hm : Tendsto (fun t : ℝ => -t) (𝓝[>] 0) (𝓝[≠] 0) :=
    tendsto_nhdsWithin_iff.mpr ⟨by simpa using ht.neg, hpos.mono fun _ h => neg_ne_zero.mpr h.ne'⟩
  have h := ((axis_log_error_limit.comp hm).add (axis_log_error_limit.comp hp)).div_const (-2)
  rw [show ((0:ℝ)+0)/(-2) = 0 by norm_num] at h
  apply h.congr'
  filter_upwards [hpos, ht.eventually (gt_mem_nhds (by norm_num : (0:ℝ) < 1))] with t hp0 hp1
  change t < 1 at hp1
  have he : axisQ0 (1/t) = (Real.log (1- -t) - Real.log (1-t))/2 := by
    have h₁ : 1/t+1 = (1- -t)/t := by field_simp
    have h₂ : 1/t-1 = (1-t)/t := by field_simp
    rw [axisQ0, h₁, h₂, Real.log_div (by linarith) hp0.ne', Real.log_div (by linarith) hp0.ne']
    ring
  simp only [Function.comp_apply, axisLogRemainder, he, axisLogError, axisOddSeries]
  norm_num [Finset.sum_range_succ]
  ring

/-- The odd inverse powers from degree one through eleven, in increasing order. -/
def axisMoments (k₀ k₂ k₄ k₆ k₈ : ℝ) : ℝ × ℝ × ℝ × ℝ × ℝ × ℝ :=
  (k₀,
   k₀/3 + 2*k₂/15,
   k₀/5 + 4*k₂/35 + 8*k₄/315,
   k₀/7 + 2*k₂/21 + 8*k₄/231 + 16*k₆/3003,
   k₀/9 + 8*k₂/99 + 16*k₄/429 + 64*k₆/6435 + 128*k₈/109395,
   k₀/11 + 10*k₂/143 + 16*k₄/429 + 32*k₆/2431 + 128*k₈/46189)

def axisPolynomial (m : ℝ × ℝ × ℝ × ℝ × ℝ × ℝ) (t : ℝ) : ℝ :=
  m.1*t + m.2.1*t^3 + m.2.2.1*t^5 + m.2.2.2.1*t^7 + m.2.2.2.2.1*t^9 +
  m.2.2.2.2.2*t^11

/-- For each even j from zero to eight, uⱼ collects the omitted powers
after multiplying Q₀(1/t) by t⁻ʲ and scaling the remainder by t⁻¹¹. -/
def axisScaledTail (k₀ k₂ k₄ k₆ k₈ t r : ℝ) : ℝ :=
  let u₈ := r
  let u₆ := t^2*(1/19 + u₈)
  let u₄ := t^2*(1/17 + u₆)
  let u₂ := t^2*(1/15 + u₄)
  let u₀ := t^2*(1/13 + u₂)
  k₀*u₀ + k₂*(3*u₂-u₀)/2 + k₄*(35*u₄-30*u₂+3*u₀)/8 +
    k₆*(231*u₆-315*u₄+105*u₂-5*u₀)/16 +
    k₈*(6435*u₈-12012*u₆+6930*u₄-1260*u₂+35*u₀)/128

set_option maxHeartbeats 2000000 in
theorem axis_tail_exact (k₀ k₂ k₄ k₆ k₈ t : ℝ) (ht : t ≠ 0) :
    (axisTail k₀ k₂ k₄ k₆ k₈ (1/t) - axisPolynomial (axisMoments k₀ k₂ k₄ k₆ k₈) t)/t^11 =
      axisScaledTail k₀ k₂ k₄ k₆ k₈ t (axisLogRemainder t) := by
  have h : axisQ0 (1/t) = axisOddSeries t + t^19 * axisLogRemainder t := by
    unfold axisLogRemainder
    field_simp
  have h₂ : legendreQ (1/t) = legendreP (1/t) * axisQ0 (1/t) - 3*(1/t)/2 := by
    unfold axisQ0 legendreQ
    ring
  unfold axisTail axisQ4 axisQ6 axisQ8
  rw [h₂, h]
  generalize axisLogRemainder t = r
  dsimp only [axisScaledTail, axisPolynomial, axisMoments, legendreP, axisOddSeries]
  field_simp
  ring

theorem axis_six_moments_limit (k₀ k₂ k₄ k₆ k₈ : ℝ) :
    Tendsto (fun t => (axisTail k₀ k₂ k₄ k₆ k₈ (1/t) -
      axisPolynomial (axisMoments k₀ k₂ k₄ k₆ k₈) t)/t^11) (𝓝[>] 0) (𝓝 0) := by
  have h : ContinuousAt (fun v : ℝ × ℝ => axisScaledTail k₀ k₂ k₄ k₆ k₈ v.1 v.2) (0, 0) := by
    unfold axisScaledTail
    fun_prop
  have ht : Tendsto (fun t : ℝ => t) (𝓝[>] 0) (𝓝 0) := tendsto_id.mono_left nhdsWithin_le_nhds
  have hlim := h.tendsto.comp (ht.prodMk_nhds axis_log_remainder_limit)
  simp only [show axisScaledTail k₀ k₂ k₄ k₆ k₈ 0 0 = 0 by simp [axisScaledTail]] at hlim
  apply hlim.congr'
  filter_upwards [self_mem_nhdsWithin] with t ht0
  exact (axis_tail_exact k₀ k₂ k₄ k₆ k₈ t (ne_of_gt ht0)).symm

/-- Rows of the inverse are the monomial coefficients of (2j+1) Pⱼ.
The sixth moment checks consistency of the five-mode expansion. -/
def recoverAxisModes (m₀ m₁ m₂ m₃ m₄ : ℝ) : ℝ × ℝ × ℝ × ℝ × ℝ :=
  (m₀,
   5*(3*m₁-m₀)/2,
   9*(35*m₂-30*m₁+3*m₀)/8,
   13*(231*m₃-315*m₂+105*m₁-5*m₀)/16,
   17*(6435*m₄-12012*m₃+6930*m₂-1260*m₁+35*m₀)/128)

theorem axis_moment_inverse (k₀ k₂ k₄ k₆ k₈ : ℝ) :
    let m := axisMoments k₀ k₂ k₄ k₆ k₈
    recoverAxisModes m.1 m.2.1 m.2.2.1 m.2.2.2.1 m.2.2.2.2.1 =
      (k₀,k₂,k₄,k₆,k₈) := by
  simp only [recoverAxisModes, axisMoments, Prod.mk.injEq]
  refine ⟨trivial, ?_, ?_, ?_, ?_⟩ <;> ring

theorem axis_moment_relation (k₀ k₂ k₄ k₆ k₈ : ℝ) :
    let m := axisMoments k₀ k₂ k₄ k₆ k₈
    63*m.1 - 3465*m.2.1 + 30030*m.2.2.1 - 90090*m.2.2.2.1 +
      109395*m.2.2.2.2.1 - 46189*m.2.2.2.2.2 = 0 := by
  dsimp only [axisMoments]
  ring

theorem axis_moment_range (m₀ m₁ m₂ m₃ m₄ m₅ : ℝ) :
    (∃ k₀ k₂ k₄ k₆ k₈, axisMoments k₀ k₂ k₄ k₆ k₈ = (m₀,m₁,m₂,m₃,m₄,m₅)) ↔
    63*m₀ - 3465*m₁ + 30030*m₂ - 90090*m₃ + 109395*m₄ - 46189*m₅ = 0 := by
  constructor
  · rintro ⟨k₀,k₂,k₄,k₆,k₈,he⟩
    have h := axis_moment_relation k₀ k₂ k₄ k₆ k₈
    rw [he] at h
    exact h
  · intro h
    let k := recoverAxisModes m₀ m₁ m₂ m₃ m₄
    refine ⟨k.1,k.2.1,k.2.2.1,k.2.2.2.1,k.2.2.2.2,?_⟩
    simp only [axisMoments, k, recoverAxisModes, Prod.mk.injEq]
    exact ⟨trivial, by ring, by ring, by ring, by ring, by linarith⟩

def axisComparison (m₀ m₁ : ℝ) : ℝ := 5*(m₀-3*m₁)/2

def axisBypass (m₀ m₂ m₃ m₄ m₅ : ℝ) : ℝ :=
  26*m₀/11 - 65*m₂ + 195*m₃ - 3315*m₄/14 + 4199*m₅/42

theorem axis_moment_comparisons (k₀ k₂ k₄ k₆ k₈ : ℝ) :
    let m := axisMoments k₀ k₂ k₄ k₆ k₈
    axisComparison m.1 m.2.1 = -k₂ ∧
      axisBypass m.1 m.2.2.1 m.2.2.2.1 m.2.2.2.2.1 m.2.2.2.2.2 = -k₂ := by
  dsimp only [axisMoments, axisComparison, axisBypass]
  constructor <;> ring

theorem axis_monopole_cancellation (m₀ m₁ a : ℝ) :
    axisComparison (m₀+a) (m₁+a/3) = axisComparison m₀ m₁ := by
  unfold axisComparison
  ring

/-- Even at fixed inverse-linear moment, the inverse-cubic moment and the
comparison can individually take arbitrary values, with all higher mode
amplitudes fixed. The two targets cannot be varied independently. -/
theorem axis_fixed_monopole (k₀ k₄ k₆ k₈ target : ℝ) :
    (∃! k₂, (axisMoments k₀ k₂ k₄ k₆ k₈).2.1 = target) ∧
    (∃! k₂, axisComparison k₀ (axisMoments k₀ k₂ k₄ k₆ k₈).2.1 = target) := by
  dsimp only [axisMoments, axisComparison]
  exact ⟨⟨(15*target-5*k₀)/2, by ring, by intros; linarith⟩,
         ⟨-target, by ring, by intros; linarith⟩⟩

/-- The quadrupole is the difference T minus R. Other decaying modes
contribute to the assumed axis expansion, independently of this ODE. -/
theorem exterior_axis_comparison {R R₁ T T₁ F : ℝ → ℝ}
    (hR : SolvesRadial R R₁ F) (hT : SolvesRadial T T₁ F)
    (k₀ k₄ k₆ k₈ : ℝ) :
    ∃ A k₂ : ℝ, ∀ x, 1 < x →
      let m := axisMoments k₀ k₂ k₄ k₆ k₈
      T x - R x = A * legendreP x + k₂ * legendreQ x ∧
      radialFlux T T₁ x - radialFlux R R₁ x = axisComparison m.1 m.2.1 ∧
      radialFlux T T₁ x - radialFlux R R₁ x =
        axisBypass m.1 m.2.2.1 m.2.2.2.1 m.2.2.2.2.1 m.2.2.2.2.2 := by
  obtain ⟨A,k₂,h⟩ := exterior_same_source_decomposition hT hR
  obtain ⟨ha,hb⟩ := axis_moment_comparisons k₀ k₂ k₄ k₆ k₈
  refine ⟨A,k₂,?_⟩
  intro x hx
  have he : radialFlux T T₁ x - radialFlux R R₁ x = -k₂ := by
    rw [(h x hx).2, neg_sub]
  exact ⟨(h x hx).1, he.trans ha.symm, he.trans hb.symm⟩

end KerrRadial
