# Lean verification of radial equations and metric algebra

This package checks a small part of the quadrupolar radial calculation in Lean.
It proves identities for real functions, including their analytic derivatives,
and classifies linear source-primitive prescriptions on the exterior interval.
A separate module proves selected polynomial identities used in the modified
driver's metric reconstruction.
The source is stated independently of the proposed solution.

The statements use

```math
p(x)=x^2-1,\qquad P_2(x)=\frac{3x^2-1}{2},
```

```math
L_2R=pR''+2xR'-6R,\qquad
C[R]=p(P_2R'-3xR).
```

The rational functions `source0`, `primitive0`, `solution2`, `source2`, and
`primitive2` are the recorded $F_0,J_0,R_2,F_2,J_2$ from
[`results/radial-response.json`](../results/radial-response.json),
written with polynomial numerators and denominators. Their scientific derivation
is in [`docs/radial-response.md`](../docs/radial-response.md) and
[`verify_radial_response.py`](../verification/verify_radial_response.py). The separate
[`verify_formal_transcription.py`](../verification/verify_formal_transcription.py) checks the
transcription against that saved record using exact symbolic equality. This
bridge is a computational check; Lean proves the statements about the formulas
written in this package.

## Proved statements

All theorem names below are in the `KerrRadial` namespace.

| Theorem | Statement and assumptions |
|---|---|
| `flux_hasDerivAt` | $C[R]'=P_2L_2R$, given explicit first and second derivative hypotheses at the point. |
| `connection_hasDerivAt_zero` | $(J-C[R])'=0$ if $L_2R=F$ and $J'=P_2F$. This theorem states a derivative at a point, not a global boundary-value uniqueness result. |
| `same_source_radial_difference` | The difference of two solutions with the same source satisfies the homogeneous radial equation. |
| `homogeneous_connection_shift` | Adding a mode with flux $-1$ shifts $J-C[R]$ by its amplitude. The flux normalization is a hypothesis; the logarithmic Legendre solution is not formalized here. |
| `subtraction_shift`, `same_source_difference` | An additive change to $J$ shifts the connection by that amount, while differences with the same $J$ cancel it. |
| `primitive2_hasDerivAt` | The recorded $J_2$ satisfies $J_2'=P_2F_2$. |
| `primitive0_hasDerivAt` | The recorded static polynomial $J_0$ satisfies $J_0'=P_2F_0$ on all of the real line. |
| `solution2_ode` | The recorded $R_2$ satisfies $pR_2''+2xR_2'-6R_2=F_2$, with ordinary analytic derivatives. |
| `connection2_identity` | $J_2-C[R_2]=-16172/218295$ in the recorded primitive convention. |
| `horizon_coefficient_arithmetic` | The exact arithmetic $-30316/218295+13(1088/218295)=-16172/218295$. This alone does not prove a horizon expansion. |

The spin-squared rational-function statements require $x-1\ne0$ and $x+1\ne0$.
They therefore apply throughout the exterior interval $x>1$, but do not assert
regularity at the horizon $x=1$. Supporting lemmas prove the quotient rule,
denominator conditions, polynomial identities, and correspondence between the
fraction derivative and Lean's analytic `deriv`.

## Linear prescription classification

[`Prescriptions.lean`](KerrRadial/Prescriptions.lean) formalizes the
[prescription-freedom theorem](../docs/prescription-freedom.md). A prescription
is a real-linear map to real functions whose derivative is $P_2F$ at every
$x>1$. Maps are represented on the real line, but derivative assumptions and
comparison conclusions concern only this exterior interval. No conclusion is
made about the values outside it.

| Theorem | Statement and assumptions |
|---|---|
| `exterior_constant_of_hasDerivAt_zero` | Zero derivative at every exterior point implies equality between any two exterior points, using interval connectedness and the mean value theorem. |
| `primitive_prescription_classification` | Two primitive prescriptions for the same linear source map differ on the exterior by one unique linear functional of the source coordinates. |
| `shiftPrimitive_isPrimitivePrescription`, `primitiveDifference_shift` | Every constant-valued linear shift is allowed and realizes exactly its declared difference functional. |
| `prescribedConnection_constant` | The connection is constant on the whole exterior, assuming actual first and second derivatives, the radial equation and the primitive relation there. |
| `prescribedConnection_change`, `prescribedConnection_same_source_difference` | The functional shifts the connection; same-source connection differences cancel the primitive. The latter cancellation is algebraic and needs no ODE assumption. |
| `prescribedConnection_same_source_invariant` | Replacing a primitive prescription leaves same-source connection differences unchanged. |
| `amplitudePrimitive_isPrimitivePrescription` | The two recorded primitives provide an explicit prescription for all linear combinations of the two sources. |
| `source0_eval_two`, `source0_eval_three`, `source2_eval_two`, `source2_eval_three`, `exteriorSource_injective` | Exact evaluations at two exterior points show that the two source coordinates represent distinct source functions. This is linear independence, not proof of a field equation by sampling. |
| `source_evaluation_determinant`, `source_evaluation_determinant_pos` | The displayed two-point source matrix has determinant $140153494528/481340475>0$. |
| `static_calibrated_prescription_classification` | Agreement on the static source at $x=2$ leaves one unique real scalar multiplying the second source coordinate. Constancy propagates that agreement across the exterior. |
| `static_calibrated_prescriptions_exist` | Every value of that scalar occurs in a primitive prescription with the same static calibration. |
| `static_and_spin_calibration_unique` | Static agreement at $x=2$ and spin-squared agreement at any one exterior point force agreement for every source coordinate throughout the exterior. |

The general classification permits an arbitrary real module of source
coordinates. The concrete calibrated result uses `SourceAmplitudes = ℝ × ℝ`
and the injective map $(a,b)\mapsto aF_0+bF_2$ restricted to the exterior. These
coordinates do not assert a new two-parameter family of vacuum metrics. No
classification of nonlinear source prescriptions is claimed. A horizon-limit
proof is not needed for the exterior independence argument, and the horizon
limits displayed in the mathematical note remain outside this formalization.

## Boundary metric identities

[`BoundaryGeometry.lean`](KerrRadial/BoundaryGeometry.lean), in namespace
`KerrBoundaryGeometry`, checks the algebra used by [the metric extension](../docs/linear-construction.md#8-metric-extension-and-leading-magnetic-curvature).
The seven explicit definitions are transcribed independently from the saved
`metric_variation_audit` in [linear-drivers.json](../results/linear-drivers.json).
The transcription tool compares all seven by symbolic equality.

| Theorem | Statement and assumptions |
|---|---|
| `gammaVariation_north_axis`, `gammaVariation_south_axis` | The reconstructed gamma correction is zero on both axes. |
| `angular_mismatch_factorization`, `angular_match_north_axis`, `angular_match_south_axis` | The angular metric mismatch has a factor $1-y^2$, and the two polar coefficients agree at either axis. |
| `horizon_area_variation_constant` | The declared relative horizon area-determinant variation is the angle-independent polynomial value 36. |
| `radial_pole_factorization` | After the stated constant chart adjustment, the radial numerator contains a factor $x-1$. |
| `regular_denominator_ne_zero` | The remaining denominator $(x+1)^3$ is nonzero for $x\ge1$. |
| `radial_pole_removed` | On $x>1$ the corrected radial expression equals the displayed rational expression without a horizon denominator. |
| `shifted_horizon_area_variation` | Adding $c$ to $U$ changes the relative determinant coefficient to $36-2c$. |
| `fixed_chart_horizon_zero_iff` | With the Kerr time transition unchanged, the radial numerator vanishes at the horizon if and only if $c=18$ within the constant family. |
| `fixed_chart_radial_factorization` | At $c=18$ the full numerator has a factor $x-1$ for every $x,y$. |

These twelve written theorems establish algebraic facts about the encoded
functions. They do not derive those functions from the Ernst equations or
formalize the coordinate transformation, tensor extension, or magnetic-curvature
interpretation. Those steps are stated and checked separately in the note.

## Unit octupolar change and the frame comparison

[Octupole.lean](KerrRadial/Octupole.lean) uses the quadrupolar projection in
[the changed-driver calculation](../docs/changed-drivers.md). The projection
precedes multiplication by $4/1575$ and the frame change.

| Theorem | Statement and assumptions |
|---|---|
| `octupoleSolution_hasDerivAt`, `octupoleSolution_second_hasDerivAt`, `octupoleSolution_ode` | The polynomial solution has the indicated analytic derivatives and solves the forced radial equation with the separately stated source. |
| `octupolePrimitive_hasDerivAt`, `octupolePrimitive_zero`, `octupolePrimitive_unique` | The polynomial primitive has derivative $P_2F$ and vanishes at zero. Uniqueness uses a derivative hypothesis on all real arguments and that normalization. |
| `octupole_connection_identity` | The unit variation of the finite-part connection is $-100/21$. |
| `frameFinite_has_zero`, `frameLaurent_has_zero` | For the supplied polynomials the first has a root in $(3/4,1)$ and the second in $(0,3/4)$. |
| `frame_comparison_identity`, `frame_comparison_negative`, `frame_no_common_zero` | A linear combination is strictly negative on $[0,1]$, excluding a common zero. |

The transcription check ties the three unit radial definitions and both
frame polynomials to the symbolic record. Lean takes those inputs as given.
The mixed reconstruction, projection and frame transformation are separate
derivations. The polynomial extension to zero does not describe the physical
black-hole interior or fix a general subtraction convention.

## Reference transport

The [comparison](../docs/reference-transport.md) uses three additional
modules. All real-function statements about the radial equation use the
exterior interval. No horizon smoothness is required of a reference.

| Module | Statements and hypotheses |
|---|---|
| [Transport](KerrRadial/Transport.lean) | `SolvesRadial.add`, `SolvesRadial.flux_primitive`, `radialFlux_add` and `radialConnection_constant` establish the calculus facts used in `common_transport`. Given two solutions of one source and a shift solving its own equation, the comparison is unchanged across frames and radii. |
| Transport | `transported_primitive` and `reference_transport` identify the transported primitive. `transport_defect` gives the constant introduced by resetting it. |
| Transport | `positive_simple_pole`, `negative_simple_pole` and `negative_double_pole` verify the three differential equations. `pole_rule_values`, `pole_rule_transport` and `corrected_pole_values` prove the coefficient algebra given the stated Laurent inputs. |
| [FramePair](KerrRadial/FramePair.lean) | `pairFinite_on_line`, `pairLaurent_on_line`, `pair_comparison_identity`, `pair_no_common_zero_below`, `pair_no_common_zero_on_line`, `pair_common_zero_iff` and `pair_positive_common_zeros` establish the line, exclusions and both simultaneous zeros for the two supplied polynomials. |
| [FrameFreedom](KerrRadial/FrameFreedom.lean) | `sourceSignature_injective` proves the coefficient map injective. `frame_functional_decomposition` and `frame_prescription_classification` give the remaining freedom for real-linear primitives agreeing on static and rotation data. `frame_prescription_shift` realizes every shift. `frame_spin_calibration_unique` requires one additional datum with nonzero corrected spin coordinate. |

The transcription tool compares both two-variable polynomials and the five
rows of the source map to the symbolic calculation. The gravitational
transformation, projection, rational inversion and Laurent data are inputs
to the formal reasoning.

## Analyticity and the horizon

The [analyticity note](../docs/analyticity.md) uses five modules.

| Module | Statements and hypotheses |
|---|---|
| [LogBranch](KerrRadial/LogBranch.lean) | Derivatives, equation and flux of the real exterior logarithmic branch. `exterior_same_source_decomposition` gives a growing and a decaying term for every difference of two solutions on the exterior. |
| [Endpoint](KerrRadial/Endpoint.lean) | A continuous remainder with a finite limit cannot hide the logarithm at either endpoint. The left approach to −1 uses the explicit real formula with logarithms of absolute values. |
| [Selection](KerrRadial/Selection.lean) | `finite_remainder_of_projected_slope` gives a sufficient inner condition. `reference_selection_iff` assumes the actual remainder finite and proves that finiteness of the reference remainder is equivalent to a zero comparison at any exterior radius. |
| [Spectral](KerrRadial/Spectral.lean) | `spectral_recurrence_limit` proves the real punctured limit from two recurrence hypotheses. `spectral_corrected_all_values` proves existence and uniqueness of a parameter giving each target. `spectral_zero_iff_defects_cancel` and `affine_periods_iff` classify cancellation at first order and separate vanishing throughout the real interval. |

The [Angular](KerrRadial/Angular.lean) module proves the obstruction to
exact separation for a normalized projection. Given a defect proportional
to endpoint evaluation, it determines the coefficient, the angular moments
and the trace term in the projected equation. `displaced_log_shift`
checks how adding the decaying quadrupole changes the displaced forcing
and the original flux. The finite-mode eigenvalues are inputs. The
classification of polynomial axis traces is a written argument.

The transcription check compares the logarithmic solution and derivative,
the tail and two response expressions, both residue derivatives and both
affine residues. The complex continuation, convergence of the series,
construction of the test functions, residue extraction and derivation of
the recurrence from the full equation remain outside Lean.

## Exterior data

The [exterior calculation](../docs/exterior-data.md) adds three modules.

| Module | Proved statements |
|---|---|
| [AxisMoments](KerrRadial/AxisMoments.lean) | A real logarithm remainder gives `axis_six_moments_limit` for the explicit finite sum. The inverse, range, comparison omitting the inverse cube and fixed-monopole freedom follow. `exterior_axis_comparison` connects the formulas to the radial flux with other mode amplitudes as parameters. |
| [ExteriorData](KerrRadial/ExteriorData.lean) | The normalized spherical pairing after angular integration, derivative of the fractional Ernst map in the linear direction, mass and quadrupole conversion, three-point trace and the consequence of the telescoping identity. |
| [MomentBound](KerrRadial/MomentBound.lean) | The shifted Chebyshev recurrence, uniform bound, missing linear coefficient, estimator equality on identical data, quantitative error and all-orders uniqueness for bounded polynomial functionals. `rodMoment_lower_bound` gives a lower bound for a supplied opposite pair of witnesses. |

The 22 transcription comparisons include five branches, their combination,
six coefficient rows, five inverse rows, two response formulas and three
surface or isolated-moment expressions. The quadrupole branch is also
compared separately against the earlier radial record. The three-dimensional
harmonic reduction, surface and measure arguments, construction of the
extremizers and geometric interpretation are outside Lean.

## Outer boundary

The [shell calculation](../docs/outer-boundary.md) adds five transcription
comparisons for the input rows `outerD0` through `outerD8`, bringing the
exterior total to 27.

| Module | Proved statements |
|---|---|
| [OuterAsymptotics](KerrRadial/OuterAsymptotics.lean) | `outer_Q0_limit` through `outer_Q8_limit` extract the five real leading constants from the axis expansion. |
| [OuterBoundary](KerrRadial/OuterBoundary.lean) | `outer_profile_relation`, `outer_angular_relation` and `outer_quadrupole_witness` check the elimination and the additional profile. `outer_two_profile_selection` and `outer_angular_selection` give decay rates and convergence from eventual trace equations and bounded higher modes. The latter requires an exactly vanishing monopole trace. |
| [ShellRigidity](KerrRadial/ShellRigidity.lean) | `shell_independence` and `shell_rigidity` apply to constant amplitudes satisfying an identity at all sufficiently large radii. |
| [ShellIntegrals](KerrRadial/ShellIntegrals.lean) | `shell_integrals_injective` proves that a polynomial of degree below the number of distinct squared radii is zero if the stated integrals vanish. The proof uses Lagrange interpolation and strict positivity of a continuous integral. |

The Neumann representation, reduction to this polynomial, two-shell
argument, fixed-monopole improvement and sharpness are written proofs.
The source inversion and projection producing the five input rows are
symbolic calculations. The protocol for the reference is an assumption.

## Reproduce

Install Lean through the official [Lean community setup guide](https://leanprover-community.github.io/install/project.html).
From this directory, run:

```sh
lake exe cache get
lake build
lake env lean CheckAxioms.lean
```

[`lean-toolchain`](lean-toolchain) pins Lean 4.19.0.
[`lakefile.toml`](lakefile.toml) selects
[Mathlib v4.19.0](https://github.com/leanprover-community/mathlib4/releases/tag/v4.19.0);
[`lake-manifest.json`](lake-manifest.json) pins Mathlib to
`c44e0c8ee63ca166450922a373c7409c5d26b00b` and records every transitive dependency.
Keep the manifest when reproducing the build. The cache is a build convenience;
it does not supply extra proof assumptions.

The local validation used an isolated Elan installation in the ignored
`.tools/elan/` directory. With that installation, prefix each command with
`ELAN_HOME="$PWD/.tools/elan"` and use `.tools/elan/bin/lake` instead of `lake`.
On the validation machine, macOS could not load Mathlib's compiled cache helper.
After `lake build cache`, the interpreter provided the same cache operation:

```sh
lake env lean --run .lake/packages/mathlib/Cache/Main.lean get \
  Mathlib.Analysis.Calculus.Deriv.Polynomial \
  Mathlib.Analysis.Calculus.Deriv.Inv \
  Mathlib.LinearAlgebra.Lagrange Mathlib.MeasureTheory.Integral.IntervalIntegral.Basic \
  Mathlib.Analysis.SpecialFunctions.Log.Deriv Mathlib.Tactic.LinearCombination \
  Mathlib.Analysis.Calculus.MeanValue Mathlib.Tactic.Linarith \
  Mathlib.Tactic.FieldSimp Mathlib.Tactic.Ring Mathlib.Tactic.NormNum
```

## Trust and limits

`CheckAxioms.lean` inspects every theorem in both project namespaces. It fails if a
project axiom is declared or a theorem depends on any axiom beyond `propext`,
`Classical.choice`, and `Quot.sound`, the standard foundations used here. The
saved [`axiom-audit.txt`](axiom-audit.txt) records the dependency report. The audit also rejected temporary controls containing a custom axiom or an
admitted proof. Its report enumerates the written theorems and Lean-generated
supporting declarations; that total is not a count of independent scientific
results. The
proofs contain no admitted steps, custom axioms, or native decision oracle.
Tactics produce proof terms checked by Lean's kernel; the axiom audit is a
separate diagnostic program.

This package does not formalize the reduction from the Einstein or Ernst
equations, the angular projection, tensor reconstruction, the horizon admissibility argument,
asymptotic matching, or an invariant response definition. It does not prove the
vanishing conjecture or establish a physical Love coefficient. In particular,
the nonzero connection above belongs to an explicitly chosen subtraction
convention. Checking the identity cannot make that convention canonical. The zero finite
part assigned to the recorded primitive and uniqueness of that normalization
have not been formalized.

The next mathematical obligations are to state the admissible tensor fields and
coordinate equivalences, justify the reduced equation for that space, and
specify the asymptotic normalization. Those choices determine which theorem
would answer the research question. A proof assistant can check their
consequences once they are stated; it cannot choose them on scientific grounds.
