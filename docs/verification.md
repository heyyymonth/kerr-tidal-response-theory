# What the verification establishes

The equations are checked in two ways: symbolic substitution into the stated
field equations, and Lean proofs of selected radial and metric algebra statements. Neither method
can decide whether a mathematical definition is the most useful one for the
research question. That requires checking the assumptions, the encoding of the
problem and the interpretation of the result.

## Evidence by claim

| Claim | Verification | What remains outside it |
|---|---|---|
| The first and mixed Ernst variations have the stated sources. | Exact arbitrary-function and explicit-field substitutions in the [baseline](../verification/verify_baseline.py) and [mixed](../verification/verify_mixed_solution.py) scripts. | Derivation of the stationary vacuum reduction from the full Einstein equations is taken from the cited theory. |
| The constructed linear and mixed fields satisfy their equations through spin squared. | Full rational PDE residuals vanish, not just sampled values. | Higher spin orders, arbitrary applied data and a pure-electric physical source map. |
| Metric expressions have the required algebraic cancellations. | Exact block, horizon and axis identities. | Joint smoothness in horizon–axis corner charts and the complete analytic extension argument. |
| Solutions are unique for the complete prescribed data in the finite angular class. | Handwritten homogeneous-kernel and difference argument, with representative symbolic checks. | A formal all-mode kernel proof; convergence and uniqueness for infinite expansions. |
| The radial primitive is determined from the source without using the unknown spin-squared field. | The source uses the linear fields and lower mixed orders; its partial fractions construct the primitive directly. | A general existence theorem for source classes beyond the one studied. |
| The declared radial connection has the stated rational value. | Direct evaluation agrees with the source-and-horizon derivation; selected identities are also checked in [Lean](../formal/README.md). | A preferred subtraction, or an independently matched physical Love coefficient. |
| Linear primitive prescriptions have precisely the stated constant-functional freedom; static calibration leaves one scalar on the two-source space. | Global interval constancy, linearity, calibrated classification, converse shifts, an explicit prescription and source independence are checked in [Lean](../formal/README.md); see [the theorem](prescription-freedom.md). | Nonlinear prescription classes, coordinate invariance, the additional normalization and the physical source map. |
| The odd boundary variation and its spin-squared companion satisfy the linear equations and change the mixed source. | 28 additional exact checks in the existing [linear script](../verification/verify_linear_drivers.py), with independent field/source expressions and nonzero defect witnesses; [derivation](linear-construction.md#7-an-explicit-boundary-data-variation). | Full source calibration and Lean formalization of the PDE/source audit. |
| The correction has a formal smooth horizon/axis extension through spin squared and changes a leading magnetic curvature datum. | 40 symbolic reconstruction/curvature checks; nine written Lean theorems for the horizon, axis and radial cancellation algebra; [tensor extension argument](linear-construction.md#8-metric-extension-and-leading-magnetic-curvature). | The tensor-chart and curvature arguments are not formalized. No convergent finite-amplitude/all-spin metric, full pure-electric identification, or new mixed response is established. |
| The fixed time transition selects $c=18$ from a vacuum family. A separate choice fixes the rotating frame. | [Derivation](linear-construction.md#9-fixed-horizon-time-and-a-choice-of-frame), 45 checks including 20 direct Ricci coefficients and a missing-gamma control, plus three Lean statements on the time transition and area. | Only the constant-shift family and specified weighted frame condition. Einstein tensor calculations and frame transport are outside Lean. |
| The changed mixed field obeys the new equation and the metric regularity conditions. | [Construction and hypotheses](changed-drivers.md), 46 additional symbolic checks including 20 direct mixed Ricci identities, plus agreement of four linear inputs across records. | Restricted polynomial prescription. The exterior Ricci check applies to the unit change before rotation. |
| The unit radial connection is $-100/21$ and the re-evaluated rules have no common zero along the specified rotation. | 62 additional radial checks, [Lean](../formal/KerrRadial/Octupole.lean) derivatives, primitive uniqueness on the real extension, connection and polynomial root proofs. | Domain of physical rotations, selection of a reference and the derivation of the two frame polynomials are outside Lean. |
| Reference transport preserves the difference and leaves one normalization open. | 55 further radial checks including separate rotation sources, five inversions and both references. [Lean](../formal/README.md#reference-transport) verifies common transport, pole algebra, the two common zeros with independent rates and the linear classification. | The metric projection, rational inverse construction and Laurent expansions are separate arguments. The two invariant rules disagree on the same solution. |
| A finite reference remainder at the horizon is equivalent to zero comparison. | [Lean](../formal/KerrRadial/Selection.lean) proves the equivalence using a same-source decomposition and a one-sided limit. | The actual remainder is assumed finite after removing the same forced pole. Metric admissibility and external reference selection are separate questions. |
| Analytic radial continuation allows every real value unless the source path is further constrained. | 53 added radial checks, including Laurent inversion on five sources and local residues. [Lean](../formal/KerrRadial/Spectral.lean) checks the two resonant-tail equations, limit, interpolation and affine residue test. | [Normal convergence and the local test functions](analyticity.md) use written proofs. The original angular problem has yet to select a source variation. |
| The angular prescription gives a conditional zero and the source forces the odd axis polynomial. | 52 angular checks including the full operator, five Wronskians, both residues on each source, trace terms and odd powers. [Lean](../formal/KerrRadial/Angular.lean) verifies the normalized projection obstruction, endpoint identities and exterior logarithmic shift. | Actual source construction and the [trace classification](analyticity.md#6-which-polynomial-traces-come-from-full-solutions) are outside Lean. Angular smoothness alone leaves the logarithmic freedom. |
| Other exterior coefficients recover the comparison in the five-mode class. | [Lean Laurent expansion and range](../formal/KerrRadial/AxisMoments.lean), exact inverse, five unit variations and a degree-ten control. | The restriction to five modes must be justified. The degree-ten example evades the inference. |
| A finite signed measure gives sharp error bounds without a cutoff. | [Lean functional estimate and uniqueness](../formal/KerrRadial/MomentBound.lean), [interpolation and surface arguments](exterior-data.md), independently solved witnesses through order six. | The correspondence with shrinking surface flux and construction of all extremizers are written proofs. Coefficient noise can be strongly amplified. |
| The surface comparison admits an isolated-moment interpretation. | [Lean surface and Ernst identities](../formal/KerrRadial/ExteriorData.lean), six solid harmonic probes and the three-point check. The first 82 checks in the [exterior record](../results/exterior-data.json) cover these three claims. | The isolated Weyl family and published multipole formulas are outside Lean. Tidal matching is open. |
| The number of shells that force a zero depends on the allowed angular profiles. | [Derivation and sharpness](outer-boundary.md), 39 further symbolic checks, [integral uniqueness](../formal/KerrRadial/ShellIntegrals.lean) and [rigidity near infinity](../formal/KerrRadial/ShellRigidity.lean). | Connecting the integral theorem to Neumann's identity, the two-shell proof, fixed-monopole refinement and sharpness arguments are outside Lean. |
| With varying references, bounded higher modes imply conditional decay. A wider law admits a pure quadrupole. | [Leading limits](../formal/KerrRadial/OuterAsymptotics.lean), [Lean selection estimates and witness](../formal/KerrRadial/OuterBoundary.lean), five transcribed rows. | Bounds, the profile space and common treatment of the polynomial and horizon pole are assumptions. No physical reference has been selected. |
| Expected evidence can be reproduced. | Complete JSON and hash comparison with pinned Python packages. | Correctness of every premise or interpretation. Reproduction alone is not a proof. |

The 16 original Ricci-component checks impose local vacuum relations before
contraction. They check the frame calculation's consistency. The 20 linear
and 20 mixed Ricci checks use the metric and its derivatives directly, without
imposing any field equations. They cover the added correction at two spin
orders in the exterior. Two nonzero-spin Kerr curvature
samples are implementation controls. Boundary decompositions and bookkeeping
checks also contribute to the recorded total; the total is not a count of
independent theorems.

## Lean coverage and trust

[formal/README.md](../formal/README.md) maps the compiled theorem names to the
radial and metric notes, lists the toolchain and dependencies, and gives the build and axiom
audit commands. The formal files state their own definitions, derivative
hypotheses and domain restrictions. In particular, the rational source must be
written independently of the proposed solution: defining it to be the result of
applying the differential operator would make a purported solution check
circular.

[verify_formal_transcription.py](../verification/verify_formal_transcription.py) compares the
eight radial functions, four frame polynomials, five source coefficient rows,
nine analytic formulas, 27 exterior expressions and seven metric polynomials with the saved calculations
by exact symbolic equality. CI first reproduces those records and
then checks the transcription. This connects the two representations without
making the symbolic system part of Lean's proof kernel.

The coverage is explicit, not automatic for every equation in the notes. A new
Markdown formula does not become verified because the existing build passes.
New derivations must follow the [per-claim review procedure](../CONTRIBUTING.md):
state their assumptions, connect the formula to the appropriate proof or check,
and identify every remaining analytic or interpretive step.

Lean constructs a proof term and checks it with its kernel. Its
[proof-validation documentation](https://lean-lang.org/doc/reference/latest/ValidatingProofs/)
explains the distinction between checking a proof and checking that its statement
encodes the intended mathematics. This project excludes unfinished proofs,
custom axioms and native-evaluation shortcuts from its formal statements; the
axiom audit makes the remaining foundational dependencies visible.

The formal layer is deliberately limited. It does not yet include the Ernst
reduction, the distorted-Kerr vacuum family, the tensor-chart regularity proof,
completeness of the full perturbation kernel, convergence of the Laurent
series or physical matching. The exterior quadrupolar radial kernel is
now classified in [LogBranch](../formal/KerrRadial/LogBranch.lean). The rational
radial identities can be proved while one of those larger premises remains
unformalized. Review [CLAIMS.md](../CLAIMS.md) alongside any build result.

## What would strengthen the argument next

The current mathematical result is that a source subtraction is needed and that
the stated calibration conditions leave freedom in it. Further decimal accuracy
in the resulting coefficient would not resolve that freedom.

The [prescription theorem](prescription-freedom.md) now supplies that
classification for real-linear rules on the span of the two recorded sources.
The next step is to identify the intended driver data, then justify an
additional normalization for that source problem or work only with quantities
independent of the remaining shift. Physical matching is a possible
later selection principle. The [target specification](target-problem.md) also
records the boundary-data comparison required before applying the calculation
to the original conjecture.

To return to the original pure-electric conjecture, a separate bridge is
required: specify the intended external data, then establish whether the
constructed seed-family drivers satisfy them or need corrections. Their
spin-linked odd growing sectors and uncalibrated amplitudes cannot be ignored.
More coefficients computed under the same reference convention would not by
themselves supply this bridge or test the original vanishing claim.

The new correction has an explicit smoothness argument at the horizon-axis
corners. Its algebraic cancellations are formalized; the chart argument and
full homogeneous-kernel classification are not. Extending Lean to those
geometric and analytic steps would strengthen coverage. The
[transport calculation](reference-transport.md) distinguishes a common
reference from a fresh application of the same coordinate rule. The
[analytic continuation calculation](analyticity.md) locates the freedom
in two source residues. With the stated angular prescription both vanish.
The exterior-data calculation gives explicit sufficient inputs. An
independent applied reference must supply them and meet the stated
angular or surface conditions.

The [outer boundary study](outer-boundary.md) shows how much depends
on the allowed angular profiles, even when one reference must fit all
surfaces. Deriving an angular rule from the exterior field and its
normal derivative would test the key premise. Changing from recovered
profiles to raw source coefficients can change the rank of the rule.

## Reproduce and review

Run the Python instructions in the [README](../README.md) and the separate
[Lean instructions](../formal/README.md). The original scientific JSON records
are preserved. Historical scope statements inside them refer to the individual
calculation; the current claim table accounts for later results.

When adding a proof, review four things: the equation being encoded, every
hypothesis, the proof's actual dependencies, and the inference made from it in
the prose. A successful build addresses the third item; it does not remove the
other three.
