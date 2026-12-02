# Freedom in the radial response prescription

The radial equation fixes a primitive only up to a constant. When the primitive
must depend linearly on its source, that constant is a linear functional of the
source. This note classifies that freedom on the source space used by the
existing quadrupolar calculation. It uses standard calculus and linear algebra;
it does not select a physical response convention.

## Domain and definitions

Keep the radial coordinate, field variable and Legendre normalization of
[the radial calculation](radial-response.md) fixed. Let

```math
I=(1,\infty),\qquad P(x)=\frac{3x^2-1}{2},\qquad
F_{a,b}(x)=aF_0(x)+bF_2(x).
```

Here $F_0,F_2$ are the independently stated sources in the
[saved radial record](../results/radial-response.json), and

```math
F_0(x)=\frac{864x^6-832x^4+96x^2}{6615}.
```

The coefficient pair $(a,b)$ labels a linear space of radial source functions.
It is not a new pair of physical tidal amplitudes. In particular, the existing
spin expansion has not been replaced by a two-parameter family of full vacuum
metrics. The source map is injective on $I$, so this coordinate space identifies
with $V=\mathrm{span}_{\mathbb R}\lbrace F_0,F_2\rbrace$.

One exact independence certificate uses two exterior points:

```math
\begin{pmatrix}F_0(2)&F_2(2)\\F_0(3)&F_2(3)\end{pmatrix}
=\begin{pmatrix}
42368/6615&-17073088/654885\\
20864/245&-21914776/72765
\end{pmatrix},\qquad
\det=\frac{140153494528}{481340475}>0.
```

A linear combination vanishing on $I$ vanishes at both points; the invertible
matrix then forces both coefficients to zero. These evaluations prove
independence of two functions; they are not samples offered as a proof of a
differential equation.

A **primitive prescription** is a real-linear map $J$ from that source space to
real functions, with

```math
\frac{d}{dx}J(F)(x)=P(x)F(x)\qquad(x\in I).
```

The differentiability requirement is part of the definition. Values outside
$I$ are immaterial; prescriptions are compared on $I$. Linearity is an explicit
restriction, not a consequence of the nonlinear Einstein equations. The
classification below does not cover arbitrary nonlinear source-dependent rules.

This class is nonempty: the recorded primitives $J_0,J_2$ define
$J[F_{a,b}]=aJ_0+bJ_2$. The static primitive is

```math
J_0(x)=\frac{144x^9-240x^7+112x^5-16x^3}{6615}.
```

Its derivative and that of the recorded $J_2$ have the required values. This
existence statement uses the explicit functions; it does not assert uniqueness
of the finite-part convention that originally selected them.

## Classification theorem

**Theorem.** For two primitive prescriptions $J,\widetilde J$, there is a unique
real-linear functional $\ell:V\to\mathbb R$ such that

```math
\widetilde J(F)(x)-J(F)(x)=\ell(F)
\qquad(F\in V,\ x\in I).
```

Conversely, every real-linear functional $\ell$ defines another primitive
prescription by adding the constant function $\ell(F)$ to $J[F]$.

**Proof.** For each $F$, the difference has derivative zero throughout the
connected interval $I$, hence is constant there by the mean value theorem.
Evaluate at $x=2$ to define $\ell(F)$. Evaluation and both prescriptions are
linear, so $\ell$ is linear. Evaluation at the same point proves uniqueness.
Conversely, a constant in $x$ has derivative zero, and addition of a linear
functional preserves linearity. The point $2$ is only a way to represent the
constant; this proof does not impose the normalization $J(F)(2)=0$.

## Static calibration leaves one scalar

Suppose the prescriptions agree on $F_0$. Their difference then satisfies
$\ell(F_0)=0$, so for one and only one real number $c$,

```math
\ell(aF_0+bF_2)=bc,\qquad c=\ell(F_2).
```

Every $c$ occurs: add $bc$ to a base prescription on $F_{a,b}$. This leaves its
static prescription unchanged. The remaining freedom is exactly one scalar,
not merely an exhibited family of possible shifts. Agreement on $F_2$ at any
one point of $I$ removes it. Choosing that extra datum still needs an independent
mathematical or matching justification.

The horizon-pole functional already exhibited in the radial note provides one
coordinate for the same freedom:

```math
a_H(F)=\frac12\lim_{x\to1^+}(x-1)^2F(x),\qquad
a_H(F_0)=0,\quad a_H(F_2)=\frac{1088}{218295}.
```

Thus $\lambda a_H$ spans the calibrated shifts on this source space. These
limit values come from the existing exact symbolic calculation. The formal
classification does not rely on a formalized horizon limit; it uses source
coordinates and exact exterior evaluations instead.

## Consequence for the connection

With the existing flux and connection definitions,

```math
C[R]=(x^2-1)(PR'-P'R),\qquad b_J[R]=J[F]-C[R],
```

a twice-differentiable solution of $\mathcal L_2R=F$ satisfies
$C[R]'=PF$. Consequently $b_J[R]$ is constant on $I$, and

```math
b_{\widetilde J}[R]=b_J[R]+\ell(F).
```

For two solutions of the same source problem,

```math
b_J[R_1]-b_J[R_2]=C[R_2]-C[R_1].
```

The primitive cancels. This is independence from additive source subtraction
within the fixed coordinate, variable and basis. It is not a proof of invariance
under arbitrary coordinate changes, different source problems or physical
matching. If complete boundary data already select one solution, this
comparison need not furnish a nontrivial new quantity.

In particular, the recorded value $b_2=-16172/218295$ is changed to $b_2+c$
by an allowed statically calibrated shift. Regularity of the metric is
unchanged. The theorem establishes insufficiency of the stated prescription
conditions to select an absolute value; it neither proves nor refutes the
original vanishing conjecture.

## Evidence and limits

The [formal package](../formal/README.md) lists the theorem names and their exact
assumptions. The correspondence for the new claims is:

| Claim in this note | Lean statement |
|---|---|
| Source coordinates are independent on $I$ | `exteriorSource_injective`, using the four source-evaluation lemmas; the displayed determinant is `source_evaluation_determinant` and `source_evaluation_determinant_pos`. |
| At least one prescription exists | `primitive0_hasDerivAt`, `primitive2_hasDerivAt` and `amplitudePrimitive_isPrimitivePrescription`. |
| All prescription differences are unique linear functionals | `primitive_prescription_classification`, using `exterior_constant_of_hasDerivAt_zero`. |
| Every such shift is allowed | `shiftPrimitive_isPrimitivePrescription` and `primitiveDifference_shift`. |
| Static agreement leaves exactly one arbitrary scalar | `static_calibrated_prescription_classification` and `static_calibrated_prescriptions_exist`. |
| One further spin normalization removes the freedom | `static_and_spin_calibration_unique`. |
| The connection is constant and has the stated transformation | `prescribedConnection_constant` and `prescribedConnection_change`. |
| Same-source differences cancel the primitive | `prescribedConnection_same_source_difference` and `prescribedConnection_same_source_invariant`. |

The [transcription check](../verification/verify_formal_transcription.py)
compares the explicit rational sources and primitives with the independently
reproduced radial record. The reduced equation's derivation, the geometric
admissible class, finite-part normalization, horizon limits and physical
identification retain the separate evidence and limitations recorded in
[verification](verification.md) and the [target problem](target-problem.md).
