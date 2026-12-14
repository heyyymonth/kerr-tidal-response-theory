# Can the exterior data determine the missing quadrupole?

Venkata Hemanth Athota · 13 December 2026

The [axis trace theorem](analyticity.md#6-which-polynomial-traces-come-from-full-solutions)
identified a free logarithmic coefficient. A polynomial trace removes it,
along with every other decaying homogeneous mode. Here we allow the
logarithms and withhold the inverse-cubic axis coefficient itself. Can
we infer the comparison from *other* exterior coefficients?

| Assumptions on the difference | What the data determine |
|---|---|
| Fixed growing data and monopole | The response can still be any real number. |
| Only even prolate modes through degree eight | The monopole and four higher coefficients determine the response exactly. All five inputs matter. |
| Allow degree ten | The same five inputs can miss a nonzero response. |
| Potential of a finite signed measure on the focal segment | All other axis coefficients determine the response. With finitely many there is a sharp uncertainty bound. |
| Smooth harmonic field in the open exterior, without a restriction on the interior singularity | Even the entire remaining sequence can miss a pure spherical quadrupole. |

Throughout, the reference and actual field have the same lower orders and
the same full mixed forcing. Only the actual metric is required to have a
regular horizon. The exterior coefficients used below would have to come
from an independent reference calculation. This note specifies which data
suffice. It supplies no values for such an external experiment.

## 1. A surface formula that does not require a mode cutoff

Work at the mixed spin-squared order, in [the fixed chart](reference-transport.md).
Write $W=w_2/f$ with $f=(x-1)/(x+1)$ and put
$H=W_{\rm ref}-W_{\rm act}$. At this order $H$ obeys the homogeneous
equation $(D_x+D_y)H=0$ because the source cancels. Use dimensionless Weyl
coordinates, dividing lengths by the fixed half-length $\sigma$ of the rod,

```math
\rho=\sqrt{(x^2-1)(1-y^2)},\qquad z=xy,\qquad
r^2=\rho^2+z^2=x^2+y^2-1,\qquad v=z/r.
```

By the [operator identity](ernst-equation.md), $H$ is an axisymmetric
flat harmonic function off the segment $\rho=0,\ -1\le z\le1$. Require it
to be classical there, including the exterior axes, and reflection even.
When expanding at infinity assume decay $O(1/r)$ after subtracting any
specified growing solid harmonics. This condition is on a homogeneous
difference. The individual tidal solutions can grow. The north axis has
$y=1$ and $x=z=r$. Write its decaying part as

```math
H(x,1)=\sum_{n\ge0}\frac{\mu_n}{x^{2n+1}} .
```

In particular $\mu_0$ is the monopole and $\mu_1$ is the withheld
coefficient. The moments concern the **difference**, in reference minus
actual order. For the recorded corrected solution the axis trace is
polynomial, so its own inverse-power coefficients vanish in this variable.
This is consistent with the earlier $-2368/218295$ in its projected
quadrupole. Evaluation on the axis sums all angular modes, while
projection retains just one. The other modes cancel that inverse cube
on the axis of the full driven field. The homogeneous formulas below
apply to differences and cannot be used on a single driven field.

Let $P=P_2$ and $H_2(x)=\tfrac52\int_{-1}^1 H(x,y)P(y)\,dy$. The comparison
of the radial calculation is $B=(x^2-1)(PH_2'-P'H_2)$. Define the harmonic probe

```math
G=P_2(x)P_2(y)=\frac32 r^2P_2(v)-\frac12.
```

For any smooth enclosing surface in the harmonic region, with outward
normal and area in the dimensionless flat coordinates, Green's identity
makes the following pairing independent of the surface,

```math
J=\frac1{4\pi}\int_{\Sigma}(G\,\partial_n H-H\,\partial_n G)\,dA .
```

Indeed the divergence is $G\Delta H-H\Delta G=0$ between surfaces.
On $x=\mathrm{const}$ the normal derivative times area is
$(x^2-1)\partial_x\,dy\,d\phi$, giving $J=B/5$. On a round sphere,
only the spherical monopole and quadrupole contribute. Their radial
coefficients are $a_0+\mu_0/r$ and $a_2r^2+\mu_1/r^3$ respectively.
To see this, expand the smooth data on any sphere outside the segment
in Legendre modes. Each decaying mode solves the spherical radial equation
with solution proportional to $r^{-j-1}$. At every larger radius the
geometric decay makes the expansion converge absolutely, including at
the pole where $P_j(1)=1$. Thus the axis series reads off these coefficients.
The $a_j$ allow for the subtracted growing modes and cancel in the pairing.

Using $\tfrac12\int_{-1}^1 P_2^2\,dv=1/5$ now gives

```math
\boxed{B=5J=\frac52(\mu_0-3\mu_1)} .
```

The monopole contribution matters because $G$ contains a constant.
For example a pure prolate $Q_0$ changes $\mu_1$ by one third of its
change in $\mu_0$, and leaves $B$ invariant. The surface formula can be
used at finite radius if the field and its normal derivative are known.
Setting the pairing to zero by definition would supply the desired answer
as a boundary condition.

## 2. Five prolate modes and one withheld coefficient

For the angular class of the calculation, after removing growing terms,

```math
H=\sum_{j=0,2,4,6,8}k_j Q_j(x)P_j(y),\qquad B=-k_2.
```

For the real exterior normalization,
[Neumann's integral](https://dlmf.nist.gov/14.12.E13) and the
[conversion from Olver's normalization](https://dlmf.nist.gov/14.3.E10)
give $Q_j(x)=\tfrac12\int_{-1}^1 P_j(t)/(x-t)\,dt$. The factorials
cancel. Expanding the kernel for $x>1$ yields

```math
\mu_n=\frac12\int_{-1}^1 t^{2n}
  \left(\sum_{j=0,2,4,6,8} k_j P_j(t)\right)dt,\qquad
\mu_0=k_0,\qquad \mu_1=\frac{k_0}3+\frac{2k_2}{15}.
```

Thus holding the growing field and the monopole fixed permits arbitrary
$k_2$. Specifying other **prolate mode amplitudes** also leaves it free.
Higher **axis coefficients** contain mixtures of these modes and provide
different information.

The polynomial in parentheses is orthogonal to $P_{10}$. Expanding
$-256P_{10}$ gives the only relation among the first six moments,

```math
63\mu_0-3465\mu_1+30030\mu_2-90090\mu_3
 +109395\mu_4-46189\mu_5=0 .
```

There is no further relation because the first five moment rows are
triangular with nonzero diagonal by orthogonality. Eliminating $\mu_1$
gives the promised reconstruction without measuring it,

```math
\boxed{B=\frac{26}{11}\mu_0-65\mu_2+195\mu_3
 -\frac{3315}{14}\mu_4+\frac{4199}{42}\mu_5} .
```

The retained rows, in powers $x^{-1},x^{-5},x^{-7},x^{-9},x^{-11}$,
have determinant $32768/20691402957225$ in the displayed mode order.
All five weights are nonzero. Vary any one of these data with the
other four fixed and the inverse matrix gives a solution with a different
$B$. The [record](../results/exterior-data.json) includes all five unit
variations. Agreement of all five inputs forces the entire decaying
difference in this class to vanish, a stronger condition than $B=0$.

### A single additional mode defeats the formula

Allow $k_{10}$. The left side of the six-moment relation becomes
$-256k_{10}/21$. The formula for $B$ then needs the additional term
$-128k_{10}/4851$. For example, take the amplitudes in increasing even
order from zero through ten,

```math
\left(0,\frac{15}{2},-\frac{135}{4},\frac{1365}{16},
 -\frac{5355}{32},\frac{72765}{256}\right).
```

They give $(\mu_0,\ldots,\mu_5)=(0,1,0,0,0,0)$, hence $B=-15/2$.
The five retained data are identical to those of the zero field. This is
a counterexample to using the finite reconstruction beyond its hypothesis.

## 3. A sharp result without a prolate cutoff

Consider the class of potentials of symmetric finite signed measures
$\lambda$ on the focal segment,

```math
H(\rho,z)=\int_{-1}^1\frac{d\lambda(t)}{\sqrt{\rho^2+(z-t)^2}},
\qquad \|\lambda\|_{\rm TV}\le V .
```

This is a mathematical source representation. Its signed weights are
not physical matter densities. Away from the segment derivatives pass
under the integral on compact sets, so $H$ is harmonic. On the north axis
the kernel is $(x-t)^{-1}$. Pushing the measure forward under $s=t^2$ gives
a bounded functional $L$ on polynomials on $[0,1]$ with

```math
\mu_n=L(s^n),\qquad |L(p)|\le V\max_{0\le s\le1}|p(s)|.
```

The finite modes in section 2 have this axis representation with density
$\tfrac12\sum k_jP_j(t)$. The corresponding potentials agree everywhere
in the exterior. Their spherical expansions agree outside the unit ball by
the axis coefficients, and harmonic uniqueness by analytic continuation
extends the identity. No positivity is required.

**Theorem.** Given the exact data $\mu_0,\mu_2,\ldots,\mu_N$, $N\ge1$,
the smallest possible worst-case absolute error over this class is

```math
\frac{V}{2N^2}\quad\text{for }\mu_1,\qquad
\frac{15V}{4N^2}\quad\text{for }B .
```

These are worst-case radii over the entire class. Particular observed
data may permit tighter bounds. Every finite $N$ with $V>0$ allows
ambiguity for some data. Knowledge of the full remaining sequence forces
a unique value even without a prescribed numerical bound, provided the
measure is finite.

**Upper bound.** Use the [Chebyshev polynomial](https://dlmf.nist.gov/18.5.E1)
$T_N(\cos\theta)=\cos(N\theta)$ and form

```math
R_N(s)=-\frac{T_N(1-2s)}{2N^2},\qquad
\widehat\mu_1=L(s-R_N),\qquad
\widehat B=\frac52(\mu_0-3\widehat\mu_1).
```

The derivative $T_N'(1)=N^2$ follows by taking the limit of the ratio
of the cosine increments at zero. Thus $R_N'(0)=1$ and $s-R_N$ has no
linear coefficient. Its degree is at most $N$, so the estimate uses
only available data. The uniform bound on $T_N$ gives the asserted errors.
For two finite measures agreeing at every other index, apply this estimate
to their difference for all $N$ and let $N$ grow.

**Sharpness.** At nodes $s_j=(1-\cos(j\pi/N))/2$ for $j=0,\ldots,N$,
let $\ell_j$ be the Lagrange cardinal polynomials and $w_j=\ell_j'(0)$.
Interpolation gives $\sum w_j p(s_j)=p'(0)$ for every polynomial of
degree at most $N$. The product formula gives $w_0<0$ and sign
$(-1)^{j+1}$ for $j>0$. Since $T_N(1-2s_j)=(-1)^j$,

```math
\sum_j |w_j|=-\sum_j w_j T_N(1-2s_j)=2N^2 .
```

Place signed weights $Vw_j/(2N^2)$ at the nodes and split each weight
equally between $t=\pm\sqrt{s_j}$, combining the two copies at zero.
This measure has total variation $V$. It annihilates every supplied
moment and gives $\mu_1=V/(2N^2)$. Its negative has identical data and
the opposite target. No method using only these data can have smaller
worst-case error, including nonlinear methods. The script constructs
witnesses independently by exact matrix inversion for orders one through six.
Both witnesses already have zero monopole. Fixing that datum to zero
does not improve the worst-case radius.

**A numerical caution.** For $N=5$ and $V=1$ the sharp ambiguity in $B$
at zero data is $3/20$, even with exact coefficients through $x^{-11}$.
If $\mu_0$ is exact and each higher datum has error at most $\varepsilon$,
an additional worst-case error for this estimator is

```math
\frac{15}{2}\left(\frac{T_N(3)-1}{2N^2}-1\right)\varepsilon .
```

Indeed the roots of $R_N$ are positive, so the monomial coefficients
alternate. Evaluate at $s=-1$ to sum their absolute values and remove
the constant and linear terms. This amplification grows exponentially.
The exact-data uniqueness theorem gives no guarantee that high-order
inversion from noisy coefficients is useful.

## 4. Why the interior assumption matters

For the decaying spherical quadrupole

```math
H_*=\frac{P_2(z/r)}{r^3}
=\frac{3x^2y^2-x^2-y^2+1}{2(x^2+y^2-1)^{5/2}},
```

the north axis is exactly $x^{-3}$. Every other moment vanishes. This
field is smooth off the origin, harmonic for $x>1$, and regular on the
two exterior axis segments. It has $B=-15/2$ by the surface formula.
Its interior singularity is stronger than that of any finite measure
on the segment. On the equator a finite measure gives $|H|\le V/\rho$,
whereas $H_*(\rho,0)=-1/(2\rho^3)$. Equivalently this field is half
the second source-position derivative of the point kernel at zero.
Even a meromorphic axis with no logarithm cannot rule it out once the
prolate cutoff is removed.

This example changes a reference while keeping the regular actual field
fixed. Its singularity on the excluded rod prevents using it as a second
regular black hole. It tests sufficiency of exterior data only.

### An equivalent condition measured wholly in the exterior

One can check the measure assumption without choosing a density inside
the segment. Subtract the prescribed growing harmonics and take the
decaying difference $H$ of section 1. On the prolate surface $x=a$ set

```math
V_a=\frac1{4\pi}\int_{x=a}|\partial_n H|\,dA
    =\frac{a^2-1}{2}\int_{-1}^1|H_x(a,y)|\,dy .
```

**Surface criterion.** A finite symmetric signed measure represents $H$
exactly when $V_a$ stays bounded as $a\downarrow1$. In that case

```math
\lim_{a\downarrow1} V_a=\|\lambda\|_{\rm TV}.
```

Absolute values must go inside the integral. The signed integral alone
only measures the monopole.

**From sources to surfaces.** For a unit point at $t$ on the segment,
the kernel is $K_t=(a^2+y^2-1-2tay+t^2)^{-1/2}$. The quantity
$-(a^2-1)\partial_aK_t=(a^2-1)(a-ty)K_t^3$ is positive, and its
integral over $y$ divided by two is one by the flux of a unit point.
The triangle inequality and integration in $t$ yield
$V_a\le\|\lambda\|_{\rm TV}$ for every $a>1$.

**From surfaces to sources.** Suppose $V_a\le C$ near one. Fix $b>1$
in that neighborhood. Integrating the radial derivative gives

```math
\int_{-1}^1|H(a,y)|\,dy\le
\int_{-1}^1|H(b,y)|\,dy+2C\int_a^b\frac{dx}{x^2-1}
=O(1+|\log(a-1)|).
```

For any polynomial $p(s)=\sum p_j s^j$, use the regular harmonic probe
$G_p=\sum p_j r^{2j}P_{2j}(v)$. It is a polynomial in $z,\rho^2$,
so on $x=a$ it and its $a$ derivative stay uniformly bounded, and
$G_p(1,y)=p(y^2)$. Pair it with $H$ as in section 1. On a sphere the
pairing of $r^{2j}P_{2j}$ with the corresponding decaying mode equals
$-\mu_j$ by orthogonality. Transport to the prolate surface to obtain

```math
L(p)=\sum_j p_j\mu_j
=\frac{a^2-1}{2}\int_{-1}^1(H\,\partial_aG_p-G_p\,\partial_aH)\,dy .
```

The term containing $H$ goes to zero by the logarithmic bound. The
other term gives $|L(p)|\le(\liminf_{a\downarrow1}V_a)\max_{[0,1]}|p|$.
By uniform polynomial approximation, $L$ extends uniquely to continuous
functions on $[0,1]$. The [Riesz–Kakutani representation theorem](https://math.jhu.edu/~js/Math637/functionalanalysis.notes.pdf#page=82)
gives a signed measure of norm at most that lower limit. Split it
symmetrically under $s\mapsto\pm\sqrt s$. This preserves the norm
because pushing back by $t\mapsto t^2$ gives the original measure.

The resulting potential has the same axis coefficients as $H$.
The exterior spherical expansion and continuation argument of section 3
give equality throughout the domain. The upper and lower bounds on
the norm now coincide. Uniqueness follows from the same polynomial
density argument and symmetry. This proves the criterion and shows
that $V$ in the error bound can be taken to be the limiting absolute flux.

The criterion restricts the strength of singularities but does not
preselect zero. For instance every finite $k_2 Q_2(x)P_2(y)$ has finite
absolute flux and comparison $-k_2$. To determine $B$, the other moment
data are still needed.

## 5. What the mass and quadrupole would mean in an isolated comparison

There is a useful check on the coordinate interpretation. Take the
decaying harmonic difference alone and introduce a **separate** static
vacuum family with real Ernst potential

```math
\mathcal E_e=f\exp(eH),\qquad f=\frac{x-1}{x+1}.
```

The parameter $e$ measures the difference. This choice has the required
first variation $fH$. The logarithm of $\mathcal E_e$ is harmonic off
the segment. The [Weyl equations](https://arxiv.org/pdf/hep-th/0110258v2#page=2)
therefore supply the remaining metric function by quadrature, with its
constant chosen at infinity. The exterior is asymptotically flat,
reflection even and centered at the rod midpoint. We work near infinity
with fixed length scale $\sigma$. No horizon extension of this family is
assumed. We use Schwarzschild here because the difference first enters
at the retained mixed spin-squared order. Multiplying that difference
by another positive spin order would exceed the calculation.

Use the [axis moment convention](https://arxiv.org/pdf/2012.05548v1)
of Fodor, Costa Filho and Hartmann, equations (15), (86), (99)–(105).
With $z_{\rm phys}=\sigma x$ on the upper axis write
$\xi=(1-\mathcal E)/(1+\mathcal E)=\sum m_j/z_{\rm phys}^{j+1}$.
A dot denotes a derivative at $e=0$. Then

```math
\begin{aligned}
\xi_0&=1/x,\qquad \dot\xi=-\tfrac12(1-x^{-2})H(x,1),\\
b_0&=\dot m_0/\sigma=-\mu_0/2,\\
b_n&=\dot m_{2n}/\sigma^{2n+1}=(\mu_{n-1}-\mu_n)/2,\qquad n\ge1.
\end{aligned}
```

The isolated gravitational monopole and quadrupole in that scalar
normalization coincide with $m_0,m_2$. Hence

```math
\boxed{B=15b_1+10b_0}.
```

For this auxiliary family at fixed mass $B=15b_1$. Fixing the monopole
alone leaves $b_1$ free. This is an isolated-metric interpretation of a
homogeneous difference. The original tidal fields grow, and their
matching and charge conventions have yet to identify an applied reference.

### Higher coefficients depend on the chosen potential

The missing-data theorem of section 3 uses the moments of $H$. Higher
coefficients of $\dot\xi$ are different. Telescoping gives

```math
\mu_1=2\sum_{n=2}^{N} b_n+\mu_N .
```

For a finite measure, $\mu_N$ tends to the total signed mass at the two
endpoints by bounded convergence. If there are no endpoint atoms, the
higher $b_n$ and the monopole determine $B$. For measures supported in
$|t|\le a<1$ the omitted term is bounded by $Va^{2N}$.

Without the endpoint condition consider the signed weights $2q$ at
zero and $-q$ at each endpoint. They give a mass-neutral difference
with north axis

```math
H(x,1)=q\left(\frac2x-\frac1{x+1}-\frac1{x-1}\right),\qquad
\dot\xi=\frac q{x^3},\qquad B=15q .
```

All $b_n$ with $n\ge2$ vanish. There is no conflict with the theorem
for $H$ because $\mu_n=-2q$ for every $n\ge1$. Nor are these raw higher
axis coefficients the invariant higher moments. In this centered static
family the fourth gravitational moment has variation
$\dot{\mathcal P}_4/\sigma^5=b_2-b_1/7=-q/7$ by equation (105) of the
cited work. A zero raw coefficient at order five would miss this change.

## 6. What is still needed

The [corrected field](analyticity.md) gives zero inverse-power data on
its axis in $W$. If an independently constructed reference also has zero
monopole and zero higher axis coefficients in the specified finite
class, the withheld coefficient vanishes. If its data differ, section 2
computes the resulting comparison without adjusting the reference. The
finite-measure theorem gives a different route when the cutoff cannot
be justified. Exterior analyticity and fixed mass alone permit the
counterexamples above.

The next test is to construct the applied field from independently chosen
outer boundary data and a rule for separating the object's self field.
Check its limiting absolute flux and derive the allowed higher moments
without imposing a polynomial axis trace. The surface criterion tests
membership in the measure class. The moment identities then test the
value. A general physical claim still needs the [response calibration](response-definition.md).

## Evidence and limitations

- [AxisMoments.lean](../formal/KerrRadial/AxisMoments.lean) proves a
  real Laurent limit through the sixth odd coefficient, the inverse and
  range of the moment map, both finite response formulas and their
  connection with the radial flux under the stated decomposition.
- [MomentBound.lean](../formal/KerrRadial/MomentBound.lean) proves the
  polynomial bound, estimator, all-orders uniqueness and lower-bound
  implication for two opposite witnesses. The general construction and
  norm of the extremal measures use the written interpolation proof.
- [ExteriorData.lean](../formal/KerrRadial/ExteriorData.lean) verifies
  the surface algebra after orthogonality, the derivative of the
  fractional transformation in the linearized direction, the mass
  and quadrupole conversion, the three-point axis identity and the
  telescoping consequence.
- [Symbolic checks](../verification/verify_exterior_data.py) and the
  [exact values](../results/exterior-data.json) cover the integral and
  Laurent columns, omitted-data witnesses, harmonic fields, transformed
  coefficients and finite examples of sharpness. The surface theorem,
  measure representation, Weyl embedding and physical interpretation
  are outside Lean. No matching or novelty claim follows.
