# Transporting the reference with the mixed field

Venkata Hemanth Athota · 12 December 2026

A radial coefficient compares a field to a reference. Rotating the frame
changes the source as well as the field. What happens if we carry the
reference through the same change?

**Result.** The difference is invariant under the two rigid rotations below.
Even with this invariance, static calibration and the standard normalization
of the homogeneous branches, one real parameter remains free on the specified
source space. Two references constructed from the source alone give the
following values on the same corrected field in every tested frame.

| Terms removed from the inverse-cubic coefficient | Result |
|---|---:|
| Contribution forced by the pole at $x=1$ | $-64/539$ |
| Contributions forced by the poles at both $x=1$ and $x=-1$ | $0$ |

The second rule assigns zero to every rational solution in the class used
here. This explains its zero without assuming that Kerr has zero independent
response. The alternative rule illustrates what the rotation test leaves
undetermined. Neither rule has been selected by independent matching.

## 1. What changes under rotation

Use the [corrected linear fields](linear-construction.md#9-fixed-horizon-time-and-a-choice-of-frame)
with $c=18$, before the final rotation, and the
[polynomial mixed correction](changed-drivers.md). Hold fixed the prolate
coordinate $x>1$, mass and spin labels, time transition and Legendre basis.
Keep only the formal coefficient of the product of the two seed amplitudes
through spin squared. The angular transition is transported with the frame.
Let the two real coefficients $p,q$ vary independently in

```math
\phi_{\rm old}=\phi_{\rm new}+\Omega t,\qquad
\Omega=-\frac{\chi}{2M}(p\epsilon_2+q\epsilon_4).
```

No separate mixed rotation is included. Only the pair $(4/3,136/3675)$
satisfies the previously chosen weighted angular condition. The other frames
test the definition. They need not be interchangeable under a specified
physical choice of observer.

Write $F$ for the **radial source**, $R$ for the spin-squared quadrupole,
$P=P_2(x)$, $X=x^2-1$ and $f=(x-1)/(x+1)$. Use the [radial conventions](radial-response.md)

```math
R=\Pi_2(w_2)/f,\qquad \mathcal L R=(XR')'-6R=F,\qquad
C[R]=X(PR'-P'R).
```

The change in the real Ernst potential is

```math
-2\Omega g_{t\phi}-\Omega^2g_{\phi\phi}.
```

At the mixed order each term in the first product uses the **other**
linear metric coefficient. The second product uses the background metric.
Both contributions are independent of the unknown mixed spin-squared field.
Thus fields with the same lower data receive a common addition

```math
\begin{aligned}
D(p,q)&=pD_p+qD_q+pqD_{pq},\\
D_p&=\Pi_2(A_4^{\rm met})/f,\qquad D_q=\Pi_2(A_2^{\rm met})/f,\\
D_{pq}&=\Pi_2(-(x+1)^2(1-y^2)/2)/f=(x+1)^2/(3f).
\end{aligned}
```

The $A_4^{\rm met}$ here includes the octupolar change. The mixed first-spin
field gains $pL_4+qL_2$ in the [notation of the rotation calculation](changed-drivers.md#4-transporting-both-rotations).
Projecting gives

```math
\begin{aligned}
D_p&=-\frac{48x^3+88x^2+64x+88}{2205}-\frac{64}{2205(x-1)},\\
D_q&=-\frac{4x^2}{9}-\frac{8x}{9}-\frac{92}{63}-\frac{64}{63(x-1)},\\
D_{pq}&=\frac{x^2+4x+7}{3}+\frac{8}{3(x-1)}.
\end{aligned}
```

In a second rotation by $(r,s)$ the two linear cross coefficients have
already changed. Its increment is
$rD_p+sD_q+(rq+sp+rs)D_{pq}$. Adding both increments gives
$D(p+r,q+s)$. Dropping the product term would break this composition law.

**Independent source check.** Write $\mathcal D,B$ for the two-variable
operators of the [mixed equation](mixed-construction.md), $\tau=2y/(x+1)^2$ for
the background twist coefficient here, and
$V=(x-2)y$, $W=2(1-y^2)/(x+1)$ for the two linear rotation terms.
Let $u_\ell,v_\ell$ be the corrected static and first-spin linear fields
before rotation. Varying the forced equation gives the effective source change

```math
\begin{aligned}
E_\ell&=2B(W,u_\ell)-2B(V,v_\ell)-W\mathcal D u_\ell-u_\ell\mathcal D W-2B(\tau,L_\ell),\\
G&=pG_p+qG_q+pqG_{pq}
=\Pi_2\!\left(pE_4+qE_2-2pqB(V,V)\right)/f^2 .
\end{aligned}
```

The [calculation](../verification/verify_radial_response.py) checks the odd
equations, all three even changes before projection, and
$\mathcal L D_i=G_i$ after projection. It constructs $G$ from lower fields
independently of $D$. This is the step that justifies applying the next
radial identity to this frame transformation.

## 2. The common transport theorem

Let $R,T,D$ be twice differentiable on the exterior and satisfy

```math
\mathcal L R=\mathcal L T=F,\qquad \mathcal L D=G.
```

Here $T$ is an exterior reference. It need not be smooth at the horizon.
It uses the same lower fields. At the retained order a change of quadrupole
from $R$ to $T$ can be made in the exterior Ernst equation by adding
$f(T-R)P_2(y)$ to $w_2$. Its residual vanishes by the
[operator reduction](radial-response.md#1-isolating-the-radial-problem).
This specifies a comparison of radial solutions. No independently matched
reference spacetime is assumed.

**Proof.** Both translated functions solve the equation with source $F+G$.
The identity $C[U]'=P\mathcal L U$ makes $C[T]-C[R]$ constant on the
connected exterior. For any two common subtraction functions $J,K$ define
$b_J[U]=J-C[U]$. Then for any radii $x,\xi>1$,

```math
\begin{aligned}
b_K[R+D](x)-b_K[T+D](x)
 &= C[T+D](x)-C[R+D](x)\\
 &= C[T](x)-C[R](x)\\
 &= b_J[R](\xi)-b_J[T](\xi).
\end{aligned}
```

If $J=C[T]$, the transported primitive is $J+C[D]$. Its derivative is
$P(F+G)$. Using a freshly constructed primitive $K$ of the same derivative
changes the answer by the constant

```math
b_K[R+D]-b_J[R]=K-J-C[D].
```

The first identity uses a common subtraction in each frame. It gives no
invariance for a rule that silently replaces $T+D$ by a different reference.
[Transport.lean](../formal/KerrRadial/Transport.lean) proves the general
calculus identities as `common_transport`, `reference_transport` and
`transport_defect` with explicit derivative hypotheses.

The radial script also checks an omission symbolically. Leaving $pqD_{pq}$
out of the reference alone changes the difference at $x=2$ by $162pq$
and destroys the common-source hypothesis when $pq\ne0$.

## 3. Constructing references from the source

Work on the real span of the static source $F_0$, the corrected unrotated
spin-squared source $F_c$ and the three increments $G_p,G_q,G_{pq}$.
The source $F_c$ is the original $F_2$ plus $4/1575$ times the
[unit variation](changed-drivers.md#5-two-radial-conventions-in-two-frames).
Each source on this span has a rational particular solution

```math
T_{\rm rat}(F)=A(x)+\frac{h}{x-1}+\frac{a}{x+1}+\frac{b}{(x+1)^2},
\qquad \deg A\le6,\qquad [x^2]A=0.
```

**Construction.** For $s=x-1$ and $d=x+1$ the three pole identities are

```math
\begin{aligned}
\mathcal L(h/s)&=2h/s^2-6h/s,\\
\mathcal L(a/d)&=-2a/d^2-6a/d,\\
\mathcal L(b/d^2)&=-8b/d^3-4b/d^2 .
\end{aligned}
```

The source coefficients of $s^{-2},d^{-1},d^{-3}$ in partial fractions
therefore give $2h,-6a,-8b$. These are algebraic coefficients. Evaluating
them uses no physical boundary condition at $x=-1$, which lies outside the
exterior. Subtract the three displayed source terms and require a polynomial
remainder $H$ of degree at most six. Descend from $n=6$ to $0$ with

```math
(n-2)(n+3)A_n=H_n+(n+2)(n+1)A_{n+2},\qquad A_7=A_8=0.
```

At $n=2$ require the right side to vanish and fix $A_2=0$.
The [saved basis calculations](../results/radial-response.json) check all
five inversions by substitution. Linearity then gives existence on their
span. The pole identities and downward recursion give uniqueness with this
normalization. A different quadratic coefficient would add a multiple of
$P$ and leave the flux unchanged.

The [Legendre equation](https://dlmf.nist.gov/14.2#i) has the exterior
branches $P,Q$ normalized in [the radial note](radial-response.md#2-a-definition-fixed-before-evaluating-the-solution).
Their fluxes are $0,-1$. Every exterior solution has the form

```math
R=T_{\rm rat}(F)+c_P P+k Q.
```

Indeed the difference is homogeneous. Its constant flux fixes $k$.
After removing $kQ$ the remaining function $U$ has zero flux, so
$(U/P)'=C[U]/(XP^2)=0$ for $x>1$. This also proves that any extra
decaying branch is normalized to one by the comparison with the rational
reference.

### Two rules that transform correctly

Let $t$ now denote the coefficient of $x^{-3}$ in the Laurent expansion of
$R$ at infinity. From the explicit exterior branches and $Q\sim2/(15x^3)$,

```math
t=h+a-2b+2k/15.
```

The term $-2b$ follows by expanding $b/(x+1)^2$. Define two rules and the
corresponding exterior references by

```math
\begin{aligned}
B_+[R]&=\tfrac{15}{2}(t-h),&
T_+(F)&=T_{\rm rat}(F)-\tfrac{15}{2}(a-2b)Q,\\
B_{\pm}[R]&=\tfrac{15}{2}(t-h-a+2b),&
T_{\pm}(F)&=T_{\rm rat}(F).
\end{aligned}
```

Each rule is $C[T]-C[R]$ for its indicated reference. Both references
are computed without the actual solution. Both give zero on the static
solution and return $k$ when applied to $c_P P+kQ$ with zero source.
The reference itself can contain a horizon logarithm.

Every $D(p,q)$ is a polynomial plus $r/(x-1)$. Adding it increases $t$
and $h$ by the same $r$ and leaves $a,b$ fixed. Equivalently the normalized
rational inverse of $G$ differs from $D$ by a multiple of $P$.
Thus each of these **freshly constructed** references transforms by $D$ up
to a growing mode. Each primitive $J(F)=C[T(F)]$ obeys the exact law

```math
J(F+G)=J(F)+C[D].
```

For the corrected unrotated source the inversion gives

```math
h=\frac{1088}{218295},\qquad a=-\frac{512}{24255},\qquad
b=-\frac{64}{24255}.
```

Only now compare with the actual solution. Direct subtraction gives
$R-T_{\rm rat}=c_P P$ and hence $k=0$. The two answers for the actual
field at every rotation are

```math
B_+=\tfrac{15}{2}(a-2b)=-\frac{64}{539},\qquad B_{\pm}=0.
```

The first rule counts the inverse-cubic term from the negative pole in the
response. The second assigns it to the reference. Requiring the reference
to have no extra logarithm would already eliminate the $Q$ difference
from a regular field of this class. Such a requirement needs its own
justification if it is to define an independent response.

### The earlier two references

The same construction gives exact exterior versions of both earlier rules.
Set $J_F$ to the [finite-part primitive](radial-response.md#2-a-definition-fixed-before-evaluating-the-solution).
Form the two source-only constants

```math
k_F=J_F-C[T_{\rm rat}],\qquad
k_L=\tfrac{15}{2}(h+a-2b).
```

Taking $T_{\rm rat}-k_F Q$ gives flux $J_F$. Taking $T_{\rm rat}-k_L Q$
sets the two free Laurent coefficients at $x^2,x^{-3}$ to zero. The latter
is an exact representative of the Frobenius prescription on this source
space, since it solves the equation and has the stated coefficients.
The separate formal recurrence agrees through $x^{-7}$. No convergence
claim for a general formal recursion is needed.

Transporting these two references from the unrotated frame gives constant
comparisons $-18812/218295$ and $-1184/14553$, respectively. Their difference
persists because they started from different references.

## 4. Two simultaneous zeros when the rules are reset

Reapplying the original finite-part and Frobenius normalizations at each
frame gives the following raw coefficients on the actual corrected field.

```math
\begin{aligned}
b_F(p,q)&=-\frac{18812}{218295}-\frac{128p}{2205}-\frac{44q}{21}+6pq,\\
b_L(p,q)&=-\frac{1184}{14553}-\frac{32p}{147}-\frac{160q}{21}+20pq.
\end{aligned}
```

The linear and product coefficients follow from applying $k_F,k_L$ to
$G_p,G_q,G_{pq}$ and agree with direct extraction from $R+D$.
The previous path $(p,q)=(4z/3,136z/3675)$ has no common zero, even when
extended to all real $z$. Allowing the rates to vary independently changes
the conclusion. In fact

```math
b_F-\tfrac3{10}b_L=\frac{4(396p+10395q-3371)}{218295}.
```

A common zero requires $q=(3371-396p)/10395$. Substitution into the
second equation yields $(5544p-23861)^2=466391545$. Both signs work, so
the complete list is

```math
(p,q)=\left(\frac{23861\mp\sqrt{466391545}}{5544},
            \frac{23333\pm\sqrt{466391545}}{145530}\right).
```

Each pair exceeds the prescribed value in one component. Neither lies in
the rectangle from the unrotated to the prescribed frame. Both are formal
changes of time direction on the same geometry. Agreement of these two raw
zeros therefore cannot identify an independently matched response.

## 5. Exactly one normalization remains

**Theorem.** On the stated five-source space, consider real-linear primitives
with $J(F)'=PF$ on $x>1$. Fix the static primitive and require the
transformation law $J(G)=C[D]$ for every rotation above. There is exactly
one remaining scalar of freedom.

**Proof.** First, the five source functions are independent. Extract the
coefficients of degrees $6,5,3,1,0$ from their polynomial quotients, in
column order $F_0,F_c,G_p,G_q,G_{pq}$. This gives

```math
\begin{pmatrix}
32/245 & -96/245 & 0 & 0 & 0\\
0 & -64/735 & 0 & 0 & 0\\
0 & 6368/24255 & -32/245 & 0 & 0\\
0 & -190688/218295 & 544/2205 & 32/9 & -16/3\\
0 & 23392/43659 & 704/2205 & 608/63 & -44/3
\end{pmatrix}.
```

Its determinant is $-8388608/8338372875$. Thus these are coordinates on
a source space. They are not five physical tidal amplitudes.

The two rules of section 3 establish existence. The difference between
any two allowed primitives is a constant in $x$ and a linear functional
of the source by the [primitive classification](prescription-freedom.md).
It vanishes on $F_0$. The rotations $(1,0),(0,1),(1,1)$ force it to vanish
on $G_p,G_q,G_p+G_q+G_{pq}$, hence on all three increments. Consequently

```math
(\widetilde J-J)(sF_0+\alpha F_c+uG_p+vG_q+wG_{pq})=\alpha c
```

for a unique real $c$. Conversely every such shift preserves the derivative,
the static primitive and transport. Equivalently $\alpha$ is $-735/64$ times the
degree-five coefficient of the polynomial quotient of the source. One
further datum on any source with $\alpha\ne0$ fixes the rule on this space.

**Implication.** These requirements cannot decide even the sign of the
absolute coefficient. The next test for a proposed normalization is whether
it constrains the $F_c$ direction independently of the chosen regular
solution. A datum only on static or rotation sources adds no information
about that direction. A physical interpretation still needs the external
field calibration, observer, mass and spin conventions and matching.

## Evidence and scope

- [Symbolic calculation](../verification/verify_radial_response.py) and
  [record](../results/radial-response.json), under `reference_transport`.
  These derive the frame contributions, invert the sources and test both
  reference constructions against the projected solutions.
- [Transport.lean](../formal/KerrRadial/Transport.lean) verifies the general
  calculus statements, three pole equations and the algebra of the two
  rules conditional on the Laurent coefficient identity.
- [FramePair.lean](../formal/KerrRadial/FramePair.lean) proves the reduction
  to the earlier line and classifies the common zeros of the two supplied
  polynomials. [FrameFreedom.lean](../formal/KerrRadial/FrameFreedom.lean)
  proves injectivity of the displayed coefficient map and the classification
  on five coordinates. [Transcription checks](../verification/verify_formal_transcription.py)
  compare both polynomials and all five rows to the symbolic record.
- The metric transformation, angular projections, polynomial inversion and
  identification of Laurent coefficients are separate from the Lean proofs.
  This analysis covers a fixed radial variable, shared lower fields and the
  specified rigid rotations. It makes no claim about general gauge changes,
  global reference metrics, or an independently matched Love coefficient.

The [analyticity test](analyticity.md) asks whether varying the separation
constant can supply the missing datum. It isolates two local conditions
on the source and proves what each one controls.
