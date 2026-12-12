# The mixed solution after changing the applied fields

Venkata Hemanth Athota · 12 December 2026

The [alternative linear pair](linear-construction.md#9-fixed-horizon-time-and-a-choice-of-frame)
changes the mixed source. We construct its regular solution through spin
squared under a polynomial prescription for the **change** in the mixed field.
The construction separates adding a magnetic octupolar perturbation from
rewriting the resulting geometry in a rotating frame. Both previously used
radial coefficients change sign in the second operation when their definitions
are reapplied using the new time direction.

## 1. Scope and boundary choices

Use the [original mixed solution](mixed-construction.md) as the starting
point, with $d=x+1$, $X=x^2-1$, $Y=1-y^2$, $f=(x-1)/d$, $t=2y/d^2$.
Use its $D,B$, reference $M,\chi$, stationary axisymmetric exterior and
reflection parities. Work with formal coefficients linear in each amplitude
and with their product, through $\chi^2$. In this note $e=\epsilon_2$ and
$a=m\epsilon_4$ with $m=4/1575$. We first compute the coefficient of $ea$
before applying the weight $m$ or the frame change.

Write $u,v$ for the quadrupole's spin-zero and first-spin coefficients.
The additional linear octupole is $i\chi V+\chi^2 fU$, where

```math
V=15x(x-1)^2P_3(y),\qquad
U=U_3+18=-3(25xy^4-15xy^2-5y^4+1)+18.
```

We impose the following restrictions on the mixed correction.

1. No new static mixed field. The other two orders have the form
   $i\chi I+\chi^2 fZ$ with $I=(x-1)^2 A$, $A,Z$ polynomials of odd and
   even angular parity, respectively.
2. In the separated bases below, set the free diagonal coefficients to zero
   except for the real constant. Fix that constant by $Z(1,1)=0$.
   Reflection gives the same condition at the other pole.
3. Transport the azimuth by the two linear rotations with no new mixed rotation.
   Keep the time transition fixed and use the transported ingoing azimuth.

These are mathematical conditions on the correction. They require no response
value and do not follow from regularity alone. For example the odd polynomial
class excludes the exceptional free spin and frame modes. The original mixed
spin residue is retained. The rule fixes one representative within this class.
It does not identify the complete physical tidal data.

## 2. Inverting the changed source

Put $W=fU$. The bilinear Ernst source of the quadrupole and the added mode is

```math
S_1=2B(u,V)-uDV,\qquad
S_2=2B(u,W)-2B(v,V)-uDW-WDu.
```

There is no zero-spin correction, so the two equations reduce to

```math
(D-4\partial_x)I=S_1/f,\qquad
DZ=(S_2-2B(t,I))/f^2.
```

The odd equation for $A$ after division by $(x-1)^2$ has radial operator
$X\partial_x^2+6x\partial_x+6$. Its eigenpolynomials are $P_n''(x)$,
$n\ge2$, with eigenvalue $n(n+1)$, by differentiating the Legendre equation
twice. The even radial operator has eigenpolynomials $P_n(x)$ with the same
eigenvalues, starting at $n=0$. Both lists have exactly one nonzero leading
coefficient at each polynomial degree, hence are bases. Use $P_j(y)$ in
the angular variable. In either equation the separated eigenvalue is

```math
n(n+1)-j(j+1).
```

The first divided source is the polynomial
$20xy(6x^2y^2+15xy^4-14xy^2+3x-2y^2)$.
Both divided sources have zero coefficients at every resonance $n=j$.
The script checks this by exact decomposition, rejects resonant forcing,
and divides every other source coefficient by its eigenvalue. This proves
existence and uniqueness under the stated modal restrictions. The only
remaining constant adds $800/147$ to the even solution with zero diagonal.
The resulting axis values are checked again in the metric calculation.

For reproducibility, these are the radial coefficients multiplying $P_j(y)$.

| $j$ | $A_j$ |
|---|---|
| 1 | $2d(9x^2-5x+2)/7$ |
| 3 | $8d(3x^2-1)/9$ |
| 5 | $-20(12x^2-1)/63$ |

| $j$ | $Z_j$ |
|---|---|
| 0 | $-4(63x^3-24x^2-33x+8)/63+800/147$ |
| 2 | $20(63x^4-54x^2+70x-17)/147$ |
| 4 | $-4(29589x^3+4968x^2-15659x+934)/4851$ |
| 6 | $-80(42x^3-140x^2+21x+9)/1617$ |

Direct substitution checks the two forced equations on $x>1$ before angular
projection. The rational fields, exterior polynomial data and mixed sources
are saved in the `alternative` entry of [mixed-solution.json](../results/mixed-solution.json).

## 3. Mixed metric including products of the linear fields

Omit powers of $M$ by measuring lengths in units of $M$. Use the
[linear reconstruction](linear-construction.md#8-metric-extension-and-leading-magnetic-curvature)
and its $Q,G$. Write $H=u/f$, $L=Z-HU$, $g_e=-2xY/3$,
$\omega_0=2Y/(x-1)$, $A_\omega=dQ$ and

```math
\omega_e=\frac{2dY(x^2-3xy^2+x+y^2)}{3(x-1)}.
```

Here $g_e$ is the static quadrupolar coefficient of $\gamma$.
The mixed coefficient of $\log F$ at second spin order is $L$.
Write $J_\omega$ and $G_m$ for the mixed coefficients of $\omega$ at
first spin order and $\gamma$ at second spin order. The twist equations give

```math
\partial_x J_\omega=-Y(I_y-2HV_y)/f^2,\qquad
\partial_y J_\omega=X(I_x-2HV_x)/f^2.
```

For the gamma quadratures define $[p,q]_{ij}=p_i q_j+p_j q_i$ and

```math
E_{ij}=[\log f,L]_{ij}+[H,U]_{ij}
+\frac{[t,I]_{ij}+[v,V]_{ij}-2H[t,V]_{ij}}{f^2}.
```

With $r=E_{xx},s=E_{yy},q=E_{xy}$,

```math
\partial_x G_m=\frac{Y(xXr-xYs-2yXq)}{4(x^2-y^2)},\qquad
\partial_y G_m=\frac{X(yXr-yYs+2xYq)}{4(x^2-y^2)}.
```

Integrate both $y$ derivatives from $y=1$. The script verifies the other
derivatives and the zero constants on the opposite axis. Define

```math
\begin{aligned}
Q_m&=(J_\omega+HA_\omega)/d,\\
K_m&=2G_m+2HU-Z+4g_eG-2GH-2g_eU,\\
T_m&=d^2(2HU-Z)-2f[(\omega_e+H\omega_0)A_\omega+\omega_0J_\omega]/Y.
\end{aligned}
```

The $ea\chi$ cross component is $(x-1)Q_m$. At $ea\chi^2$ the diagonal
components in $(t,x,y,\phi)$ order are
$(-fZ,d^2K_m/X,d^2K_m/Y,YT_m)$. The saved coefficients are polynomials
after cancellation, apart from the displayed coordinate factors.

**Local extension.** Substitution into the unchanged Kerr ingoing transition
gives the radial numerator $d^4K_m-16Z-8dQ_m$ over $(x-1)d^3$.
Exact polynomial division verifies that the numerator contains $x-1$.
The two mixed radial cross terms are $4Z/d^2+Q_m/d$ and $-4Q_m/d$.
Both $Q_m$ and $T_m-d^2K_m$ are divisible by $Y$. Thus the regular-axis
argument in section 8 of the linear note applies jointly at the horizon
corners, and the generator conditions have zero variation. The mixed metric
extends coefficient by coefficient in the same chart.

The area determinant is a sensitive check. At $x=1$, taking only the mixed
metric coefficients gives $K_m+T_m/4=20Y^2(y^2-2)$. The relative variation
of the full determinant also contains the linear products

```math
(2g_e-H)(-U-4Q/d^2)-H(2G-U).
```

Their sum with the first expression vanishes identically. The apparent
nonzero area change would come from omitting those products.

**Independent vacuum check.** The direct Ricci expansion of the linear note
extends to three formal variables of square zero tracking $\chi,a\chi,e$.
The added field starts at $a\chi$, so only the static and first-spin parts
of the pure quadrupole and Kerr background can enter the two target terms.
All ten independent components at each of $ea\chi$ and $ea\chi^2$ vanish
identically in the open exterior, without imposing field equations. This
tests the unit correction before rotation. The original two-seed solution
uses the cited exact family. Adding the two mixed fields follows by linearity
in the second applied amplitude at this order.

## 4. Transporting both rotations

Use $\Omega=-\chi(\beta_2\epsilon_2+\beta_4\epsilon_4)/(2M)$ with
$\beta_2=4/3$ and $\beta_4=136/3675$. The exterior transformation
$\phi_{\rm old}=\phi_{\rm new}+\Omega t$ induces the smooth ingoing
transformation $\varphi_{\rm old}=\varphi_{\rm new}+\Omega v$ when the
angular transition uses the transformed horizon angular velocity. Thus it
preserves the preceding extension. Holding that angular transition numerically
fixed would be a different comparison.

Let $A_2^{\rm met},A_4^{\rm met}$ be the metric cross coefficients in
[section 9](linear-construction.md#9-fixed-horizon-time-and-a-choice-of-frame),
including the added $m(x-1)Q$ in $A_4^{\rm met}$. Write

```math
L_2=2xyXY/3,\qquad L_4=xyXY(7x^2y^2-3x^2-3y^2+3)/105.
```

The twist equations at the mixed order give

```math
(L_\ell)_x=2N_\ell Y(\Psi_\ell)_y,\qquad
(L_\ell)_y=-2N_\ell X(\Psi_\ell)_x.
```

Reflection fixes the odd integration constant. The real potential transforms as

```math
F'=F-2\Omega g_{t\phi}-\Omega^2 g_{\phi\phi}.
```

Consequently the complete alternative mixed field is

```math
\begin{aligned}
w_0^*&=w_0,\\
w_1^*&=w_1+mI+\beta_2 L_4+\beta_4 L_2,\\
w_2^*&=w_2+mfZ+\beta_2 A_4^{\rm met}+\beta_4 A_2^{\rm met}
-\beta_2\beta_4d^2Y/2.
\end{aligned}
```

The final product comes from the quadratic rotation term even though the
calculation is linear in each applied amplitude. The script builds the source
from the changed linear pair independently and verifies the full forced
equations for $w_1^{\ast}$ and $w_2^{\ast}$. The mixed dipole residue stays $1024/33075$.
The four changed linear inputs are compared against the separate linear record.

## 5. Two radial conventions in two frames

For the **unit** octupolar correction, before weighting or rotating,
the [radial reduction](radial-response.md) gives

```math
R=Z_2,\qquad F_2^{\rm oct}=\Pi_2(S_2-2B(t,I))/f^2
=\frac{40}{21}(63x^4-54x^2-20x+15).
```

The projection uses the linear data and $I$. It has no dependence on $Z$.
The primitive of $P_2 F_2^{\rm oct}$ with zero constant Laurent coefficient is

```math
J=\frac{20x}{21}(27x^6-45x^4-15x^3+33x^2+10x-15).
```

The finite-part rule gives $J-C[R]=-100/21$. The Frobenius rule gives zero
because $R$ is polynomial. After the weight $m$, these contributions are
$-16/1323$ and zero respectively. For the rotation alone the additional
radial solution, including the octupolar cross term, is

```math
\Delta R_{\rm frame}=-\frac{64x^3}{2205}-\frac{352x^2}{6615}
-\frac{64x}{11025}+\frac{608}{77175}+\frac{512}{9261(x-1)}.
```

The last pole arises from division by the background $f$. It is compatible
with a smooth mixed Ernst field. The [radial record](../results/radial-response.json)
gives the independent projected sources, primitive derivatives, horizon
balance, Frobenius resonance checks and both extractions.

| Spin-squared quadrupolar coefficient | Finite part | Frobenius |
|---|---:|---:|
| Original seed fields | $-16172/218295$ | $-1184/14553$ |
| With the normalized octupolar change, before rotation | $-18812/218295$ | $-1184/14553$ |
| Same corrected geometry after rotation | $419756/7640325$ | $33952/101871$ |

The first change alters the applied data. The last two rows describe the
same corrected geometry. In those rows we reapply each rule to the Ernst
potential built from the chosen time direction. We do **not** transport a
fixed physical response functional. The sign change demonstrates why neither
raw coefficient can be treated as invariant under this operation. A physical
frame convention could itself restrict allowed rotations. This comparison
does not refute the independently matched conjecture.

[Octupole.lean](../formal/KerrRadial/Octupole.lean) proves the unit radial
equation, derivatives, primitive normalization and connection identity.
For this polynomial primitive the zero constant is equivalent to $J(0)=0$
on its polynomial extension. The uniqueness theorem assumes a derivative
on all of $\mathbb R$. No extension through the black-hole interior is used.
The spectral and metric derivations, full rotated solution and interpretation
are outside Lean. The [mixed](../verification/verify_mixed_solution.py) and
[radial](../verification/verify_radial_response.py) scripts give their exact
symbolic checks. The [project map](target-problem.md) distinguishes the
remaining normalization, gauge and matching questions.

## 6. A zero can be produced by a change of frame

Scale both rotation coefficients by the same real $z$ between zero and one.
The geometry after the octupolar correction is held fixed. Here $z=0$ is
the unrotated frame and $z=1$ enforces the weighted shift convention. The
intermediate frames are diagnostic comparisons. Only the endpoint $z=1$
obeys that convention.

In section 4 the pieces linear in the rotation acquire a factor $z$, while
the last product acquires $z^2$. Its projected radial contribution is
$\beta_2\beta_4 d^2/(3f)$ since $\Pi_2(Y)=-2/3$. Its two coefficient
contributions are $1088/3675$ and $2176/2205$. By linearity of each fixed
extraction rule, a coefficient with endpoint values $b(0),b(1)$ and quadratic
contribution $q$ is $b(0)+z[b(1)-b(0)]+z(z-1)q$. Direct substitution gives

```math
b_F(z)=\frac{4(565488z^2-295944z-164605)}{7640325},
```
```math
b_{\rm L}(z)=\frac{32(15708z^2-9108z-1295)}{509355}.
```

At $z=0$ both are negative. At $z=3/4$ they are $-273904/7640325$ and
$22712/509355$ respectively. At $z=1$ both are positive. Continuity gives
a zero of $b_{\rm L}$ in $(0,3/4)$ and a zero of $b_F$ in $(3/4,1)$.
They cannot vanish together anywhere on this interval of frames, since

```math
b_F(z)-\frac3{10}b_{\rm L}(z)
=\frac{4(31944z-117985)}{7640325}<0,\qquad 0\le z\le1.
```

This is a counterexample to treating the **zero of either raw extraction**
as invariant under these changes of time direction. It concerns two explicit
rules and this rotation family. The [reference transport calculation](reference-transport.md)
allows the two rates to vary independently. It distinguishes resetting a
reference in each frame from carrying the same reference with the solution.
