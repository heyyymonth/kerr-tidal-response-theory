# A finite-order construction of two regular linear Kerr drivers

Venkata Hemanth Athota · 22 November 2026

We construct six rational Ernst perturbation functions for two tidal drivers
through spin squared. They satisfy the linearized equations identically. A
metric reconstruction establishes local horizon and axis smoothness, and a
separated Schwarzschild kernel argument gives uniqueness in a finite-mode class
with the stated growing data, parameter choices and gauge fixed.

The boundary data include spin-linked odd angular terms. Identifying these
solutions with purely electric external tides whose independent magnetic
moments vanish requires a further calibration. This note constructs the linear
fields; it assigns no mixed response coefficient or physical Love number.

## 1. Fixed domain and mathematical normalization

Use $x\ge1$, $-1\le y\le1$, $|\chi|<1$, and a reference scale $M>0$:

```math
k=\sqrt{1-\chi^2},\quad \sigma=Mk,\quad
\alpha=\frac{\chi}{1+k},\quad
\mathcal E_K=1-\frac{2p}{x+p+iqy},\quad p=1/k,\quad q=\chi/k.
```

The sign of the imaginary Ernst potential fixes the twist convention. Reversing
the azimuthal coordinate reverses the metric's signed angular momentum. Here
$M,\chi$ are the fixed reference Kerr labels; no identification of distorted
Komar charges with newly matched physical parameters is needed or asserted.

Let $R_0^2=x^2+y^2-1$, $z_0=xy$, and $H_j=R_0^jP_j(z_0/R_0)$. These are
polynomials, including at $R_0=0$:

```math
H_0=1,\quad H_1=z_0,\quad H_2=(3z_0^2-R_0^2)/2,
```
```math
H_3=(5z_0^3-3z_0R_0^2)/2,\quad
H_4=(35z_0^4-30z_0^2R_0^2+3R_0^4)/8.
```

For each $\ell=2,4$ define an amplitude $\epsilon_\ell$ by the harmonic seed

```math
U=\epsilon_\ell N_\ell k^\ell(H_\ell-1),\qquad
N_2=1/3,\quad N_4=1/105.
```

The factor $k^\ell$ fixes the leading solid harmonic measured in units of $M$.
Subtracting one sets $U(1,\pm1)=0$ at both horizon poles; it is an explicit
constant-potential/time-normalization convention. The constants $N_\ell$
agree with the earlier linear STF Taylor convention, but $\epsilon_\ell$ is
a mathematical seed amplitude that has not been identified with a fully matched
physical tidal moment. The label $\ell$ specifies the zero-spin driver, not
every angular component at nonzero spin.

## 2. Exact map and the six functions

We use the known distorted-Kerr solution-generating map, as recorded in
[Gounis et al., published Eq. (4.1)](https://doi.org/10.1088/1475-7516/2025/03/002)
and the metric in [Abdolrahimi et al., section 2](https://arxiv.org/html/1509.01665v2).
Define

```math
A_\ell=2(x-y)\sum_{j=0}^{\ell-1}H_j,\qquad
B_\ell=2(x+y)\sum_{j=0}^{\ell-1}(-1)^jH_j,
```
```math
a=-\alpha e^{\epsilon_\ell N_\ell k^\ell A_\ell},\quad
b=\alpha e^{\epsilon_\ell N_\ell k^\ell B_\ell},\quad
Z=x(1+ab)+iy(b-a),\quad C_E=1-ab-i(a+b),
```
```math
\mathcal E=e^{2U}\frac{Z-C_E}{Z+C_E}.
```

For zero amplitude this is exactly $\mathcal E_K$. Differentiate in amplitude
at fixed $(x,y,M,\chi)$ and write

```math
h_\ell=\left.\frac{\partial\mathcal E}{\partial\epsilon_\ell}\right|_0
=u_\ell^{(0)}+i\chi v_\ell^{(1)}+\chi^2u_\ell^{(2)}+O(\chi^3).
```

Here all three displayed functions are real. Put
$\Psi=H_\ell-1$, $S=A_\ell+B_\ell$, $T=A_\ell-B_\ell$,
$f=(x-1)/(x+1)$ and $g=[-x(x+1)+2y^2]/(x+1)^3$. Then the closed forms are

```math
u_\ell^{(0)}=2N_\ell f\Psi,
```
```math
v_\ell^{(1)}=N_\ell\frac{4y\Psi+yS-xT}{(x+1)^2},
```
```math
u_\ell^{(2)}=N_\ell\left[
2\Psi g+\frac{-xS+yT}{(x+1)^2}
+\frac{2y(yS-xT)}{(x+1)^3}\right]-\frac\ell2u_\ell^{(0)}.
```

The last term is required by $k^\ell=1-\ell\chi^2/2+O(\chi^4)$.
These finite polynomial formulas specify all six functions without quadratures;
their fully expanded rational forms are saved in [linear-drivers.json](../results/linear-drivers.json).
For example,

```math
u_2^{(0)}=\frac{(x-1)(3x^2y^2-x^2-y^2-1)}{3(x+1)}.
```

Their only radial denominators are powers of $x+1$, so the potentials are smooth
on the closed exterior coordinate domain. Metric regularity requires the
reconstruction in section 4.

## 3. Direct differential-equation check and boundary data

Let $D$ and $B$ be the operators in
[the Ernst equation note](ernst-equation.md#ernst-equation), and set
$t=2y/(x+1)^2$, so $\mathcal E_K=f+i\chi t+\chi^2g+O(\chi^3)$.
Independent substitution checks the three residuals, for each $\ell$:

```math
fDu_0+u_0Df-2B(f,u_0)=0,
```
```math
fDv_1+u_0Dt-2B(f,v_1)-2B(t,u_0)=0,
```
```math
fDu_2+gDu_0+u_2Df+u_0Dg
-2B(f,u_2)-2B(g,u_0)+2B(t,v_1)=0.
```

The real fields are even in $y$, the imaginary field odd. At $x=1$,
$u_\ell^{(0)}=v_\ell^{(1)}=0$, while

```math
u_2^{(2)}=-\frac{(1-y^2)^2}{6},\qquad
u_4^{(2)}=-\frac{(1-y^2)^2(1+y^2)}{210}.
```

**Complete boundary prescription.** For each of the six rational fields, use
polynomial division in $x$ to specify its full nondecaying polynomial part.
These polynomials are saved as `polynomial_boundary_data` in the same record.
They are prescribed formal exterior data, not a claim of asymptotic flatness
for the finite-amplitude exact metric. Fix the rod scale, coordinates, twist
origin, and azimuthal/time conventions. To fix the remaining spin mode, project
$v_\ell^{(1)}$ on $P_1(y)$ using
$\tfrac32\int_{-1}^1yv_\ell^{(1)}dy$ and prescribe its partial-fraction
coefficient of $(x+1)^{-2}$ as $-16/15$ for $\ell=2$ and $-32/735$ for
$\ell=4$. This algebraic residue is not a condition of inner-horizon regularity
and is not claimed to fix a separately matched physical angular momentum.

In particular the leading odd growing term is

```math
v_\ell^{(1)}=-4N_\ell x^{\ell-1}P_{\ell-1}(y)+O(x^{\ell-2}).
```

For $\ell=2$ this includes a rotating-frame type mode; for $\ell=4$ it
includes an odd $\ell=3$ growing sector. Discarding these while leaving the
other coefficients unchanged fails the sourced recursion. A different
prescription with those independent growing modes removed requires a new
solution, including compensating second-spin-order corrections.

## 4. Metric reconstruction and smooth horizon

For this one-driver seed write $c=\epsilon_\ell N_\ell k^\ell$. The second
metric potential reduces to

```math
V=c\sum_{j=0}^{\ell-1}[(-1)^{\ell-j+1}(x+y)-x+y]H_j
+\frac\ell2c^2[H_\ell^2-R_0^2H_{\ell-1}^2].
```

Direct polynomial evaluation gives $V(1,y)=2U(1,y)$ and $V(x,\pm1)=0$.
In the following metric formulas $\mathsf A,\mathsf B,\mathsf C$ differ
from the auxiliary $A_\ell,B_\ell$ above. Put $X=x^2-1$, $Y=1-y^2$ and

```math
\mathsf A=X(1+ab)^2-Y(b-a)^2,\quad
\mathsf B=[x+1+(x-1)ab]^2+[(1+y)a+(1-y)b]^2,
```
```math
\mathsf C=X(1+ab)[b-a-y(a+b)]+Y(b-a)[1+ab+x(1-ab)].
```

The known vacuum metric has
$g_{tt}=-e^{2U}\mathsf A/\mathsf B$,
$g_{t\phi}=(2\sigma\mathsf C+K e^{2U}\mathsf A)/\mathsf B$,
$g_{xx}=\sigma^2\mathsf B e^{-2U+2V}/[(1-\alpha^2)^2X]$,
and $g_{yy}=Xg_{xx}/Y$, with $K=-4\sigma\alpha/(1-\alpha^2)$.
We use that published exact vacuum family as input, and independently verify
the displayed linear Ernst equations and the following regularity identities.
We have not recomputed the full exact metric's Ricci tensor.

The apparent $\mathsf A^{-1}$ in $g_{\phi\phi}$ is removable. Define

```math
\mathsf D=Y[(x+1)^2+ab(x-1)^2]^2
-X[a(1+y)^2-b(1-y)^2]^2.
```

The polynomial identity
$\mathsf B^2XY-4\mathsf C^2=\mathsf A\mathsf D$ yields

```math
g_{\phi\phi}=\frac{\sigma^2e^{-2U}\mathsf D-4\sigma K\mathsf C
-K^2e^{2U}\mathsf A}{\mathsf B},\qquad
\det(g_{t\phi\text{ block}})=-\sigma^2XY.
```

This cancellation handles the stationary-limit surface as well as the horizon.
At $x=1$, let $e=e^{2U(1,y)}>0$. Then
$a=-\alpha/e$, $b=\alpha/e$, and
$\mathsf B_H=4(1+\alpha^2y^2/e^2)>0$. All stationary-block components
are analytic near the horizon. Define the constants

```math
\Omega_H=-\frac{\alpha(1-\alpha^2)}{2\sigma(1+\alpha^2)},\qquad
\Lambda=\frac{4\sigma^2(1+\alpha^2)}{(1-\alpha^2)^2},\qquad b_H=\Lambda/\sigma.
```

The horizon generator $\xi=\partial_t+\Omega_H\partial_\phi$ obeys
$g_{\xi\phi}=g_{\xi\xi}=0$ there, and $g_{yy,H}g_{\phi\phi,H}=\Lambda^2$.
Apply the horizon-penetrating differential transformation

```math
dt=dv-\frac{b_H}{X}dx,\qquad
d\phi=d\varphi-\frac{\Omega_Hb_H}{X}dx.
```

The determinant identity gives
$g_{\xi\xi}=g_{\xi\phi}^2/g_{\phi\phi}-\sigma^2XY/g_{\phi\phi}$.
Since $g_{\xi\phi}=O(X)$, the new radial pole is proportional to

```math
\frac1X\left[Yg_{yy}-\frac{b_H^2\sigma^2Y}{g_{\phi\phi}}\right].
```

Its numerator vanishes at $X=0$ by the horizon area identity, so the pole is
removable analytically. Cross terms are finite for the same reason. The sign
of the transformation selects one of the two horizon-penetrating patches;
time reversal supplies the other. Thus a smooth local Killing-horizon extension
exists, rather than merely a bounded Ernst potential.

On both axes the even seeds give $ab=-\alpha^2$, $V=0$, and the chosen $K$
sets the axial shift to zero. Elementary flatness follows with azimuthal period
$2\pi$. At the horizon corners the two-metric is
$\Lambda[dy^2/F+F d\varphi^2]$, where

```math
F=\frac{(1+\alpha^2)(1-y^2)e}{\alpha^2y^2+e^2}.
```

The pole normalization gives $e(\pm1)=1$, hence $F'(1)=-2$, $F'(-1)=2$.
The same even-axis factors make the horizon-penetrating cross terms smooth in
local polar Cartesian coordinates. On any fixed compact exterior interval,
$\mathsf B$ stays positive for sufficiently small amplitudes, by continuity
from Kerr. No claim about a growing tide at arbitrarily large radius follows.
The patch constants are independent of amplitude in this pole convention and
analytic at $\chi=0$, so amplitude and finite-order spin differentiation preserve
this local smoothness.

## 5. Kernel classification and a restricted uniqueness lemma

In a fixed rod/coordinate gauge, write a Schwarzschild homogeneous perturbation
as $h=u+iv$. The operator splits exactly:

```math
\mathrm{Re}(L_0h)=f^2D(u/f),\qquad
\mathrm{Im}(L_0h)=f(Dv-4\partial_xv).
```

For a finite Legendre expansion, the real radial branches are $fP_j(x)$ and
$fQ_j(x)$. Horizon regularity of a homogeneous real difference in this fixed-rod
gauge requires $u/f$ smooth; the $Q_j$ logarithms are excluded. This condition
does not require the individual sourced $u_\ell^{(2)}$ to vanish at the horizon.
The remaining $P_j$ coefficients are fixed by the
polynomial exterior data, including the constant normalization.

For imaginary modes the radial equation is

```math
(x^2-1)R_j''+(2x-4)R_j'-j(j+1)R_j=0.
```

For $j\ge2$ a basis is $(x-1)^2P_j''(x)$ and $(x-1)^2Q_j''(x)$.
Indeed the radial operator applied to $(x-1)^2F''$ equals $(x-1)^2$
times the second derivative of the Legendre equation for $F$; this is an
identity for arbitrary $F$ and $j$, not an inference from low-mode examples.
The second branch has finite horizon value $1/2$, but derivative
$-j(j+1)/4$. The twist reconstruction, up to its conventional overall sign,
gives

```math
g_{t\phi}=\frac{\sigma(x+1)^2R_j'}{j(j+1)}(1-y^2)P_j'(y).
```

Thus its horizon value requires an angular velocity proportional to $P_j'(y)$.
For $j\ge2$ that is nonconstant and is incompatible with a smooth Killing
horizon generated by a constant combination of the two Killing fields. In a
finite sum these higher polynomials cannot cancel to a constant except by
eliminating their coefficients. The growing $P_j''$ branch is fixed by exterior data.

The exceptional $j=1$ branches are $x-2$ (rotating frame) and $(x+1)^{-2}$
(spin variation); the former is fixed by the growing data, the latter by the
declared residue condition. At $j=0$ there are a twist constant
and $x/(x+1)^2$ (NUT-type) branch. Both are excluded by the imposed odd twist
reflection condition; the twist origin is also fixed explicitly. Variations
of the rod scale and coordinates are outside this fixed-gauge problem.

**Restricted lemma.** In formal series through $\chi^2$ with real-even,
imaginary-odd spin parity, finite angular expansions, the stated horizon/axis
conditions, fixed polynomial exterior data from section 3 and fixed exceptional
modes, the six displayed fields are unique. Proof: subtract two candidates.
Their zero-spin difference lies in the just-classified homogeneous kernel and
vanishes. The difference at order $\chi$ therefore obeys the same homogeneous
equation and vanishes; the difference at order $\chi^2$ does likewise.
Uniqueness depends on the complete boundary data, including the spin-linked
odd growing modes and the exceptional-mode prescription. Infinite angular sums
require separate convergence control, and no convergent all-spin theorem is asserted.

## 6. Verification and related constructions

[verify_linear_drivers.py](../verification/verify_linear_drivers.py) retains 82 exact checks of
the map derivative, six differential equations, parity, horizon values, metric
identities and representative kernel branches. The general kernel and analytic
extension arguments above are proofs with stated assumptions, not consequences
of counting tests. The [saved record](../results/linear-drivers.json) preserves
all six expressions and all their nondecaying boundary polynomials.

[The mixed construction](mixed-construction.md) uses these fields to construct
their driven interaction, with its own mixed-order boundary data and uniqueness
argument. [The radial reduction](radial-response.md) then evaluates a connection
coefficient under a specified subtraction convention. Zero independent magnetic
growing data, a different rotating frame or physical matching would require a
further transformation. In particular, the present $\epsilon_\ell$ family has
not been identified with the external variables in the
[response definition](response-definition.md).

## 7. An explicit boundary-data variation

This calculation, added on 7 December 2026, separates a change of the applied
data from a change of response convention. It constructs another formal linear
Ernst field through spin squared. Section 8 supplies its formal metric extension
and leading magnetic curvature. Full physical source calibration remains open.

For an angular projection $v_\ell^{(1)}=\sum_j v_{\ell j}(x)P_j(y)$, the full
odd content of the recorded drivers is $j=1,3$ for $\ell=2$ and $j=1,3,5$ for
$\ell=4$. The exact projections and angular reconstructions are saved in the
`boundary_data_audit` section of [linear-drivers.json](../results/linear-drivers.json).
Their polynomial radial parts are:

| Driver | Angular mode | Polynomial part of $v_{\ell j}$ |
|---|---|---|
| $\ell=2$ | $j=1$ | $-4x/3+16/5$ |
| $\ell=2$ | $j=3$ | $4/5$ |
| $\ell=4$ | $j=1$ | $-136x/3675+64/735$ |
| $\ell=4$ | $j=3$ | $-4x^3/105+88x^2/945-52x/525+104/945$ |
| $\ell=4$ | $j=5$ | $4x^2/189-8x/147+92/1323$ |

The $j=1$ growing homogeneous branch is the rotating-frame mode of section 5.
The $j=3$ sector admits the following explicitly completed homogeneous
perturbation, with no zero-spin change:

```math
\delta h=i\chi V_3+\chi^2W_3,\qquad
V_3=15x(x-1)^2P_3(y),
```
```math
W_3=fU_3,\qquad
U_3=\frac{(60-90x)P_2(y)+(24-120x)P_4(y)}7.
```

**Exact differential identities.** With $f,t,D,B$ as above, direct
substitution gives

```math
fDV_3-2B(f,V_3)=0,\qquad
fDW_3+W_3Df-2B(f,W_3)+2B(t,V_3)=0.
```

To obtain the second identity, use the real-sector factorization
$L_0(fU)=f^2DU$. The required polynomial source is

```math
-\frac{2B(t,V_3)}{f^2}
=\frac{360x-360}{7}P_2(y)+\frac{2160x-480}{7}P_4(y).
```

The displayed $U_3$ solves that separated equation. This derivation fixes a
particular completion; additional real homogeneous solutions would correspond
to further second-spin-order boundary choices. The displayed functions have
the required reflection parities, and $V_3$, its first radial derivative and
$W_3$ vanish at $x=1$. These are statements about the potentials, not a proof of
the full metric's horizon-axis extension.

Set

```math
\lambda=\frac4{1575},\qquad
\widetilde h_4=h_4+\lambda\delta h.
```

This cancels the leading $x^3P_3(y)$ term while preserving the zero-spin driver,
the entire odd dipole and its declared spin residue $-32/735$. The $j=5$
projection also stays unchanged. The remaining $j=3$ polynomial is

```math
\frac{16x^2}{945}-\frac{32x}{525}+\frac{104}{945}.
```

Thus cancelling the leading homogeneous datum does not set the full odd field
to zero. Once that leading datum is fixed, the lower terms cannot be adjusted
independently by another multiple of the same $V_3$. Both corrected spin
recursions hold exactly. Keeping the changed $v_4^{(1)}$ but omitting
$\lambda W_3$ instead produces a spin-squared residual of $44/945$ at
$(x,y)=(2,1/2)$, proving that the companion correction is necessary.

### The old mixed source changes

Keep $h_2$ unchanged and denote its coefficients by $u_{20},v_{21},u_{22}$.
Per unit coefficient of $\delta h$, the variation of the mixed source is
$i\chi\Delta S_1+\chi^2\Delta S_2+O(\chi^3)$, where

```math
\Delta S_1=2B(u_{20},V_3)-u_{20}DV_3,
```
```math
\Delta S_2=2B(u_{20},W_3)-2B(v_{21},V_3)
-u_{20}DW_3-W_3Du_{20}.
```

The independent expansion of the mixed bilinear source verifies these
identities. At the same exterior point,

```math
\lambda\Delta S_1=\frac{34}{315},\qquad
\lambda\Delta S_2=-\frac{901}{3780}.
```

These exact nonzero witnesses establish that the old mixed field cannot solve
the changed source problem unchanged. They are not point samples offered as
proof of a differential identity. No new mixed solution or response coefficient
is assigned here. In particular, the earlier $b_2$ and its two-source
prescription classification cannot automatically be transferred to this
modified problem.

The 28 additional symbolic checks cover the projections, completed linear
equations, parity and potential horizon values, changed boundary data,
unchanged dipole normalization, and mixed-source variation. They extend the
existing script to 110 checks without changing the original six driver
functions or their 82 checks. The saved `boundary_data_audit` records the
scope of that calculation on 7 December. Sections 8 and 9 add metric and
curvature evidence. The PDE and source variation remain outside Lean.

## 8. Metric extension and leading magnetic curvature

Added 10 December 2026. Let $a$ multiply the correction of section 7, so that
$\delta\mathcal E=a(i\chi V_3+\chi^2fU_3)$. In this section $a$ is a
perturbation amplitude, not the auxiliary soliton function used above. All
metric variations are linear in $a$ and retained through $\chi^2$; omitted
terms include $a^2$ and higher spin orders. For the corrected hexadecapolar
driver take $a=4\epsilon_4/1575$. No convergent finite-amplitude or all-spin
family is asserted.

### Reconstruction

Use the Weyl-Papapetrou form

```math
ds^2=-F(dt-\omega d\phi)^2+
F^{-1}[e^{2\gamma}(d\rho^2+dz^2)+\rho^2d\phi^2],
\qquad \rho=\sigma\sqrt{XY},\quad z=\sigma xy.
```

Here $X=x^2-1$, $Y=1-y^2$, and $F$ is the full real Ernst potential;
$f=(x-1)/(x+1)$ remains its Schwarzschild part. The twist convention is fixed
by the background metric in section 4, whose first-spin term is
$g_{t\phi}=2M\chi Y/(x+1)$. It gives

```math
\omega_x=-\sigma YF^{-2}\varpi_y,\qquad
\omega_y=\sigma XF^{-2}\varpi_x.
```

The two Weyl quadratures are

```math
\gamma_\rho=\frac{\rho}{4F^2}
(F_\rho^2-F_z^2+\varpi_\rho^2-\varpi_z^2),\qquad
\gamma_z=\frac{\rho}{2F^2}(F_\rho F_z+\varpi_\rho\varpi_z).
```

These are the stationary vacuum reconstruction equations used with the Ernst
equation. Their reduction from Einstein's equations is a standard input, not
newly formalized here. For the stated correction, the two twist equations and
both gamma equations independently give

```math
\delta\omega=aM\chi(x+1)Q,\qquad
\delta\gamma=a\chi^2G,
```
```math
Q=-\frac{15}{8}(x+1)^2(3x-1)Y(5y^2-1),\qquad
G=\frac{45}{2}x(1-y^4).
```

The integration constants set the axial shift and $\gamma$ to zero on both
axes. In particular $G_x=45(1-y^4)/2$ and $G_y=-90xy^3$. The gamma calculation
includes the cross term between the background twist $\chi t$ and the added
twist $a\chi V_3$; dropping it would change the metric.

Write $U=U_3$, $K=2G-U$ and $T=-(x+1)^2U-4Q$. The independent metric
components in the original coordinates are

```math
\delta g_{tt}=-a\chi^2fU,\qquad
\delta g_{t\phi}=aM\chi(x-1)Q,\qquad
\delta g_{\phi\phi}=aM^2\chi^2YT,
```
```math
\delta g_{xx}=\frac{aM^2\chi^2(x+1)^2K}{X},\qquad
\delta g_{yy}=\frac{aM^2\chi^2(x+1)^2K}{Y}.
```

The explicit gamma quadratures, twist reconstruction and stationary-block
determinant variation are checked in the existing linear-driver script. Together
with section 7's Ernst residuals, they establish the formal vacuum reconstruction
at the retained orders, conditional on the standard reduction. Section 9
independently computes the Ricci variation directly from the metric.

### Horizon and axis extension

The horizon generator remains $\partial_t+\Omega_K\partial_\phi$ to this
order. Its null and orthogonality conditions have zero variation at $x=1$.
The decisive angular identity is

```math
K(1,y)+\frac14T(1,y)=36.
```

Thus the horizon area determinant changes relatively by $36a\chi^2$, and
its square root changes relatively by $18a\chi^2$. Retaining the original
Kerr horizon chart would leave a radial pole with residue $72aM^2\chi^2$.
Instead use

```math
dt=dv-\frac{b_K+72aM\chi^2}{X}dx,\qquad
d\phi=d\varphi-\frac{\Omega_K b_K}{X}dx.
```

Here $b_K=\Lambda_K/\sigma$ is the background quantity of section 4. The
azimuthal correction induced by the change of $b$ starts at $a\chi^3$ and is
outside this calculation. The required time-coordinate change is constant
over the horizon. It is fixed by the area identity, not chosen separately at
each angle to hide a singularity.

Define the polynomial

```math
\begin{aligned}
\Xi=3[&(10x^4-30x^3-190x^2-330x+60)y^4\\
&+(-15x^4+15x^3+165x^2+285x+30)y^2\\
&+15x^4+61x^3+115x^2+151x+170].
\end{aligned}
```

Exact factorization gives

```math
(x+1)^4K-16U-8(x+1)Q-576=(x-1)\Xi.
```

Consequently the new radial and cross components are

```math
\delta g_{xx}^{\rm in}=\frac{aM^2\chi^2\Xi}{(x+1)^3},\qquad
\delta g_{vx}^{\rm in}=aM\chi^2
\left[\frac{4U+72}{(x+1)^2}+\frac{Q}{x+1}\right],\qquad
\delta g_{\varphi x}^{\rm in}=-\frac{4aM^2\chi Q}{x+1}.
```

The remaining components retain their displayed values with $t,\phi$ replaced
by $v,\varphi$. There is no $x-1$ denominator. Since $x+1$ is nonzero near
the horizon, every coefficient is analytic there away from the coordinate
poles. The axis identity is

```math
T-(x+1)^2K=\frac{15}{2}(x+1)^2Y(9xy^2-9x-5y^2+1).
```

To check the poles as tensors, set $y=\cos\theta$. The angular part has the
form $A\,d\theta^2+B\sin^2\theta\,d\varphi^2$, with
$B-A=O(\sin^2\theta)$. Its coefficients are analytic in $\sin^2\theta$
near each pole, so it extends in local polar Cartesian coordinates with
azimuthal period $2\pi$. The cross terms contain $Yd\varphi$, which is also
smooth there. The other coefficients are analytic in $x$ and $y$. These facts
give a joint extension at both horizon-axis corners, coefficient by coefficient.
The background metric is nondegenerate in these charts. This proves formal
local admissibility at the retained orders, without an existence claim for a
convergent exact family.

The chosen completion has $U(1,\pm1)=-18$. Adding the allowed real homogeneous
constant $18$ to $U$ would remove the penetration-coefficient change, but would
also change the declared spin-squared exterior normalization. Section 9 tests
this choice separately. For the original $a=4\epsilon_4/1575$ correction,
the added relative area-scale
change is $8\epsilon_4\chi^2/175$, and the change of $b$ is
$32M\epsilon_4\chi^2/175$. These quantities use the fixed reference Kerr
labels, not matched physical mass and spin.

### Leading magnetic curvature in the declared frame

This is a formal buffer-region coefficient: expand first in amplitude and
spin, then extract the highest radial power. It is not a fixed-amplitude limit
to spatial infinity. For Cartesian lengths $(X_c,Y_c,Z_c)$ and
$R^2=X_c^2+Y_c^2+Z_c^2$, put

```math
H_3=Z_c^3-\frac32Z_c(X_c^2+Y_c^2),\qquad
\delta\varpi_{\rm lead}=\frac{15a\chi}{M^3}H_3.
```

The reconstructed leading Cartesian one-form $A_i=g_{0i}$ is

```math
\boldsymbol A=-\frac{45a\chi}{8M^3}
(4Z_c^2-X_c^2-Y_c^2)(-Y_c,X_c,0),\qquad
\nabla\times\boldsymbol A=-\nabla\delta\varpi_{\rm lead}.
```

Use stationary rest observers at leading order and the conventions

```math
R^a{}_{bcd}=\partial_c\Gamma^a_{bd}-\partial_d\Gamma^a_{bc}+\cdots,
\qquad \epsilon_{X_cY_cZ_c}=1,\qquad
\mathcal B_{ij}=\tfrac12\epsilon_i{}^{kl}C_{klj0}.
```

The stationary weak-field formula in
[Costa and Herdeiro, section 2.2, Eqs. (17), (23)](https://arxiv.org/html/gr-qc/0612140v2#S2.SS2)
uses a potential denoted here by $A_i^{\rm CH}$. In our convention

```math
A_i=g_{0i}=-2A_i^{\rm CH},\qquad
\mathcal B_{ij}=-\tfrac12\partial_j(\nabla\times\boldsymbol A)_i.
```

Substitution gives

```math
\mathcal B^{\rm lead}=\frac{45a\chi}{2M^3}
\begin{pmatrix}
-Z_c&0&-X_c\\
0&-Z_c&-Y_c\\
-X_c&-Y_c&2Z_c
\end{pmatrix}.
```

The tensor is nonzero, symmetric, trace-free and divergence-free. In particular
$\delta\mathcal B_{Z_cZ_c}^{\rm lead}=4\epsilon_4\chi Z_c/(35M^3)$
for the selected correction. It cancels the old driver's highest-growing
magnetic octupolar coefficient. In fact the exact seed metric gives, after
removing $M\epsilon_4\chi$, the leading $g_{t\phi}$ term
$x^4Y(5y^2-1)/70$. The sum with the correction starts at
$-2x^3Y(5y^2-1)/105$. Conversion to Cartesian components removes one radial
power, and two derivatives remove two more. Products of the background spin
field $O(R^{-2})$ and the static electric perturbation $O(R^4)$ contribute at
most $O(1)$ in curvature, including the leading stationary frame conversion.
They cannot change the coefficient linear in $R$. Lower magnetic terms remain.
Full calibration of a purely electric tide requires further data.

The odd dipole is different. Its homogeneous twist $(x-2)y$ reconstructs to
$g_{t\phi}=-aM\chi(x+1)^2Y/2$, an infinitesimal rigid rotation with
$\Omega=-a\chi/(2M)$ and Schwarzschild areal coordinate $r=M(x+1)$. Its leading
Cartesian twist is linear, hence has zero tidal Hessian. This does not claim
that rotating observers measure zero full magnetic Weyl curvature.

### Verification boundary

The 40 symbolic checks for this section cover reconstruction, horizon and axis
identities, chart transformation and leading curvature. The original 110
checks and their outputs are preserved.
The saved `metric_variation_audit` contains all coefficients, with powers of
$M$, amplitude and spin specified in the field names.

[BoundaryGeometry.lean](../formal/KerrRadial/BoundaryGeometry.lean) proves the
polynomial horizon and axis identities and rational pole cancellation:
`horizon_area_variation_constant`, `angular_mismatch_factorization`,
`radial_pole_factorization`, `radial_pole_removed` and supporting axis and
denominator lemmas. Seven explicit definitions are compared with the symbolic
record by the transcription check. The tensor reconstruction, polar-chart
argument and curvature interpretation are not Lean theorems. No corrected
mixed solution, response value or preferred subtraction is supplied here.

## 9. Fixed horizon time and a choice of frame

The calculations below, added 12 December 2026, answer two separate questions.
Which correction uses the original Kerr time transition? Which rigid rotation
removes the constant part of a specified angular shift? These criteria refer
only to the linear fields. Neither uses a value of the mixed response.

### A fixed time transition selects one constant

Keep the odd octupole of section 8 and allow only the additional real
homogeneous term $a\chi^2cf$, with $c$ a real constant. Thus
$U_c=U+c$, $K_c=K-c$, $T_c=T-(x+1)^2c$. The twist, $G$, and the angular
mismatch are unchanged. The relative horizon area-determinant variation per
$a\chi^2$ becomes $36-2c$. With the **unchanged** Kerr transition, the
radial coefficient divided by $aM^2\chi^2$ is

```math
\frac{N_c}{(x-1)(x+1)^3},\qquad
N_c=(x+1)^4K_c-16U_c-8(x+1)Q.
```

Writing $d=x+1$, the exact identity

```math
N_c=32(18-c)+(x-1)[\Xi-c(x+3)(d^2+4)]
```

gives the residue $4(18-c)$. Consequently **$c=18$ is necessary and
sufficient in this constant-only family** for the radial pole to cancel in
the fixed chart. The other components are smooth by the same axis and corner
argument as in section 8. Equivalently $U_c(1,\pm1)=0$ at this value.
For general $c$, changing $b_K$ by $4aM\chi^2(18-c)$ cancels the pole.
The corresponding change of the exterior-to-ingoing time relation contains
a logarithm at $x=1$. A regular extension in that adjusted chart by itself
does not establish regularity under the fixed Kerr transition.

For the normalized hexadecapolar correction the fixed-chart choice adds
$8f/175$ to the real spin-squared coefficient of the section 7 driver.
Its polynomial part changes by $8/175$. It therefore changes the exterior
data even though the leading magnetic cancellation is identical. Neither
smoothness alone nor this restricted uniqueness test fixes other allowed
real homogeneous multipoles.

### Independent vacuum check

The direct Ricci calculation uses the metric coefficients of section 8 with
$U_c$ and $M=1$ in the open exterior. Introduce two formal variables $s,z$
with $s^2=z^2=0$. They track the background spin and the leading added field
respectively. In this bookkeeping $s$ represents $\chi$, $z$ represents
$a\chi$ and $sz$ represents $a\chi^2$. The metric is

```math
g=g_S+s g_{K,1}+z h_1+sz h_2(c).
```

Here $g_S$ is Schwarzschild and the only nonzero independent entry of
$g_{K,1}$ is $2Y/d$ in the $t\phi$ slot. The correction begins at $a\chi$,
so the pure Kerr spin-squared term first multiplies it at $a\chi^3$.
This explains why retaining only these four coefficients suffices for the
two desired variations. The script expands the inverse by $g^{-1}g=I$,
forms the Christoffel symbols and contracts their derivatives and products.
It substitutes no field equations. All ten independent components of each
of $[z]R_{\mu\nu}$ and $[sz]R_{\mu\nu}$ vanish as rational identities for
arbitrary $c$. As a control, omitting $G$ gives
$[sz]R_{yy}=-45x(5y^2-1)$. This directly tests the added metric at the
retained orders. Smoothness at the coordinate boundaries uses the preceding
chart proof. The calculation does not cover a full finite-amplitude metric.

### Removing a rigid rotation

Use $\phi_{\rm old}=\phi_{\rm new}+\Omega t$ with
$\Omega=-\epsilon_\ell\chi\beta_\ell/(2M)$. Acting on Kerr at linear
amplitude gives the pair

```math
V_1=(x-2)y,\qquad W_1=2Y/d,\qquad
\Delta h_\ell=\beta_\ell(i\chi V_1+\chi^2W_1).
```

The first term follows from the twist equations for the added metric cross
component $-M\epsilon_\ell\chi\beta_\ell d^2Y/2$. The second follows from
$\Delta g_{tt}=2\Omega g_{t\phi,K}$ at this amplitude order. A rotation
leaves the horizon area and time transition fixed. Its generator in the new
frame has angular velocity $\Omega_K-\Omega$. The ingoing azimuth is
$\varphi_{\rm new}=\varphi_{\rm old}-\Omega v$, a smooth change even on the
axis. The exterior azimuthal transition must be transported as well. Requiring
its original numerical value would exclude this frame choice.

To specify the rotation independently, take the constant Laurent coefficient
of the weighted angular shift

```math
D_\ell(x)=\frac34\int_{-1}^{1}Y
\left[M\frac{g_{t\phi}}{g_{\phi\phi}}\right]_{\epsilon_\ell\chi}dy.
```

The weight integrates to one including the factor $3/4$. It selects the
axial dipole in the leading spherical metric. It is a declared coordinate
convention. With the $S,T$ of section 2 and before the rotation the seed
cross component divided by $M\epsilon_\ell\chi$ is

```math
A_\ell^{\rm met}
=N_\ell\frac{X(S+yT)+dYS-4X\Psi_\ell}{d^2}.
```

For $\ell=4$ add $(4/1575)(x-1)Q$ to this expression. Its dipole projection
vanishes. The integrand including $Y$ but before the factor $3/4$ is then
$A_\ell^{\rm met}/d^2+2Yu_\ell^{(0)}/(fd^3)$, with the second term from
varying the static denominator. Direct integration gives

```math
D_2=\frac23-\frac8{5d}+\frac8{5d^2}-\frac{32}{15d^3},\qquad
D_4=\frac{68}{3675}-\frac{48}{1225d}+\frac{48}{1225d^2}-\frac{256}{3675d^3}.
```

Rotation shifts $D_\ell$ by $-\beta_\ell/2$. Requiring its constant term
to vanish uniquely fixes $\beta_2=4/3$ and $\beta_4=136/3675$ within rigid
rotations. Both growing twist dipoles disappear. Their lower terms and
exceptional spin residues remain in the saved expressions.

### A restricted pair of linear fields

Write $m_2=0$, $m_4=4/1575$. With the preceding choices a concrete pair is

```math
h_\ell^{*}=h_\ell+i\chi(\beta_\ell V_1+m_\ell V_3)
+\chi^2[\beta_\ell W_1+m_\ell f(U_3+18)].
```

Within the span of these corrections the conditions fix the coefficients
without using the response. The script substitutes both fields back into the
linear equations. The original fields remain available separately. The
additional 45 checks for this section include the 20 Ricci coefficients,
the control with $G$ omitted and the time and frame comparisons. The saved
`boundary_choices` entry gives the full linear fields and polynomial data.
Lean checks the constant-choice algebra in `shifted_horizon_area_variation`,
`fixed_chart_horizon_zero_iff` and `fixed_chart_radial_factorization`.

The [changed mixed solution](changed-drivers.md) uses this pair with a
polynomial prescription for the correction. The frame depends on both applied
amplitudes. Its mixed transport contains products with the linear fields and
between the two rotations. The octupolar change also has its own mixed source.
The physical source map and independent response remain open.
