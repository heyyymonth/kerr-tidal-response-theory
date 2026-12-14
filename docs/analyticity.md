# Does analyticity select the quadrupolar response?

Venkata Hemanth Athota · 13 December 2026

The [frame calculation](reference-transport.md) left one real number free.
Here we ask if analyticity fixes it. The answer depends on **what is
continued and where**. The last two rows impose the integer Laurent
prescription of section 2 at every displaced parameter. Without it a
homogeneous solution could be added at nonzero displacement.

| Requirement on the reference | Consequence for the regular corrected field |
|---|---|
| Analytic on the exterior, with an integer Laurent expansion at infinity | Every real comparison is possible. |
| Finite remainder after removing the forced horizon pole | Equivalent to a zero comparison. Transferring this condition from the actual field to the reference would assume the answer. |
| Analytic in an auxiliary separation parameter, with static calibration and common frame transport | Every real comparison is still possible if the source path is unspecified. |
| In addition, both local flux residues of the deformed source vanish | Zero follows. For an affine path this fixes its entire polar variation. |

The last statement is a **conditional vanishing theorem for a radial problem**.
Both residues can be evaluated before constructing a reference or inspecting
the response. One of them uses a singular point outside the physical exterior.
Section 5 derives both cancellations from an angular prescription. Section 6
shows exactly which polynomial axis data a full exterior solution can have
and why requiring polynomial data is a strong additional assumption.

## 1. The actual field and the reference

Use the same corrected quadrupole–hexadecapole interaction through spin
squared, fixed coordinates, and rigid rotations as in the
[transport theorem](reference-transport.md#1-what-changes-under-rotation).
Write $R=\Pi_2(w_2)/f$ for the actual projected field with $f=(x-1)/(x+1)$.
A reference $T$ solves the same radial equation on $x>1$. Set

```math
\begin{aligned}
X&=x^2-1,\qquad P=(3x^2-1)/2,\\
\mathcal L R&=(XR')'-6R=F=\mathcal L T,\\
C[R]&=X(PR'-P'R),\qquad B=C[T]-C[R].
\end{aligned}
```

Here $C[R]'=PF$, so $B$ is constant. On the five-source span
$F_0,F_c,G_p,G_q,G_{pq}$, [partial fraction inversion](reference-transport.md#3-constructing-references-from-the-source)
gives a rational particular solution

```math
T_{\rm rat}=A(x)+T_p,\qquad
T_p=\frac h{x-1}+\frac a{x+1}+\frac b{(x+1)^2},
\qquad \deg A\le 6,\quad [x^2]A=0.
```

The subscript on $T_p$ denotes the polar part. The coefficients $h,a,b$
come from the source alone. For the unrotated corrected source $F_c$ they are

```math
(h,a,b)=\left(\frac{1088}{218295},-\frac{512}{24255},-\frac{64}{24255}\right).
```

Use the [exterior Legendre branch](https://dlmf.nist.gov/14.7.E7), with
[the degree-one polynomial](https://dlmf.nist.gov/14.7.E4) evaluated explicitly,

```math
Q=\frac P2\bigl(\log(x+1)-\log(x-1)\bigr)-\frac{3x}{2}.
```

Direct differentiation gives $\mathcal L Q=0$ and $C[Q]=-1$.
Every same-source difference has the form $R-T=cP+BQ$. Indeed, subtract
$BQ$ from the difference. The result $U$ has zero flux, so
$(U/P)'=C[U]/(XP^2)=0$ on the connected exterior. This fixes the sign
of the comparison and leaves the growing solution free.

### The horizon condition is already decisive

Suppose $R-h/(x-1)$ has a finite right limit at $1$. This is true for
the recorded corrected solution. More generally, if the right slope of
$fR$ with boundary value $h/2$ exists and equals $m$, then

```math
R-\frac h{x-1}=(x+1)\frac{fR-h/2}{x-1}+\frac h2
\ \longrightarrow\ 2m+\frac h2 .
```

Since $P(1)=1$ and $Q$ diverges logarithmically, the decomposition gives

```math
\lim_{x\downarrow1}\left(T-\frac h{x-1}\right)
\text{ exists and is finite}\quad\Longleftrightarrow\quad B=0 .
```

The two finite limits may differ by any growing-mode amplitude. Merely
asking $fT$ to have a finite value misses the logarithm because $fQ$
tends to zero. The distinction concerns the slope. A regular physical
field supplies an inner boundary condition on $R$. An external subtraction
rule must justify its own conditions on $T$.

### Exterior analyticity leaves the logarithmic branch

For complex $x$ off the segment $[-1,1]$, take the logarithm of the
ratio with value zero at infinity. Its [power series](https://dlmf.nist.gov/4.6.E1)
gives, for $|x|>1$,

```math
\log\frac{x+1}{x-1}
=2\sum_{j=0}^{\infty}\frac{x^{-2j-1}}{2j+1},
\qquad Q=\frac{2}{15x^3}+O(x^{-5}).
```

Thus every $T_{\rm rat}+cP+kQ$ is single-valued on the slit domain
and meromorphic at infinity. Continuing the germ once counterclockwise
around $1$ alone adds $-\pi i P$ to $Q$. Around $-1$ alone it adds
$+\pi i P$. These changes cancel around the pair. Loops around a single
point require continuation across the chosen cut.

Requiring meromorphic extension at either individual endpoint excludes
$kQ$. At $-1$ this tests the same germ continued via infinity, with both
negative-endpoint poles removed. It adds a condition outside $x>1$.
Requiring a meromorphic **flux** is weaker still. Every $C[T]$ is the
rational function $C[T_{\rm rat}]-k$, for arbitrary $k$.

## 2. Moving the separation constant

Vary the coefficient 6 in the [Legendre equation](https://dlmf.nist.gov/14.2.E1).
This is an auxiliary radial prescription. The quadrupole projection,
the spin expansion and the physical amplitudes stay fixed. No continuous
family of smooth angular harmonics is assumed.

```math
\mathcal L_\delta=\mathcal L-\delta,\qquad
\mathcal L_\delta T_\delta=F_\delta,\qquad
F_\delta=F+\delta H+O(\delta^2).
```

Take $F$ on the specified span. Allow coefficients holomorphic for
$|\delta|<1$, real for real $\delta$, in the finite space of polynomials
of degree at most six plus poles of order at most two at $1$ and three
at $-1$. In this section $H$ is the first source variation.

**Prescription.** For $0<|\delta|<1$ require an integer Laurent series
for $T_\delta$ at infinity with powers at most six. Use its limit at
zero as $T$. This excludes noninteger powers for the auxiliary equation.
For a specified source path the prescription is unique.

### Existence, uniqueness and the limit

Write $f_n(\delta)=[x^n]F_\delta$, $f_n=f_n(0)$,
$H_n=f_n'(0)$ and $c_n(\delta)=[x^n]T_\delta$. Applying the operator
to $x^n$ gives the downward recursion, starting at $c_7=c_8=0$,

```math
\bigl((n-2)(n+3)-\delta\bigr)c_n(\delta)
=f_n(\delta)+(n+2)(n+1)c_{n+2}(\delta).
```

All denominators are nonzero on the punctured disc. At zero only the
indices $2,-3$ are resonant. The numerator at $2$ vanishes at zero
because $T_{\rm rat}$ solves the undeformed equation and its coefficients
above degree two are unique. This removes the first singularity.
The factor of $c_{n+2}$ vanishes at $n=-1,-2$, separating the negative
powers from the polynomial. At the second resonance,

```math
\begin{aligned}
c_{-1}(\delta)&=-f_{-1}(\delta)/(6+\delta),\\
-\delta c_{-3}(\delta)&=f_{-3}(\delta)+2c_{-1}(\delta),\\
f_{-1}&=-6(h+a),\qquad f_{-3}=f_{-1}/3.
\end{aligned}
```

The last line follows by applying the same recursion to $T_{\rm rat}$.
It cancels the second numerator at zero. Differentiating that numerator
gives the finite limit

```math
c_{-3}(0)=-\frac{f_{-1}}{18}+\frac{H_{-1}}3-H_{-3}.
```

For an affine path $F+\delta H$, the exact coefficient before taking the
limit is $(2H_{-1}-f_{-1}/3)/(6+\delta)-H_{-3}$.
Higher source derivatives do not enter this limit.

**Convergence.** On each compact parameter disc about zero in $|\delta|<1$,
the polar orders give $|f_{-m}(\delta)|=O(m^2)$ uniformly, by the binomial
series. For $m\ge5$ the denominator has modulus at least $m(m-1)-7$.
The factor multiplying $|c_{-m+2}|$ is at most

```math
\frac{(m-2)(m-1)}{m(m-1)-7}<1.
```

The forcing contributes a bounded increment, so iteration along each parity
from the finite initial terms gives $|c_{-m}|=O(m)$. The series and its
first two $x$ derivatives converge normally on compact subsets of
$|x|>1,\ |\delta|<1$. It defines a jointly holomorphic family there and
solves the equation term by term. The recursion fixes each coefficient
away from zero. Removability then fixes the limit. This establishes the
analytic assertion beyond the finite series checked symbolically.

### What the limit measures

The regular solution has inverse-cubic coefficient $h+a-2b$. This follows
by comparing it with $T_{\rm rat}$ using the finite-remainder test. As
$[x^{-3}]Q=2/15$, the comparison with the limiting reference is

```math
\begin{aligned}
B&=\frac{15}{2}\bigl(h+a-2b-c_{-3}(0)\bigr)\\
 &=5(h+a-3b)+\frac{15}{2}\left(H_{-3}-\frac{H_{-1}}3\right).
\end{aligned}
```

An extra $kQ$ in the actual field would increase $B$ by $k$.
Holding $F$ fixed gives $-256/6237$ for the corrected source.
Adding a frame shift with polar part $r/(x-1)$ replaces $h$ by $h+r$,
so this fixed-source prescription changes by $5r$. It fails the common
transport test.

## 3. A family that transports correctly

The five sources are independent. Specify a real-linear variation on this
basis, with real parameter $\theta$, and take $F_\delta=F+\delta H_\theta(F)$.

```math
\begin{aligned}
H_\theta(F_0)&=0,\\
H_\theta(F_c)&=-\frac h{x-1}-\theta\left(\frac a{x+1}+\frac b{(x+1)^2}\right),\\
H_\theta(G_i)&=-D_i,\qquad i\in\{p,q,pq\}.
\end{aligned}
```

Here $h,a,b$ on the second line are those of $F_c$. The rotation fields
$D_i$ include their polynomial parts and obey $\mathcal L D_i=G_i$.
Consequently $G_i-\delta D_i=\mathcal L_\delta D_i$. Each $D_i$ already
has the required Laurent expansion. Uniqueness implies that the reference
shifts by exactly $pD_p+qD_q+pqD_{pq}$ even before taking the limit.
The same holds at zero by continuity. The static source is polynomial,
so its limiting solution differs from the static rational inverse by at
most a multiple of $P$ and its primitive agrees.

The inverse powers in $H_\theta$ give, in every such frame,

```math
B_\theta=5(1-\theta)(a-3b)=-\frac{320}{4851}(1-\theta).
```

| $\theta$ | $B_\theta$ for the same corrected geometry |
|---:|---:|
| $0$ | $-320/4851$ |
| $1$ | $0$ |
| $-4/5$ | $-64/539$ |

The last entry recovers the value of the earlier horizon-only subtraction.
The parameter $\theta=0$ has a different meaning. It varies just the
positive pole in the source on the corrected direction, then applies the
Laurent prescription at displaced separation constant.

For each real target $z$ there is exactly one $\theta=1+4851z/320$ with
$B_\theta=z$. This proves that analytic continuation in the separation
constant, static calibration and exact transport together leave the
entire scalar freedom found in the [classification](reference-transport.md).
All members agree on the same original equation at $\delta=0$.

## 4. A test using the source alone

At each singular point $\sigma=\pm1$ let $Y_{\sigma,\delta}$ be the local
analytic homogeneous solution normalized to one there. Set $t=x-\sigma$
and $\lambda=6+\delta$. Substitution in $\mathcal L_\delta Y=0$ gives

```math
\begin{aligned}
2\sigma(j+1)^2 y_{j+1}&=(\lambda-j(j+1))y_j,\qquad y_0=1,\\
Y_{\sigma,\delta}&=1+\frac{\sigma\lambda}{2}t+
 \frac{\lambda(\lambda-2)}{16}t^2+O(t^3).
\end{aligned}
```

The series terminates or the absolute coefficient ratio tends to $1/2$,
so this defines the germ. At $\delta=0$ both germs are $P$. Away from zero
they are defined separately. The local Green identity reads

```math
\left(X(Y_{\sigma,\delta}T_\delta'-Y_{\sigma,\delta}'T_\delta)\right)'
=Y_{\sigma,\delta}F_\delta .
```

Write $\Omega_\sigma(\delta)$ for the coefficient of $t^{-1}$ on the
right. The integral around a small positive circle equals $2\pi i\Omega_\sigma$.
A nonzero residue forces a logarithm in the local flux. In particular it
precludes a meromorphic particular solution there. This is a condition
on the deformed forcing, calculable from three Taylor coefficients of a
known local test function. It requires no chosen value of $B$.

Let $s=x-1$, $u=x+1$. Denote the principal parts of $F_\delta$ by
$\alpha_1/s+\alpha_2/s^2$ and $\beta_1/u+\beta_2/u^2+\beta_3/u^3$.
The coefficients depend on $\delta$. Multiplication gives

```math
\begin{aligned}
\Omega_+&=\alpha_1+\lambda\alpha_2/2,\\
\Omega_-&=\beta_1-\lambda\beta_2/2+\lambda(\lambda-2)\beta_3/16.
\end{aligned}
```

**Sufficiency in the rational class.** For each displaced parameter, set

```math
V_\delta=\frac{\alpha_2}{2s}
+\left(-\frac{\beta_2}{2}+\frac{\lambda-2}{16}\beta_3\right)\frac1u
-\frac{\beta_3}{8u^2}.
```

Subtracting $\mathcal L_\delta V_\delta$ leaves exactly the two simple
poles $\Omega_+/s+\Omega_-/u$ and the original polynomial. If both
residues vanish the polynomial recursion is invertible for $0<|\delta|<1$.
It produces a rational solution with polar part $V_\delta$. By uniqueness
this is the Laurent reference. The limit at zero then has polar part
$T_p$ and no $Q$ term. Hence the regular comparison is zero.

### Which part of the condition matters at zero?

Write $A_j=\alpha_j'(0)$, $B_j=\beta_j'(0)$, the two sets of polar
coefficients of $H$. At zero the source pole coefficients are
$(2h,-8b)$ at orders two and three at the respective endpoints, with
$\alpha_1=-6h$, $\beta_1=-6a$ and $\beta_2=-2a-4b$.
Both $\Omega_\pm(0)$ already vanish for all five sources. Differentiate
the two residue formulas to obtain

```math
\begin{aligned}
\rho_+&=\Omega_+'(0)=A_1+3A_2+h,\\
\rho_-&=\Omega_-'(0)=B_1-3B_2+\tfrac32 B_3+a-3b.
\end{aligned}
```

Equivalently these are the two residues of $P(H+T_p)$. Their sum equals
its $x^{-1}$ coefficient since there are no other finite poles. Using
$H_{-1}=A_1+B_1$ and $H_{-3}=A_1+2A_2+B_1-2B_2+B_3$ in section 2 yields

```math
\boxed{B=5(\rho_++\rho_-)} .
```

Thus cancellation is necessary and sufficient for zero in this prescription.
Separate vanishing is stronger. For example $H=-T_p+1/s-1/u$ gives
$(\rho_+,\rho_-)=(1,-1)$ and $B=0$. For the transported family in
section 3, $\rho_+=0$ for every $\theta$ and
$\rho_-=(1-\theta)(a-3b)$. On the corrected source only $\theta=1$
passes the second test.

Separate vanishing also has a constructive meaning. It is equivalent to
the existence of $U=v/s+w/u+z/u^2$ with the polar part of $H$ equal to
$\mathcal L U-T_p$. Comparing coefficients gives

```math
\begin{aligned}
A_1&=-6v-h,& A_2&=2v,\\
B_1&=-6w-a,& B_2&=-2w-4z-b,& B_3&=-8z .
\end{aligned}
```

Eliminating $v,w,z$ gives precisely the two tests above. Conversely take
$v=A_2/2$, $w=-(B_1+a)/6$ and $z=-B_3/8$. A compatible first variation
admits the exact completion $F_\delta=F+\delta H-\delta^2 U$ because
its polar part is $\mathcal L_\delta(T_p+\delta U)$. Other higher-order
choices need not preserve both residues.

### Uniqueness for an affine source path

For the narrower class $F_\delta=F+\delta H$ the full tests expand exactly as

```math
\begin{aligned}
\Omega_+&=\delta\rho_++\delta^2 A_2/2,\\
\Omega_-&=\delta\rho_-+\delta^2(-B_2/2+5B_3/8-b/2)+\delta^3 B_3/16.
\end{aligned}
```

Both vanish throughout a neighborhood of zero if and only if

```math
(A_1,A_2,B_1,B_2,B_3)=(-h,0,-a,-b,0).
```

The highest coefficients force $A_2=B_3=0$, the remaining quadratic
coefficient fixes $B_2=-b$, and the two linear coefficients fix $A_1,B_1$.
Direct substitution gives the converse. This singles out $-T_p$ as the
polar variation. Polynomial variations remain free and can change the
growing solution at zero without changing $B$.

## 5. An angular prescription that passes both tests

Can an angular condition produce a path with vanishing residues without
putting a condition at $x=-1$ directly into the definition? For the
specified finite modes the answer is yes. A choice about **axis data**
enters instead.

### The projection cannot commute exactly

Before taking the quadrupole, write $W=w_2/f$ and denote the real
forcing after division by $f^2$ by $S$. All lower spin terms have been
moved to the right as in the [radial reduction](radial-response.md).
The [symbolic calculation](../verification/verify_radial_response.py)
checks the operator identity for arbitrary $W$ and retains the full angular
dependence of each forcing. In this section use

```math
(D_x+D_y)W=S,\qquad
D_x=\partial_x(X\partial_x),\qquad
D_y=\partial_y((1-y^2)\partial_y).
```

Take the angular space spanned by $P_j(y)$ for $j=0,2,4,6,8$.
A linear functional $M_\delta$ independent of $x$ must satisfy
$M_\delta P_2=1$ to keep the quadrupole normalized. Exact separation
at $\lambda=6+\delta$ would require
$M_\delta D_y=-\lambda M_\delta$. Applying both sides to $P_2$ gives
$-6=-\lambda$. This is impossible for $\delta\ne0$, regardless of the
choice on the other modes.

**Additional rule.** Allow only a term proportional to the axis evaluation
$E(V)=V(-1)$. Reflection symmetry gives the same value at $+1$.
This is a choice of defect for the angular equation. No derivative traces
or interior terms are included. Testing on $P_2$ forces the coefficient
to be $\delta$. Testing on the remaining modes gives the unique moments

```math
\begin{aligned}
M_\delta D_y+\lambda M_\delta&=\delta E,\\
M_\delta P_2&=1,\qquad
M_\delta P_j=\frac{\delta}{6+\delta-j(j+1)}\quad(j\ne2).
\end{aligned}
```

These moments are analytic on the stated parameter disc, and $M_0=\Pi_2$.
The construction is finite-dimensional. It requires no smooth angular
eigenfunction at noninteger degree. Applying it to the equation gives

```math
\mathcal L_\delta(M_\delta W)=M_\delta S-\delta W(x,-1).
```

The final term involves the solution. Inserting the unknown reference
trace here would leave the prescription incomplete.

### Specify the reference before evaluating the actual field

Prescribe the auxiliary forcing by $F_\delta=M_\delta S-\delta Z$,
where $Z(x)$ is any prescribed polynomial of degree at most six. Take
$Z=0$ for a rule depending only on the full source. This is a prescription
for a radial forcing. It does not construct a separate spacetime with
vanishing axis data. Since $Z$ changes no polar coefficients, all such
choices give the same limiting flux.

**Result on the five sources.** With these moments, both local residues
vanish identically in $\delta$. The limiting reference therefore gives
zero comparison for the regular corrected field in every tested frame.

**Direct source verification.** Apply $M_\delta$ separately to the
five partial fraction coefficients of $S$ in $x$. For example the corrected
positive-endpoint coefficients satisfy

```math
\alpha_1=\frac{-1024(\delta-34)}
 {35(\delta-66)(\delta-36)(\delta-14)},\qquad
\alpha_2=-\frac{2\alpha_1}{6+\delta}.
```

For the negative endpoint put
$K=128/(105(\delta-66)(\delta-36)(\delta-14))$. The coefficients are

```math
\begin{aligned}
\beta_1&=-K(\delta-18)(3\delta^2-158\delta-192),\\
\beta_2&=\frac{2K}{6+\delta}(3\delta^3-52\delta^2-4020\delta-4320),\\
\beta_3&=\frac{96K}{6+\delta}(\delta^2-48\delta-36).
\end{aligned}
```

Substitution in section 4 gives $\Omega_+=\Omega_-=0$. The static source
has no poles. Each rotation has only the positive pair with the same
ratio $\alpha_2/\alpha_1=-2/(6+\delta)$. The
[record](../results/radial-response.json) under `analyticity.angular`
lists all five sets, computed from the lower fields and source variations.
The script checks that subtracting the poles leaves a polynomial of
degree at most six, evaluates both residues and separately cancels the
inverse-cubic resonance. Linearity extends the identities to the span.

| Source | Inverse-cubic coefficient of the limiting reference | Comparison for the regular field |
|---|---:|---:|
| Static | $0$ | $0$ |
| Corrected spin squared | $-2368/218295$ | $0$ |
| Rotation $p$ | $-64/2205$ | $0$ |
| Rotation $q$ | $-64/63$ | $0$ |
| Rotation $pq$ | $8/3$ | $0$ |

**Independent field check.** The actual corrected $W$ is rational in $x$
with an expansion in these five even angular modes. Its pole coefficients
are divisible by $1-y^2$, so $W(x,-1)$ is a polynomial of degree at most
six. Thus $M_\delta W$ solves the prescribed displaced equation up to a
polynomial source $\delta(Z-W(x,-1))$. Its polynomial inverse for
$\delta\ne0$ has a removable limit, by the degree-two recursion in section 2.
That limit solves the homogeneous equation and is a multiple of $P$.
The limiting flux therefore agrees with that of $W$ projected at zero.
For each full rotation field the trace is exactly zero. Its displaced
reference increment is its $M_\delta$ projection, which tends to the
required $D_i$ at zero. This proves common transport for the comparison.
The displaced increment need not equal the fixed $D_i$ away from zero.

### Where the freedom returns

On the open exterior $kQ(x)P_2(y)$ solves the homogeneous equation, is
smooth in the angular variable at both axes and changes the trace by $kQ$.
It leaves $S$ unchanged. If $Z$ is enlarged to $Z+kQ$, the displaced
forcing changes by $-\delta kQ$. Since
$\mathcal L_\delta(kQ)=-\delta kQ$, the displaced Laurent reference
changes by exactly $kQ$, and $B$ changes by $-k$. This follows directly
from the explicit solution and Laurent uniqueness. The enlarged path
is outside the rational forcing class used in the residue proof.

Hence ordinary angular smoothness in the exterior cannot justify the
polynomial trace restriction. The prescription assigns a definite zero
to the declared problem.

## 6. Which polynomial traces come from full solutions?

There is a stricter question than specifying the right side of a radial
equation. Does a proposed $Z$ actually equal the trace of a solution of
the two-variable exterior problem?

**Trace theorem.** Fix one of the five full forcings above, or a linear
combination. Consider all classical solutions of $(D_x+D_y)W=S$ on $x>1$
with the same five even angular modes. Allow the growing homogeneous
terms to vary freely. Among traces polynomial in $x$ of degree at most
six, the possible traces are precisely

```math
Z_{\rm odd}(S)+\mathrm{span}_{\mathbb R}\{1,x^2,x^4,x^6\}.
```

For the corrected source the required odd part is

```math
Z_{\rm odd}(S_c)=-\frac{4x^5}{315}+\frac{200x^3}{1323}
                 +\frac{5972x}{19845}.
```

It is zero for the static and rotation inputs. In particular **the zero
trace is impossible for the full corrected solution** in this class.
The zero trace term in section 5 was an auxiliary radial choice. Replacing
it by the realizable $Z_{\rm odd}(S_c)$ preserves the limiting flux.

**Proof of necessity.** We have an explicit rational solution with
polynomial trace from the preceding field check. The difference of any
two solutions separates mode by mode. Since the exterior Wronskian is
nonzero, each difference has trace

```math
\sum_{j=0,2,4,6,8}\bigl(c_j P_j(x)+k_j Q_j(x)\bigr).
```

Here $P_j(-1)=1$ in the angular variable. The
[exterior formula](https://dlmf.nist.gov/14.7.E7) writes $Q_j$ as
$P_j$ times half the common logarithm minus a polynomial. For $j=0$
the polynomial is zero. Thus the logarithm has coefficient
$\tfrac12\sum_j k_j P_j(x)$. A nonzero polynomial times this logarithm
cannot be polynomial, even if the coefficient vanishes at $1$. Its first
nonzero Taylor term there produces a logarithm after finitely many
derivatives. Linear independence now forces **every** $k_j=0$. The
remaining $P_j$ are even and the degree bound eliminates $P_8$.

**Computing the odd part from the source.** Write $S_j(x)$ for the
angular coefficient of degree $j$. In a rational particular solution
with polynomial part of degree at most six, denote its polynomial
coefficients by $a_{jn}$. A proper rational remainder stays proper under
$D_x$. For each even $j$ the three downward steps

```math
a_{jn}=\frac{[x^n]S_j+(n+2)(n+1)a_{j,n+2}}
 {n(n+1)-j(j+1)},\qquad n=5,3,1,\qquad a_{j7}=0
```

have nonzero denominators. Brackets take the coefficient at infinity.
Summing these odd polynomials over $j$ gives $Z_{\rm odd}$ because the
trace is polynomial. The source calculation is checked independently
against the five actual traces in the saved record.

**Sufficiency.** The even polynomials through degree six are exactly
the span of $P_0,P_2,P_4,P_6$. Add the corresponding
$P_j(x)P_j(y)$ terms to the known solution to realize any desired even
part. These additions preserve the exterior equation. Complete growing
data or fixed charges could forbid some of them. The theorem concerns
the exterior equation with those additions allowed.

This also sharpens the interpretation of the zero. Within the finite
class a polynomial trace already excludes all decaying homogeneous
differences. The source calculation proves that a consistent rule of
this kind exists. It cannot establish that this rule is compulsory.

**How to test a proposed full reference.** Take the trace difference
in the order reference minus actual. Let $L(x)$ be the polynomial
multiplying $\log((x+1)/(x-1))$ in that difference. Write $[P_2]L$
for the coefficient in the Legendre basis in $x$, distinct from the
monomial coefficient of $x^2$. The difference of the quadrupoles is
$c_2P_2+k_2Q_2$. The flux normalization and the common logarithm give

```math
B=C[T]-C[R]=-k_2=-2[P_2]L .
```

This corollary concerns a pair of full exterior solutions with the
same forcing. It does not require testing the other four logarithmic
coefficients. It also does not assign an axis trace to an arbitrary
auxiliary radial forcing.

**Next question.** Which independent exterior data constrain this one
coefficient of the reference trace, allowing for growing-mode and
charge conventions? Physical identification separately requires the
[external amplitude and charge calibration](target-problem.md).

The [exterior-data calculation](exterior-data.md) answers the question
for three specified function classes, including a test that withholds
the inverse-cubic axis coefficient.

## Evidence

- [LogBranch](../formal/KerrRadial/LogBranch.lean),
  [Endpoint](../formal/KerrRadial/Endpoint.lean) and
  [Selection](../formal/KerrRadial/Selection.lean) prove the real exterior
  branch equations, decomposition, one-sided endpoint tests and the
  equivalence at the horizon.
- [Spectral](../formal/KerrRadial/Spectral.lean) proves the two-coefficient
  recurrence and limit for affine forcing, the response algebra, all real
  values, the first-order conditions and the affine classification on
  the real interval $|\delta|<1$ given the two residue formulas.
- [Angular](../formal/KerrRadial/Angular.lean) proves the projection
  obstruction, forced endpoint coefficient, mode moments, projected
  identity and the change of forcing and flux from the logarithmic branch.
  The angular eigenvalue relation and normalization are hypotheses.
- The [radial calculation](../verification/verify_radial_response.py)
  derives those formulas and checks the inversion on the five basis
  sources through $x^{-7}$. It also checks the angular moments, full
  equations, five Wronskians and forced odd parts of the traces.
  See `analyticity` in the [saved record](../results/radial-response.json).
  The [transcription check](../verification/verify_formal_transcription.py)
  compares nine definitions with Lean.
- Complex continuation, normal convergence, local analytic germs, the
  full trace classification, reduction from metric data and choice of source path are outside
  the formal proofs. No physical matching or priority claim follows.
