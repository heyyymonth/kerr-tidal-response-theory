# Can one reference field fit several outer surfaces?

Venkata Hemanth Athota · 14 December 2026

A reference for an applied tide should give compatible values when
evaluated at different radii. How much does this requirement determine?
Here a **shell** means a confocal surface $x=L>1$. We test which angular
profiles may enter the reference value on a shell. We prescribe neither
the quadrupole of the difference nor its inverse-cubic axis coefficient.

**Conditional theorem.** Fix the corrected source and the polynomial
data of section 1. Require **one field** on all tested shells. The table
gives the smallest number of distinct shells that forces the comparison
$B$ to vanish for *every* allowed choice of the scalar coefficients.

| Profiles available after carrying the polynomial and horizon pole | Free monopole | Monopole fixed |
|---|---:|---:|
| Two source-derived profiles $a,b$ | 2 | 2 |
| Also $D_y a,D_y b$ | 5 | 4 |
| Also $D_y^2 b$ | No number suffices | No number suffices |

At each finite threshold **all five decaying modes vanish**. With one
fewer shell every real $B$ is possible. The last row even permits an
arbitrary pure quadrupole on every shell at once. Thus the choice of
angular profiles carries substantial information. The field equation
alone does not select a row.

## 1. Inputs from the driven equation

Work at the formal mixed order $\epsilon_2\epsilon_4\chi^2$ with the
[corrected drivers](changed-drivers.md) before their common rigid
rotation. Keep their lower orders, the chart, rod scale, and growing
data fixed. Use the [same normalization](reference-transport.md)
$W=w_2/f$, $f=(x-1)/(x+1)$, $-1\le y\le1$. The equation is

```math
(D_x+D_y)W=S,\qquad
D_x=\partial_x((x^2-1)\partial_x),\qquad
D_y=\partial_y((1-y^2)\partial_y).
```

Only the forcing in this equation is needed to recover the pole
profiles. Let $\alpha_2$ be the coefficient of $(x-1)^{-2}$ in $S$,
and $\beta_i$ that of $(x+1)^{-i}$. A direct inversion gives

```math
h=\alpha_2/2,\qquad b=-\beta_3/8,\qquad
a=((D_y+2)b-\beta_2)/2.
```

Indeed $D_x$ applied to $(x-1)^{-1},(x+1)^{-1},(x+1)^{-2}$ gives,
respectively, $2/(x-1)^2$, $-2/(x+1)^2$ and
$2/(x+1)^2-8/(x+1)^3$. The simple poles of $S$ must also agree with
$D_y h$ and $D_y a$. The [calculation](../verification/verify_exterior_data.py)
builds $S$ from the lower orders, inverts its polynomial part separately
and checks the full equation. It gives

```math
\begin{aligned}
h(y)&=2(y^2-1)^3(y^2+1)/315,\\
a(y)&=2(y^2-1)(51y^6-11y^4+5y^2+3)/105,\\
b(y)&=-4y^2(y^2-1)^2(y^2+1)/35 .
\end{aligned}
```

Write $A$ for the polynomial solution of the polynomial part of the
equation, with its free growing coefficients specified separately.
On $P_m(x)P_j(y)$ the eigenvalue is $m(m+1)-j(j+1)$. Divide by it
off the diagonal. The diagonal forcing vanishes here. Prescribe those
free coefficients in common, including the constant. The previously
constructed regular field satisfies

```math
W_{\rm act}=A+\frac{h}{x-1}+\frac{a}{x+1}+\frac{b}{(x+1)^2}.
```

This equality is a separate check against the actual field. The
coefficients of $A$ cancel below. Under the [three rotation terms](reference-transport.md)
only $A,h$ change. We carry both exactly in the boundary rule to
preserve that transformation. The $x=-1$ pole is outside the domain.
The words *horizon pole* refer to the normalization by $f$.

## 2. The boundary rule and what is being varied

Choose a fixed real vector space $V$ spanned by one row of profiles
in the table, including all preceding rows. At each tested radius
require the reference value to have the form

```math
W_{\rm ref}(L,y)=A(L,y)+h(y)/(L-1)+g_L(y),\qquad g_L\in V .
```

For example, in the first row $g_L=u(L)a+v(L)b$. Each scalar is shared
across all angular modes. The second row permits two more scalars
multiplying the angular Laplacians. We allow arbitrary scalar values at
the specified radii. The problem asks what *all* such choices imply.
A particular prescribed set of values can be inconsistent.

Take the same forcing, axis regularity in the open exterior and the
same polynomial data. Restrict the homogeneous difference to even
Legendre modes through eight. By [separation](analyticity.md#6-which-polynomial-traces-come-from-full-solutions)
and the [flux normalization](exterior-data.md),

```math
H=W_{\rm ref}-W_{\rm act}=\sum_{j=0,2,4,6,8} k_j Q_j(x)P_j(y),
\qquad B=-k_2.
```

The monopole condition is $k_0=0$ when imposed. It concerns the
homogeneous difference in $W$. No identification with a physical mass
variation is assumed. Only the actual spacetime must have a smooth
horizon. The reference is an exterior comparison solution.

Since $a,b\in V$, the boundary condition is precisely

```math
H(L,y)\in V,\qquad d_j(L)=k_jQ_j(L).
```

It is always feasible with $H=0$, using $g_L=a/(L+1)+b/(L+1)^2$.
Conversely, any allowed difference trace gives an allowed $g_L$ by
adding back those two terms. This tests uniqueness without imposing
an axis polynomial. Several shells here constrain one vector $k$.
Section 6 treats a different experiment in which $k$ can change.

The [exact coefficients](../results/exterior-data.json) in the
Legendre basis are

| $j$ | $a_j$ | $b_j$ |
|---:|---:|---:|
| 0 | $-256/3675$ | $-128/11025$ |
| 2 | $-512/24255$ | $-64/24255$ |
| 4 | $14528/525525$ | $4096/175175$ |
| 6 | $5312/121275$ | $-832/121275$ |
| 8 | $4352/225225$ | $-512/225225$ |

Each application of $D_y$ multiplies row $j$ by $-j(j+1)$.
By [Neumann's formula](https://dlmf.nist.gov/14.12.E13) with
[the factorial conversion](https://dlmf.nist.gov/14.3.E10), followed
by [Rodrigues' formula](https://dlmf.nist.gov/14.7.E10) and $j$
integrations by parts,

```math
Q_j(L)=\frac12\int_{-1}^1\frac{P_j(t)}{L-t}\,dt
=\frac1{2^{j+1}}\int_{-1}^1\frac{(1-t^2)^j}{(L-t)^{j+1}}\,dt>0.
```

All boundary terms vanish. For $L\ge2$ the rescaled integrands are
uniformly bounded. Thus $L^{j+1}Q_j(L)\to C_j$ with
$C_j=2^j(j!)^2/(2j+1)!$ by elementary integration. Differentiating
the kernel also gives $Q_j'=O(L^{-j-2})$. These limits describe
formal coefficients. The tidal expansion need only describe a small
metric perturbation on fixed compact regions.

## 3. Why two shells suffice for the two profiles

Choose $1<L_1<L_2$. The ratios $q_j=Q_j(L_2)/Q_j(L_1)$ strictly
decrease with $j$. Indeed for $i<j$ the Wronskian
$(x^2-1)(Q_i Q'_j-Q'_i Q_j)$ has derivative
$[j(j+1)-i(i+1)]Q_iQ_j>0$ and tends to zero at infinity. It is
negative, so $Q_j/Q_i$ strictly decreases with $x$.

Write $r_j=a_j/b_j$. In order the first four are
$6,8,227/192,-83/13$ and the fifth is $-17/2$. A nonzero field
would give two nonzero linear forms $\ell_1,\ell_2$ such that
$q_j\ell_1(r_j)=\ell_2(r_j)$, by dividing each trace by $b_j$.
Proportional forms are impossible since at most one of the five
arguments can be a root. Independent forms cannot have a common root.
Thus the $q_j$ would be a linear fractional transform of the $r_j$.
Such transforms preserve

```math
\frac{(r_0-r_2)(r_4-r_6)}{(r_0-r_4)(r_2-r_6)}=-\frac{202}{925}.
```

The same expression in the strictly ordered $q_j$ is positive.
This contradiction proves the result. On a single shell the trace
$a-r_0 b$ has zero monopole and nonzero quadrupole. Scale it freely
and divide each mode by its positive $Q_j(L)$ to obtain the requested
exterior solution.

## 4. One angular Laplacian and the exact shell count

The four columns $a,b,D_y a,D_y b$ have rank four. Their minor in
rows $0,4,6,8$ is $63350767616/301138634671875$. Consequently the
following single relation is necessary **and sufficient** for an
allowed trace,

```math
68d_0-472d_2-52d_4-184d_6+221d_8=0.
```

The same numbers work at every radius. Substituting $d_j=k_jQ_j(L)$
already proves uniqueness if we can use arbitrarily large shells.
Multiply by $L^{j+1}$ for the smallest index with nonzero $k_j$ and
take the limit. The leading term cannot cancel.

### Five shells, or four with fixed monopole

Put $c=(68,-472,-52,-184,221)$ in increasing mode order and form
the polynomial $p(s)=\sum_j c_j k_jP_j(\sqrt{s})$ of degree at most
four. By evenness and Neumann's integral the
condition at $L_i$ reduces, after dividing by $L_i$, to

```math
\int_0^1\frac{p(t^2)}{A_i-t^2}\,dt=0,\qquad A_i=L_i^2>1.
```

For $n$ distinct squared radii set $D(s)=\prod_{i=1}^n(A_i-s)$.
Write $\langle u,v\rangle=\int_0^1 u(t^2)v(t^2)\,dt/D(t^2)$.
The weight is strictly positive. The $n$ polynomials $D(s)/(A_i-s)$
are a basis through degree $n-1$, as evaluation at the $A_i$ shows.
Thus $p$ is orthogonal to every polynomial of degree below $n$.
Five shells imply $\langle p,p\rangle=0$. Hence $p=0$ and every
$k_j=0$ by distinct degrees and nonzero $c_j$.

If $k_0=0$, then $\int_0^1 p(t^2)\,dt=0$ by Legendre orthogonality.
This adds $\langle p,D\rangle=0$, supplying degree $n$. Four shells
now suffice.

### Why one fewer shell permits any comparison

In both remaining cases, orthogonality extends precisely through
degree three. Take the monic quartic $p$ orthogonal to the cubics,
obtained by subtracting the projection of $s^4$ onto them. Every such
polynomial is realized by some $k$ because the weighted Legendre
polynomials above form a basis. At each shell the four-column rank
test realizes the required trace. The scalar functions can even be
interpolated smoothly through these finitely many values.

We must still show that the surviving mode has $k_2\ne0$. Write
$R(s)=(3s-1)/2$. Then

```math
c_2 k_2/5=\int_0^1 p(t^2)P_2(t)\,dt=\langle p,DR\rangle .
```

For **three shells with fixed monopole**, $DR$ has leading term
$-3s^4/2$. The pairing equals $-3\langle p,p\rangle/2\ne0$.

For **four shells with free monopole**, write
$p=s^4-\tau s^3+\cdots$. Division of $DR$ by $p$ gives quotient
$(3s+3\tau-3\sum_i A_i-1)/2$. The cubic remainder drops out. We
need the strict bound

```math
\tau+\frac{\langle p,sp\rangle}{\langle p,p\rangle}
<\sum_i A_i+\frac13 .
```

The left side is the trace of multiplication by $s$ followed by
orthogonal projection onto the polynomials of degree at most four.
Indeed on the subspace through degree three the compression has trace
$\tau$. In the monomial basis the last column comes from projecting
$s^4$ to $s^4-p$ and the other diagonal entries vanish. Completing
an orthonormal basis of that subspace with the normalized $p$ adds
the displayed quotient.

Now compute the same trace in an orthonormal basis starting with a
multiple of $(1-s)^2$. Its first diagonal entry is the average of
$t^2$ with weight $(1-t^2)^4/D(t^2)$. This weight is decreasing since
each factor $(1-s)/(A_i-s)$ decreases. Its average of $t^2$ is at
most the uniform average $1/3$. To see this, integrate the product
of the differences of the increasing function and decreasing weight
over two independent uniform points. The product is nonpositive.
The other four diagonal entries are each strictly below one. This
bounds the trace by less than $4+1/3$, proving the inequality since
all $A_i>1$. The pairing is strictly negative. Scaling $p$ gives
any comparison in either case.

### Testing approximate agreement

For five distinct shells let $M_{ij}=c_j Q_j(L_i)$ and let $r_i$ be
the left side of the angular constraint evaluated on shell $i$.
The proof above shows that $M$ is invertible. Given bounds
$|r_i|\le\delta_i$ on the **true** residuals, it follows from
$Mk=r$ and the triangle inequality that

```math
|B|\le\sum_i |(M^{-1})_{2i}|\,\delta_i ,
```

where row 2 denotes degree two. This bound is attained by choosing
the residual signs to match that row and taking $k=M^{-1}r$.
Here no other restrictions are imposed on the difference. The estimate
is conditional on a single field and an exact mode cutoff. It allows
the shell rule to fail by a specified amount. Exact uniqueness alone
gives no small-error guarantee for nearby radii.

## 5. A boundary rule that keeps a pure quadrupole

Add just $D_y^2 b$ to the four columns. The determinant becomes
$-549755813888/1505693173359375$. In particular,

```math
-64800a+388800b-1320D_y a+23070D_y b+295D_y^2 b=512P_2(y).
```

Take $g_L=a/(L+1)+b/(L+1)^2$ plus the left side multiplied by
$\lambda Q_2(L)/512$. This single law on **every** shell realizes

```math
H(x,y)=\lambda Q_2(x)P_2(y),\qquad k_0=0,\qquad B=-\lambda .
```

It respects the common frame transport and has bounded absolute
flux in the [measure criterion](exterior-data.md). It is a witness to
nonuniqueness of this boundary class. Its logarithm at the rod is
allowed for the reference. This constructs neither a second regular
black hole nor an independently matched counterexample.

## 6. If each radius defines a different reference

Suppose $k_j=k_j(L)$ can change as $L$ grows. Here *bounded* means
bounded uniformly for all large $L$. For the five modes this is
equivalent to a uniform bound on the absolute flux limit as the
inner surface shrinks, taken separately for each $L$. Indeed the
associated signed density is $\sum k_j(L)P_j(t)/2$. Its total variation
is at most $\sum |k_j(L)|$, and orthogonality bounds each $|k_j(L)|$
by $2j+1$ times that variation. A uniform bound on the difference
on one fixed interior confocal surface also suffices by projection.

For the two original profiles, direct elimination gives

```math
d_2=3d_6-\frac{221}{28}d_8,\qquad
d_0=\frac{58}{5}d_6-\frac{299}{10}d_8.
```

Thus bounded $k_6,k_8$ give $B(L)=O(L^{-4})$. The rate is attained
by $d_6=Q_6(L),d_8=0$ since the two rows are independent and the
lower modes stay bounded. If $d_0=0$ exactly, $d_2=-65d_8/406$ gives
$O(L^{-6})$, attained by choosing $d_8=Q_8(L)$ with $d_0=0$.
In both examples there can be a nonzero limiting higher mode.

With one Laplacian and exact $d_0=0$, the constraint in section 4
and bounded $k_4,k_6,k_8$ give $B(L)=O(L^{-2})$. Set $k_4=1$ and
$k_6=k_8=0$ to attain this rate. Merely taking $k_0(L)\to0$ is
weaker. The difference trace

```math
\lambda Q_2(L)\left(P_2(y)+\frac{118}{17}P_0(y)\right)
```

satisfies the same constraint with $k_0(L)\to0$ and $B(L)=-\lambda$.
These traces describe different solutions as the shell moves. This
explains why a bounded limiting family can behave differently from
one field required to fit several radii.

## 7. What the choice of profiles assumes

The number of Laplacians is counted **after** recovering $a,b$.
Changing the inputs changes the result. For example take the three
raw negative-pole coefficients of the forcing,

```math
(\beta_1,\beta_2,\beta_3)=(D_y a,(D_y+2)b-2a,-8b).
```

Using only these as $g_L$ cannot even give a family with bounded
$k_j(L)$ for all large $L$. Multiply the shell equation by $L$ and
project to degrees $4,6,8$. The scaled profile $L g_L$ must tend to
$a$ in those rows. The raw three-by-three block there is invertible.
Its unique fit misses $a_2$ by $-544/33765$ (required minus fitted).
Yet bounded $k_2$ would require that discrepancy to vanish. Conversely,
adding $D_y\beta_1,D_y\beta_2$ already gives rank five. The
[record](../results/exterior-data.json) includes both tests.

## 8. Applying the test to independent data

Suppose an external calculation supplies the reference value and
normal derivative on one shell. Convert the latter to $\partial_x$
in the fixed chart. Subtract the common polynomial and the three
source-derived terms in section 1 from both data, differentiating
the terms for the derivative datum. Denote the resulting mode pairs
by $(d_j,e_j)$. With $X=L^2-1$ the exterior Wronskian is
$X(P_jQ'_j-P'_jQ_j)=-1$. The two-by-two system then gives the
following checks, with functions evaluated at $L$,

```math
X(Q_j e_j-Q'_j d_j)=0,\qquad
k_j=-X(P_j e_j-P'_j d_j).
```

The first equality tests the absence of an extra growing mode. If it
fails, the external problem has different growing data. If it holds,
the difference at another shell $T$ must be $d_j Q_j(T)/Q_j(L)$.
This propagation applies to the homogeneous difference. Propagating
the full driven field with the same formula would omit its source.

The outstanding step is to derive the reference data and the treatment
of the driven terms from an independently posed exterior problem. Test
the angular constraint on the propagated values before using the
quadrupole to interpret the result. The present calculation does not
select a preferred profile space or identify the physical amplitudes.

## Verification

- [OuterAsymptotics](../formal/KerrRadial/OuterAsymptotics.lean)
  proves the five leading limits from the logarithmic branches.
- [OuterBoundary](../formal/KerrRadial/OuterBoundary.lean) proves
  `outer_profile_relation`, `outer_angular_relation`,
  `outer_two_profile_selection`, `outer_angular_selection` and
  `outer_quadrupole_witness` for the explicit rows.
- [ShellRigidity](../formal/KerrRadial/ShellRigidity.lean) proves
  `shell_rigidity` for one field on all sufficiently large shells.
  [ShellIntegrals](../formal/KerrRadial/ShellIntegrals.lean) proves
  `shell_integrals_injective` for arbitrary finite sets of squared
  radii, including the five-shell integral step.
- The [symbolic checks](../verification/verify_exterior_data.py)
  verify the source inversion, frame shifts, projection, determinants,
  trace identities, witnesses and polynomial quotients. The passage
  from the PDE to the integral conditions, two-shell argument, fixed
  monopole refinement, sharpness proofs and choice of boundary law
  remain written mathematics outside Lean.
