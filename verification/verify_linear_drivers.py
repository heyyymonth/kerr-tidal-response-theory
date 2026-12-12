"""Linear distorted-Kerr drivers, exact spin recursion and regularity identities.

This is a declared solution-generating boundary prescription, not a physical
pure-electric source calibration or a computed mixed Love coefficient.
"""

import argparse
import hashlib
import json
from itertools import product
from pathlib import Path

import sympy as sp


x, y = sp.symbols("x y", real=True)


def D(h):
    return sp.diff((x*x-1)*sp.diff(h, x), x) + sp.diff((1-y*y)*sp.diff(h, y), y)


def B(a, b):
    return (x*x-1)*sp.diff(a, x)*sp.diff(b, x) + (1-y*y)*sp.diff(a, y)*sp.diff(b, y)


def harmonics():
    r2, z = x*x+y*y-1, x*y
    return [sp.Integer(1), z, (3*z*z-r2)/2, (5*z**3-3*z*r2)/2,
            (35*z**4-30*z*z*r2+3*r2*r2)/8]


def driver(ell):
    H = harmonics()
    n = {2: sp.Rational(1, 3), 4: sp.Rational(1, 105)}[ell]
    psi = sp.expand(H[ell]-1)
    a = 2*(x-y)*sum(H[:ell])
    b = 2*(x+y)*sum((-1)**j*H[j] for j in range(ell))
    sigma, delta = sp.expand(a+b), sp.expand(a-b)
    f = (x-1)/(x+1)
    g = (-x*(x+1)+2*y*y)/(x+1)**3
    u0 = 2*n*f*psi
    v1 = n*(4*y*psi+y*sigma-x*delta)/(x+1)**2
    u2 = n*(2*psi*g+(-x*sigma+y*delta)/(x+1)**2
            + 2*y*(y*sigma-x*delta)/(x+1)**3) - sp.Rational(ell, 2)*u0
    return [sp.factor(v) for v in (u0, v1, u2)], (psi, a, b)


def correction_metric(U, G, Q):
    """Kerr and octupole metric coefficients, M=1, in (t,x,y,phi) order."""
    X, Y = x**2-1, 1-y**2
    f = (x-1)/(x+1)
    r2 = (x+1)**2
    K, T = 2*G-U, -r2*U-4*Q
    metric = [sp.diag(-f, r2/X, r2/Y, r2*Y), sp.zeros(4), sp.zeros(4),
              sp.diag(-f*U, r2*K/X, r2*K/Y, Y*T)]
    metric[1][0, 3] = metric[1][3, 0] = 2*Y/(x+1)
    metric[2][0, 3] = metric[2][3, 0] = (x-1)*Q
    return metric


def ricci_variation(metric):
    """Direct Ricci coefficients, without substituting the field equations.

    Use square-zero generators for spin, octupole amplitude times spin and
    optionally the quadrupole amplitude (bits 1, 2, 4). The last two indices
    are the requested first- and second-spin variations. Products can only
    use disjoint bit sets. The background at index zero must be diagonal.
    """
    size = len(metric)
    if size not in (4, 8) or not metric[0].is_diagonal():
        raise ValueError("Expected four or eight coefficients on a diagonal background")
    inv0 = sp.diag(*(1/metric[0][i, i] for i in range(4)))
    inverse = [inv0]
    pairs = [[(p, n ^ p) for p in range(n+1) if (p & n) == p] for n in range(size)]
    for n in range(1, size):
        inv = -inv0*sum((metric[p]*inverse[q] for p,q in pairs[n] if p), sp.zeros(4))
        inverse.append(inv.applyfunc(sp.cancel))

    def deriv(expr, i):
        return sp.diff(expr, (x,y)[i-1]) if i in (1,2) else sp.S.Zero

    first = {}
    Gamma = {}
    for n,i,j,k in product(range(size), range(4), range(4), range(4)):
        first[n,i,j,k] = (deriv(metric[n][i,k], j)+deriv(metric[n][i,j], k)
                            -deriv(metric[n][j,k], i))/2
    for n,i,j,k in product(range(size), range(4), range(4), range(4)):
        if j <= k:
            val = sum(inverse[p][i,m]*first[q,m,j,k] for p,q in pairs[n] for m in range(4))
            Gamma[n,i,j,k] = Gamma[n,i,k,j] = sp.cancel(val)
    trace = {(n,i): sp.cancel(sum(Gamma[n,k,k,i] for k in range(4)))
             for n,i in product(range(size), range(4))}
    result = {}
    for n,i,j in product((size-2, size-1), range(4), range(4)):
        if i <= j:
            diff = sum(deriv(Gamma[n,k,i,j], k) for k in (1,2))-deriv(trace[n,i], j)
            quad = sum(trace[p,k]*Gamma[q,k,i,j]
                       -sum(Gamma[p,k,j,l]*Gamma[q,l,i,k] for l in range(4))
                       for p,q in pairs[n] for k in range(4))
            result[n-size+3,i,j] = sp.factor(sp.cancel(diff+quad))
    return result


def boundary_choices(check, V3, U3, G, Q, Xi, coupling):
    """Compare a fixed horizon transition and a separately transported frame."""
    d, X, Y = x+1, x*x-1, 1-y*y
    f, t = (x-1)/d, 2*y/d**2
    c = sp.Symbol("c", real=True)
    K = 2*G-U3-c
    T = -d**2*(U3+c)-4*Q
    numerator = d**4*K-16*(U3+c)-8*d*Q
    check("Constant completion preserves the real equation",
          f*D(c*f)+c*f*D(f)-2*B(f, c*f))
    check("Shifted horizon determinant variation", (K+T/4).subs(x, 1), 36-2*c)
    check("Fixed Kerr chart radial numerator at horizon", numerator.subs(x, 1), 32*(18-c))
    check("Shifted radial factorization with adjusted chart",
          numerator-32*(18-c), (x-1)*(Xi-c*(x+3)*(d*d+4)))
    check("Fixed Kerr chart pole-normalized completion", (U3+18).subs({x: 1, y: 1}))
    check("Fixed Kerr chart exterior constant change", 18*coupling, sp.Rational(8, 175))

    # Directly vary Ricci for the added mode, without using Ernst or vacuum
    # substitutions. The omitted-gamma control must fail at second spin order.
    ricci = ricci_variation(correction_metric(U3+c, G, Q))
    for (spin, i, j), residual in ricci.items():
        check(f"Direct correction Ricci spin{spin} component {i}{j}", residual)
    defect = ricci_variation(correction_metric(U3+c, 0, Q))[2, 2, 2]
    check("Direct correction Ricci yy detects missing gamma", defect, -45*x*(5*y*y-1))

    # old_phi = new_phi + Omega*t, with M*Omega/(amplitude*chi) = -1/2.
    V1, W1 = (x-2)*y, 2*Y/d
    check("Frame change spin-squared companion from Kerr g_tt", W1, -2*(-sp.Rational(1, 2))*2*Y/d)
    check("Frame change spin-squared Ernst equation",
          f*D(W1)+W1*D(f)-2*B(f, W1)+2*B(t, V1))
    data = {}
    for ell, n, rotation, j3 in ((2, sp.Rational(1, 3), sp.Rational(4, 3), 0),
                                 (4, sp.Rational(1, 105), sp.Rational(136, 3675), coupling)):
        (u, v, w), (psi, A, Bseed) = driver(ell)
        S, L = A+Bseed, A-Bseed
        # First-spin metric obtained from the exact seed map, independently
        # of the twist quadratures. Factor out M*epsilon_ell*chi.
        cross = sp.factor(n*(X*(S+y*L)+d*Y*S-4*psi*X)/d**2)
        omega = (cross-2*Y*u/(x-1))/f
        check(f"Frame ell{ell} seed twist x", sp.diff(omega, x),
              -Y*(sp.diff(v, y)-2*u*sp.diff(t, y)/f)/f**2)
        check(f"Frame ell{ell} seed twist y", sp.diff(omega, y),
              X*(sp.diff(v, x)-2*u*sp.diff(t, x)/f)/f**2)
        if ell == 4:
            expected = Y*(5*y*y-1)
            check("Original metric leading octupole", sp.limit(cross/x**4, x, sp.oo), expected/70)
            check("Changed metric leading octupole cancels with lower term left",
                  sp.limit((cross+j3*(x-1)*Q)/x**3, x, sp.oo), -2*expected/105)
        # Project the variation of M*g_tphi/g_phiphi with weight 3Y/4.
        # The last term below varies the static metric denominator.
        weighted = (cross+j3*(x-1)*Q)/d**2+2*Y*u/(f*d**3)
        dipole = sp.factor(sp.Rational(3, 4)*sp.integrate(sp.cancel(weighted), (y, -1, 1)))
        check(f"Frame ell{ell} unique zero of constant angular shift",
              sp.limit(dipole, x, sp.oo), rotation/2)
        new_v = sp.factor(v+j3*V3+rotation*V1)
        new_w = sp.factor(w+j3*f*(U3+18)+rotation*W1)
        vector = sp.factor(sp.Rational(3, 2)*sp.integrate(sp.expand(y*new_v), (y, -1, 1)))
        check(f"Frame ell{ell} no growing twist dipole", sp.limit(vector/x, x, sp.oo))
        check(f"Frame ell{ell} spin residue preserved", sp.limit(d**2*vector, x, -1),
              {2: -sp.Rational(16, 15), 4: -sp.Rational(32, 735)}[ell])
        g = (-x*d+2*y*y)/d**3
        check(f"Frame ell{ell} combined spin1 equation",
              f*D(new_v)+u*D(t)-2*B(f, new_v)-2*B(t, u))
        check(f"Frame ell{ell} combined spin2 equation",
              f*D(new_w)+g*D(u)+new_w*D(f)+u*D(g)
              -2*B(f, new_w)-2*B(g, u)+2*B(t, new_v))
        data[str(ell)] = {
            "original_metric_cross": str(cross), "weighted_shift_before_rotation": str(sp.apart(dipole, x)),
            "frame_coefficient": str(rotation), "octupole_coefficient": str(j3),
            "twist_dipole_after_rotation": str(sp.apart(vector, x)),
            "u0": str(u), "v1": str(new_v), "u2": str(new_w),
            "polynomial_boundary_data": [str(sp.factor(sp.div(*sp.fraction(z), x)[0]))
                                         for z in (u, new_v, new_w)],
        }
    return {
        "scope": "One restricted linear representative with fixed time transition and transported azimuth",
        "fixed_time_constant_per_unit_octupole": "18",
        "fixed_chart_radial_residue_per_unit_octupole": "4*(18-c)",
        "direct_ricci": {
            "scope": "Variation of the added octupole with arbitrary real constant c, M=1, exterior",
            "index_order": ["t", "x", "y", "phi"],
            "independent_components_per_spin": 10,
            "spin_orders": [1, 2],
            "omitted_gamma_spin2_Ryy": str(defect),
        },
        "linear_fields": data,
        "not_established": ["Selection by physical matching", "Mixed boundary data or a mixed response for these fields"],
    }


def run():
    checks, solutions = [], {}

    def check(name, actual, expected=0):
        if sp.cancel(sp.expand(actual-expected)) != 0:
            raise AssertionError(f"{name}: {sp.factor(actual-expected)}")
        checks.append({"name": name, "expected": str(expected), "status": "verified"})

    f, t = (x-1)/(x+1), 2*y/(x+1)**2
    g = (-x*(x+1)+2*y*y)/(x+1)**3
    # Independently expand the rational linearization of the exact Ernst map.
    alpha, P, S, T = sp.symbols("alpha P S T", real=True)
    z0, c0 = x*(1-alpha**2)+2*sp.I*alpha*y, 1+alpha**2
    dz, dc = S*(-x*alpha**2+sp.I*alpha*y), alpha**2*S+sp.I*alpha*T
    exact_linear = 2*P*(z0-c0)/(z0+c0)+2*(c0*dz-z0*dc)/(z0+c0)**2
    check("Soliton derivative at spin zero", exact_linear.subs(alpha, 0), 2*f*P)
    check("Soliton derivative at first spin order", sp.diff(exact_linear, alpha).subs(alpha, 0)/2,
          sp.I*(4*y*P+y*S-x*T)/(x+1)**2)
    check("Soliton derivative at second spin order", sp.diff(exact_linear, alpha, 2).subs(alpha, 0)/8,
          2*P*g+(-x*S+y*T)/(x+1)**2+2*y*(y*S-x*T)/(x+1)**3)

    H = harmonics()
    for ell in (2, 4):
        (u0, v1, u2), (psi, aa, bb) = driver(ell)
        check(f"ell{ell} harmonic seed", D(psi))
        check(f"ell{ell} recursion spin0", f*D(u0)+u0*D(f)-2*B(f, u0))
        check(f"ell{ell} recursion spin1", f*D(v1)+u0*D(t)-2*B(f, v1)-2*B(t, u0))
        check(f"ell{ell} recursion spin2", f*D(u2)+g*D(u0)+u2*D(f)+u0*D(g)
              -2*B(f, u2)-2*B(g, u0)+2*B(t, v1))
        for label, field, parity in (("u0", u0, 1), ("v1", v1, -1), ("u2", u2, 1)):
            check(f"ell{ell} {label} reflection", field.subs(y, -y), parity*field)
        check(f"ell{ell} horizon u0", u0.subs(x, 1))
        check(f"ell{ell} horizon v1", v1.subs(x, 1))
        horizon_u2 = -(1-y*y)**2 / 6 if ell == 2 else -(1-y*y)**2*(1+y*y)/210
        check(f"ell{ell} horizon u2", u2.subs(x, 1), horizon_u2)
        check(f"ell{ell} auxiliary horizon a", aa.subs(x, 1), 2*(1-y**ell))
        check(f"ell{ell} auxiliary horizon b", bb.subs(x, 1), 2*(1-y**ell))
        vlin = sum(((-1)**(ell-j+1)*(x+y)-x+y)*H[j] for j in range(ell))
        vquad = sp.Rational(ell, 2)*(H[ell]**2-(x*x+y*y-1)*H[ell-1]**2)
        check(f"ell{ell} V linear horizon", vlin.subs(x, 1), 2*(y**ell-1))
        check(f"ell{ell} V quadratic horizon", vquad.subs(x, 1))
        for pole in (-1, 1):
            check(f"ell{ell} auxiliary axis balance {pole}", (aa+bb).subs(y, pole))
            check(f"ell{ell} auxiliary axis normalization {pole}", aa.subs(y, pole), 2*pole*(x**ell-1))
            check(f"ell{ell} V linear axis {pole}", vlin.subs(y, pole))
            check(f"ell{ell} V quadratic axis {pole}", vquad.subs(y, pole))
        # All polynomial (nondecaying) radial terms are part of the boundary data.
        polynomial_parts = [sp.div(*sp.fraction(v), x)[0] for v in (u0, v1, u2)]
        solutions[str(ell)] = {key: str(val) for key, val in zip(("u0", "v1", "u2"), (u0, v1, u2))}
        solutions[str(ell)]["polynomial_boundary_data"] = [str(sp.factor(v)) for v in polynomial_parts]
        dipole = sp.Rational(3, 2)*sp.integrate(v1*y, (y, -1, 1))
        spin_residue = sp.limit((x+1)**2*dipole, x, -1)
        check(f"ell{ell} declared spin-mode normalization", spin_residue,
              {2: -sp.Rational(16, 15), 4: -sp.Rational(32, 735)}[ell])
        solutions[str(ell)]["spin_mode_residue"] = str(spin_residue)
        leading_imag = sp.Poly(polynomial_parts[1], x).coeff_monomial(x**(ell-1))
        n = {2: sp.Rational(1, 3), 4: sp.Rational(1, 105)}[ell]
        check(f"ell{ell} spin-linked odd growing term", leading_imag, -4*n*sp.legendre(ell-1, y))

    # A denominators cancel from the stationary metric block, including ergosurfaces.
    a, b = sp.symbols("a b", real=True)
    X, Y = x*x-1, 1-y*y
    A = X*(1+a*b)**2-Y*(b-a)**2
    BB = (x+1+(x-1)*a*b)**2+((1+y)*a+(1-y)*b)**2
    C = X*(1+a*b)*(b-a-y*(a+b))+Y*(b-a)*(1+a*b+x*(1-a*b))
    DD = Y*((x+1)**2+a*b*(x-1)**2)**2-X*(a*(1+y)**2-b*(1-y)**2)**2
    check("Stationary block removes A denominators", BB**2*X*Y-4*C**2, A*DD)
    sig, e, K = sp.symbols("sig e K", nonzero=True, real=True)
    gtt = -e*A/BB
    gtp = (2*sig*C+K*e*A)/BB
    gpp = (sig**2*DD/e-4*sig*K*C-K*K*e*A)/BB
    check("Stationary block determinant", gtt*gpp-gtp**2, -sig**2*X*Y)
    horizon = {x: 1, a: -alpha/e, b: alpha/e, K: -4*sig*alpha/(1-alpha**2)}
    tt, tp, pp = [sp.factor(v.subs(horizon, simultaneous=True)) for v in (gtt, gtp, gpp)]
    omega = -alpha*(1-alpha**2)/(2*sig*(1+alpha**2))
    area_scale = 4*sig**2*(1+alpha**2)/(1-alpha**2)**2
    gyy = 4*sig**2*(e*e+alpha*alpha*y*y)/(e*(1-alpha**2)**2*Y)
    check("Horizon generator is null", tt+2*omega*tp+omega**2*pp)
    check("Horizon generator orthogonal to axial direction", tp+omega*pp)
    check("Horizon area determinant", gyy*pp, area_scale**2)
    ingoing_residue = area_scale/sig
    check("Ingoing radial pole cancellation", gyy*Y-ingoing_residue**2*sig**2*Y/pp)
    shape = (1+alpha**2)*Y*e/(alpha**2*y*y+e*e)
    # At either pole e=1, and the e' term vanishes because Y=0.
    for pole in (-1, 1):
        check(f"Horizon axis slope {pole}", sp.diff(shape, y).subs({y: pole, e: 1}), -2*pole)

    # Schwarzschild operator reduction and representative radial branches.
    U, W = sp.Function("U")(x, y), sp.Function("W")(x, y)
    check("Real kernel reduction", f*D(f*U)+f*U*D(f)-2*B(f, f*U), f*f*D(U))
    check("Imaginary kernel reduction", f*D(W)-2*B(f, W), f*(D(W)-4*sp.diff(W, x)))
    ell_symbol = sp.Symbol("ell", integer=True, nonnegative=True)
    leg = sp.Function("leg")(x)
    radial = (x-1)**2*sp.diff(leg, x, 2)
    legendre_equation = (x*x-1)*sp.diff(leg, x, 2)+2*x*sp.diff(leg, x)-ell_symbol*(ell_symbol+1)*leg
    check("All-ell differentiated Legendre identity", (x*x-1)*sp.diff(radial, x, 2)
          +(2*x-4)*sp.diff(radial, x)-ell_symbol*(ell_symbol+1)*radial,
          (x-1)**2*sp.diff(legendre_equation, x, 2))
    Q = [sp.log((x+1)/(x-1))/2]
    Q.append(x*Q[0]-1)
    for ell in range(1, 5):
        Q.append(((2*ell+1)*x*Q[ell]-ell*Q[ell-1])/(ell+1))
    for ell in (2, 3, 4, 5):
        for label, leg in (("P", sp.legendre(ell, x)), ("Q", Q[ell])):
            radial = (x-1)**2*sp.diff(leg, x, 2)
            check(f"Imaginary {label}{ell} radial equation", (x*x-1)*sp.diff(radial, x, 2)
                  +(2*x-4)*sp.diff(radial, x)-ell*(ell+1)*radial)
        radial = (x-1)**2*sp.diff(Q[ell], x, 2)
        check(f"Imaginary Q{ell} finite horizon value", sp.limit(radial, x, 1, dir="+"), sp.Rational(1, 2))
        check(f"Imaginary Q{ell} horizon derivative", sp.limit(sp.diff(radial, x), x, 1, dir="+"), -sp.Rational(ell*(ell+1), 4))
    for label, radial, ell in (("rotation", x-2, 1), ("spin", 1/(x+1)**2, 1),
                               ("twist constant", 1, 0), ("NUT", x/(x+1)**2, 0)):
        check(f"Exceptional radial mode {label}", (x*x-1)*sp.diff(radial, x, 2)
              +(2*x-4)*sp.diff(radial, x)-ell*(ell+1)*radial)

    # A separate boundary-data audit. The original driver() and its complete
    # prescribed data above are unchanged. These source coordinates do not
    # identify a physically pure-electric tide or a new regular metric family.
    def project(field, j):
        return sp.factor(sp.Rational(2*j+1, 2)
                         * sp.integrate(sp.expand(field)*sp.legendre(j, y), (y, -1, 1)))

    expected_odd = {
        2: {
            1: -4*(x-1)*(5*x*x+3*x-4)/(15*(x+1)**2),
            3: 4*(x-1)*(3*x+1)/(15*(x+1)**2),
        },
        4: {
            1: -8*(x-1)*(17*x*x+11*x-16)/(3675*(x+1)**2),
            3: -4*(x-1)*(45*x**4+25*x**3-33*x*x-39*x-6)/(4725*(x+1)**2),
            5: 4*(x-1)*(35*x**3+15*x*x-15*x-3)/(6615*(x+1)**2),
        },
    }
    odd_projections = {}
    for ell, modes in expected_odd.items():
        odd = driver(ell)[0][1]
        projected = {j: project(odd, j) for j in modes}
        for j, expected in modes.items():
            check(f"Boundary audit ell{ell} odd j{j} projection", projected[j], expected)
        check(f"Boundary audit ell{ell} complete odd angular reconstruction",
              odd, sum(rad*sp.legendre(j, y) for j, rad in projected.items()))
        odd_projections[str(ell)] = {str(j): str(rad) for j, rad in projected.items()}

    V3 = 15*x*(x-1)**2*sp.legendre(3, y)
    U3 = ((60-90*x)*sp.legendre(2, y)+(24-120*x)*sp.legendre(4, y))/7
    W3 = sp.factor(f*U3)
    coefficient = sp.Rational(4, 1575)
    check("Boundary audit j3 growing homogeneous branch", V3,
          (x-1)**2*sp.diff(sp.legendre(3, x), x, 2)*sp.legendre(3, y))
    check("Boundary audit j3 spin1 homogeneous equation", f*D(V3)-2*B(f, V3))
    check("Boundary audit j3 spin2 completion equation",
          f*D(W3)+W3*D(f)-2*B(f, W3)+2*B(t, V3))
    check("Boundary audit j3 imaginary reflection", V3.subs(y, -y), -V3)
    check("Boundary audit j3 real reflection", W3.subs(y, -y), W3)
    check("Boundary audit j3 potential horizon value spin1", V3.subs(x, 1))
    check("Boundary audit j3 potential horizon value spin2", W3.subs(x, 1))
    check("Boundary audit j3 potential horizon derivative spin1", sp.diff(V3, x).subs(x, 1))

    u40, v41, u42 = driver(4)[0]
    corrected_v = sp.factor(v41+coefficient*V3)
    corrected_u = sp.factor(u42+coefficient*W3)
    corrected_j3 = project(corrected_v, 3)
    corrected_j3_polynomial = sp.div(*sp.fraction(corrected_j3), x)[0]
    check("Boundary audit ell4 removes leading x3 j3 data",
          sp.Poly(corrected_j3_polynomial, x).coeff_monomial(x**3))
    check("Boundary audit ell4 remaining j3 polynomial data", corrected_j3_polynomial,
          16*x*x/945-32*x/525+sp.Rational(104, 945))
    check("Boundary audit ell4 j5 data unchanged", project(corrected_v, 5), expected_odd[4][5])
    corrected_dipole = project(corrected_v, 1)
    check("Boundary audit ell4 full dipole unchanged", corrected_dipole, expected_odd[4][1])
    check("Boundary audit ell4 spin residue unchanged",
          sp.limit((x+1)**2*corrected_dipole, x, -1), -sp.Rational(32, 735))
    check("Boundary audit corrected ell4 recursion spin0", f*D(u40)+u40*D(f)-2*B(f, u40))
    check("Boundary audit corrected ell4 recursion spin1",
          f*D(corrected_v)+u40*D(t)-2*B(f, corrected_v)-2*B(t, u40))
    check("Boundary audit corrected ell4 recursion spin2",
          f*D(corrected_u)+g*D(u40)+corrected_u*D(f)+u40*D(g)
          -2*B(f, corrected_u)-2*B(g, u40)+2*B(t, corrected_v))
    witness = {x: 2, y: sp.Rational(1, 2)}
    omitted_completion_defect = sp.factor(2*coefficient*B(t, V3))
    check("Boundary audit omitted spin2 completion has nonzero defect",
          omitted_completion_defect.subs(witness), sp.Rational(44, 945))

    # Independently expand the mixed-source bilinear expression for a changed
    # ell4 driver, and compare its coefficients with the explicit formulas.
    u20, v21, u22 = driver(2)[0]
    delta_S1 = sp.factor(2*B(u20, V3)-u20*D(V3))
    delta_S2 = sp.factor(2*B(u20, W3)-2*B(v21, V3)-u20*D(W3)-W3*D(u20))
    chi = sp.Symbol("chi", real=True)
    h2 = u20+sp.I*chi*v21+chi**2*u22
    delta_h4 = sp.I*chi*V3+chi**2*W3
    expanded_delta_source = sp.expand(2*B(h2, delta_h4)
                                      - sp.re(h2)*D(delta_h4)-sp.re(delta_h4)*D(h2))
    check("Boundary audit mixed-source spin1 variation",
          expanded_delta_source.coeff(chi, 1)/sp.I, delta_S1)
    check("Boundary audit mixed-source spin2 variation",
          expanded_delta_source.coeff(chi, 2), delta_S2)
    check("Boundary audit normalized mixed-source spin1 nonzero witness",
          coefficient*delta_S1.subs(witness), sp.Rational(34, 315))
    check("Boundary audit normalized mixed-source spin2 nonzero witness",
          coefficient*delta_S2.subs(witness), -sp.Rational(901, 3780))

    boundary_audit = {
        "evidence_level": "Exact formal Ernst correction and source variation; no tensor regularity or physical source calibration",
        "odd_legendre_projections": odd_projections,
        "homogeneous_completion": {"delta_u0": "0", "V3": str(sp.factor(V3)), "U3": str(sp.factor(U3)),
                                   "W3": str(W3), "coefficient": str(coefficient)},
        "corrected_ell4": {"u0": str(u40), "v1": str(corrected_v), "u2": str(corrected_u),
                           "j3_polynomial_boundary_data": str(sp.factor(corrected_j3_polynomial)),
                           "spin_mode_residue": "-32/735"},
        "omitted_completion_defect": str(omitted_completion_defect),
        "mixed_source_variation_per_unit_coefficient": {"spin1": str(delta_S1), "spin2": str(delta_S2)},
        "normalized_point_witnesses": {"x": "2", "y": "1/2", "omitted_completion_defect": "44/945",
                                       "mixed_source_spin1": "34/315", "mixed_source_spin2": "-901/3780"},
        "not_established": ["Metric extension and axis regularity of the modified driver",
                            "Pure-electric physical source calibration", "A mixed solution for the changed source",
                            "A new response coefficient or preferred subtraction"],
    }

    # Reconstruct the correction's tensor coefficients, linear in its own
    # amplitude and through chi**2. M factors are restored in the written note.
    # The twist sign is fixed against the positive-spin Kerr metric, not chosen
    # by the desired correction. These quadratures use ds²=-F(dt-omega*dphi)²+...
    omega_k1 = 2*Y/(x-1)
    check("Geometry Kerr twist sign x", sp.diff(omega_k1, x), -Y*sp.diff(t, y)/f**2)
    check("Geometry Kerr twist sign y", sp.diff(omega_k1, y), X*sp.diff(t, x)/f**2)
    Q3 = -sp.Rational(15, 8)*(x+1)**2*(3*x-1)*Y*(5*y*y-1)
    omega3 = (x+1)*Q3
    check("Geometry corrected twist quadrature x", sp.diff(omega3, x), -Y*sp.diff(V3, y)/f**2)
    check("Geometry corrected twist quadrature y", sp.diff(omega3, y), X*sp.diff(V3, x)/f**2)

    # Independent linearization of the Weyl gamma quadratures. At this order
    # the squared twist gradient contributes the cross term between t and V3.
    fx = sp.diff(f, x)
    aa = 2*fx*sp.diff(W3, x)+2*sp.diff(t, x)*sp.diff(V3, x)-2*W3*fx**2/f
    bb = 2*sp.diff(t, y)*sp.diff(V3, y)
    cc = fx*sp.diff(W3, y)+sp.diff(t, x)*sp.diff(V3, y)+sp.diff(V3, x)*sp.diff(t, y)
    gamma_x = Y*(x*X*aa-x*Y*bb-2*y*X*cc)/(4*f**2*(x*x-y*y))
    gamma_y = X*(y*X*aa-y*Y*bb+2*x*Y*cc)/(4*f**2*(x*x-y*y))
    G3 = sp.Rational(45, 2)*x*(1-y**4)
    check("Geometry gamma quadrature x", sp.diff(G3, x), gamma_x)
    check("Geometry gamma quadrature y", sp.diff(G3, y), gamma_y)
    for pole in (-1, 1):
        check(f"Geometry gamma axis {pole}", G3.subs(y, pole))

    K3 = sp.factor(2*G3-U3)
    T3 = sp.factor(-(x+1)**2*U3-4*Q3)
    cross = (x-1)*Q3
    check("Geometry stationary cross component", cross, f*omega3)
    check("Geometry azimuthal reconstruction", Y*T3,
          -X*Y*W3/f**2-2*f*omega_k1*omega3)
    check("Geometry stationary determinant variation",
          -W3*(x+1)**2*Y-f*Y*T3-2*f*omega_k1*cross)
    check("Geometry horizon generator orthogonality", cross.subs(x, 1))
    check("Geometry horizon generator null variation", (-W3-cross/2).subs(x, 1))
    check("Geometry horizon area determinant variation",
          (K3+T3/4).subs(x, 1), 36)
    check("Geometry axis elementary flatness factor",
          T3-(x+1)**2*K3,
          sp.Rational(15, 2)*(x+1)**2*Y*(9*x*y*y-9*x-5*y*y+1))

    # The old Kerr ingoing chart has a residue. Its amplitude-dependent
    # correction b=b_K+72*M*epsilon*chi² is fixed by the horizon area identity.
    old_xx = (x+1)**2*K3/X-(16*W3+8*cross)/X**2
    check("Geometry unchanged Kerr chart pole residue",
          sp.limit((x-1)*old_xx, x, 1), 72)
    Xi3 = 3*((10*x**4-30*x**3-190*x*x-330*x+60)*y**4
             +(-15*x**4+15*x**3+165*x*x+285*x+30)*y*y
             +15*x**4+61*x**3+115*x*x+151*x+170)
    check("Geometry radial numerator factorization",
          (x+1)**4*K3-16*U3-8*(x+1)*Q3-576, (x-1)*Xi3)
    ingoing_xx = Xi3/(x+1)**3
    check("Geometry adjusted ingoing radial component", ingoing_xx,
          old_xx-576/((x-1)*(x+1)**3))
    ingoing_vx = (4*U3+72)/(x+1)**2+Q3/(x+1)
    check("Geometry adjusted ingoing time cross component", ingoing_vx,
          (4*W3+cross)/X+72/(x+1)**2)
    ingoing_phix = -4*Q3/(x+1)
    check("Geometry ingoing azimuthal cross component", ingoing_phix, -4*cross/X)
    check("Geometry normalized horizon area-scale variation", coefficient*18, sp.Rational(8, 175))
    check("Geometry normalized penetration-coefficient variation", coefficient*72, sp.Rational(32, 175))

    # Highest-growing magnetic curvature in the declared stationary frame.
    # Cartesian lengths are measured in M; multiply potential and curvature by
    # amplitude*chi and amplitude*chi/M² respectively when restoring units.
    cx, cy, cz = sp.symbols("Xc Yc Zc", real=True)
    cart = (cx, cy, cz)
    H3 = cz**3-sp.Rational(3, 2)*cz*(cx*cx+cy*cy)
    avec = -sp.Rational(45, 8)*(4*cz*cz-cx*cx-cy*cy)*sp.Matrix([-cy, cx, 0])
    # Contract the Cartesian one-form with d/dphi and compare its homogeneous
    # radial coefficient with the independently reconstructed g_tphi.
    cart_phi = sp.expand(-cy*avec[0]+cx*avec[1])
    cylindrical_phi = sp.factor(cart_phi.subs(cy, 0).subs(cx**2, x*x*Y).subs(cz, x*y))
    check("Geometry leading Cartesian metric correspondence", cylindrical_phi,
          x**4*sp.Poly(sp.expand(cross), x).coeff_monomial(x**4))
    curl = sp.Matrix([sp.diff(avec[2], cy)-sp.diff(avec[1], cz),
                      sp.diff(avec[0], cz)-sp.diff(avec[2], cx),
                      sp.diff(avec[1], cx)-sp.diff(avec[0], cy)])
    for j, coord in enumerate(cart):
        check(f"Geometry leading twist curl component {j}", curl[j], -15*sp.diff(H3, coord))
    magnetic = -curl.jacobian(cart)/2
    expected_magnetic = sp.Rational(45, 2)*sp.Matrix([[-cz, 0, -cx], [0, -cz, -cy], [-cx, -cy, 2*cz]])
    for i in range(3):
        for j in range(i, 3):
            check(f"Geometry leading magnetic component {i}{j}", magnetic[i, j], expected_magnetic[i, j])
    # These properties follow as polynomials, not by numerical point samples.
    check("Geometry leading magnetic trace", sp.trace(magnetic))
    for i in range(3):
        check(f"Geometry leading magnetic divergence {i}",
              sum(sp.diff(magnetic[i, j], cart[j]) for j in range(3)))
    check("Geometry normalized magnetic ZZ", coefficient*magnetic[2, 2], sp.Rational(4, 35)*cz)
    rotating_twist = (x-2)*y
    rotating_omega = -(x+1)**3*Y/(2*(x-1))
    check("Geometry rotating-frame twist quadrature x", sp.diff(rotating_omega, x),
          -Y*sp.diff(rotating_twist, y)/f**2)
    check("Geometry rotating-frame twist quadrature y", sp.diff(rotating_omega, y),
          X*sp.diff(rotating_twist, x)/f**2)
    check("Geometry dipole is rigid coordinate rotation", f*rotating_omega, -(x+1)**2*Y/2)

    geometry_audit = {
        "evidence_level": "Formal amplitude-linear metric reconstruction through spin squared; exact algebra and written local extension argument",
        "polynomials": {"angularFactor": str(Y), "completionU": str(sp.expand(U3)),
                        "gammaVariation": str(G3), "meridionalK": str(K3), "crossQ": str(Q3),
                        "azimuthalT": str(T3), "radialNumeratorXi": str(Xi3)},
        "omega_spin1_over_M": str(omega3),
        "metric_coefficients": {"tt_spin2": str(-W3), "tphi_spin1_over_M": str(cross),
                                "phiphi_spin2_over_M2": str(Y*T3),
                                "xx_spin2_over_M2": str((x+1)**2*K3/X),
                                "yy_spin2_over_M2": str((x+1)**2*K3/Y)},
        "ingoing_coefficients": {"vx_spin2_over_M": str(sp.factor(ingoing_vx)),
                                 "phix_spin1_over_M2": str(sp.factor(ingoing_phix)),
                                 "xx_spin2_over_M2": str(ingoing_xx)},
        "horizon": {"relative_area_scale_spin2": "18", "penetration_shift_spin2_over_M": "72",
                    "normalized_relative_area_scale_spin2": "8/175", "normalized_penetration_shift_spin2_over_M": "32/175"},
        "leading_magnetic": {"dimensionless_cartesian_H3": str(H3),
                             "g0i_over_amplitude_chi": [str(v) for v in avec],
                             "tensor_in_units_amplitude_chi_over_M2": [[str(v) for v in row] for row in magnetic.tolist()],
                             "normalized_ZZ_in_units_epsilon4_chi_over_M2": str(coefficient*magnetic[2, 2])},
        "not_established": ["Convergent finite-amplitude or all-spin metric family", "Full pure-electric physical source calibration",
                            "A mixed solution for the changed source", "A new response coefficient or preferred subtraction"],
    }

    choices = boundary_choices(check, V3, U3, G3, Q3, Xi3, coefficient)
    return {
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "sympy_version": sp.__version__, "checks_passed": len(checks), "checks": checks,
        "evidence_level": "Exact linear Ernst recursion and metric regularity identities for a prescribed family; conditional finite-mode uniqueness",
        "solutions": solutions,
        "boundary_data_audit": boundary_audit,
        "metric_variation_audit": geometry_audit,
        "boundary_choices": choices,
        "not_established": ["Pure-electric physical tidal calibration", "Unrestricted global uniqueness or convergent spin series",
                            "Mixed driven solution or independent response coefficient", "Novelty of this reconstruction"],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.write:
        (Path(__file__).parent.parent / "results" / "linear-drivers.json").write_text(json.dumps(result, indent=2)+"\n")
    print(f"Verified {result['checks_passed']} linear-driver checks; no mixed response computed.")
