"""
synthtool.forms.brune - General RLC network synthesis via Brune cycles.
Synthesizes any positive-real driving-point function into a passive one-port
using minimum-resistance extraction, perfectly coupled inductors (k=1),
and Foster-style jw pole/zero removal.
"""

from typing import List, Tuple, Optional
import sympy as sp
from ..analysis import polys, Unrealizable, EPS
from ..netlist import BruneNetlist, BruneSection, Element

s = sp.symbols('s')


def _find_min_real_part(Z: sp.Expr) -> Tuple[sp.Expr, sp.Expr]:
    """Find minimum value of Re[Z(jw)] for w >= 0 and the frequency w0^2 where it occurs.
    
    Returns
    -------
    Tuple[sp.Expr, sp.Expr]
        (R_min, w0_sq) where w0_sq is w0^2.
    """
    w = sp.symbols('w', real=True)
    u = sp.symbols('u', real=True)
    N, D = polys(Z)
    
    num = sp.expand(N.as_expr().subs(s, sp.I * w) * D.as_expr().subs(s, -sp.I * w))
    P_w = sp.expand(sp.re(num))
    den_w = sp.expand(sp.re(D.as_expr().subs(s, sp.I * w) * D.as_expr().subs(s, -sp.I * w)))

    P_u = P_w.subs(w**2, u) if P_w.has(w) else P_w
    D_u = den_w.subs(w**2, u) if den_w.has(w) else den_w

    poly_P = sp.Poly(P_u, u, domain='QQ') if P_u != 0 else sp.Poly(0, u, domain='QQ')
    poly_D = sp.Poly(D_u, u, domain='QQ')

    candidates = []

    # 1. At u = 0 (w = 0)
    r_zero = sp.cancel(P_u.subs(u, 0) / D_u.subs(u, 0))
    candidates.append((r_zero, sp.Rational(0)))

    # 2. At u -> infinity
    if poly_P.degree() == poly_D.degree():
        r_inf = sp.Rational(poly_P.LC(), poly_D.LC())
        candidates.append((r_inf, sp.oo))
    elif poly_P.degree() < poly_D.degree():
        candidates.append((sp.Rational(0), sp.oo))

    # 3. Critical points where d/du (P_u / D_u) = 0
    # W(u) = P'_u * D_u - P_u * D'_u = 0
    P_diff = sp.diff(P_u, u)
    D_diff = sp.diff(D_u, u)
    W = sp.cancel(P_diff * D_u - P_u * D_diff)
    poly_W = sp.Poly(W, u)

    if poly_W.degree() > 0:
        for r in poly_W.real_roots():
            if r > EPS:
                # Value at critical point
                val = sp.cancel((P_u / D_u).subs(u, r))
                candidates.append((val, r))

    # Pick the minimum candidate
    candidates.sort(key=lambda item: float(item[0]))
    best_r, best_u = candidates[0]
    return best_r, best_u


def brune_synthesize(Z: sp.Expr) -> BruneNetlist:
    """Synthesize arbitrary positive-real Z(s) using the Brune cycle.
    
    Parameters
    ----------
    Z : sp.Expr
        Positive-real driving-point impedance.
        
    Returns
    -------
    BruneNetlist
        Synthesized netlist with Brune sections and termination.
    """
    current_Z = sp.cancel(Z)
    sections: List[BruneSection] = []

    for _ in range(100):
        # Check if already a constant resistor
        if not current_Z.has(s):
            r_val = float(current_Z)
            if r_val < -EPS:
                raise Unrealizable("Negative termination resistance in Brune synthesis")
            return BruneNetlist(sections=sections, termination_r=r_val)

        N, D = polys(current_Z)

        # -------------------------------------------------------------
        # Step 1: Remove any jw-axis poles and zeros (Foster extraction)
        # -------------------------------------------------------------
        # Pole at infinity of Z
        if N.degree() > D.degree():
            l_inf = sp.Rational(N.LC(), D.LC())
            if l_inf > 0:
                sections.append(BruneSection(
                    kind='SeriesLC',
                    elements=[Element('L', float(l_inf), l_inf), Element('C', 1e30)]  # pure L
                ))
                current_Z = sp.cancel(current_Z - s * l_inf)
                continue

        # Pole at origin of Z
        if D.eval(0) == 0:
            Dp = D.diff(s)
            k0 = sp.Rational(N.eval(0), Dp.eval(0))
            if k0 > 0:
                c0 = 1 / k0
                sections.append(BruneSection(
                    kind='SeriesLC',
                    elements=[Element('L', 0.0), Element('C', float(c0), c0)]
                ))
                current_Z = sp.cancel(current_Z - k0 / s)
                continue

        # Pole at infinity of Y (zero at infinity of Z)
        if D.degree() > N.degree():
            c_inf = sp.Rational(D.LC(), N.LC())
            if c_inf > 0:
                sections.append(BruneSection(
                    kind='ShuntLC',
                    elements=[Element('L', 0.0), Element('C', float(c_inf), c_inf)]
                ))
                current_Y = sp.cancel(1 / current_Z - s * c_inf)
                current_Z = sp.cancel(1 / current_Y)
                continue

        # Pole at origin of Y (zero at origin of Z)
        if N.eval(0) == 0:
            Np = N.diff(s)
            k0 = sp.Rational(D.eval(0), Np.eval(0))
            if k0 > 0:
                l0 = 1 / k0
                sections.append(BruneSection(
                    kind='ShuntLC',
                    elements=[Element('L', float(l0), l0), Element('C', 1e30)]
                ))
                current_Y = sp.cancel(1 / current_Z - k0 / s)
                current_Z = sp.cancel(1 / current_Y)
                continue

        # -------------------------------------------------------------
        # Step 2: Minimum real part extraction
        # -------------------------------------------------------------
        r_min, w0_sq = _find_min_real_part(current_Z)
        if float(r_min) > EPS:
            sections.append(BruneSection(kind='R_min', r_val=float(r_min)))
            current_Z = sp.cancel(current_Z - r_min)
            continue

        # -------------------------------------------------------------
        # Step 3: Brune cycle with perfectly coupled inductors
        # -------------------------------------------------------------
        if w0_sq == sp.oo or w0_sq == 0:
            # Degenerate case handled by next pole/zero removal pass
            continue

        w0 = sp.sqrt(w0_sq)
        # Evaluate Z(j*w0) = j*X0
        Z_jw0 = current_Z.subs(s, sp.I * w0)
        X0 = sp.im(sp.simplify(Z_jw0))
        L1 = sp.simplify(X0 / w0)

        # Z2 = current_Z - s * L1
        Z2 = sp.cancel(current_Z - s * L1)
        Y2 = sp.cancel(1 / Z2)

        # Y2 has pole at s = +- j*w0
        # Compute exact residue A where Y2 = (A*s) / (s^2 + w0^2) + Y3
        rem = sp.cancel((s**2 + w0_sq) * Y2)
        p_num = sp.Poly(sp.numer(rem), s)
        p_den = sp.Poly(sp.denom(rem), s)
        _, r_n = sp.div(p_num, sp.Poly(s**2 + w0_sq, s))
        _, r_d = sp.div(p_den, sp.Poly(s**2 + w0_sq, s))

        # r_d is of form d1*s + d0
        d1 = r_d.coeff_monomial(s)
        d0 = r_d.coeff_monomial(1)
        # Multiply by d0 - d1*s to make denominator real: d0^2 + d1^2*w0_sq
        mult_den = d0**2 + d1**2 * w0_sq
        num_mult = sp.expand(r_n.as_expr() * (d0 - d1 * s))
        _, r_mult = sp.div(sp.Poly(num_mult, s), sp.Poly(s**2 + w0_sq, s))
        coeff_s = r_mult.coeff_monomial(s)

        A = coeff_s / mult_den
        L2 = sp.simplify(1 / A)
        C2 = sp.simplify(A / w0_sq)

        # Y3 = Y2 - (A*s) / (s^2 + w0_sq)
        Y3 = sp.cancel(Y2 - (A * s) / (s**2 + w0_sq))
        Z3 = sp.cancel(1 / Y3)

        # L3 is pole at infinity of Z3
        L3 = sp.simplify(sp.limit(Z3 / s, s, sp.oo))
        Z4 = sp.cancel(Z3 - s * L3)

        sections.append(BruneSection(
            kind='BruneT',
            l1=float(L1),
            l2=float(L2),
            l3=float(L3),
            c2=float(C2),
            w0=float(w0)
        ))

        current_Z = Z4

    raise Unrealizable("Brune synthesis did not converge within step limit")
