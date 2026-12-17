"""
synthtool.verify - Independent round-trip verification of synthesized networks
and enumeration of feasible realization architectures.
"""

from typing import Dict, Tuple, List, Optional
import sympy as sp
from .analysis import Unrealizable
from .netlist import Realization, Ladder, FosterI, FosterII, BruneNetlist
from .forms.foster import foster
from .forms.cauer import cauer
from .forms.brune import brune_synthesize

s = sp.symbols('s')

TEST_PTS: List[complex] = [
    0.3 + 0.9j,
    1.7 + 0.2j,
    0.05 + 2.3j,
    3.0 + 3.0j,
    0.9 - 1.1j
]

ALL_FORMS: Dict[str, str] = {
    'foster1': 'Foster I   (series chain of parallel blocks, from Z)',
    'foster2': 'Foster II  (parallel branches of series blocks, from Y)',
    'cauer1':  'Cauer I    (ladder, expansion about s = infinity)',
    'cauer2':  'Cauer II   (ladder, expansion about s = 0)',
    'brune':   'Brune      (general RLC, coupled inductors, k = 1)'
}


def verify_symbolic_ladder(Z: sp.Expr, ladder: Ladder) -> bool:
    """Exact symbolic verification for Ladder realizations using val_exact."""
    if not ladder.arms or any(arm.val_exact is None for arm in ladder.arms):
        return False
    F = None
    for arm in reversed(ladder.arms):
        v = arm.val_exact
        if arm.comp == 'L':
            z_el = s * v
        elif arm.comp == 'C':
            z_el = 1 / (s * v)
        else:
            z_el = v
        t = z_el if arm.kind == 'Z' else 1 / z_el
        F = t if F is None else t + 1 / F
    z_built = F if ladder.arms[0].kind == 'Z' else 1 / F
    return sp.simplify(sp.cancel(z_built - Z)) == 0


def verify(Z: sp.Expr, realization: Realization, tol: float = 1e-7) -> bool:
    """Verify that a synthesized realization matches Z(s) at complex test points.
    
    Uses exact symbolic verification for Ladder networks when exact rational
    values are available, and falls back to numerical complex-plane checks.
    
    Parameters
    ----------
    Z : sp.Expr
        Target driving-point impedance.
    realization : Realization
        Synthesized netlist.
    tol : float
        Relative tolerance.
        
    Returns
    -------
    bool
        True if all test evaluations match within tolerance.
    """
    if isinstance(realization, Ladder) and all(a.val_exact is not None for a in realization.arms):
        if verify_symbolic_ladder(Z, realization):
            return True
        return False

    f = sp.lambdify(s, Z, 'cmath')
    for sv in TEST_PTS:
        try:
            expected = f(sv)
            actual = realization.rebuild_z(sv)
            diff = abs(expected - actual)
            max_mag = max(1.0, abs(expected))
            if diff > tol * max_mag:
                return False
        except Exception:
            return False
    return True


def realise(Z: sp.Expr, form: str) -> Realization:
    """Synthesize impedance Z(s) into the specified form.
    
    Parameters
    ----------
    Z : sp.Expr
        Positive-real impedance.
    form : str
        One of 'foster1', 'foster2', 'cauer1', 'cauer2', 'brune'.
    """
    if form == 'foster1':
        return foster(Z, 'Z')
    elif form == 'foster2':
        return foster(sp.cancel(1 / Z), 'Y')
    elif form == 'cauer1':
        return cauer(Z, 'inf')
    elif form == 'cauer2':
        return cauer(Z, 'zero')
    elif form == 'brune':
        return brune_synthesize(Z)
    else:
        raise ValueError(f"Unknown synthesis form '{form}'")


def feasible_forms(Z: sp.Expr, include_brune: bool = True) -> Tuple[Dict[str, Realization], Dict[str, str]]:
    """Determine all feasible and verified realization forms for impedance Z(s).
    
    Returns
    -------
    Tuple[Dict[str, Realization], Dict[str, str]]
        (ok_forms, why_unavailable)
    """
    ok: Dict[str, Realization] = {}
    why: Dict[str, str] = {}

    form_keys = list(ALL_FORMS.keys()) if include_brune else [k for k in ALL_FORMS if k != 'brune']

    for form in form_keys:
        try:
            net = realise(Z, form)
            if verify(Z, net):
                ok[form] = net
            else:
                why[form] = "Round-trip numerical verification failed"
        except Unrealizable as err:
            why[form] = str(err)
        except Exception as err:
            why[form] = f"Error during synthesis: {err}"

    return ok, why
