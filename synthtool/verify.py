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


def verify(Z: sp.Expr, realization: Realization, tol: float = 1e-7) -> bool:
    """Verify that a synthesized realization matches Z(s) at complex test points.
    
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
