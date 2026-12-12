"""
tests/test_brune.py - Unit tests for general RLC Brune synthesis and coupled inductors.
"""

import pytest
import sympy as sp
from synthtool.inputs import parse_tf
from synthtool.forms.brune import brune_synthesize
from synthtool.verify import verify, realise
from synthtool.netlist import BruneNetlist

s = sp.symbols('s')


def test_brune_rlc_simple():
    """Test Brune synthesis on (s^2 + s + 1)/(s + 1)."""
    Z = parse_tf("(s^2 + s + 1)/(s + 1)")
    net = brune_synthesize(Z)
    assert isinstance(net, BruneNetlist)
    assert verify(Z, net)


def test_brune_rlc_classic_cycle():
    """Test Brune synthesis on classic minimum function (s^2 + s + 2)/(s^2 + 2*s + 1)."""
    Z = parse_tf("(s^2 + s + 2)/(s^2 + 2*s + 1)")
    net = brune_synthesize(Z)
    assert isinstance(net, BruneNetlist)
    assert verify(Z, net)

    # Check sections
    r_min_sec = [sec for sec in net.sections if sec.kind == 'R_min'][0]
    assert pytest.approx(r_min_sec.r_val, rel=1e-5) == 7.0 / 16.0

    brune_sec = [sec for sec in net.sections if sec.kind == 'BruneT'][0]
    # Inductances: L1 = -3/16, L2 = 15/32, L3 = 5/16, C2 = 32/25
    assert pytest.approx(brune_sec.l1, rel=1e-5) == -3.0 / 16.0
    assert pytest.approx(brune_sec.l2, rel=1e-5) == 15.0 / 32.0
    assert pytest.approx(brune_sec.l3, rel=1e-5) == 5.0 / 16.0
    assert pytest.approx(brune_sec.c2, rel=1e-5) == 32.0 / 25.0

    # Test fundamental Brune relation: L1*L2 + L2*L3 + L3*L1 == 0
    l1, l2, l3 = brune_sec.l1, brune_sec.l2, brune_sec.l3
    coupling_sum = l1*l2 + l2*l3 + l3*l1
    assert abs(coupling_sum) < 1e-12

    # Termination resistance R = 25/16
    assert pytest.approx(net.termination_r, rel=1e-5) == 25.0 / 16.0
