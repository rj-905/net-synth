"""
tests/test_scaling_and_spice.py - Tests for scaling, symbolic mode, and SPICE netlist export.
"""

import pytest
import sympy as sp
from synthtool.inputs import parse_tf
from synthtool.verify import realise
from synthtool.texout import tex_body, to_spice

s = sp.symbols('s')


def test_denormalization():
    Z = parse_tf("(s+2)/(s+3)")
    net = realise(Z, 'cauer1')  # shunt R=1, series L=1, shunt R=2

    zscale = 1000.0  # 1 kOhm
    wscale = 1e6     # 1 Mrad/s
    scaled = net.denormalize(zscale, wscale)

    # R' = R * zscale = 1000 Ohm
    # L' = L * zscale / wscale = 1 * 1000 / 1e6 = 1e-3 H (1 mH)
    assert pytest.approx(scaled.arms[0].val, rel=1e-5) == 1000.0
    assert pytest.approx(scaled.arms[1].val, rel=1e-5) == 0.001
    assert pytest.approx(scaled.arms[2].val, rel=1e-5) == 2000.0


def test_symbolic_tex():
    Z = parse_tf("(s+2)/(s+3)")
    net = realise(Z, 'cauer1')
    body = tex_body(net, symbolic=True)
    # Symbolic mode should have {$R_{1}$} without numeric value
    assert "{$R_{1}$}" in body
    assert "{$L_{1}$}" in body
    assert "1\\," not in body


def test_spice_export():
    Z = parse_tf("(s+1)(s+3)/(s(s+2))")
    net = realise(Z, 'cauer1')
    spice_deck = to_spice(net, title="Test RC Ladder")
    assert "* Test RC Ladder" in spice_deck
    assert "Vin 1 0 AC 1.0" in spice_deck
    assert ".ac dec 20 1 100k" in spice_deck
    assert ".end" in spice_deck
    assert "R1" in spice_deck
    assert "C1" in spice_deck
