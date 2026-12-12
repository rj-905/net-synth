"""
tests/test_analysis.py - Unit tests for exact PR testing, Routh-Hurwitz, and decomposition.
"""

import pytest
import sympy as sp
from synthtool.inputs import parse_tf
from synthtool.analysis import pr_check, count_rhp_roots, decompose, classify

s = sp.symbols('s')


def test_routh_hurwitz():
    # Stable polynomials (0 RHP roots)
    assert count_rhp_roots(s + 2) == 0
    assert count_rhp_roots(s**2 + 3*s + 2) == 0
    assert count_rhp_roots((s + 1)*(s + 2)*(s + 3)) == 0

    # Unstable polynomials (with RHP roots)
    assert count_rhp_roots(s - 1) == 1
    assert count_rhp_roots(s**2 - 2*s + 1) == 2
    assert count_rhp_roots(s**3 - s**2 + 4*s - 4) >= 1

    # Symmetric roots on jw axis
    assert count_rhp_roots(s**2 + 4) == 0
    assert count_rhp_roots((s**2 + 1)*(s**2 + 9)) == 0


def test_pr_check_valid():
    # LC
    assert pr_check(parse_tf("(s^2+1)(s^2+9)/(s(s^2+4))")) == []
    # RC
    assert pr_check(parse_tf("(s+1)(s+3)/(s(s+2))")) == []
    # RL
    assert pr_check(parse_tf("(s+2)/(s+3)")) == []
    # General RLC
    assert pr_check(parse_tf("(s^2+s+1)/(s+1)")) == []
    assert pr_check(parse_tf("(s^2+s+2)/(s^2+2*s+1)")) == []


def test_pr_check_invalid():
    # Degree gap > 1
    bad1 = pr_check(parse_tf("s^2 + s + 1"))
    assert any("degrees of N" in b for b in bad1)

    # Negative leading coefficient
    bad2 = pr_check(parse_tf("-(s+1)/(s+2)"))
    assert any("leading coefficient ratio" in b for b in bad2)

    # Right half plane root
    bad3 = pr_check(parse_tf("(s-1)/(s+2)"))
    assert any("right half plane" in b for b in bad3)

    # Repeated jw-axis pole
    bad4 = pr_check(parse_tf("(s+1)/(s*(s**2+4)**2)"))
    assert any("repeated pole on the jw axis" in b or "repeated" in b for b in bad4)


def test_classification():
    d_lc = decompose(parse_tf("(s^2+1)(s^2+9)/(s(s^2+4))"))
    assert classify(d_lc) == 'LC'

    d_rc = decompose(parse_tf("(s+1)(s+3)/(s(s+2))"))
    assert classify(d_rc) == 'A'

    d_rl = decompose(parse_tf("(s+2)/(s+3)"))
    assert classify(d_rl) == 'B'

    d_rlc = decompose(parse_tf("(s^2+s+1)/(s+1)"))
    assert classify(d_rlc) == 'RLC'
