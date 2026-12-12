"""
tests/test_inputs.py - Unit tests for equation normalization, parsing, and OCR handling.
"""

import pytest
import sympy as sp
from synthtool.inputs import normalise, parse_tf, ocr_image

s = sp.symbols('s')


def test_normalise():
    assert normalise("s^2 − 4 × s + 1") == "s^2 - 4 * s + 1"
    assert normalise("S(S+1)") == "s(s+1)"
    assert normalise("[s+1]{s+2}") == "(s+1)(s+2)"
    assert normalise("s\n+\r1") == "s + 1"


def test_parse_tf_valid():
    # Implicit multiplication
    e1 = parse_tf("s(s+2)")
    assert e1 == sp.expand(s * (s + 2))

    # Exponentiation via ^
    e2 = parse_tf("(s^2 + 1)/(s^2 + 4)")
    assert sp.cancel(e2 - (s**2 + 1) / (s**2 + 4)) == 0

    # Type Y gives 1/Y
    e3 = parse_tf("s + 1", network_type='Y')
    assert sp.cancel(e3 - 1 / (s + 1)) == 0


def test_parse_tf_invalid():
    # Only s is allowed
    with pytest.raises(ValueError, match="Only the complex frequency variable 's' is allowed"):
        parse_tf("s + x + 1")

    # Empty
    with pytest.raises(ValueError, match="Empty"):
        parse_tf("   ")

    # Zero
    with pytest.raises(ValueError, match="cannot be identically zero"):
        parse_tf("0")

    # Invalid type
    with pytest.raises(ValueError, match="network_type must be 'Z' or 'Y'"):
        parse_tf("s + 1", network_type='H')
