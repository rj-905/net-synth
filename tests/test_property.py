"""
tests/test_property.py - Property-based tests with random positive-real functions.
"""

import random
import pytest
import sympy as sp
from synthtool.verify import feasible_forms, verify

s = sp.symbols('s')


def test_random_lc_property():
    """Generate random LC functions from interlaced imaginary poles/zeros and verify all forms."""
    random.seed(42)
    for _ in range(5):
        # Generate 2 to 3 interlacing positive frequencies
        # e.g. w1 < w2 < w3 < w4
        freqs = sorted(random.sample(range(1, 20), 4))
        # Form Z(s) = H * s * (s^2 + w2^2) / ((s^2 + w1^2)(s^2 + w3^2))
        H = random.randint(1, 5)
        num = H * s * (s**2 + freqs[1]**2)
        den = (s**2 + freqs[0]**2) * (s**2 + freqs[2]**2)
        Z = sp.cancel(num / den)

        ok_forms, _ = feasible_forms(Z, include_brune=False)
        assert len(ok_forms) > 0, f"No forms found for valid LC function: {Z}"
        for form_name, net in ok_forms.items():
            assert verify(Z, net), f"Verification failed for {form_name} on LC: {Z}"


def test_random_rc_property():
    """Generate random RC functions from interlaced negative real critical frequencies."""
    random.seed(123)
    for _ in range(5):
        # RC poles and zeros interlace on negative real axis, starting with pole closest to origin:
        # 0 <= p1 < z1 < p2 < z2
        pts = sorted(random.sample(range(1, 15), 4))
        p1, z1, p2, z2 = pts[0], pts[1], pts[2], pts[3]
        H = random.randint(1, 4)
        num = H * (s + z1) * (s + z2)
        den = (s + p1) * (s + p2)
        Z = sp.cancel(num / den)

        ok_forms, _ = feasible_forms(Z, include_brune=False)
        assert len(ok_forms) > 0, f"No forms found for valid RC function: {Z}"
        for form_name, net in ok_forms.items():
            assert verify(Z, net), f"Verification failed for {form_name} on RC: {Z}"


def test_random_rl_property():
    """Generate random RL functions from interlaced negative real critical frequencies."""
    random.seed(456)
    for _ in range(5):
        # RL zeros and poles interlace on negative real axis, starting with zero closest to origin:
        # 0 <= z1 < p1 < z2 < p2
        pts = sorted(random.sample(range(1, 15), 4))
        z1, p1, z2, p2 = pts[0], pts[1], pts[2], pts[3]
        H = random.randint(1, 4)
        num = H * (s + z1) * (s + z2)
        den = (s + p1) * (s + p2)
        Z = sp.cancel(num / den)

        ok_forms, _ = feasible_forms(Z, include_brune=False)
        assert len(ok_forms) > 0, f"No forms found for valid RL function: {Z}"
        for form_name, net in ok_forms.items():
            assert verify(Z, net), f"Verification failed for {form_name} on RL: {Z}"
