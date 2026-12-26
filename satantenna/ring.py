"""Cavity model of a flat metal ring above a ground plane, in its main mode (TM11).

inner_mm = 0 gives a full disc.
"""
from dataclasses import dataclass

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import jv, jvp, yv, yvp

C = 299792458.0
EPS0 = 8.8541878128e-12
ETA0 = 376.730313668
MU0 = 4e-7 * np.pi


@dataclass(frozen=True)
class Board:
    thickness_mm: float
    permittivity: float = 2.2      # RT/duroid 5880
    loss_tangent: float = 0.0009
    conductivity: float = 5.8e7    # copper


@dataclass(frozen=True)
class Ring:
    inner_mm: float
    outer_mm: float


def _effective_radii(ring, board):
    """The field reaches a little beyond the metal edges, about 3/4 of the thickness."""
    extra = 0.75 * board.thickness_mm
    if ring.inner_mm and ring.inner_mm <= extra:
        raise ValueError("the board is too thick for this ring: the field closes the hole")
    return (ring.inner_mm - extra) / 1000 if ring.inner_mm else 0.0, (ring.outer_mm + extra) / 1000


def _wave_number(a, b):
    """Smallest k for which the TM11 field fits between radius a and b."""
    if a == 0:
        return 1.841183781 / b
    condition = lambda k: jvp(1, k * a) * yvp(1, k * b) - jvp(1, k * b) * yvp(1, k * a)
    # Between a very narrow ring (k b = 1) and a full disc (k b = 1.841).
    return brentq(condition, 0.99 / b, 1.8413 / b)


def resonance_hz(ring, board):
    a, b = _effective_radii(ring, board)
    return _wave_number(a, b) * C / (2 * np.pi * np.sqrt(board.permittivity))


def mode_field(k, a):
    """How the field changes with radius."""
    if a == 0:
        return lambda r: jv(1, k * r)
    return lambda r: jv(1, k * r) * yvp(1, k * a) - jvp(1, k * a) * yv(1, k * r)


def surface_wave_share(frequency_hz, board):
    """Share of the launched power that is trapped in the board (thin-board formula)."""
    e = board.permittivity
    k0h = 2 * np.pi * frequency_hz / C * board.thickness_mm / 1000
    ratio = 0.75 * np.pi * k0h * (1 - 1 / e) ** 3 / (1 - 1 / e + 0.4 / e**2)
    return ratio / (1 + ratio)


def quality(ring, board):
    """Q of each loss: radiated, surface wave, metal and board. Lower means more power goes there."""
    a, b = _effective_radii(ring, board)
    k, h = _wave_number(a, b), board.thickness_mm / 1000
    f = k * C / (2 * np.pi * np.sqrt(board.permittivity))
    w, k0 = 2 * np.pi * f, 2 * np.pi * f / C
    field = mode_field(k, a)
    stored = 0.5 * EPS0 * board.permittivity * h * np.pi * quad(lambda r: field(r) ** 2 * r, a, b)[0]

    edges = [(b, h * field(b))] + ([(a, -h * field(a))] if a else [])

    def pattern(theta):
        s = np.sin(theta)
        minus = sum(v * r * (jv(0, k0 * r * s) - jv(2, k0 * r * s)) for r, v in edges)
        plus = sum(v * r * (jv(0, k0 * r * s) + jv(2, k0 * r * s)) for r, v in edges)
        return (minus**2 + (np.cos(theta) * plus) ** 2) * s

    radiated = np.pi * (k0 / 2) ** 2 / (2 * ETA0) * quad(pattern, 0, np.pi / 2)[0]
    q_radiated = w * stored / radiated
    share = surface_wave_share(f, board)
    return {"radiated": q_radiated, "surface": q_radiated * (1 - share) / share,
            "metal": h * np.sqrt(np.pi * f * MU0 * board.conductivity), "board": 1 / board.loss_tangent}


def efficiency(ring, board):
    """Share of the accepted power that is radiated into the air."""
    q = quality(ring, board)
    return (1 / q["radiated"]) / sum(1 / x for x in q.values())


def bandwidth_percent(ring, board):
    """Band in which at most about 11 % of the power is reflected (VSWR 2)."""
    return 100 * sum(1 / x for x in quality(ring, board).values()) / np.sqrt(2)


def size_outer(frequency_hz, inner_share, board):
    """Outer radius for a frequency, when the inner radius is a fixed share of the outer."""
    ring = lambda outer: Ring(inner_share * outer, outer)
    smallest = 0.751 * board.thickness_mm / inner_share if inner_share else 0.1
    gap = lambda x: resonance_hz(ring(x), board) - frequency_hz
    if gap(smallest) < 0:
        raise ValueError("the board is too thick for this frequency")
    return ring(brentq(gap, smallest, 100.0))

