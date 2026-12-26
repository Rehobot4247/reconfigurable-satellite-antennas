import numpy as np
import pytest
from scipy.integrate import quad
from scipy.special import jv

from satantenna import (Board, Ring, bandwidth_percent, efficiency, quality, resonance_hz,
                         size_outer, surface_wave_share)
from satantenna.ring import _wave_number


def test_ring_mode_matches_the_published_value():
    # Known solution for an outer radius twice the inner radius: k a = 0.6773.
    assert _wave_number(1.0, 2.0) == pytest.approx(0.6773, abs=2e-4)


def test_narrow_ring_is_one_wavelength_around():
    assert _wave_number(1.0, 1.02) * 1.01 == pytest.approx(1, abs=1e-3)


def test_small_hole_becomes_a_disc():
    assert _wave_number(0.01, 1.0) == pytest.approx(1.8412, abs=2e-3)


def test_disc_radiation_matches_the_textbook_formula():
    """Conductance of a disc: (k0 r)^2 / 480 times an integral of Bessel functions."""
    board, disc = Board(0.787), Ring(0, 6.62)
    radius = (disc.outer_mm + 0.75 * board.thickness_mm) / 1000
    k0 = 2 * np.pi * resonance_hz(disc, board) / 299792458
    both = lambda t: ((jv(0, x := k0 * radius * np.sin(t)) - jv(2, x)) ** 2
                      + (np.cos(t) * (jv(0, x) + jv(2, x))) ** 2) * np.sin(t)
    conductance = (k0 * radius) ** 2 / 480 * quad(both, 0, np.pi / 2)[0]
    # Stored energy of a disc with 1 V at the edge, from the closed form of the Bessel integral.
    k = 1.841183781
    c = 8.8541878e-12 * board.permittivity / (board.thickness_mm / 1000) * np.pi * radius**2 * (1 - 1 / k**2) / 2
    expected = k0 * 299792458 * c / conductance
    assert quality(disc, board)["radiated"] == pytest.approx(expected, rel=0.002)


def test_metal_loss_matches_skin_depth():
    board, disc = Board(0.787), Ring(0, 6.62)
    depth_mm = 1000 * np.sqrt(1 / (np.pi * resonance_hz(disc, board) * 4e-7 * np.pi * 5.8e7))
    assert quality(disc, board)["metal"] == pytest.approx(0.787 / depth_mm, rel=1e-6)


@pytest.mark.parametrize("share", [0, 0.3, 0.5, 0.7])
@pytest.mark.parametrize("thickness", [0.127, 0.787, 1.575])
def test_size_gives_the_wanted_frequency(share, thickness):
    board = Board(thickness)
    ring = size_outer(8.2125e9, share, board)
    assert resonance_hz(ring, board) == pytest.approx(8.2125e9, rel=1e-6)
    assert 0 < efficiency(ring, board) < 1


def test_thicker_board_gives_more_bandwidth_and_more_trapped_power():
    boards = [Board(t) for t in (0.508, 0.787, 1.575, 3.0)]
    bands = [bandwidth_percent(size_outer(8.2125e9, 0.5, b), b) for b in boards]
    trapped = [surface_wave_share(8.2125e9, b) for b in boards]
    assert bands == sorted(bands) and trapped == sorted(trapped)


def test_impossible_shapes_are_rejected():
    with pytest.raises(ValueError):
        resonance_hz(Ring(1.0, 5.0), Board(3.0))
    with pytest.raises(ValueError):
        size_outer(18.6e9, 0.5, Board(3.0))
