from pathlib import Path

import numpy as np
import pytest

from satantenna.s11 import decibel, load, matched_bands, reference, vswr

RESULTS = sorted((Path(__file__).resolve().parents[1] / "results").glob("*.csv"))


def test_known_match_values():
    assert vswr(np.array([1 / 3]))[0] == pytest.approx(2)
    assert decibel(np.array([0.1]))[0] == pytest.approx(-20)


def test_changing_the_reference_line():
    short_of_100_ohm = np.array([(100 - 50) / (100 + 50)])   # a 100 ohm load on a 50 ohm line
    assert abs(reference(short_of_100_ohm, 100)[0]) == pytest.approx(0, abs=1e-12)


def test_matched_bands_finds_one_dip():
    frequency = np.linspace(1, 10, 901)
    s11 = 1 - 0.95 / (1 + ((frequency - 5) / 0.1) ** 2)
    (start, stop, best, _), = matched_bands(frequency, s11)
    assert start < best < stop
    assert best == pytest.approx(5)


def test_all_eight_results_are_there():
    assert len(RESULTS) == 8


@pytest.mark.parametrize("path", RESULTS, ids=lambda p: p.stem)
def test_antenna_never_returns_more_power_than_it_gets(path):
    _, s11 = load(path)
    assert np.abs(s11).max() < 1.02
