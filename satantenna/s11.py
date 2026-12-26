"""S11, VSWR and matched bands from a simulation result."""
from pathlib import Path

import numpy as np

SOURCE_OHM = 50.0


def from_time(path, frequency_ghz):
    """Complex S11 (50 ohm) from the time signals written by solver/fdtd.c."""
    time, source, port = np.loadtxt(path, delimiter=",").T
    step = [np.exp(-2j * np.pi * f * 1e9 * time) for f in frequency_ghz]
    return np.array([2 * (e @ port) / (e @ source) - 1 for e in step])


def load(path):
    """Frequency in GHz and complex S11 (50 ohm) from a file in results/."""
    frequency, real, imag = np.loadtxt(Path(path), delimiter=",", skiprows=1).T
    return frequency, real + 1j * imag


def reference(s11, ohm):
    """The same antenna seen from a line of another impedance."""
    impedance = SOURCE_OHM * (1 + s11) / (1 - s11)
    return (impedance - ohm) / (impedance + ohm)


def decibel(s11):
    return 20 * np.log10(np.maximum(np.abs(s11), 1e-6))


def vswr(s11):
    size = np.minimum(np.abs(s11), 0.999)
    return (1 + size) / (1 - size)


def matched_bands(frequency_ghz, s11, limit_db=-10):
    """List of (start, stop, best frequency, best S11 in dB) where S11 is below the limit."""
    level = decibel(s11)
    edges = np.flatnonzero(np.diff(np.r_[0, level < limit_db, 0]))
    bands = []
    for start, stop in zip(edges[::2], edges[1::2]):
        best = start + int(np.argmin(level[start:stop]))
        bands.append((float(frequency_ghz[start]), float(frequency_ghz[stop - 1]),
                      float(frequency_ghz[best]), float(level[best])))
    return bands
