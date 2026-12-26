"""Reconfigurable satellite antennas: ring sizing, S11, VSWR and matched bands."""
from .ring import (Board, Ring, bandwidth_percent, efficiency, mode_field, quality, resonance_hz,
                   size_outer, surface_wave_share)

__all__ = ["Board", "Ring", "bandwidth_percent", "efficiency", "mode_field", "quality",
           "resonance_hz", "size_outer", "surface_wave_share"]
