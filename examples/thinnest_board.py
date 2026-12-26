"""How thin can the board of a ring antenna at 8.2 GHz be?

Run from the project folder:  python examples/thinnest_board.py
"""
import sys
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from satantenna import Board, bandwidth_percent, efficiency, size_outer, surface_wave_share

BAND_HZ = (8.025e9, 8.4e9)       # X-band downlink of Earth observation satellites
CENTRE_HZ = sum(BAND_HZ) / 2
INNER_SHARE = 0.5                # inner radius is half of the outer radius
STOCK_MM = (0.127, 0.254, 0.508, 0.787, 1.575, 3.175)  # standard RT/duroid 5880 sheets
OLD_MM = 3.0                     # the sheet that was available in 2021
MIN_EFFICIENCY = 0.80            # goal of this example
CHANNEL_HZ = 100e6               # one downlink channel, as an example


def study(thickness_mm):
    board = Board(thickness_mm)
    ring = size_outer(CENTRE_HZ, INNER_SHARE, board)
    return ring, efficiency(ring, board), bandwidth_percent(ring, board), surface_wave_share(CENTRE_HZ, board)


def main():
    print(f"Ring antenna at {CENTRE_HZ / 1e9:.2f} GHz on RT/duroid 5880")
    print("Board mm   Inner mm   Outer mm   Efficiency   Bandwidth MHz   Trapped in board")
    results = {}
    for t in sorted((*STOCK_MM, OLD_MM)):
        ring, eff, band, trapped = results[t] = study(t)
        print(f"{t:7.3f} {ring.inner_mm:10.2f} {ring.outer_mm:10.2f} {eff:11.0%} {band / 100 * CENTRE_HZ / 1e6:14.0f} {trapped:16.0%}")
    good = [t for t in STOCK_MM if results[t][1] >= MIN_EFFICIENCY]
    wide = [t for t in good if results[t][2] / 100 * CENTRE_HZ >= CHANNEL_HZ]
    print(f"\nThinnest sheet with at least {MIN_EFFICIENCY:.0%} efficiency: {good[0]} mm")
    print(f"Thinnest that also covers a {CHANNEL_HZ / 1e6:.0f} MHz channel: {wide[0]} mm")
    print(f"The whole band needs {(BAND_HZ[1] - BAND_HZ[0]) / 1e6:.0f} MHz")

    plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False})
    blue, red, grey = "#1f4e79", "#b03a2e", "#8a8a8a"
    line = np.linspace(0.1, 3.2, 63)
    curves = [study(t) for t in line]
    fig, ax = plt.subplots(2, 1, figsize=(9, 8), sharex=True, layout="constrained")
    ax[0].plot(line, [c[1] * 100 for c in curves], color=blue, lw=2)
    ax[1].plot(line, [c[2] / 100 * CENTRE_HZ / 1e6 for c in curves], color=blue, lw=2)
    for t in STOCK_MM:
        ax[0].plot(t, results[t][1] * 100, "o", color=blue)
        ax[1].plot(t, results[t][2] / 100 * CENTRE_HZ / 1e6, "o", color=blue)
    chosen = wide[0]
    ax[0].plot(chosen, results[chosen][1] * 100, "o", color="#2e7d4f", ms=11)
    ax[1].plot(chosen, results[chosen][2] / 100 * CENTRE_HZ / 1e6, "o", color="#2e7d4f", ms=11)
    ax[0].annotate(f"{chosen} mm", (chosen, results[chosen][1] * 100), xytext=(0, -24), textcoords="offset points",
                   color="#2e7d4f", ha="center")
    for a in ax:
        a.axvline(OLD_MM, color=grey, ls=":", lw=1.5)
        a.grid(alpha=0.25)
    ax[0].text(OLD_MM - 0.03, 12, "2021 board, 3 mm", color=grey, ha="right")
    ax[0].axhline(MIN_EFFICIENCY * 100, color=red, ls="--", lw=1.5)
    ax[1].axhline((BAND_HZ[1] - BAND_HZ[0]) / 1e6, color=red, ls="--", lw=1.5)
    ax[1].text(0.1, (BAND_HZ[1] - BAND_HZ[0]) / 1e6 + 18, "whole X-band downlink", color=red)
    ax[1].axhline(CHANNEL_HZ / 1e6, color=red, ls="--", lw=1)
    ax[1].text(3.2, CHANNEL_HZ / 1e6 - 12, "one 100 MHz channel", color=red, ha="right", va="top")
    ax[0].set(ylabel="Power that is radiated (%)", ylim=(0, 100),
              title="Too thin wastes power as heat. Too thick traps it in the board")
    ax[1].set(ylabel="Bandwidth (MHz)", xlabel="Board thickness (mm)", xlim=(0, 3.25), ylim=(0, None),
              title="A thinner board works over a narrower band")
    out = ROOT / "docs" / "thinnest_board.png"
    fig.savefig(out, dpi=150)
    print(f"Chart saved: {out.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
