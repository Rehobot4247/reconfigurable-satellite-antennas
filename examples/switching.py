"""Draw both antennas and compare S11 and VSWR with the RF switches on and off.

Run from the project folder:  python examples/switching.py
"""
import sys
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Wedge

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from satantenna.s11 import decibel, load, matched_bands, vswr

COPPER, BOARD, SWITCH = "#c98a3d", "#e8efe6", "#c0392b"
ON, OFF = "#1257a8", "#d9822b"
NAMES = {"ring": "Annular ring", "meander": "Meander line"}

# Metal strips of the meander line: left, right, bottom, top (mm)
MEANDER = [(7, 12, -1, 1), (6.5, 7, -1, 7), (5.5, 6.5, 6.5, 7), (5.5, 6, -1, -.5), (5.5, 6, .5, 7),
           (4.2, 5.8, -1, -.5), (4.2, 4.7, -1, 7), (3.1, 4.7, 6.5, 7), (2.9, 3.4, .5, 7), (1.3, 3.5, -1.1, -.5),
           (1.2, 1.7, -1, 7), (-.5, 1.7, 6.4, 7), (-.5, 0, -1, 7), (-2.2, 0, -1, -.5), (-2.2, -1.7, -1, 7),
           (-4.5, -3.2, 6.5, 7), (-5, -4.5, -1, 7), (7, 12, -12, -1.4), (7.4, 12, 1.4, 12)]
MEANDER_SWITCHES = [(5.5, 6, -.5, .5), (2.9, 3.4, -.5, .5), (-3.2, -2.2, 6.5, 7)]
RING_SWITCHES = [(4.2, 5.2, -2.3, -1.3), (10, 11.5, 1.3, 2.3)]


def box(axis, left, right, bottom, top, colour, layer=2):
    axis.add_patch(Rectangle((left, bottom), right - left, top - bottom, color=colour, lw=0, zorder=layer))


def draw(name, axis):
    half = 25 if name == "ring" else 12
    box(axis, -half, half, -half, half, BOARD, 0)
    if name == "ring":
        for inner, outer in ((2.1, 2.7), (7, 8.1), (12.8, 14.3)):
            axis.add_patch(Wedge((-2.5, 0), outer, 0, 360, width=outer - inner, color=COPPER, lw=0, zorder=1))
        box(axis, 3.2, 6.2, -2.3, 4, BOARD, 2)          # openings in the rings
        box(axis, 9.5, 12.5, -4.7, 2.3, BOARD, 2)
        for strip in ((3, 4.7, 3.9, 4.9), (-.2, 22.3, -1.3, 1.3), (22.3, 25, -2.8, 2.6)):
            box(axis, *strip, COPPER, 3)
    else:
        for strip in MEANDER:
            box(axis, *strip, COPPER)
    for switch in RING_SWITCHES if name == "ring" else MEANDER_SWITCHES:
        box(axis, *switch, SWITCH, 4)
    axis.set(xlim=(-half - 1, half + 1), ylim=(-half - 1, half + 1), aspect="equal",
             title=f"{NAMES[name]}, {2 * half} x {2 * half} mm")
    axis.axis("off")


def main():
    plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False})
    figure, axes = plt.subplots(1, 2, figsize=(9, 4.8))
    for name, axis in zip(NAMES, axes):
        draw(name, axis)
    figure.legend(handles=[Rectangle((0, 0), 1, 1, color=c) for c in (COPPER, SWITCH, BOARD)],
                  labels=["Copper", "RF switch", "Board"], loc="lower center", ncol=3, frameon=False)
    figure.savefig(ROOT / "docs" / "antennas.png", dpi=150, bbox_inches="tight")

    for board in ("0p787", "3p0"):
        figure, axes = plt.subplots(2, 2, figsize=(10, 6.6), sharex=True)
        for column, name in enumerate(NAMES):
            for state, colour in (("on", ON), ("off", OFF)):
                frequency, s11 = load(ROOT / "results" / f"{name}_{board}mm_{state}.csv")
                axes[0, column].plot(frequency, decibel(s11), color=colour, lw=1.8, label=f"Switches {state}")
                axes[1, column].plot(frequency, vswr(s11), color=colour, lw=1.8)
                print(f"\n{NAMES[name]}, {board.replace('p', '.')} mm board, switches {state}")
                for start, stop, best, level in matched_bands(frequency, s11):
                    ratio = vswr(s11)[np.searchsorted(frequency, best - 1e-6)]
                    print(f"  {start:5.2f} to {stop:5.2f} GHz   best {best:5.2f} GHz  {level:6.1f} dB  VSWR {ratio:.2f}")
            axes[0, column].axhline(-10, color="0.4", ls="--", lw=1)
            axes[1, column].axhline(2, color="0.4", ls="--", lw=1)
            axes[0, column].set(title=NAMES[name], ylim=(-35, 1), xlim=(1, 15))
            axes[1, column].set(ylim=(1, 10), xlabel="Frequency (GHz)")
        axes[0, 0].set_ylabel("S11 (dB), good below -10")
        axes[1, 0].set_ylabel("VSWR, good below 2")
        axes[0, 0].legend(loc="lower left", frameon=True, fontsize=9)
        for axis in axes.flat:
            axis.grid(alpha=0.25)
        figure.suptitle(f"Estimated match on a {board.replace('p', '.').rstrip('0').rstrip('.')} mm board (50 ohm)")
        figure.tight_layout()
        figure.savefig(ROOT / "docs" / f"s11_{board}mm.png", dpi=150)


if __name__ == "__main__":
    main()
