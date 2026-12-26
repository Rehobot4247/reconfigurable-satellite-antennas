"""Turn the time signals of the solver into an S11 file for results/.

    python solver/to_s11.py run.csv results/ring_0p787mm_on.csv
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from satantenna.s11 import from_time

frequency = np.round(np.arange(1, 15.001, 0.01), 2)
s11 = from_time(sys.argv[1], frequency)
np.savetxt(sys.argv[2], np.c_[frequency, s11.real, s11.imag], delimiter=",", comments="",
           fmt=["%.2f", "%.5f", "%.5f"], header="frequency_ghz,s11_real,s11_imag")
