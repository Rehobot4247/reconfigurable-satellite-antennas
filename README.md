# Reconfigurable Satellite Antennas: Annular Ring and Meander Line

Two printed antennas that change frequency with RF switches, redesigned from a thick 3 mm board to a thin 0.787 mm board.

![The two antennas, with copper, board and RF switches](docs/antennas.png)

I designed the first versions for my master's thesis at Bahir Dar University (2021), on a 3 mm board because it was the only sheet I had. This project asks two questions:

1. How thin can the board be?
2. Does the switching still work on the thin board?

## Main results

**The switches change the frequency on both antennas.** Best matched band between 1 and 15 GHz, on a 50 ohm line:

| Antenna | Board | Switches on | Switches off |
|---|---|---|---|
| Annular ring | 3 mm | 8.45 GHz (-38 dB) | 5.01 GHz (-33 dB) |
| Annular ring | 0.787 mm | 13.57 GHz (-31 dB) | 9.78 GHz (-30 dB) |
| Meander line | 3 mm | 10.19 GHz (-24 dB) | 11.26 GHz (-36 dB) |
| Meander line | 0.787 mm | 9.18 GHz (-17 dB) | 6.68 GHz (-12 dB) |

**The thin board has a price.** The ring on 3 mm covers about 1,090 MHz around 8.5 GHz. On 0.787 mm it covers about 40 MHz, so it does not cover the full X-band satellite downlink (8.025 to 8.4 GHz).

![S11 and VSWR on the 0.787 mm board](docs/s11_0p787mm.png)

S11 shows how much power the antenna sends back. Below -10 dB is a good match, which is the same as a VSWR below about 2. [The same plot for the 3 mm board](docs/s11_3p0mm.png).

These are simulation estimates, not measurements. A good match does not prove that the antenna radiates well.

## MSc thesis results (2021, 3 mm board)

The original designs were simulated in Ansys HFSS, and the annular ring was built. These are the thesis results on the 3 mm board, for the four on/off states of the switches.

![The annular ring as built, with its RF switches and bias lines](docs/msc_annular_ring_prototype.png)

Best matches in HFSS (S11), including a third thesis design, a circular ring:

| Antenna | Best matches (S11) |
|---|---|
| Annular ring | 4.89 GHz (-44.6 dB), 5.96 GHz (-33.1 dB), 11.93 GHz (-22.5 dB), 17.53 GHz (-33.3 dB), 20.95 GHz (-40.4 dB) |
| Circular ring | 6.07 GHz (-30.2 dB), 9.21 GHz (-20.7 dB), 15.88 GHz (-34.1 dB), 18.60 GHz (-45.7 dB) |

![HFSS S11 of the annular ring for the four switch states](docs/msc_annular_ring_s11_hfss.png)

![HFSS S11 of the circular ring for the four switch states](docs/msc_circular_ring_s11_hfss.png)

![HFSS surface current on the meander line, with the switches in red](docs/msc_meander_current_hfss.png)

## How thin can the board be?

A simpler model of one ring at 8.2 GHz, on RT/duroid 5880:

| Board | Power radiated | Bandwidth | Power trapped in the board |
|---|---|---|---|
| 0.127 mm | 19 % | 48 MHz | 1 % |
| 0.508 mm | 74 % | 63 MHz | 5 % |
| **0.787 mm** | **83 %** | **102 MHz** | **8 %** |
| 1.575 mm | 84 % | 298 MHz | 14 % |
| 3.0 mm | 76 % | 924 MHz | 24 % |

Too thin, and the metal turns the power into heat. Too thick, and the power stays in the board. **0.787 mm** is the thinnest good choice, and **1.575 mm** is better when bandwidth matters more.

## The designs

| | Annular ring | Meander line |
|---|---|---|
| Board | 50 x 50 mm | 24 x 24 mm |
| Shape | Three rings, two of them open | Folded strip, 0.5 mm wide |
| RF switches | 2 | 3 |

- **Board material:** Rogers RT/duroid 5880.
- **RF switch:** MACOM MA4AGBLP912, a PIN diode used as a fast switch. On: 4 ohm. Off: 10 kohm and 28 fF. Both with 0.5 nH.

## Run it

```bash
pip install -e ".[dev]"
python examples/switching.py        # draws the antennas, S11 and VSWR
python examples/thinnest_board.py   # compares the board thicknesses
pytest
```

To run a full simulation again (about 5 to 10 minutes on two processor cores, Linux or WSL):

```bash
gcc -O3 -march=native -ffast-math -fno-finite-math-only -fopenmp solver/fdtd.c -o fdtd -lm
./fdtd ring 0.787 on 9 run.csv
python solver/to_s11.py run.csv results/ring_0p787mm_on.csv
```

## What is inside

| Folder | Content |
|---|---|
| `satantenna/` | Python: ring sizing, S11, VSWR and matched bands |
| `solver/` | C program that solves Maxwell's equations around the antenna, step by step in time (FDTD) |
| `results/` | S11 of both antennas, two boards, switches on and off |
| `examples/` | The figures on this page |
| `tests/` | 31 checks |

## Limits

- **Accuracy:** on a textbook 10 GHz patch antenna the solver gave 9.58 GHz, about 4 % low. Expect errors of that size here.
- **Copper is perfect** in the full simulation, so real antennas lose a little more.
- **The power lines of the switches are not included.**
- **The shapes are the 2021 shapes.** Only the board changed, so neither antenna is tuned for 0.787 mm yet.

## Next steps

- Check both antennas on the 0.787 mm board in Ansys HFSS, with gain and efficiency.
- Tune the ring for X-band on a 1.575 mm board.

## Author

Rehobot Bekele Buruso, PhD · [LinkedIn](https://www.linkedin.com/in/bekeleburuso327)
