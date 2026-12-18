# Kikuchi line identification for on-axis crystal alignment

Hackathon challenge 1.28. The method is in `align.py`. The microscope data is not in this repository.

## Result

To bring GaAs [110] onto the beam for the UNKNOWN pattern:

| | Clear UNKNOWN (23.33.54) | Blocked UNKNOWN (23.32.22) |
|---|---|---|
| **Alpha** | **-4.14 ± 0.13 deg** | **-4.13 ± 0.16 deg** |
| **Beta** | **-3.20 ± 0.11 deg** | **-3.16 ± 0.14 deg** |

The two files show the same tilt within the measurement error. The clear one is measured directly. The blocked one is measured by how far it has moved from the clear one.

As an independent check, `align_blocked.py` solves the blocked pattern on its own: alpha -4.25, beta -3.35 deg, about ± 0.15 deg each (see *Blocked pattern on its own*).

## Expected outputs and where they are

| Expected output | Script | Files it writes |
|---|---|---|
| 1. Bands and pole in each pattern | `bands_figure.py`, `contact_sheet.py` | `bands.png`, `bands.txt`, `all_results.png` |
| 2. Alpha and beta corrections with direction and uncertainty, checked against known tilts | `align.py` | `result.txt`, `result.png` |
| 3. Closed-loop test in a digital twin (optional) | `closed_loop.py` (uses `twin.py`) | `closed_loop.txt`, `twin.png` |
| Extra: blocked pattern solved on its own | `align_blocked.py`, `blocked_figure.py` | `result_blocked.txt`, `result_blocked.png` |

`align.py` is the method. The other scripts import it, except `align_blocked.py`, which stands alone.

## Idea

A crystal produces Kikuchi bands at angles and widths fixed by its structure. All bands of the [110] zone cross at one point, the pole. The crystal is on axis when the pole sits on the beam.

So we draw the bands GaAs should show, slide the drawing over the image until it fits best, and read off the pole. The distance from pole to beam gives the tilt.

![The method in six labelled panels](result.png)

The panels follow the steps below. Panel 1 marks the three things seen in a pattern: the direct beam, the faint Kikuchi bands, and bright diffraction lines, which the method does not use.

## Method

**1. Load.** Each EMI file holds a 512 x 512 image. It is stored upside down, so we flip it.

**2. Clean (panel 2).** Take the logarithm, subtract a blurred copy to remove the smooth glow, and divide by the local contrast so faint bands count as much as strong ones. The edge of the bright disc and the dark outer area are blanked out.

**3. Draw the expected bands (panel 3).** Each band is a straight strip through the pole:

- Direction: parallel to its crystal planes.
- Half-width: the Bragg angle, wavelength / (2 x plane spacing).
- Brightness: how strongly the planes scatter.

We use the 10 strongest bands: two each from {111}, {113}, {224} and {331}, and one each from {220} and {004}.

**4. Find the camera rotation.** Try every angle in 2 deg steps on one on-axis pattern (23.30.01). The best fit is 172 deg, used for every pattern.

**5. Find the pole (panel 4).** Compute the match between drawing and image at every position. The best match is the pole. The bands through that point are the identified bands.

**6. Calibrate (panel 5).** Six known patterns differ only in alpha. A straight-line fit of pole position against alpha gives 22.3 px per degree. Beta is taken at right angles to alpha with the same scale.

**7. Convert to a correction (panel 6).** Split the beam-to-pole offset into its alpha and beta parts, divide by 22.3 px per degree, and reverse the sign. The uncertainty combines 1 px in the pole position with 3 % in the scale. Both are our estimates.

**8. Blocked UNKNOWN.** In 23.32.22 the HAADF detector hides everything beyond about 50 px from the beam, including the pole. The band drawing needs the pattern visible to about 80 px, so step 5 cannot be used. Instead:

- Compare the visible part with every clear pattern and take the best match.
- Slide that clear pattern until it fits best. The distance moved gives the change in pole position.
- Convert the pole to a correction as in step 7, with 2 px added to the uncertainty.

### Fixed inputs

| Quantity | Value | Source |
|---|---|---|
| Beam centre | (258, 256) px | Centre of the bright disc |
| Angular scale for band widths | 1.23 px per mrad | Disc radius 30.13 px / convergence angle 24.46 mrad |
| Wavelength | 0.0197 Å | 300 kV |
| GaAs lattice parameter | 5.653 Å | Literature |

## Results for every pattern

The correction is the tilt needed to reach [110]. Pole positions are relative to the beam (x to the right, y down).

| Pattern | Alpha, beta in file name (deg) | Pole (px) | Score | Alpha correction (deg) | Beta correction (deg) |
|---|---|---|---|---|---|
| 22.44.39 | -3.08, 2.88 | (-2, -6) | 0.45 | +0.28 ± 0.05 | +0.04 ± 0.04 |
| 22.51.30 | -1.85, 2.88 | (+4, +20) | 0.42 | -0.91 ± 0.05 | -0.03 ± 0.04 |
| 22.53.32 | -0.77, 2.88 | (+8, +44) | 0.36 | -2.00 ± 0.07 | -0.02 ± 0.04 |
| 23.06.07 | -3.87, 2.88 | (-4, -24) | 0.40 | +1.09 ± 0.06 | -0.00 ± 0.04 |
| 23.14.35 | -5.26, 2.88 | (-9, -55) | 0.36 | +2.50 ± 0.09 | -0.02 ± 0.04 |
| 23.15.26 | -7.91, 2.88 | (-19, -113) | 0.37 | +5.13 ± 0.16 | -0.01 ± 0.04 |
| 23.17.45 | -7.91, 3.02 | (+4, -114) | 0.38 | +5.00 ± 0.16 | -1.04 ± 0.05 |
| 23.18.35 | -7.91, 3.29 | (+23, -121) | 0.31 | +5.17 ± 0.16 | -1.93 ± 0.07 |
| 23.20.19 | -5.18, 3.29 | (+35, -63) | 0.38 | +2.52 ± 0.09 | -2.02 ± 0.08 |
| 23.21.37 | -0.82, 3.29 | (+51, +40) | 0.35 | -2.15 ± 0.08 | -1.95 ± 0.07 |
| 23.23.08 | 0.75, 2.14 | (-15, +44) | 0.38 | -1.83 ± 0.07 | +0.99 ± 0.05 |
| 23.24.20 | 1.34, 2.02 | (-36, +55) | 0.35 | -2.16 ± 0.08 | +2.00 ± 0.07 |
| 23.25.00 | -1.62, 2.02 | (-53, -13) | 0.33 | +0.97 ± 0.05 | +2.24 ± 0.08 |
| 23.30.01 | -2.67, 1.83 | (-1, -1) | 0.47 | +0.05 ± 0.04 | +0.04 ± 0.04 |
| **23.33.54 UNKNOWN** | not given | **(+86, +79)** | **0.36** | **-4.14 ± 0.13** | **-3.20 ± 0.11** |

`align.py` skips the three known patterns with the HAADF detector in the way. `contact_sheet.py` solves them the same way as the blocked UNKNOWN (step 8): it finds the clear pattern with the same centre and takes over its pole.

| Blocked pattern | Alpha, beta in file name (deg) | Best match (next best) | Pole (px) | Alpha correction (deg) | Beta correction (deg) |
|---|---|---|---|---|---|
| 22.42.59 | -3.08, 2.88 | 22.44.39 at 0.76 (0.64) | (-2, -6) | +0.28 ± 0.10 | +0.04 ± 0.10 |
| 23.02.05 | -0.77, 2.88 | -0.77, 2.88 at 0.80 (0.26) | (+9, +44) | -2.01 ± 0.12 | -0.07 ± 0.10 |
| 23.29.09 | -2.67, 1.83 | 23.30.01 at 0.81 (0.51) | (-1, -1) | +0.05 ± 0.10 | +0.04 ± 0.10 |

Each one matches the clear pattern recorded at the same tilt, with a shift of 0 px. For 23.02.05 there are two clear exposures at that tilt and both match at 0.80; the next best is a different tilt. This only works when a clear pattern at the same tilt exists.

### The identified bands

![Identified bands by name](bands.png)

The top row is an easy case, a crystal already on axis. The bottom row is the UNKNOWN.

- **A, D: as recorded.** The white circle is the direct beam. The bands are the faint rays around it.
- **B, E: cleaned.** The glow is removed and weak parts are brightened. The bands are the long light strips. The grain near the rim is noise.
- **C, F: identified.** Each pair of coloured lines marks the two edges of one band, and the label names the crystal planes that cause it. The colours group planes of the same type. The yellow cross is the beam. The red circle is the pole, where all bands cross.

In C the pole sits on the beam, so this crystal is on axis. In F the pole is far to the lower right. The distance and direction from cross to circle give the tilt correction.

**What is not a band.** The short bright streaks in D to F are diffraction lines, and the curved arcs at the upper left are not straight, so they cannot be bands. The method does not use either of them. The strips can look wider or narrower than the drawn edges, because we draw one simple strip for each set of planes.

**How well each band is supported.** The ten bands are fitted together as one set, not detected one by one. To test each one, we removed it from the drawing and measured how much the match score dropped. A larger drop means stronger support from the image.

| Band | Width (px) | Drop, on-axis pattern (0.469) | Drop, UNKNOWN (0.357) |
|---|---|---|---|
| (2 -2 0) | 12 | 0.111 | 0.091 |
| (0 0 4) | 17 | 0.057 | 0.038 |
| (1 -1 -3) | 14 | 0.029 | 0.031 |
| (2 -2 -4) | 21 | 0.010 | 0.018 |
| (3 -3 -1) | 19 | 0.009 | 0.015 |
| (1 -1 -1) | 7 | 0.028 | 0.008 |
| (1 -1 1) | 7 | 0.033 | 0.003 |
| (1 -1 3) | 14 | 0.025 | 0.002 |
| (3 -3 1) | 19 | 0.009 | 0.002 |
| (2 -2 4) | 21 | 0.006 | 0.000 |

On axis, every band improves the match. In the UNKNOWN, five bands carry most of it. The last four rows add almost nothing: only a short piece of three of them is in view, and (3 -3 1) runs through the faint, noisy area at the right. Their positions in F follow from the other bands, not from being seen clearly.

### Every pattern

The sheet below shows every pattern as recorded (left) and analysed (right). The coloured lines are the edges of the same ten bands, with the colours of the figure above, placed at the pole that was found. In the blocked patterns the bands are hidden, so only the pole is marked; there it comes from the matching clear pattern. [Open full size](all_results.png).

![Every pattern with its bands and pole](all_results.png)

## Checks

- **Known alpha tilts.** Leaving each of the six calibration patterns out in turn and predicting its alpha gives an rms error of 0.016 deg.
- **On-axis pattern.** 23.30.01 gives a correction of +0.05, +0.04 deg, so it is recognised as on axis. This pattern was also used to find the camera rotation.
- **Clear peak.** The UNKNOWN pole scores 0.36. The best score more than 20 px away is 0.16.
- **Blocked UNKNOWN, best match.** It matches the clear UNKNOWN at 0.88. The next best of all the clear patterns reaches 0.53.
- **Blocked UNKNOWN, shift.** The measured shift is 1 px. The three blocked known patterns give 0 px against their clear partners, as they should. For two on-axis patterns that are really 5 px apart, the method gives 3 px in the right direction, so we allow ± 2 px (0.09 deg).

## Blocked pattern on its own

Step 8 needs a clear pattern at the same tilt. `align_blocked.py` is a second, separate script that finds the pole from the blocked image alone. We use it as an independent check, not for the result above.

**Method.**

1. Simulate how a GaAs crystal diffracts the beam for every direction around [110].
2. For each of 17,905 possible pole positions, draw what would be visible through the hole of the HAADF detector.
3. Compare the blocked image with every drawing. The best match gives the pole.
4. Convert pixels to alpha and beta as in step 7. The calibration uses the same six known patterns, but only their centres.

![Blocked UNKNOWN solved on its own](result_blocked.png)

*1: the blocked UNKNOWN after cleaning; grey areas are not used. 2: the best simulated view. 3: the match for every pole position. 4: the poles found from the centre only (dots) against those from the full pattern (circles).*

**Result.** The blocked UNKNOWN alone gives a pole at (+86, +77) px and a correction of alpha -4.25, beta -3.35 deg, with about ± 0.15 deg each (our estimate). The clear UNKNOWN is not used. The values agree with -4.14 and -3.20 deg from the clear pattern within the uncertainties.

**Limits.** The agreement is with our own full-pattern method. The simulation is for pure GaAs, 450 Å thick, with the pole within about 7 deg of the beam. Beta has no calibration of its own, as in `align.py`.

## Closed-loop test in a simulated microscope

This is the optional digital-twin test. Script: `closed_loop.py`. It uses the simulated microscope in `twin.py`.

**What it does.** Each run starts 2 to 6.5 deg from the zone axis, in a random direction. Then it repeats three steps: take a simulated image, find the pole with `align.py`, tilt by the correction. It stops when the estimated distance is below 0.1 deg, or after 6 tilts.

The simulated microscope is made imperfect on purpose: image noise, small errors in scale and camera rotation, random tilt errors of 0.03 deg, and 0.05 deg of backlash when the tilt reverses.

![One simulated run](twin.png)

This is the slowest of the 40 runs, the only one that needed four tilts.

**Result, 40 runs**

| | Result |
|---|---|
| Ended within 0.2 deg of the zone axis | 40 of 40 |
| Distance after the first tilt | 0.15 deg (median); 29 of 40 already within 0.2 deg |
| Final distance | 0.05 deg (median), 0.14 deg (largest) |
| Tilt steps | 1.9 on average (1 step: 12 runs, 2: 21, 3: 6, 4: 1) |

Most of the way is covered by the first tilt. The later ones are small corrections, because the stopping limit of 0.1 deg is only about 2 px.

**When it fails.** It relies on the stage moving as commanded. We also let beta move 4.7 times too far, which is how the stage would have to behave if the file names with beta 3.29 were correct. Then 0 of 40 runs succeeded.

**Limits.** The simulated images show the bands but not the bright diffraction lines of the real ones. Specimen drift and a blocking detector are not included. The test shows that the loop works, not how it would perform on the real microscope.

## Limitations

- **Specific to this setup.** The script is for GaAs near [110] at this voltage, camera length and microscope. Another setup needs a new calibration, and another crystal a new band list.
- **A blocked pattern needs a clear partner in `align.py`.** With the HAADF detector in, `align.py` finds the pole only by matching a clear pattern at the same tilt. If there is none, it reports that the correction is unknown. `align_blocked.py` works without a partner, but rests on a simulation and is less well tested.

## How to run

The scripts need numpy, scipy and matplotlib; `contact_sheet.py` also needs pillow. They read the data from `../Hackathon Files/`, so put the folder `Hackathon Files` next to this one.

The method. It prints the results and redraws `result.png`:

```bash
python3 align.py > result.txt
```

The figure with named bands and the test of each band:

```bash
python3 bands_figure.py > bands.txt
```

The sheet with every pattern:

```bash
python3 contact_sheet.py
```

The closed-loop test:

```bash
python3 closed_loop.py > closed_loop.txt
```

Each of these takes 1 to 2 minutes.

The blocked pattern on its own takes about 3 minutes. The first run saves the simulation as `simulation.npy` (174 MB):

```bash
python3 align_blocked.py > result_blocked.txt
```

Its figure. Run it after `align.py` and `align_blocked.py`:

```bash
python3 blocked_figure.py
```
