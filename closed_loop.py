"""Closed-loop test of align.py in a simulated microscope (twin.py).

Each run starts 2 to 6.5 deg from the zone axis in a random direction. Then: take a simulated image, find the pole
with align.py, tilt by the correction, repeat. Stop when the estimated distance is below 0.1 deg.

Run:  python3 closed_loop.py      (prints the results, draws twin.png)
"""
import os
from multiprocessing import Pool
import numpy as np
from align import HERE, BEAM, CLEAR, KNOWN, load, find_pole, draw_bands
from twin import Twin


def calibrate():
    """Same calibration as align.py: pole movement per degree of alpha and beta."""
    bands = draw_bands(172); step = np.polyfit(list(KNOWN.values()), np.array([find_pole(load(f), bands)[0] for f in KNOWN]), 1)[0]
    return np.column_stack([step, (step[1], -step[0])])


def run(job):
    seed, beta_gain, per_degree = job
    bands = draw_bands(172); twin = Twin(np.random.default_rng(seed), beta_gain); true, shots = [np.hypot(*twin.err)], []
    for step in range(7):
        img = twin.image(); pole = find_pole(img, bands)[0]; move = -np.linalg.solve(per_degree, pole)
        shots.append((img, pole, move))
        if np.hypot(*move) < 0.1 or step == 6: break
        twin.tilt(move); true.append(np.hypot(*twin.err))
    return true, shots if seed == 1031 else None


def main():
    per_degree = calibrate()
    with Pool() as pool:
        for name, gain in (("stage moves as commanded", 1.0), ("beta moves 4.7 times too far", 4.7)):
            result = pool.map(run, [(1000 + i, gain, per_degree) for i in range(40)], chunksize=1)
            final = np.array([t[-1] for t, _ in result]); steps = np.array([len(t) - 1 for t, _ in result]); first = np.array([t[1] for t, _ in result])
            print("%-30s within 0.2 deg: %d of 40;  final distance median %.2f, largest %.2f deg;  steps mean %.1f, most %d;  after step 1 median %.2f deg, within 0.2 deg: %d;  runs with 1, 2, 3, 4 steps: %s"
                  % (name, (final < 0.2).sum(), np.median(final), final.max(), steps.mean(), steps.max(), np.median(first), (first < 0.2).sum(), [int((steps == n).sum()) for n in (1, 2, 3, 4)]))
            if gain == 1: figure(*result[31])


def figure(true, shots):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, len(shots) + 1, figsize=(6.2 * (len(shots) + 1), 7.4))
    for k, a in enumerate(ax):
        img = load(CLEAR) if k == 0 else shots[k - 1][0]
        a.imshow(np.log(img + 8), cmap="gray", vmin=np.log(10), vmax=np.log(2500)); a.set_xlim(85, 430); a.set_ylim(428, 83); a.axis("off")
        if k == 0: a.set_title("REAL pattern, for comparison\n(UNKNOWN, 23.33.54)\n", fontsize=15); continue
        _, pole, move = shots[k - 1]; size = np.hypot(*move)
        a.plot(*BEAM, "+", color="#d19a00", ms=16, mew=3); a.plot(BEAM[0] + pole[0], BEAM[1] + pole[1], "o", mfc="none", mec="#ff5d5d", ms=20, mew=3)
        a.set_title("SIMULATED, %s\ntrue distance from zone axis %.2f°\n%s" % ("start" if k == 1 else "after step %d" % (k - 1), true[k - 1],
                    "stop: estimated distance %.2f° < 0.1°" % size if size < .1 else "tilt by Δα %+.2f°, Δβ %+.2f°" % tuple(move)), fontsize=15)
    plt.tight_layout(); plt.savefig(os.path.join(HERE, "twin.png"), dpi=75, bbox_inches="tight", pad_inches=.15)


if __name__ == "__main__":
    main()
