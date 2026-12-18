"""Find the tilt that brings GaAs [110] onto the beam when the HAADF detector blocks all but the centre of the pattern.

  1. Simulate how a GaAs crystal diffracts the beam for every direction around [110] (Bloch waves).
  2. From that, draw the blocked view that each possible pole position would give: the library.
  3. Compare the blocked image with every view in the library; the best match gives the pole.
  4. Convert the distance from beam to pole into alpha and beta, calibrated on the centres of known patterns.

Run:  python3 align_blocked.py > result_blocked.txt      (about 3 minutes; needs numpy and scipy)
The first run saves the simulation as simulation.npy (174 MB); the pole positions go to found.npz for blocked_figure.py.
"""
import glob, os, struct
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
from multiprocessing import Pool
import numpy as np
from scipy.ndimage import gaussian_filter, shift

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "Hackathon Files")

# microscope
BEAM = (258, 256)                          # centre of the bright disc (x, y), px
DISC = 30.13                               # radius of the bright disc, px = 24.46 mrad (from the metadata of the known HAADF scans)
WAVELENGTH = 0.0197                        # electrons at 300 kV, Angstrom
PX = 1000 * WAVELENGTH * DISC / 24.46      # px per 1/Angstrom
ROTATION = 172                             # crystal against camera, deg (same value as align.py)

# crystal
LATTICE, THICKNESS = 5.653, 450            # Angstrom; any thickness from 300 to 800 gives the same answers
ABSORPTION, VIBRATION, RELATIVISTIC = 0.07, 0.65, 1.587
ATOM = {"Ga": ([2.321, 2.486, 1.688, .599], [65.602, 15.458, 2.581, .351]),          # Doyle-Turner scattering factors
        "As": ([2.399, 2.790, 1.529, .594], [45.718, 12.817, 2.280, .328])}
BEAMS = 70                                 # strongest beams kept for each direction
DIFFUSE = 0.3                              # smooth background added to the simulation, relative to its mean

REACH = 190                                # simulated directions, px from the pole
HALF = 56                                  # the visible centre is cut out as a square of +-56 px

KNOWN = {"22.44.39": -3.08, "22.51.30": -1.85, "22.53.32": -0.77, "23.06.07": -3.87, "23.14.35": -5.26, "23.15.26": -7.91}


# ---------- 1. simulate the crystal ----------
def potential(h, l):
    """How strongly the planes (h -h l) scatter."""
    if (h - l) % 2: return 0
    s2 = (2 * h * h + l * l) / LATTICE ** 2 / 4
    ga, as_ = [sum(a * np.exp(-b * s2) for a, b in zip(*ATOM[e])) * np.exp(-VIBRATION * s2) for e in ("Ga", "As")]
    return RELATIVISTIC * 4 * (ga + as_ * 1j ** (l % 4)) / (np.pi * LATTICE ** 3)


HL = np.array(sorted(((h, l) for h in range(-13, 14) for l in range(-18, 19) if (h - l) % 2 == 0 and 2 * h * h + l * l < (3 * LATTICE) ** 2),
                     key=lambda t: 2 * t[0] ** 2 + t[1] ** 2))                        # the diffracted beams; HL[0] is the direct beam
t = np.deg2rad(ROTATION)
G = np.stack([HL[:, 0] * np.sqrt(2), HL[:, 1]], 1) / LATTICE @ np.array([[np.cos(t), np.sin(t)], [-np.sin(t), np.cos(t)]])
TABLE = np.array([[potential(h, l) for l in range(-40, 41)] for h in range(-30, 31)])
STRENGTH = abs(TABLE[HL[:, 0] + 30, HL[:, 1] + 40])


def simulate_row(iy):
    """Intensity of every diffracted beam for one row of incoming directions (px from the pole)."""
    ix = np.arange(-REACH, REACH + 1); ix = ix[ix ** 2 + iy ** 2 <= REACH ** 2]
    out = np.zeros((len(HL), 2 * REACH + 1), np.float32)
    direction = np.stack([ix, np.full(len(ix), iy)], 1) / PX
    off_bragg = -(2 * direction @ G.T + (G ** 2).sum(1))                             # 0 when the beam meets the Bragg condition
    rank = abs(off_bragg) / (STRENGTH + 1e-4); rank[:, 0] = -1
    use = np.sort(np.argpartition(rank, BEAMS, 1)[:, :BEAMS], 1)
    step = HL[use][:, :, None] - HL[use][:, None]
    V = TABLE[step[..., 0] + 30, step[..., 1] + 40]
    M = V.copy(); i = np.arange(BEAMS); M[:, i, i] = np.take_along_axis(off_bragg, use, 1)
    value, wave = np.linalg.eigh(M)                                                  # the Bloch waves
    damp = np.einsum("kgj,kgh,khj->kj", wave.conj(), ABSORPTION * V, wave, optimize=True).real
    travel = np.exp((1j * value - damp) * np.pi * WAVELENGTH * THICKNESS)
    out[use, (ix + REACH)[:, None]] = abs(np.einsum("kgj,kj,kj->kg", wave, travel, wave[:, 0].conj())) ** 2
    return out


# ---------- 2. draw the blocked view for a pole position ----------
v, u = np.indices((2 * HALF + 1, 2 * HALF + 1)) - HALF
r = np.hypot(u, v)
ZONES = [(r < 26.5, r < 25), ((r > 34) & (r < 49), (r > 35.5) & (r < 47))]           # disc and ring: (area used to flatten, area compared)


def fingerprint(picture):
    """Remove the smooth background separately in disc and ring and bring both to the same contrast."""
    parts = []
    for area, keep in ZONES:
        blur = lambda a, s: gaussian_filter(a * area, s) / np.maximum(gaussian_filter(area.astype(float), s), 1e-3)
        detail = blur(np.log(picture), 1) - blur(np.log(picture), 9)
        f = (detail / (np.sqrt(blur(detail ** 2, 14)) + 0.03))[keep]
        f = f - f.mean(); parts.append(f / np.linalg.norm(f) / np.sqrt(2))
    return np.concatenate(parts)


def start(path):
    """Each worker loads the simulation. Beam g arrives as a disc centred at g."""
    global DISCS
    maps, DISCS = np.load(path, mmap_mode="r"), []
    for g, m in zip(G * PX, maps):
        if np.hypot(*g) > 49 + DISC: continue
        whole = np.round(g).astype(int); row, col = np.nonzero(np.hypot(u - g[0], v - g[1]) < DISC)
        DISCS.append((row, col, v[row, col] - whole[1] + REACH, u[row, col] - whole[0] + REACH, shift(np.asarray(m), (g - whole)[::-1], order=1)))


def view(pole):
    """Simulated blocked view with the pole at (x, y) px from the beam: all discs added up."""
    picture = np.zeros(u.shape)
    for row, col, a, b, m in DISCS:
        picture[row, col] += m[np.clip(a - pole[1], 0, 2 * REACH), np.clip(b - pole[0], 0, 2 * REACH)]
    return picture + DIFFUSE * picture[ZONES[1][0]].mean()


def view_print(pole): return fingerprint(view(pole))


# ---------- 3. compare ----------
def load_centre(path):
    raw = open(path, "rb").read(); at = raw.find(struct.pack("<II", 512, 512)) + 8
    img = np.frombuffer(raw, "<i4", 512 * 512, at).reshape(512, 512)[::-1].astype(float)
    return img[BEAM[1] - HALF:BEAM[1] + HALF + 1, BEAM[0] - HALF:BEAM[0] + HALF + 1] + 5


def find_pole(pool, image, poles, library):
    """Best library view, then a finer search (1 px, then a parabola) around it. Also the best score elsewhere."""
    mine = fingerprint(image); score = library @ mine; p = poles[score.argmax()]
    near = np.array([p + (i, j) for i in range(-4, 5) for j in range(-4, 5)]); s = (np.stack(pool.map(view_print, near)) @ mine).reshape(9, 9)
    i, j = np.unravel_index(s.argmax(), s.shape); top = s[i, j]
    peak = lambda a, k: 0 if k in (0, 8) else (a[k - 1] - a[k + 1]) / (a[k - 1] + a[k + 1] - 2 * a[k]) / 2
    best = p + (i - 4, j - 4) + np.array([peak(s[:, j], i), peak(s[i], j)])
    return best, top, score[np.hypot(*(poles - best).T) > 12].max(), score


def main():
    saved = os.path.join(HERE, "simulation.npy")
    if not os.path.exists(saved):
        with Pool() as pool: np.save(saved, np.stack(pool.map(simulate_row, range(-REACH, REACH + 1)), 1))
    poles = np.array([(i, j) for i in range(-150, 151, 2) for j in range(-150, 151, 2) if np.hypot(i, j) < 151])
    files = [f for f in sorted(glob.glob(DATA + "/*FluCam*.emi")) if not f.endswith((" 00.emi", "no aperture.emi"))]
    files += sorted(glob.glob(DATA + "/Unknown/*FluCam*.emi"))
    with Pool(None, start, (saved,)) as pool:
        library = np.stack(pool.map(view_print, poles, chunksize=64))
        print("library: %d blocked views" % len(library))
        found = {os.path.basename(f)[:8]: find_pole(pool, load_centre(f), poles, library) for f in files}

    # ---------- 4. calibrate ----------
    alpha = np.array(list(KNOWN.values())); at = np.array([found[k][0] for k in KNOWN])
    step, zero = np.polyfit(alpha, at, 1); scale = np.hypot(*step); ua = step / scale; ub = np.array([ua[1], -ua[0]])
    miss = []
    for i in range(len(alpha)):
        k = np.arange(len(alpha)) != i; s, c = np.polyfit(alpha[k], at[k], 1); miss.append((at[i] - c) @ s / (s @ s) - alpha[i])
    print("calibration: %.1f px per degree along %.0f deg; alpha check, each left out in turn: rms %.3f deg" % (scale, np.degrees(np.arctan2(*step[::-1])), np.sqrt(np.mean(np.square(miss)))))
    for f in files:
        p, top, other, _ = found[os.path.basename(f)[:8]]; d = -np.array([p @ ua, p @ ub]) / scale
        print("%-38s pole (%+6.1f,%+6.1f)  score %.2f, next %.2f  tilt alpha %+.2f  beta %+.2f" % (os.path.basename(f)[:-4], *p, top, other, *d))
    np.savez(os.path.join(HERE, "found.npz"), poles=poles, names=list(found), pole=[x[0] for x in found.values()], score=[x[1] for x in found.values()], next=[x[2] for x in found.values()], maps=[x[3] for x in found.values()])


if __name__ == "__main__":
    main()
