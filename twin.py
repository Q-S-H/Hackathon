"""A simulated microscope (digital twin) for the closed-loop test in closed_loop.py.

It draws Kikuchi patterns for a GaAs crystal near [110] and tilts it on command. It is made to differ from
align.py on purpose, so the test is not circular: more bands (including ones that miss the pole), soft band
edges, other band strengths, a slightly different scale and rotation in every run, and noise.
"""
import numpy as np
from scipy.ndimage import gaussian_filter

WAVELENGTH, LATTICE = 0.019687, 5.6533                 # Angstrom
BEAM = np.array([257.74, 255.75])                      # centre of the bright disc, px
ROTATION = np.deg2rad(171.7)                           # crystal against camera
ALPHA_STEP = np.array([4.02, 21.90])                   # pole movement for 1 deg of alpha, px (from the real patterns)
ALPHA_AXIS = ALPHA_STEP / np.hypot(*ALPHA_STEP); BETA_AXIS = np.array([ALPHA_AXIS[1], -ALPHA_AXIS[0]])
ATOM = {"Ga": ([2.3205, 2.4955, 1.6879, 0.5992], [65.6019, 15.4577, 2.5806, 0.3510]),         # Doyle-Turner scattering factors
        "As": ([2.3989, 2.7898, 1.5288, 0.5936], [45.7179, 12.8166, 2.2799, 0.3277])}
Y, X = np.indices((512, 512)).astype(float); RADIUS = np.hypot(X - BEAM[0], Y - BEAM[1])


def strength(h, k, l):
    """How strongly the planes (h k l) scatter."""
    if len({h % 2, k % 2, l % 2}) != 1: return 0.0
    s2 = (h * h + k * k + l * l) / (4 * LATTICE ** 2)
    f = {e: sum(a * np.exp(-b * s2) for a, b in zip(*ATOM[e])) * np.exp(-0.6 * s2) for e in ATOM}
    return abs(4 * (f["Ga"] + f["As"] * np.exp(0.5j * np.pi * (h + k + l))))


def all_bands(n=6):
    """Every band of GaAs: (direction of the band normal, Bragg angle in rad, strength).
    Directions are given along [1-10], [001] and the zone axis [110]."""
    frame = np.array([[1, -1, 0], [0, 0, np.sqrt(2)], [1, 1, 0]]) / np.sqrt(2); out = []
    for h in range(-n, n + 1):
        for k in range(-n, n + 1):
            for l in range(-n, n + 1):
                if (h, k, l) <= (0, 0, 0) or strength(h, k, l) < 0.5: continue
                g = np.array([h, k, l]) / LATTICE; length = np.linalg.norm(g)
                out.append((frame @ g / length, WAVELENGTH * length / 2, strength(h, k, l)))
    return out


BANDS = [b for b in all_bands() if abs(b[0][2]) < 0.25 and b[2] > 4]      # bands through or close to the [110] pole


def band_picture(pole, rotation, scale):
    """Band contrast on the camera for a pole at (x, y) px. scale: px per mrad."""
    u, v = (X - pole[0]) / scale * 1e-3, (Y - pole[1]) / scale * 1e-3
    c, s = np.cos(rotation), np.sin(rotation); k1, k2 = c * u + s * v, -s * u + c * v
    norm = 1 / np.sqrt(1 + u * u + v * v); picture = np.zeros_like(X); edge = 1.8 / scale * 1e-3
    for normal, bragg, f in BANDS:
        t = (normal[0] * k1 + normal[1] * k2 + normal[2]) * norm
        picture += f ** 1.4 * 0.5 * (np.tanh((t + bragg) / edge) - np.tanh((t - bragg) / edge))
    return picture


def edges(picture):
    g = gaussian_filter(picture, 0.8) - gaussian_filter(picture, 4)
    return g / (np.sqrt(gaussian_filter(g ** 2, 14)) + 0.05 * g.std() + 1e-9)


class Twin:
    def __init__(self, rng, beta_gain=1.0):
        self.rng = rng; direction = rng.uniform(0, 2 * np.pi); distance = rng.uniform(2, 6.5)
        self.err = distance * np.array([np.cos(direction), np.sin(direction)])       # true (alpha, beta) distance from the zone axis, deg
        self.gain = np.array([1.0, beta_gain])                                       # how far the stage really moves per commanded degree
        self.scale = 1.277 * rng.normal(1, .02); self.rotation = ROTATION + np.deg2rad(rng.normal(0, .5))
        turn = np.deg2rad(rng.normal(0, 2)); self.turn = np.array([[np.cos(turn), -np.sin(turn)], [np.sin(turn), np.cos(turn)]])
        self.last = np.zeros(2); self.axis = BEAM + rng.normal(0, .5, 2)

    def tilt(self, move):
        """Stage: 0.03 deg random error and 0.05 deg backlash when the direction reverses."""
        move = np.asarray(move, float); reversed_ = (np.sign(move) != np.sign(self.last)) & (self.last != 0)
        self.err = self.err + move * self.gain - 0.05 * np.sign(move) * reversed_ + self.rng.normal(0, .03, 2) * (move != 0); self.last = move

    def image(self):
        """Camera image at the present tilt: bright disc, glow, bands and noise."""
        pole = self.axis + self.turn @ (np.c_[ALPHA_AXIS, BETA_AXIS] @ self.err) * self.scale * 17.4533
        bands = band_picture(pole, self.rotation, self.scale); bands = (bands - bands.mean()) / bands.std()
        glow = 420 * np.exp(-(RADIUS - 30) / 17) + 28 * np.exp(-RADIUS / 45)
        clean = np.where(RADIUS < 30.1, 3600 * (1 - .05 * bands), np.clip(glow, 0, 700) * (1 + .13 * bands + .05 * edges(bands)))
        return np.clip(self.rng.poisson(np.clip(gaussian_filter(clean, .8), 0, None) * .5) / .5 + self.rng.normal(0, 1.5, clean.shape), 0, None)
