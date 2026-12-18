"""Find the tilt that brings GaAs [110] onto the beam, from one Kikuchi pattern.

  1. Clean the image so the faint bands stand out.
  2. Draw the bands that GaAs should show around its [110] pole.
  3. Slide that drawing over the image; the best match is the pole.
  4. Convert the distance from beam to pole into alpha and beta, calibrated on known patterns.

Run:  python3 align.py        (needs numpy, scipy, matplotlib)
"""
import glob, os, struct
import numpy as np
from scipy.ndimage import gaussian_filter
from scipy.signal import fftconvolve
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "Hackathon Files")

BEAM = (258, 256)                 # centre of the bright disc (x, y), px
DISC = 30                         # radius of the bright disc, px
PX_PER_MRAD = 30.13 / 24.46       # disc radius in px / convergence angle in mrad (from the metadata of the known HAADF scans)
WAVELENGTH = 0.0197               # electrons at 300 kV, Angstrom
LATTICE = 5.653                   # GaAs, Angstrom

# Strongest bands through [110]: (h k l) and relative strength |F|
BANDS = [((1, -1, 1), 26), ((1, -1, -1), 26), ((2, -2, 0), 24), ((0, 0, 4), 17), ((1, -1, 3), 15),
         ((1, -1, -3), 15), ((2, -2, 4), 13), ((2, -2, -4), 13), ((3, -3, 1), 11), ((3, -3, -1), 11)]

# Known patterns with the same beta (2.88), used to calibrate: file -> alpha
KNOWN = {"22.44.39 FluCam -308 +288 no HAADF.emi": -3.08, "22.51.30 FluCam -185 +288 no HAADF.emi": -1.85,
         "22.53.32 FluCam -077 +288 no haadf.emi": -0.77, "23.06.07 FluCam -387 +288.emi": -3.87,
         "23.14.35 FluCam-526 +288.emi": -5.26, "23.15.26 FluCam -791 +288 no haadf.emi": -7.91}
CLEAR, BLOCKED = "Unknown/23.33.54 FluCam UNKNOWN.emi", "Unknown/23.32.22 FluCam UNKNOWN.emi"

y, x = np.indices((512, 512))
radius = np.hypot(x - BEAM[0], y - BEAM[1])


def load(name):
    raw = open(os.path.join(DATA, name), "rb").read()
    start = raw.find(struct.pack("<II", 512, 512)) + 8
    return np.frombuffer(raw, "<i4", 512 * 512, start).reshape(512, 512)[::-1].astype(float)


def flatten(img):
    """Remove the smooth background and give every region the same contrast."""
    detail = gaussian_filter(img, 1) - gaussian_filter(img, 9)
    return detail / (np.sqrt(gaussian_filter(detail ** 2, 14)) + 0.03)


def clean(img):
    out = flatten(np.log(img + 5))
    out[(abs(radius - DISC) < 4) | (radius > 140)] = 0          # ignore the disc edge and the dark outer area
    return out


def draw_bands(angle, size=1023):
    """Simulated pattern with the pole in the middle. Each band is a strip of half-width = Bragg angle."""
    v, u = np.indices((size, size)) - size // 2
    picture = np.zeros((size, size))
    for (h, k, l), strength in BANDS:
        across, up = (h - k) / np.sqrt(2), l                    # direction of the band normal, seen along [110]
        length = np.hypot(across, up)
        bragg = WAVELENGTH * length / LATTICE / 2 * 1000 * PX_PER_MRAD
        direction = np.arctan2(up, across) + np.deg2rad(angle)
        distance = u * np.cos(direction) + v * np.sin(direction)
        picture += strength * (abs(distance) < bragg)
    return flatten(picture)


def find_pole(img, bands):
    """Slide the drawing over the image. Returns pole position relative to the beam, score, score map."""
    img = clean(img)
    overlap = fftconvolve(img, bands[::-1, ::-1], mode="same")
    energy = fftconvolve((img != 0).astype(float), bands[::-1, ::-1] ** 2, mode="same")
    score = overlap / np.sqrt(np.maximum(energy, 1) * (img ** 2).sum())
    score[radius > 175] = 0
    row, col = np.unravel_index(score.argmax(), score.shape)
    return np.array([col - BEAM[0], row - BEAM[1]]), score.max(), score


def same_centre(a, b):
    """Correlation of two patterns inside the disc and just outside it (all the HAADF detector leaves visible)."""
    a, b = flatten(np.log(a + 5)), flatten(np.log(b + 5))
    return np.mean([np.corrcoef(a[z], b[z])[0, 1] for z in (radius < 26, (radius > 35) & (radius < 45))])


def find_shift(blocked, clear, reach=12):
    """How far (x, y) the blocked pattern has moved from the clear one: slide the clear one until the visible parts fit best."""
    moves = [(dx, dy) for dx in range(-reach, reach + 1) for dy in range(-reach, reach + 1)]
    a, b = flatten(np.log(blocked + 5)), flatten(np.log(clear + 5))
    zones = (radius < 26, (radius > 35) & (radius < 45))
    fit = [np.mean([np.corrcoef(a[z], np.roll(b, (dy, dx), (0, 1))[z])[0, 1] for z in zones]) for dx, dy in moves]
    return np.array(moves[int(np.argmax(fit))])


def main():
    # camera rotation: try every angle on an on-axis pattern
    on_axis = load("23.30.01 FluCam -267 +183 no haadf.emi")
    angle = max(range(0, 180, 2), key=lambda a: find_pole(on_axis, draw_bands(a))[1])
    bands = draw_bands(angle)
    print("camera rotation: %d deg" % angle)

    # calibration: how the pole moves per degree of alpha
    alpha = np.array(list(KNOWN.values()))
    poles = np.array([find_pole(load(f), bands)[0] for f in KNOWN])
    step, start = np.polyfit(alpha, poles, 1)
    scale = np.hypot(*step)
    alpha_axis = step / scale
    beta_axis = np.array([alpha_axis[1], -alpha_axis[0]])       # at right angles to alpha, same scale
    print("calibration: %.1f px per degree; alpha moves the pole along %.0f deg" % (scale, np.degrees(np.arctan2(step[1], step[0]))))

    # check: leave one known pattern out, calibrate on the rest, predict its alpha
    error = []
    for i in range(len(alpha)):
        keep = np.arange(len(alpha)) != i
        s, c = np.polyfit(alpha[keep], poles[keep], 1)
        error.append((poles[i] - c) @ s / (s @ s) - alpha[i])
    print("alpha check, each known pattern left out in turn: rms error %.3f deg" % np.sqrt(np.mean(np.square(error))))

    def correction(pole):
        d = -np.array([pole @ alpha_axis, pole @ beta_axis]) / scale
        return d, np.hypot(1 / scale, 0.03 * d)                 # +- 1 px and 3 % of the scale

    rows, images = [], []
    for f in sorted(glob.glob(DATA + "/*FluCam*.emi")) + [os.path.join(DATA, CLEAR)]:
        img = load(os.path.relpath(f, DATA))
        if img[(radius > 55) & (radius < 62)].mean() < 10 or f.endswith((" 00.emi", "no aperture.emi")):
            continue                                            # HAADF detector in the way, or duplicate file
        pole, score, _ = find_pole(img, bands); d, s = correction(pole)
        rows.append((os.path.basename(f)[:-4], pole, score, d, s)); images.append(img)
        print("%-38s pole (%+4d,%+4d)  score %.2f  tilt alpha %+.2f +- %.2f  beta %+.2f +- %.2f" % (rows[-1][0], *pole, score, d[0], s[0], d[1], s[1]))

    # blocked UNKNOWN: find the clear pattern that looks the same, then measure how far it has moved from it
    blocked = load(BLOCKED)
    match = np.array([same_centre(blocked, img) for img in images])
    best, second = np.argsort(match)[::-1][:2]
    print("\nblocked UNKNOWN: best match %s (%.2f), next %s (%.2f)" % (rows[best][0], match[best], rows[second][0], match[second]))
    if match[best] > 0.7:                                       # blocked known patterns reach 0.76 to 0.81 with their own tilt
        move = find_shift(blocked, images[best])
        pole = rows[best][1] + move; d, s = correction(pole); s = np.hypot(s, 2 / scale)        # +- 2 px for the shift
        print("moved by (%+d,%+d) px -> pole (%+d,%+d)  tilt alpha %+.2f +- %.2f  beta %+.2f +- %.2f" % (*move, *pole, d[0], s[0], d[1], s[1]))
    else:
        print("no clear pattern with the same tilt: correction unknown")
    figure(images[-1], bands, alpha, poles, step, start, rows[-1], alpha_axis, beta_axis)


def band_edges(hkl):
    """For drawing: direction of the band normal (rad) and half-width (px)."""
    across, up = (hkl[0] - hkl[1]) / np.sqrt(2), hkl[2]
    return np.arctan2(up, across) + np.deg2rad(172), WAVELENGTH * np.hypot(across, up) / LATTICE / 2 * 1000 * PX_PER_MRAD


def band_name(hkl): return "(" + "".join(("$\\bar{%d}$" % -i) if i < 0 else str(i) for i in hkl) + ")"


def figure(img, bands, alpha, poles, step, start, result, alpha_axis, beta_axis):
    """result.png: the method in six labelled panels."""
    name, pole, score, d, s = result; beam = np.array(BEAM); at = beam + pole; scale = np.hypot(*step)
    fig, ax = plt.subplots(2, 3, figsize=(21, 15)); ax = ax.ravel()

    def note(a, text, point, where, color="white"):
        a.annotate(text, point, where, color=color, fontsize=15, ha="center", va="center",
                   arrowprops=dict(arrowstyle="->", color=color, lw=1.8, shrinkA=2, shrinkB=4))

    raw = dict(X=np.log(img + 8), cmap="gray", vmin=np.log(10), vmax=np.log(2500))
    along = np.array([-np.sin(band_edges((2, -2, 0))[0]), np.cos(band_edges((2, -2, 0))[0])])       # direction of the (2 -2 0) band
    on_band = at + 150 * along if (at + 150 * along)[1] < at[1] else at - 150 * along

    ax[0].imshow(**raw); ax[0].set_title("1. Recorded pattern (UNKNOWN)")
    note(ax[0], "direct beam", beam + (-8, -22), (150, 115)); note(ax[0], "Kikuchi band\n(faint ray)", on_band, (385, 125))
    note(ax[0], "diffraction lines\n(not used)", (238, 292), (150, 385))
    ax[0].plot([330, 330 + 2 * scale], [408, 408], color="white", lw=3); ax[0].text(330 + scale, 396, "2°", color="white", fontsize=15, ha="center")

    ax[1].imshow(clean(img), cmap="gray", vmin=-2, vmax=2.5); ax[1].set_title("2. Cleaned: glow removed, faint parts brightened")
    note(ax[1], "band =\nlight strip", on_band, (392, 118), "black"); note(ax[1], "disc edge\nblanked", beam + (-22, -22), (128, 112), "black")
    ax[1].text(258, 418, "outside the circle: too faint, not used", fontsize=15, ha="center")

    mid = bands.shape[0] // 2
    ax[2].imshow(bands[mid - at[1]:mid - at[1] + 512, mid - at[0]:mid - at[0] + 512], cmap="gray", vmin=-2, vmax=2.5)
    ax[2].set_title("3. Drawing of the bands GaAs must show\n(all cross at the pole), slid to the best match")
    placed = []
    for hkl, _ in BANDS:
        t, _ = band_edges(hkl); run = np.array([-np.sin(t), np.cos(t)]); reach = np.arange(-420, 420.)
        inside = reach[np.all((at + reach[:, None] * run > (112, 110)) & (at + reach[:, None] * run < (403, 401)), 1)]
        far = inside[0] if abs(inside[0]) > abs(inside[-1]) else inside[-1]
        while any(np.hypot(*(at + far * run - p)) < 38 for p in placed): far -= 10 * np.sign(far)        # keep the labels apart
        placed.append(at + far * run)
        ax[2].text(*placed[-1], band_name(hkl), fontsize=14, ha="center", va="center", bbox=dict(fc="white", ec="none", pad=1.5, alpha=.85))
    ax[2].annotate("pole [110]", at, (170, 408), fontsize=15, ha="center", va="center", bbox=dict(fc="white", ec="none", pad=2),
                   arrowprops=dict(arrowstyle="->", color="black", lw=1.8, shrinkB=4))

    ax[3].imshow(find_pole(img, bands)[2], cmap="Blues", vmin=0); ax[3].plot(*at, "o", mfc="none", mec="#eb6834", ms=26, mew=3); ax[3].plot(*beam, "+", color="#444444", ms=18, mew=3)
    ax[3].set_title("4. Match between drawing and pattern\nfor every position of the pole")
    note(ax[3], "best match (%.2f)\n= pole" % score, at + (-10, -10), (250, 135), "black"); note(ax[3], "beam", beam + (-6, 6), (190, 300), "black")
    ax[3].text(258, 418, "darker = better match", fontsize=15, ha="center")

    position = poles @ alpha_axis; line = np.array([-8.6, 0.2])
    ax[4].plot(line, np.polyval(np.polyfit(alpha, position, 1), line), color="#666666", lw=1.5); ax[4].plot(alpha, position, "o", color="#257de0", ms=12, mec="white")
    ax[4].set_title("5. Calibration on 6 patterns with known alpha"); ax[4].set_xlabel("alpha tilt in the file name (deg)", fontsize=15); ax[4].set_ylabel("pole position along the alpha direction (px)", fontsize=15)
    ax[4].text(-4.6, position.min() + 12, "slope = %.1f px per degree" % scale, fontsize=16); ax[4].tick_params(labelsize=13)
    ax[4].set_box_aspect(1); ax[4].grid(color="#e7e7e7"); [ax[4].spines[k].set_visible(False) for k in ("top", "right")]

    ax[5].imshow(**raw); corner = beam + alpha_axis * (pole @ alpha_axis)
    for a, b, color, label, shift in ((at, corner, "#ffb000", "beta %+.2f°" % d[1], (-25, 28)), (corner, beam, "#4cc9f0", "alpha %+.2f°" % d[0], (-68, 30))):
        ax[5].annotate("", b, a, arrowprops=dict(arrowstyle="->", color=color, lw=3.5)); ax[5].text(*((a + b) / 2 + shift), label, color=color, fontsize=17, ha="center")
    ax[5].plot(*at, "o", mfc="none", mec="#ff5d5d", ms=22, mew=3); ax[5].plot(*beam, "+", color="yellow", ms=18, mew=3)
    note(ax[5], "pole [110]", at + (6, -8), (392, 250)); note(ax[5], "beam", beam + (-6, -6), (165, 150))
    ax[5].set_title("6. Tilt that brings the pole onto the beam\nalpha %+.2f ± %.2f°, beta %+.2f ± %.2f°" % (d[0], s[0], d[1], s[1]))

    for k in (0, 1, 2, 3, 5): ax[k].set_xlim(85, 430); ax[k].set_ylim(428, 83); ax[k].set_xticks([]); ax[k].set_yticks([])
    for a in ax: a.title.set_fontsize(18)
    plt.subplots_adjust(left=.02, right=.98, bottom=.06, top=.93, hspace=.2, wspace=.1)
    plt.savefig(os.path.join(HERE, "result.png"), dpi=80)


if __name__ == "__main__":
    main()
