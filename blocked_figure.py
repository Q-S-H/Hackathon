"""Draw result_blocked.png: how align_blocked.py finds the pole of the blocked UNKNOWN,
and how its poles compare with those of align.py.

Run after align.py and align_blocked.py:  python3 blocked_figure.py
"""
import os, re
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import align_blocked as A

HERE = A.HERE
UNKNOWN = "23.32.22"                                  # the blocked UNKNOWN
PARTNER = {"22.42.59": "22.44.39", "23.02.05": "22.53.32", "23.29.09": "23.30.01", "23.32.22": "23.33.54"}   # blocked: clear pattern at the same tilt


def cleaned(picture):
    """The picture as the comparison sees it: background removed in disc and ring; everything else is not used."""
    out = np.full(A.u.shape, np.nan)
    for area, keep in A.ZONES:
        blur = lambda a, s: A.gaussian_filter(a * area, s) / np.maximum(A.gaussian_filter(area.astype(float), s), 1e-3)
        detail = blur(np.log(picture), 1) - blur(np.log(picture), 9)
        out[keep] = (detail / (np.sqrt(blur(detail ** 2, 14)) + 0.03))[keep]
    return out


def read(name, pattern):
    """{recording time: numbers} from the lines of a result file."""
    out = {}
    for line in open(os.path.join(HERE, name)):
        m = re.match(r"(\d\d\.\d\d\.\d\d)" + pattern, line)
        if m: out[m[1]] = tuple(float(x) for x in m.groups()[1:])
    return out


def main():
    z = np.load(os.path.join(HERE, "found.npz"))
    names = list(z["names"]); k = names.index(UNKNOWN); pole = z["pole"][k]
    A.start(os.path.join(HERE, "simulation.npy"))
    image = A.load_centre(os.path.join(A.DATA, "Unknown", UNKNOWN + " FluCam UNKNOWN.emi"))
    simulated = A.view(np.round(pole).astype(int))

    fig, ax = plt.subplots(1, 4, figsize=(21, 6))
    grey = plt.get_cmap("gray").copy(); grey.set_bad("#d9d9d9")

    # 1 and 2: the blocked image and the best simulated view
    titles = ("1. Blocked UNKNOWN, cleaned\n(all that is visible)",
              "2. Best of %s simulated views\nmatch %.2f, next best %.2f" % (format(len(z["poles"]), ","), z["score"][k], z["next"][k]))
    for a, picture, title in zip(ax, (image, simulated), titles):
        a.imshow(cleaned(picture), cmap=grey, vmin=-2, vmax=2.5); a.axis("off"); a.set_title(title)

    # 3: the match for every pole position that was tried
    P = z["poles"]; match = np.full((151, 151), np.nan); match[(P[:, 1] + 150) // 2, (P[:, 0] + 150) // 2] = z["maps"][k]
    shown = ax[2].imshow(match, cmap="Blues", vmin=0, extent=(-151, 151, 151, -151))
    ax[2].plot(*pole, "o", mfc="none", mec="#eb6834", ms=22, mew=3); ax[2].plot(0, 0, "+", color="#444444", ms=14, mew=2)
    ax[2].set_title("3. Match for every pole position\n(+ beam, circle = pole found)"); ax[2].set_xlabel("px from the beam")
    plt.colorbar(shown, ax=ax[2], shrink=0.75)

    # 4: poles from the centre only against poles from the full pattern (align.py)
    full = read("result.txt", r".*pole \( *([+-]\d+), *([+-]\d+)\)")
    full.update({blocked: full[clear] for blocked, clear in PARTNER.items()})
    for name, p in zip(names, z["pole"]):
        ax[3].plot(*full[name], "o", mfc="none", mec="#888888", ms=15, mew=1.5)
        ax[3].plot(*p, "o", color="#eb6834" if name in (UNKNOWN, PARTNER[UNKNOWN]) else "#257de0", ms=6)
    ax[3].plot([], [], "o", mfc="none", mec="#888888", ms=12, label="full pattern (align.py)")
    ax[3].plot([], [], "o", color="#257de0", label="centre only, known")
    ax[3].plot([], [], "o", color="#eb6834", label="centre only, UNKNOWN")
    ax[3].set_xlim(-150, 150); ax[3].set_ylim(150, -150); ax[3].set_aspect("equal"); ax[3].grid(color="#e7e7e7")
    ax[3].legend(fontsize=10, loc="lower left"); ax[3].set_xlabel("px from the beam")
    ax[3].set_title("4. Pole positions: centre only\nagainst full pattern")

    for a in ax: a.title.set_fontsize(14)
    plt.tight_layout(); plt.savefig(os.path.join(HERE, "result_blocked.png"), dpi=90)

    # the two methods in degrees, on the known clear patterns
    tilt = r".*alpha ([+-][\d.]+).*?beta ([+-][\d.]+)"
    full, centre = read("result.txt", tilt), read("result_blocked.txt", tilt)
    known = [q for q in full if q != PARTNER[UNKNOWN]]
    d = np.array([np.subtract(centre[q], full[q]) for q in known])
    print("%d known clear patterns, centre only against full pattern: alpha rms %.2f, largest %.2f deg; beta rms %.2f, largest %.2f deg"
          % (len(d), np.sqrt((d[:, 0] ** 2).mean()), abs(d[:, 0]).max(), np.sqrt((d[:, 1] ** 2).mean()), abs(d[:, 1]).max()))
    print("blocked UNKNOWN, centre only: alpha %+.2f  beta %+.2f;  clear UNKNOWN, full pattern: alpha %+.2f  beta %+.2f"
          % (*centre[UNKNOWN], *full[PARTNER[UNKNOWN]]))


if __name__ == "__main__":
    main()
