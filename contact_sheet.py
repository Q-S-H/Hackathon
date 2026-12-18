"""all_results.png: every Kikuchi pattern, input (left) and analysed with align.py (right), side by side."""
import re
from PIL import Image
from matplotlib.lines import Line2D
from matplotlib.legend_handler import HandlerLine2D
from matplotlib.patches import Rectangle
from align import *
from bands_figure import FAMILY, family

TIF = DATA + "/TIF Files Known/"
ONLY_TIF = {"FluCam CCD -077 +288 no haadf.tif": (-0.77, 2.88), "FluCam CCD -791 +329 .tif": (-7.91, 3.29)}     # no EMI exists for these two


def load_tif(path):
    """TIFs are the same counts stretched to 16 bits: background is about 0, so only the scale must be undone."""
    a = np.asarray(Image.open(path)).astype(float)[:512]
    return a / np.diff(np.unique(a)).min()


class OnDark(HandlerLine2D):
    """Key sample on a small dark tile, so each colour looks as it does on the images."""
    def create_artists(self, legend, original, x, y, width, height, fontsize, trans):
        tile = Rectangle((x - 5, y - .75 * height), width + 10, 2.5 * height, facecolor="#141414", edgecolor="none", transform=trans)
        return [tile] + super().create_artists(legend, original, x, y, width, height, fontsize, trans)


def main():
    bands = draw_bands(172)                                     # rotation found by align.py
    alpha = np.array(list(KNOWN.values())); poles = np.array([find_pole(load(f), bands)[0] for f in KNOWN])
    step, _ = np.polyfit(alpha, poles, 1); scale = np.hypot(*step); a_axis = step / scale; b_axis = np.array([a_axis[1], -a_axis[0]])

    # collect the patterns: known ones by time, the two that exist only as TIF, then the UNKNOWNs
    items = []
    for f in sorted(glob.glob(DATA + "/*FluCam*.emi")) + sorted(glob.glob(DATA + "/Unknown/*FluCam*.emi")):
        n = os.path.basename(f)
        if n.endswith((" 00.emi", "no aperture.emi")): continue  # duplicates
        img = load(os.path.relpath(f, DATA)); m = re.search(r"FluCam ?([+-]?\d{3}) ([+-]?\d{3})", n)
        items.append(dict(time=n[:8], img=img, label=tuple(int(v) / 100 for v in m.groups()) if m else None, blocked=img[(radius > 55) & (radius < 62)].mean() < 10))
    unknown = [i for i in items if not i["label"]]
    items = [i for i in items if i["label"]] + [dict(time="TIF only", img=load_tif(TIF + n), label=l, blocked=False) for n, l in ONLY_TIF.items()] + unknown

    # analyse: clear patterns directly, blocked ones through the clear pattern with the same centre
    clear = [i for i in items if not i["blocked"]]
    for i in clear: i["pole"], i["score"], _ = find_pole(i["img"], bands); i["source"] = ""
    for i in items:
        if i["blocked"]:
            c = sorted(((same_centre(i["img"], j["img"]), j["time"], k) for k, j in enumerate(clear)), reverse=True)
            print("blocked", i["time"], "best matches:", [(round(float(s), 2), t) for s, t, _ in c[:3]])
            i["pole"] = clear[c[0][2]]["pole"] + find_shift(i["img"], clear[c[0][2]]["img"]); i["source"] = c[0][1].replace("TIF only", "-0.77° TIF")

    fig = plt.figure(figsize=(30, 46)); beam = np.array(BEAM); gray = plt.get_cmap("gray").copy(); gray.set_bad("#141414")
    grid = fig.add_gridspec(7, 3, hspace=.2, wspace=.06, left=.012, right=.988, top=.942, bottom=.006)
    fig.text(.5, .989, "Every Kikuchi pattern: input (left) and analysed (right)", ha="center", va="center", fontsize=34)
    for k, i in enumerate(items):
        pair = grid[k // 3, k % 3].subgridspec(1, 2, wspace=.02); a, b = fig.add_subplot(pair[0]), fig.add_subplot(pair[1]); p = beam + i["pole"]
        a.imshow(np.log(i["img"] + 8), cmap="gray", vmin=np.log(10), vmax=np.log(2500))
        b.imshow(flatten(np.log(i["img"] + 5)) if i["blocked"] else np.where(radius > 140, np.nan, clean(i["img"])), cmap=gray, vmin=-2, vmax=2.5)
        if not i["blocked"]:
            for hkl, _ in BANDS:
                t, w = band_edges(hkl); n, run = np.array([np.cos(t), np.sin(t)]), np.array([-np.sin(t), np.cos(t)])
                s = np.arange(-400, 400.); s = s[np.hypot(*(p + s[:, None] * run - beam).T) < 139]
                for e in (-w, w): b.plot(*(p + e * n + s[[0, -1], None] * run).T, color=FAMILY[family(hkl)], lw=1.3)
        d = -np.array([i["pole"] @ a_axis, i["pole"] @ b_axis]) / scale; e = np.sqrt((1 / scale) ** 2 + (.03 * d) ** 2 + (2 / scale) ** 2 * i["blocked"])
        b.plot(*p, "o", mfc="none", mec="#ff5d5d", ms=20, mew=3); b.annotate("", beam, p, arrowprops=dict(arrowstyle="->", color="#ff5d5d", lw=3)); b.plot(*beam, "+", color="yellow", ms=20, mew=3)
        what = "UNKNOWN" if not i["label"] else "file name α %+.2f°, β %+.2f°" % i["label"]
        a.set_title("INPUT  %s%s\n%s" % (i["time"], "  (HAADF detector in)" if i["blocked"] else "", what), fontsize=18)
        b.set_title("ANALYSED%s\nΔα %+.2f ± %.2f°,  Δβ %+.2f ± %.2f°" % ("  (pole from %s)" % i["source"] if i["blocked"] else "", d[0], e[0], d[1], e[1]), fontsize=18)
        print("%-9s %s pole %s  alpha %+.2f beta %+.2f  %s" % (i["time"], i["label"], i["pole"], *d, i["source"]))
        for q in (a, b): q.set_facecolor("#141414"); q.set_xlim(95, 420); q.set_ylim(420, 95); q.set_xticks([]); q.set_yticks([])

    marks = [Line2D([], [], marker="+", color="none", mec="yellow", ms=22, mew=3.5, label="beam"), Line2D([], [], marker="o", color="none", mfc="none", mec="#ff5d5d", ms=20, mew=3, label="[110] pole"),
             Line2D([], [], color="#ff5d5d", lw=3, label="pole must move this way")]
    lines = [Line2D([], [], color=c, lw=4, label=("band edges: {%s}" if f == "111" else "{%s}") % f) for f, c in FAMILY.items()]
    fig.legend(handles=marks + lines, loc="center", bbox_to_anchor=(.5, .971), ncol=9, fontsize=20, frameon=False, handler_map={Line2D: OnDark()}, handlelength=2.2, columnspacing=2.2)
    fig.savefig(os.path.join(HERE, "all_results.png"), dpi=70)


if __name__ == "__main__":
    main()
