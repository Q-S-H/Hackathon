"""bands.png: the identified bands by name, for an on-axis pattern and the UNKNOWN. Also tests every band on its own."""
import align
from align import *

FAMILY = {"111": "#5aa9ff", "220": "#ff7a45", "004": "#35d39a", "113": "#ffc53d", "224": "#ff7fb0", "331": "#b9a8ff"}
PATTERNS = [("23.30.01 FluCam -267 +183 no haadf.emi", "On-axis pattern (23.30.01)"), (CLEAR, "UNKNOWN (23.33.54)")]


def family(hkl): return {(1, 1, 1): "111", (0, 2, 2): "220", (0, 0, 4): "004", (1, 1, 3): "113", (2, 2, 4): "224", (1, 3, 3): "331"}[tuple(sorted(map(abs, hkl)))]

def match(img, pole, drawing):
    """Match score of one drawing with its pole at a given position."""
    mid = drawing.shape[0] // 2; px, py = BEAM[0] + pole[0], BEAM[1] + pole[1]
    d = drawing[mid - py:mid - py + 512, mid - px:mid - px + 512]; m = img != 0
    return (img * d)[m].sum() / np.sqrt((img[m] ** 2).sum() * (d[m] ** 2).sum())


def main():
    everything = list(align.BANDS); full = draw_bands(172); found = [(load(f), t) for f, t in PATTERNS]; found = [(i, clean(i), find_pole(i, full)[0], t) for i, t in found]
    print("score with all ten bands:", ["%.3f" % match(c, p, full) for _, c, p, _ in found])
    for b in everything:
        align.BANDS = [x for x in everything if x is not b]; without = draw_bands(172); align.BANDS = [b]; alone = draw_bands(172)
        # the same single band turned to 36 other directions: how often is the true direction beaten?
        rank = []
        for _, c, p, _ in found:
            true = match(c, p, alone); other = [match(c, p, draw_bands(172 + a)) for a in range(5, 180, 5)]; rank.append((true, np.mean(np.array(other) < true)))
        print("%-12s half-width %4.1f px  score without it %s   alone %s" % (b[0], band_edges(b[0])[1], ["%.3f" % match(c, p, without) for _, c, p, _ in found], ["%.2f (beats %.0f%% of other directions)" % (t, 100 * r) for t, r in rank]))
    align.BANDS = everything

    fig, ax = plt.subplots(2, 3, figsize=(21, 15.4)); beam = np.array(BEAM); gray = plt.get_cmap("gray").copy(); gray.set_bad("#141414")
    for row, (img, c, pole, title) in zip(ax, found):
        p = beam + pole
        row[0].imshow(np.log(img + 8), cmap="gray", vmin=np.log(10), vmax=np.log(2500)); row[0].set_title("%s: as recorded" % title)
        for a in row[1:]: a.imshow(np.where(radius > 140, np.nan, c), cmap=gray, vmin=-2, vmax=2.5)
        row[1].set_title("Cleaned: bands are the light strips"); row[2].set_title("Bands identified: coloured lines are band edges")
        for hkl, _ in everything:
            t, w = band_edges(hkl); n, along, color = np.array([np.cos(t), np.sin(t)]), np.array([-np.sin(t), np.cos(t)]), FAMILY[family(hkl)]
            s = np.arange(-400, 400.); pts = p + s[:, None] * along; inside = np.hypot(*(pts - beam).T) < 139; s = s[inside]
            for e in (-w, w): row[2].plot(*(p + e * n + s[[0, -1], None] * along).T, color=color, lw=2)
            end = s[0] if abs(s[0]) > abs(s[-1]) else s[-1]
            if abs(abs(s[0]) - abs(s[-1])) < 8: end = s[0] if (s[0] * along)[1] < 0 else s[-1]
            at = p + end * along; out = (at - beam) / np.hypot(*(at - beam)); row[2].text(*(beam + out * 156), band_name(hkl), color="white", fontsize=16, ha="center", va="center")
        for a, k in zip(row, "ABC" if row is ax[0] or row[0] is ax[0][0] else "DEF"): a.text(88, 94, k, color="white", fontsize=24, weight="bold")
        row[2].plot(*p, "o", mfc="none", mec="#ff5d5d", ms=22, mew=3.5); row[2].plot(*beam, "+", color="yellow", ms=18, mew=3)
        for a in row: a.set_facecolor("#141414"); a.set_xlim(82, 434); a.set_ylim(432, 80); a.set_xticks([]); a.set_yticks([]); a.title.set_fontsize(19)
    plt.tight_layout(h_pad=2.5); plt.savefig(os.path.join(HERE, "bands.png"), dpi=85)


if __name__ == "__main__":
    main()
