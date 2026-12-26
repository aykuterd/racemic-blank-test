"""J. Comput. Chem. grafik özeti: 5 x 5 cm kare, tek parça görsel."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon

MAVI, TURUNCU, GRI, METIN = "#257de0", "#f47230", "#8a8a8a", "#191919"
fig = plt.figure(figsize=(5 / 2.54, 5 / 2.54))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 5); ax.set_ylim(0, 5); ax.axis("off")


def el(x, y, yon, renk, dolu=True):
    """Bir enantiyomer: sağa ya da sola bakan üçgen; dolu değilse ağda yok."""
    ax.add_patch(Polygon([[x - yon*.32, y], [x + yon*.32, y], [x - yon*.32, y + .62]], facecolor=renk if dolu else "none",
                         edgecolor=renk, lw=0.8, ls="-" if dolu else (0, (2, 1.5))))


def panel(y, yazi, enerji, tam):
    """Solda R, sağda S; yükseklik = enerji; ok = tepkime. Üstte bir ayna tepkimesi eksik."""
    ax.plot([2.5, 2.5], [y - .35, y + 1.45], color=GRI, lw=0.8, ls="--")
    for x, d, c, e, var in ((1.75, 1, MAVI, enerji[0], True), (3.25, -1, TURUNCU, enerji[1], tam)):
        el(x, y + e, d, c)
        ax.plot([x - .5, x + .5], [y + e - .1] * 2, color=METIN, lw=1.3)
        u = x - d * 1.3
        ax.annotate("", (u + d * .1, y + .3), (x - d * .5, y + .3),
                    arrowprops=dict(arrowstyle="->", color=c if var else GRI, lw=1.1, ls="-" if var else (0, (2, 2))))
        if not var:
            ax.text((u + x - d * .4) / 2, y + .3, "×", color=METIN, fontsize=9, ha="center", va="center")
    ax.text(2.5, y - .62, yazi, ha="center", va="center", fontsize=6.3, color=METIN, linespacing=1.15)


panel(3.3, "missing mirror reaction,\nunequal energies: false excess", (.35, -.05), False)
panel(0.95, "mirrors added,\nshared energies: racemic", (.1, .1), True)
D = Path(__file__).resolve().parent / "sekiller"
for uz in ("png", "pdf"):
    fig.savefig(D / f"v2_toc.{uz}", dpi=600)
