"""J. Comput. Chem. grafik özeti: 5 x 5 cm kare, tek parça görsel."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon

MAVI, TURUNCU, GRI, METIN = "#257de0", "#f47230", "#8a8a8a", "#191919"
fig = plt.figure(figsize=(5 / 2.54, 5 / 2.54))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 5); ax.set_ylim(0, 5); ax.axis("off")


def satir(y, sol, sag, yazi):
    """İki enantiyomer, ortada ayna; kuyu derinliği = enerji."""
    ax.plot([2.5, 2.5], [y - 0.75, y + 1.0], color=GRI, lw=0.8, ls="--")
    for x, d, c, e in ((1.35, 1, MAVI, sol), (3.65, -1, TURUNCU, sag)):
        ax.add_patch(Polygon([[x - d*.35, y + e], [x + d*.35, y + e], [x - d*.35, y + e + .7]], color=c, lw=0))
        ax.plot([x - .6, x + .6], [y + e - .12] * 2, color=METIN, lw=1.4)
    ax.text(2.5, y - 1.0, yazi, ha="center", va="center", fontsize=6.5, color=METIN)


satir(3.55, 0.25, -0.45, "unequal energies: false excess")
satir(1.25, -0.1, -0.1, "shared energies: racemic")
D = Path(__file__).resolve().parent / "sekiller"
for uz in ("png", "pdf"):
    fig.savefig(D / f"v2_toc.{uz}", dpi=600)
