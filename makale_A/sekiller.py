"""Makale A şekilleri ve metindeki sayılar.

Kullanım: python makale_A/sekiller.py <tsv_klasörü> <kinetik_cikti>
Girdi: ayna/sonuclar/*.csv, <tsv>/compounds.tsv, <kinetik_cikti>/kinetik_ee.csv (O, S1, S2),
<kinetik_cikti>/M/kinetik_ee.csv (M). Çıktı: makale_A/sekiller/sekil{1..4}.{png,pdf}, sayilar.txt
"""
import csv
import math
import sys
from collections import Counter
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

KOK = Path(__file__).resolve().parent
SONUC = KOK.parent / "ayna" / "sonuclar"
CIKTI = KOK / "sekiller"
sys.path.insert(0, str(KOK.parent / "ayna"))

# Varsayılan doğrulanmış palet (dataviz, açık mod), sabit sırada
MAVI, TURUNCU, CAMGOBEGI, SARI = "#257de0", "#f47230", "#00b894", "#f2a600"
METIN, IKINCIL, IZGARA = "#191919", "#666666", "#e6e6e6"
RT_500 = 8.314462618 * 500 / 4184  # kcal/mol
ON_KAT_500 = RT_500 * math.log(10)  # 10 kat hız farkı, 500 K

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8.5, "axes.titlesize": 9,
    "axes.edgecolor": IKINCIL, "axes.labelcolor": METIN, "xtick.color": IKINCIL,
    "ytick.color": IKINCIL, "text.color": METIN, "axes.spines.top": False,
    "axes.spines.right": False, "axes.grid": True, "grid.color": IZGARA, "grid.linewidth": 0.6,
    "axes.axisbelow": True, "lines.linewidth": 2, "legend.frameon": False, "savefig.dpi": 300,
})
SAYI = []


def kaydet(fig, ad):
    CIKTI.mkdir(exist_ok=True)
    for uz in ("png", "pdf"):
        fig.savefig(CIKTI / f"{ad}.{uz}", bbox_inches="tight")
    plt.close(fig)


def oku(f):
    with open(f, encoding="utf-8") as h:
        return list(csv.DictReader(h, delimiter="\t" if str(f).endswith(".tsv") else ","))


def yuzdelik(x):
    x = np.asarray(x, float)
    return f"median {np.median(x):.2f}, P90 {np.quantile(x, .9):.2f}, max {x.max():.2f}"


def sekil1(tsv):
    """(a) eşi eksik kiral bileşik oranı, karbon sayısına göre; (b) en düşük aktivasyon enerjisi farkı."""
    from rdkit import Chem, RDLogger
    from ayna_denetimi import aynala, kanonik
    RDLogger.DisableLog("rdApp.*")
    kan, karbon = {}, {}
    for b in oku(Path(tsv) / "compounds.tsv"):
        m = Chem.MolFromSmiles(b["smiles"])
        if m is None:
            continue
        a = aynala(m)
        k = kanonik(m)
        kan[k] = kanonik(a) if a else k
        karbon[k] = sum(x.GetSymbol() == "C" for x in m.GetAtoms())
    kiral = [k for k in kan if kan[k] != k]
    eksik = [k for k in kiral if kan[k] not in kan]
    top, yok = Counter(karbon[k] for k in kiral), Counter(karbon[k] for k in eksik)
    SAYI.append(f"compounds {len(kan)}, chiral {len(kiral)}, mirror missing {len(eksik)} "
                f"({100*len(eksik)/len(kiral):.1f}%)")
    cs = [c for c in sorted(top) if top[c] >= 5]
    oran = [100 * yok[c] / top[c] for c in cs]
    SAYI.append("missing by C count: " + ", ".join(f"C{c} {o:.1f}% (n={top[c]})" for c, o in zip(cs, oran)))

    bar = oku(SONUC / "bariyer_farki.csv")
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.0, 2.6), gridspec_kw={"width_ratios": [1, 1.4]})
    a1.bar([f"C{c}" for c in cs], oran, color=MAVI, width=0.6)
    for i, o in enumerate(oran):
        a1.text(i, o + 1.5, f"{o:.0f}", ha="center", va="bottom", fontsize=7.5, color=METIN)
    a1.set_ylabel("chiral compounds without\nmirror image in network (%)")
    a1.set_ylim(0, 100)
    a1.grid(axis="x", visible=False)
    a1.set_title("a", loc="left", fontweight="bold")

    kutu = np.logspace(-3, 2, 41)
    for tur, renk, ad in (("ML", MAVI, "MD-ET"), ("PBE0", TURUNCU, "PBE0")):
        d = np.abs([float(r["en_dusuk_bariyer_farki_kcal"]) for r in bar if r["tur"] == tur])
        d = np.maximum(d, 1.01e-3)
        a2.hist(d, bins=kutu, histtype="step", color=renk, linewidth=2, label=f"{ad} (n = {len(d)})")
        SAYI.append(f"lowest-barrier |diff| {ad}: n={len(d)}, {yuzdelik(d)}, "
                    f">{ON_KAT_500:.2f} kcal/mol: {100*np.mean(d > ON_KAT_500):.1f}%, "
                    f">1 kcal/mol: {100*np.mean(d > 1):.1f}%")
        a2.plot(np.median(d), 0, marker="v", markersize=7, color=renk, clip_on=False, zorder=5)
    a2.axvline(ON_KAT_500, color=IKINCIL, linestyle="--", linewidth=1)
    a2.set_ylim(0, a2.get_ylim()[1] * 1.3)
    a2.text(ON_KAT_500 * 1.1, a2.get_ylim()[1] * 0.97, "10× rate at 500 K", va="top", fontsize=7.5,
            color=IKINCIL)
    a2.set_xscale("log")
    a2.set_xlabel("|difference in ΔE‡| between mirror-related reactions (kcal/mol)")
    a2.set_ylabel("reaction pairs (triangles: medians)")
    a2.legend(loc="upper left", fontsize=7.5, bbox_to_anchor=(0, 0.88))
    a2.set_title("b", loc="left", fontweight="bold")
    fig.tight_layout()
    kaydet(fig, "sekil1")


def sekil2():
    """Ayna TS eşleşmesi: RMSD dilimine göre ML ve PBE0 enerji farkı."""
    ts = oku(SONUC / "ts_eslesme.csv")
    r = np.array([float(x["rmsd_A"]) if x["rmsd_A"] else np.nan for x in ts])
    SAYI.append(f"TS sides: {len(ts)}; mirror TS found (RMSD<0.1 Å): {100*np.mean(r < 0.1):.1f}%, "
                f"<0.01 Å: {100*np.mean(r < 0.01):.1f}%, <1 Å: {100*np.mean(r < 1):.1f}%, "
                f"no graph match: {100*np.mean(np.isnan(r)):.1f}%")
    sinir = [0.001, 0.01, 0.03, 0.1, 0.3, 1.0]
    etiket = [f"{a:g}–{b:g}" for a, b in zip(sinir[:-1], sinir[1:])]
    fig, ax = plt.subplots(figsize=(3.8, 3.0))
    x = np.arange(len(etiket))
    ax.axvline(2.5, color=IKINCIL, linestyle="--", linewidth=1)  # 0,1 Å = eşleşme eşiği
    ax.text(2.55, 0.97, "0.1 Å matching\ncutoff", transform=ax.get_xaxis_transform(), va="top",
            fontsize=7, color=IKINCIL)
    for kol, renk, ad, kay in (("ml_ts_enerji_farki_kcal", MAVI, "MD-ET", -0.1),
                               ("pbe0_ts_enerji_farki_kcal", TURUNCU, "PBE0", 0.1)):
        e = np.array([abs(float(x[kol])) if x[kol] else np.nan for x in ts])
        med, alt, ust, n = [], [], [], []
        for a, b in zip(sinir[:-1], sinir[1:]):
            s = (r >= a) & (r < b) & ~np.isnan(e)
            med.append(np.median(e[s])); alt.append(np.quantile(e[s], .25)); ust.append(np.quantile(e[s], .75))
            n.append(s.sum())
        med, alt, ust = map(np.array, (med, alt, ust))
        ax.errorbar(x + kay, med, yerr=[med - alt, ust - med], color=renk, marker="o", markersize=5,
                    linewidth=2, capsize=0, elinewidth=1, label=ad)
        SAYI.append(f"{ad} |ΔE_TS| median by RMSD bin: " +
                    ", ".join(f"[{l}) {m:.3f} (n={k})" for l, m, k in zip(etiket, med, n)))
    ax.set_yscale("log")
    nler = [int(((r >= a) & (r < b)).sum()) for a, b in zip(sinir[:-1], sinir[1:])]
    ax.set_xticks(x, [f"{e}\nn={k:,}" for e, k in zip(etiket, nler)], fontsize=7)
    ax.set_xlabel("RMSD to mirrored partner TS (Å)")
    ax.set_ylabel("|E(TS) − E(mirror TS)| (kcal/mol)")
    ax.legend(loc="upper left", fontsize=7.5)
    fig.tight_layout()
    kaydet(fig, "sekil2")


def sekil3(kin):
    """Rasemik başlangıçtan ee'nin zamanla gelişimi, dört senaryo."""
    satir = oku(Path(kin) / "kinetik_ee.csv")
    fm = Path(kin) / "M" / "kinetik_ee.csv"
    if fm.exists():
        satir += oku(fm)
    sen = [("O", MAVI, "O: data as is"), ("M", SARI, "M: missing mirrors added"),
           ("S1", TURUNCU, "S1: barriers symmetrised"), ("S2", CAMGOBEGI, "S2: both")]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.0, 2.7))
    for ad, renk, et in sen:
        s = [x for x in satir if x["senaryo"] == ad]
        if not s:
            continue
        t = np.array([float(x["t_s"]) for x in s])
        g10 = np.array([100 * float(x["oran_gt_10yuzde"]) for x in s])
        w = np.maximum([float(x["ee_agirlikli"]) for x in s], 1e-18)
        ls = "--" if ad == "S1" else "-"
        a1.plot(t, g10, color=renk, label=et, linestyle=ls)
        a2.plot(t, w, color=renk, label=et, linestyle=ls)
        son = s[-1]
        SAYI.append(f"{ad} t=1e8 s: pairs {son['cift']}, median |ee| {float(son['ee_medyan']):.3f}, "
                    f">10% {100*float(son['oran_gt_10yuzde']):.1f}%, weighted {float(son['ee_agirlikli']):.3g}")
    for a in (a1, a2):
        a.set_xscale("log")
        a.set_xlabel("time (s)")
    a1.set_ylabel("pairs with |ee| > 10% (%)")
    a1.set_ylim(-2, 80)
    a1.set_title("a", loc="left", fontweight="bold")
    a2.set_yscale("log")
    a2.set_ylabel("concentration-weighted |ee|")
    a2.set_title("b", loc="left", fontweight="bold")
    a2.set_ylim(1e-18, 1)
    a2.axhspan(1e-18, 1e-14, color=IZGARA, zorder=0)
    a2.text(2e-6, 2e-16, "round-off level (< 10$^{-14}$)", fontsize=7.5, color=IKINCIL, va="center")
    ins = a2.inset_axes([0.14, 0.34, 0.52, 0.30])  # O, S1, M doğrusal ölçekte ayrışsın
    for ad, renk, et in sen[:3]:
        s_ = [x for x in satir if x["senaryo"] == ad]
        ins.plot([float(x["t_s"]) for x in s_], [float(x["ee_agirlikli"]) for x in s_], color=renk,
                 linewidth=1.5, linestyle="--" if ad == "S1" else "-")
    ins.set_xscale("log"); ins.set_ylim(0, 0.5)
    ins.tick_params(labelsize=6.5, length=2); ins.set_title("linear scale", fontsize=7, pad=2)
    ins.grid(False)
    h, l = a1.get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=4, fontsize=7.5, bbox_to_anchor=(0.5, -0.04))
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    kaydet(fig, "sekil3")


def sekil4():
    """Çift çift |ee|: O'ya karşı S1, ayna eşi olmayan tepkime payına göre."""
    c = oku(SONUC / "cift_ee.csv")
    eo = np.array([float(x["ee_O"]) for x in c]); es = np.array([float(x["ee_S1"]) for x in c])
    em = np.array([float(x["ee_M"]) for x in c])
    ne = np.array([int(x["esli_tepkime"]) for x in c]); na = np.array([int(x["acik_tepkime"]) for x in c])
    ok = ~np.isnan(eo) & ~np.isnan(es)
    d = es - eo
    E = 0.01  # artan_ciftler.py ile aynı eşik
    grup = [("|ee| decreased", ok & (d < -E), MAVI), ("|ee| increased", ok & (d > E), TURUNCU),
            ("unchanged (±0.01)", ok & (np.abs(d) <= E), CAMGOBEGI)]
    fig, ax = plt.subplots(figsize=(3.6, 3.3))
    for et, s, renk in grup:
        pay = np.median(na[s] / np.maximum(ne[s] + na[s], 1))
        ax.scatter(eo[s], es[s], s=7, color=renk, alpha=0.3, linewidths=0,
                   label=f"{et} (n = {s.sum()})")
        SAYI.append(f"S1 vs O {et}: n={s.sum()}, median unmatched share {pay:.2f}, "
                    f"no unmatched reaction {100*np.mean(na[s] == 0):.1f}%, no matched {100*np.mean(ne[s] == 0):.1f}%, "
                    f"median |ee_O| {np.median(eo[s]):.3f}, median |ee_S1| {np.median(es[s]):.3f}")
    ax.plot([0, 1], [0, 1], color=IKINCIL, linewidth=1, linestyle="--")
    ax.set_xlabel("|ee| in O (data as distributed)")
    ax.set_ylabel("|ee| in S1 (rate records copied)")
    ax.set_xlim(-0.02, 1.02); ax.set_ylim(-0.02, 1.02)
    ax.set_aspect("equal")
    ax.legend(loc="upper left", fontsize=7, markerscale=1.8, handletextpad=0.2)
    fig.tight_layout()
    kaydet(fig, "sekil4")
    okm = ok & ~np.isnan(em)
    if okm.any():
        SAYI.append(f"common O/S1/M pairs {okm.sum()}: median |ee| O {np.median(eo[okm]):.3f}, "
                    f"S1 {np.median(es[okm]):.3f}, M {np.median(em[okm]):.3f}; "
                    f">10%: O {100*np.mean(eo[okm] > .1):.1f}%, S1 {100*np.mean(es[okm] > .1):.1f}%, "
                    f"M {100*np.mean(em[okm] > .1):.1f}%")
        for et, s, _ in grup:
            s = s & okm
            SAYI.append(f"  {et}: median |ee_M| {np.median(em[s]):.3f} (O {np.median(eo[s]):.3f}, "
                        f"S1 {np.median(es[s]):.3f})")


if __name__ == "__main__":
    tsv, kin = sys.argv[1], sys.argv[2]
    sekil1(tsv)
    sekil2()
    sekil3(kin)
    if (SONUC / "cift_ee.csv").exists():
        sekil4()
    (KOK / "sayilar.txt").write_text("\n".join(SAYI) + "\n", encoding="utf-8")
    print("\n".join(SAYI))
