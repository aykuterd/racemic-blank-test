"""Makale A v2'nin ek sayıları ve şekilleri (kinetik koşu yapmaz, kayıtlı yörüngeleri okur).

Kullanım: python ayna/v2_analiz.py <tsv> <reaction-atlas deposu> <kinetik_cikti>
Çıktı: ekrana sayılar; makale_A/sekiller/v2_sekil3.{png,pdf}, v2_sekil4.{png,pdf}
"""
import math
import sys
from pathlib import Path

import numpy as np

KOK = Path(__file__).resolve().parent
sys.path[:0] = [str(KOK), str(KOK.parent / "makale_A")]
DURUM = ("O", "S1", "E", "M", "S2", "EM")


def dG_artik(kay, sinir=1e10):
    """Sınıra değmeyen tepkimelerde ln(kf/kb) = -dG/kT uydurmasının artıkları (kT)."""
    from scipy import sparse
    from scipy.sparse.linalg import lsqr
    kay = [k for k in kay if max(k[2], k[3]) < sinir * (1 - 1e-9)]
    idx = {}
    sat, sut, deg = [], [], []
    for j, (rc, pc, _, _) in enumerate(kay):
        for c, i in ((rc, -1), (pc, 1)):
            for s, n in c.items():
                sat.append(j); sut.append(idx.setdefault(s, len(idx))); deg.append(i * n)
    A = sparse.csr_matrix((deg, (sat, sut)), shape=(len(kay), len(idx)))
    b = np.array([-math.log(k[2] / k[3]) for k in kay])
    return np.abs(A @ lsqr(A, b, atol=1e-14, btol=1e-14, iter_lim=20000)[0] - b)


def main(tsv, depo, cikti):
    sys.path.insert(0, depo)
    import kinetik as K
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.*")
    cikti = Path(cikti)
    en, elle = K.kayitlar(Path(tsv))
    veri = {"O": en, "S1": K.simetrize(en, ekle=False)[0], "M": K.simetrize(en, ekle=True, enerji=False)[0],
            "S2": K.simetrize(en, ekle=True)[0]}
    for ad in ("E", "EM"):
        veri[ad], say = K.enerji_simetrize(en, Path(tsv), ekle=ad == "EM")
    print("EM sayaçları:", dict(say))
    ham, tam = K.model_kur(en, elle).smiles_list, K.model_kur(veri["S2"], elle).smiles_list
    idx = {s: i for i, s in enumerate(tam)}
    cift = sorted({tuple(sorted((s, K.ayna_smi(s)))) for s in idx if K.ayna_smi(s) != s})
    p = np.array([idx[a] for a, _ in cift]); q = np.array([idx[b] for _, b in cift])
    hs = set(ham); varO = np.array([a in hs and b in hs for a, b in cift])
    Y = {}
    for ad in DURUM:
        f = cikti / f"kinetik_{ad}.npz"
        d = np.load(f if f.exists() else cikti / ad / f"kinetik_{ad}.npz")
        y = np.full((len(d["t"]), len(tam)), 1e-3)
        y[:, [idx[s] for s in (tam if ad in ("M", "S2", "EM") else ham)]] = np.maximum(d["y"], 0)
        Y[ad] = (d["t"], y)

    print("\n== ayrıntılı denge uydurması (sınıra değenler ve elle dengeler dahil değil / elle dahil)")
    art = {}
    for ad in DURUM:
        kay = [(e["rc"], e["pc"], e["kf"], e["kb"]) for e in veri[ad].values()]
        r = art[ad] = dG_artik(kay); r2 = dG_artik(kay + list(elle))
        print(f"{ad:3s} n={len(r):,} medyan {np.median(r):.2e} enb {r.max():.2e} >0.01: {np.sum(r > .01):,} >1: {np.sum(r > 1):,}"
              f" | elle dahil n={len(r2):,} medyan {np.median(r2):.2e} >1: {np.sum(r2 > 1):,}")

    print("\n== kayıtlı her anda ortak çiftlerde >%10 oranı")
    t = Y["O"][0]
    for j, tt in enumerate(t):
        s = {}
        for ad in DURUM:
            assert np.isclose(Y[ad][0][j], tt)
            s[ad] = (Y[ad][1][j, p], Y[ad][1][j, q])
        ok = np.logical_and.reduce([a + b > 1e-12 for a, b in s.values()])
        print(f"{tt:.0e} n={ok.sum()} " + "  ".join(f"{ad} {100*np.mean(np.abs(a-b)[ok]/(a+b)[ok] > .1):.2f}" for ad, (a, b) in s.items()))

    son = {ad: y[-1] for ad, (_, y) in Y.items()}
    ee = {ad: np.where(y[p] + y[q] > 1e-12, np.abs(y[p] - y[q]) / np.maximum(y[p] + y[q], 1e-300), np.nan) for ad, y in son.items()}
    from scipy.stats import spearmanr
    print("\n== E ile S1 (iki enantiyomeri de O'da olan çiftler)")
    ok = varO & ~np.isnan(ee["E"]) & ~np.isnan(ee["S1"]) & ~np.isnan(ee["O"])
    d = np.abs(ee["E"] - ee["S1"])[ok]
    print(f"n={ok.sum()} |fark|<0.01: {100*np.mean(d < .01):.1f}%  Spearman {spearmanr(ee['E'][ok], ee['S1'][ok])[0]:.2f}  "
          f">0.1: {100*np.mean(d > .1):.1f}%")
    okm = ok & ~np.isnan(ee["M"])
    for x in ("S1", "E"):
        a, b = (ee["O"] - ee[x])[okm] > .01, (ee["O"] - ee["M"])[okm] > .01
        print(f"{x}/M n={okm.sum()} ikisi {np.sum(a & b)} yalnız {x} {np.sum(a & ~b)} yalnız M {np.sum(~a & b)} hiçbiri {np.sum(~a & ~b)} "
              f"rho {spearmanr((ee['O']-ee[x])[okm], (ee['O']-ee['M'])[okm])[0]:.2f}")
    print("\n== eşik duyarlılığı (altı durumda da eşik üstü ortak çiftler)")
    for e in (1e-15, 1e-12, 1e-9, 1e-6, 1e-4):
        o = np.logical_and.reduce([y[p] + y[q] > e for y in son.values()])
        print(f"{e:.0e} n={o.sum()} " + "  ".join(f"{ad} {100*np.mean((np.abs(y[p]-y[q])/np.maximum(y[p]+y[q],1e-300))[o] > .1):.1f}" for ad, y in son.items()))
    print("\n== iki enantiyomeri de O'da olan / olmayan, altı durumda ölçülen")
    o6 = np.logical_and.reduce([~np.isnan(v) for v in ee.values()])
    for et, m in (("ikisi de", o6 & varO), ("biri eksik", o6 & ~varO)):
        print(et, m.sum(), "  ".join(f"{ad} {100*np.mean(ee[ad][m] > .1):.1f}" for ad in DURUM))

    print("\n== şekerler: rasemat toplamı (M) / |ee|")
    seker = {"glyceraldehyde": "C([C@H](C=O)O)O", "erythrose": "C([C@H]([C@H](C=O)O)O)O",
             "threose": "C([C@H]([C@@H](C=O)O)O)O", "erythrulose": "C([C@H](C(=O)CO)O)O",
             "glycolaldehyde": "C(C=O)O", "dihydroxyacetone": "C(C(=O)CO)O"}
    for ad, s in seker.items():
        k = K.kanonik(K.Chem.MolFromSmiles(s)); z = K.ayna_smi(k); i, j = idx[k], idx[z]
        print(f"{ad:17s}" + "  ".join(f"{x} {y[i] + (y[j] if i != j else 0):.2e}" + (f"/{abs(y[i]-y[j])/(y[i]+y[j]):.3f}" if i != j else "")
                                      for x, y in son.items()))

    # --- şekiller
    import sekiller as S
    plt = S.plt
    RENK = {"O": S.MAVI, "S1": S.TURUNCU, "E": "#8e5bd0", "M": S.SARI, "S2": S.CAMGOBEGI, "EM": S.METIN}
    AD = {"O": "O: data as is", "S1": "S1: records copied", "E": "E: energies shared", "M": "M: mirrors added",
          "S2": "S2: S1 + M", "EM": "EM: E + M"}
    CIZGI = {"S1": "--", "E": ":", "EM": (0, (3, 2))}
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.0, 2.8))
    for ad in DURUM:
        g, w = [], []
        for y in Y[ad][1]:
            a, b = y[p], y[q]
            if ad in ("O", "S1", "E"):
                a, b = a[varO], b[varO]     # kendi çift kümesi
            o = a + b > 1e-12
            g.append(100 * np.mean(np.abs(a - b)[o] / (a + b)[o] > .1)); w.append(np.abs(a - b)[o].sum() / (a + b)[o].sum())
        m = t > 0
        for ax, v in ((a1, np.array(g)), (a2, np.maximum(w, 1e-18))):
            ax.plot(t[m], v[m], color=RENK[ad], linestyle=CIZGI.get(ad, "-"), linewidth=1.8, label=AD[ad])
        print(f"şekil 3 son nokta {ad}: {g[-1]:.1f}% {w[-1]:.3g}")
    for ax in (a1, a2):
        ax.set_xscale("log"); ax.set_xlabel("time (s)")
    a1.set_ylabel("pairs with |ee| > 10% (%)"); a1.set_ylim(-2, 80); a1.set_title("a", loc="left", fontweight="bold")
    a2.set_yscale("log"); a2.set_ylim(1e-18, 3); a2.set_ylabel("concentration-weighted |ee|")
    a2.set_title("b", loc="left", fontweight="bold")
    a2.axhspan(1e-18, 1e-14, color=S.IZGARA, zorder=0)
    a2.text(2e-6, 2e-15, "round-off level", fontsize=7.5, color=S.IKINCIL, va="center")
    fig.legend(*a1.get_legend_handles_labels(), loc="lower center", ncol=3, fontsize=7.5, bbox_to_anchor=(0.5, -0.06))
    fig.tight_layout(rect=(0, 0.1, 1, 1)); S.kaydet(fig, "v2_sekil3")

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.0, 3.1))
    for ad in ("O", "S2"):
        r = np.sort(art[ad])
        a1.plot(r, 100 * np.arange(1, len(r) + 1) / len(r), color=RENK[ad], linestyle=CIZGI.get(ad, "-"), label=ad)
    a1.set_xscale("log"); a1.set_xlim(1e-5, 1e2); a1.set_ylim(0, 102)
    a1.set_xlabel("detailed-balance residual ($k_\\mathrm{B}T$)"); a1.set_ylabel("reactions at or below (%)")
    a1.axhline(100, color=RENK["EM"], linestyle=CIZGI["EM"], label="EM")
    a1.legend(loc="upper left", fontsize=7.5, bbox_to_anchor=(0.02, 0.92)); a1.set_title("a", loc="left", fontweight="bold")
    x, y = (son[k][p] + son[k][q] for k in ("S2", "EM"))
    o = varO & (x > 1e-12) & (y > 1e-12)
    a2.scatter(x[o], y[o], s=6, color=S.MAVI, alpha=.35, linewidths=0)
    c = np.array([1e-12, 1e-1])
    a2.plot(c, c, color=S.IKINCIL, lw=1, ls="--")
    for k in (10, .1):
        a2.plot(c, c * k, color=S.IKINCIL, lw=.7, ls=":")
    a2.set_xscale("log"); a2.set_yscale("log"); a2.set_xlim(1e-12, 1e-1); a2.set_ylim(1e-12, 1e-1); a2.set_aspect("equal")
    a2.set_xlabel("[R] + [S] in S2 (M)"); a2.set_ylabel("[R] + [S] in EM (M)"); a2.set_title("b", loc="left", fontweight="bold")
    fig.tight_layout(); S.kaydet(fig, "v2_sekil4")
    print("şekil 4b çift:", o.sum())


if __name__ == "__main__":
    main(*sys.argv[1:4])
