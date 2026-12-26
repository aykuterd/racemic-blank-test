"""Ana ve duyarlılık koşularının özeti; bootstrap aralıkları (S4) ve rasemat toplamı (S2).

Kullanım: python ayna/duyarlilik_ozet.py <tsv> <reaction-atlas deposu> <kinetik_cikti>
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))


def olc(a, b):
    top = a + b
    ok = top > 1e-12
    return ok, np.abs(a - b)[ok] / top[ok], float(np.abs(a - b)[ok].sum() / top[ok].sum())


def aralik(ee, rng, n=2000):
    """Çift düzeyinde %95 bootstrap: medyan ve >%10 oranı (çiftler bağımsız değil; alt sınır)."""
    s = ee[rng.integers(0, len(ee), (n, len(ee)))]
    return np.quantile(np.median(s, 1), [.025, .975]), 100 * np.quantile((s > .1).mean(1), [.025, .975])


def main(tsv, depo, cikti):
    sys.path.insert(0, depo)
    import kinetik as K
    from loguru import logger
    logger.remove()
    cikti = Path(cikti)
    en_iyi, elle = K.kayitlar(Path(tsv))
    ham = K.model_kur(en_iyi, elle).smiles_list
    tam = K.model_kur(K.simetrize(en_iyi, ekle=True)[0], elle).smiles_list
    idx = {s: i for i, s in enumerate(tam)}
    cift = sorted({tuple(sorted((s, K.ayna_smi(s)))) for s in idx
                   if K.ayna_smi(s) != s and K.ayna_smi(s) in idx})
    p = np.array([idx[a] for a, _ in cift]); q = np.array([idx[b] for _, b in cift])

    dosyalar = [("ana", f.stem[8:], f) for f in sorted(cikti.glob("kinetik_*.npz"))]
    dosyalar += [("ana", ad, cikti / f"{ad}/kinetik_{ad}.npz") for ad in ("M", "E", "EM")]
    dosyalar += [(f.parts[-3], f.parts[-2], f) for f in sorted(cikti.glob("duyarlilik/*/*/kinetik_*.npz"))]
    rng = np.random.default_rng(0)
    son, hepsi = {}, {}
    print("ayar;senaryo;t_s;çift;medyan;>%10;ağırlıklı | ortak envanter: çift;medyan;>%10  (ana: %95 aralık)")
    for ayar, ad, f in dosyalar:
        d = np.load(f)
        liste = tam if ad.startswith(("S2", "M", "EM")) else ham
        y = np.zeros((len(d["t"]), len(tam)))
        if ayar != "tohum":
            # eklenen türler tepkimesiz: başlangıç derişiminde sabit (tohumda 0; tohumların hepsi ağda)
            y[:] = K.baslangic(tam, "rastgele" if ayar == "rastgele" else "esit",
                               1e-4 if ayar == "yuk_1e-4" else 1e-3)
        y[:, [idx[s] for s in liste]] = np.maximum(d["y"], 0)
        for hedef in (1e7, 1e8):
            j = np.flatnonzero(np.isclose(d["t"], hedef))
            if not len(j):
                continue
            yy = y[j[0]]
            # kendi envanteri: iki üyesi de modelde olan çiftler (makale Tablo 1)
            var = set(liste)
            m = np.array([a in var and b in var for a, b in cift])
            ok, ee, w = olc(yy[p[m]], yy[q[m]])
            ok2, ee2, _ = olc(yy[p], yy[q])
            hepsi[(ayar, ad, hedef)] = (yy[p], yy[q])
            ek = ""
            if ayar == "ana":
                (ml, mu), (fl, fu) = aralik(ee2, rng)
                ek = f"  [{ml:.3f}-{mu:.3f}] [%{fl:.1f}-{fu:.1f}]"
                if hedef == 1e8:
                    son[ad] = yy
            print(f"{ayar};{ad};{hedef:.0e};{ok.sum()};{np.median(ee):.3f};{100*np.mean(ee > .1):.1f};{w:.3g}"
                  f" | {ok2.sum()};{np.median(ee2):.3f};{100*np.mean(ee2 > .1):.1f}{ek}")

    # dört senaryonun hepsinde ölçülebilen ortak çiftler (makale §3.4 karşılaştırması)
    for ayar in ("ana", "T400", "T600", "siki_tol", "yuk_1e-4", "rastgele"):
        for hedef in (1e7, 1e8):
            k = [(ad, hepsi.get((ayar, ad, hedef))) for ad in ("O", "S1", "M", "S2")]
            if any(v is None for _, v in k):
                continue
            ok = np.logical_and.reduce([(a + b) > 1e-12 for _, (a, b) in k])
            def hucre(e):
                if ayar != "ana" or len(e) < 2 or not e.any():
                    return ""
                (ml, mu), (fl, fu) = aralik(e, rng)
                return f" [{ml:.3f}-{mu:.3f}] [%{fl:.1f}-{fu:.1f}]"
            print(f"ORTAK {ayar} {hedef:.0e} n={ok.sum()}: " + "  ".join(
                f"{ad} med {np.median(e):.3f} >10% {100*np.mean(e > .1):.1f}{hucre(e)}"
                for ad, (a, b) in k for e in [np.abs(a - b)[ok] / (a + b)[ok]]))

    # altı durumun hepsinde ölçülebilen çiftler (E ve EM yalnız 400, 500, 600 K'de koşuldu)
    for ayar in ("ana", "T400", "T600"):
        k = [(ad, hepsi.get((ayar, ad, 1e8))) for ad in ("O", "S1", "E", "M", "S2", "EM")]
        if any(v is None for _, v in k):
            print(f"ORTAK6 {ayar}: eksik koşu {[ad for ad, v in k if v is None]}")
            continue
        ok = np.logical_and.reduce([(a + b) > 1e-12 for _, (a, b) in k])
        print(f"ORTAK6 {ayar} n={ok.sum()}: " + "  ".join(
            f"{ad} med {np.median(e):.3f} >10% {100*np.mean(e > .1):.1f} ağırlıklı {w:.3g} enb {e.max():.1e}"
            + ("" if not e.max() > 1e-3 else " [%{:.1f}-{:.1f}]".format(*aralik(e, rng)[1]))
            for ad, (a, b) in k for _, e, w in [olc(a[ok], b[ok])]))

    # S2 (hakem maddesi): rasemat toplamları (R + S), yalnız O'da da bulunan çiftler/türler
    var = np.array([s in set(ham) for s in tam])
    m = var[p] & var[q]
    ciftli = set(p) | set(q)
    akiral = np.array([i for i in range(len(tam)) if i not in ciftli and var[i]])
    for ad_, a, b in (("rasemat toplamı", (son["O"][p] + son["O"][q])[m], (son["S2"][p] + son["S2"][q])[m]),
                      ("akiral tür", son["O"][akiral], son["S2"][akiral])):
        ok = (a > 1e-12) | (b > 1e-12)
        r = np.abs(np.log10(np.maximum(a[ok], 1e-30) / np.maximum(b[ok], 1e-30)))
        print(f"{ad_} O/S2: n={ok.sum()}  |log10 oran| medyan {np.median(r):.2f}  "
              f">2 kat %{100*np.mean(r > np.log10(2)):.1f}  >10 kat %{100*np.mean(r > 1):.1f}")
    from rdkit import Chem
    duz = [Chem.MolToSmiles(mm, isomericSmiles=False) if (mm := Chem.MolFromSmiles(t)) else t for t in tam]
    for ad_, s in (("glikolaldehit", "O=CCO"), ("dihidroksiaseton", "O=C(CO)CO"), ("gliseraldehit", "O=CC(O)CO"),
                   ("tetrulozlar (eritruloz)", "O=C(CO)C(O)CO"), ("aldotetrozlar", "O=CC(O)C(O)CO")):
        s = Chem.CanonSmiles(s)
        es = [i for i, t in enumerate(duz) if t == s and var[i]]
        print(f"  {ad_:24s} O {son['O'][es].sum():.3e}  S2 {son['S2'][es].sum():.3e}  ({len(es)} izomer)")


if __name__ == "__main__":
    main(*sys.argv[1:4])
