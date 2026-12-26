"""Altı durumu ortak, aynaca tam tür listesinde karşılaştırır (Stanford hakem önerisi).

Kullanım: python ayna/ortak_envanter.py <tsv> <reaction-atlas deposu> <kinetik_cikti>

M ve S2 aynaca tam tür listesine (O'da eksik enantiyomerler eklenmiş) sahip. O ve S1'e aynı
türler tepkimesiz eklenirse 1 mM'de sabit kalırlar ve öbür türlerin yörüngesi değişmez
(eklenen tür hiçbir tepkimeye girmez). Böylece bütün durumlar aynı tür listesi, aynı başlangıç
(her tür 1 mM) ve aynı çift listesi üzerinde, yeni kinetik koşu olmadan karşılaştırılır.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from rdkit import RDLogger  # noqa: E402

RDLogger.DisableLog("rdApp.*")


DORT = ("O", "S1", "M", "S2")   # makalenin ilk sürümündeki durumlar
DURUM = DORT + ("E", "EM")      # E, EM: enerji temelli simetrize (kinetik.enerji_simetrize)


def main(tsv, depo, cikti):
    sys.path.insert(0, depo)
    import kinetik as K
    en_iyi, elle = K.kayitlar(Path(tsv))
    tam = K.model_kur(K.simetrize(en_iyi, ekle=True)[0], elle).smiles_list
    idx = {s: i for i, s in enumerate(tam)}
    cift = sorted({tuple(sorted((s, K.ayna_smi(s)))) for s in idx
                   if K.ayna_smi(s) != s and K.ayna_smi(s) in idx})
    p = np.array([idx[a] for a, _ in cift]); q = np.array([idx[b] for _, b in cift])
    print(f"ortak tür listesi {len(tam):,}, çift {len(cift):,}")

    yol = {"O": "kinetik_O.npz", "S1": "kinetik_S1.npz", "M": "M/kinetik_M.npz", "S2": "kinetik_S2.npz",
           "E": "E/kinetik_E.npz", "EM": "EM/kinetik_EM.npz"}
    smi = {"O": K.model_kur(en_iyi, elle).smiles_list}
    smi["S1"] = smi["E"] = smi["O"]
    smi["M"] = smi["S2"] = smi["EM"] = tam
    Y = {}
    for ad, f in yol.items():
        d = np.load(Path(cikti) / f)
        assert d["t"][-1] >= 1e8 * 0.999, ad
        y = np.full((len(d["t"]), len(tam)), 1e-3)   # eklenen türler tepkimesiz: 1 mM sabit
        j = np.array([idx[s] for s in smi[ad]])
        y[:, j] = np.maximum(d["y"], 0)
        Y[ad] = (d["t"], y)

    print("senaryo    t(s)   ölçülen çift  medyan|ee|  >%10    ağırlıklı|ee|")
    for ad in DURUM:
        t, y = Y[ad]
        for j in (len(t) - 1,):
            a, b = y[j, p], y[j, q]
            top = a + b; ok = top > 1e-12
            ee = np.abs(a - b)[ok] / top[ok]
            print(f"{ad:7s} {t[j]:8.0e} {ok.sum():10,d} {np.median(ee):10.3f} {100*np.mean(ee > .1):6.1f}"
                  f"  {np.abs(a - b)[ok].sum() / top[ok].sum():.3g}")
    # ölçülebilen ortak çiftler: ilk dört durumda, sonra altısında (aşağıdaki kırılım altısıyla)
    ok = np.ones(len(cift), bool)
    for ad in DORT:
        t, y = Y[ad]; ok &= (y[-1, p] + y[-1, q]) > 1e-12
    print(f"ilk dördünde ölçülen {ok.sum():,} çift")
    for ad in ("E", "EM"):
        t, y = Y[ad]; ok &= (y[-1, p] + y[-1, q]) > 1e-12
    print(f"altısında da ölçülen {ok.sum():,} çift:")
    for ad in DURUM:
        t, y = Y[ad]; a, b = y[-1, p][ok], y[-1, q][ok]
        ee = np.abs(a - b) / (a + b)
        print(f"  {ad:3s} medyan {np.median(ee):.3f}  >%10 %{100*np.mean(ee > .1):.1f}  "
              f"ağırlıklı {np.abs(a - b).sum() / (a + b).sum():.3g}")
    # O'da eksik olan enantiyomerin dahil olduğu çiftler ile O'da tam olan çiftler ayrı
    o_var = set(smi["O"])
    tam_o = np.array([a in o_var and b in o_var for a, b in cift])
    for etiket, m in (("O'da iki eşi de olan", tam_o & ok), ("O'da bir eşi eksik", ~tam_o & ok)):
        print(f"{etiket} ({m.sum():,} çift):")
        for ad in DURUM:
            t, y = Y[ad]; a, b = y[-1, p][m], y[-1, q][m]
            ee = np.abs(a - b) / (a + b)
            print(f"  {ad:3s} medyan {np.median(ee):.3f}  >%10 %{100*np.mean(ee > .1):.1f}")


if __name__ == "__main__":
    main(*sys.argv[1:4])
