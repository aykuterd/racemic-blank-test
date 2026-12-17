"""O -> S1 geçişinde ee'si artan / azalan / değişmeyen enantiyomer çiftlerinin yerel yapısı.

Her çift (R, S) için kinetik modelde R ya da S'ye dokunan tepkimeler sayılır:
  eşli  : aynası da modelde olan tepkime (S1 bunların enerjisini eşitler)
  açık  : aynası modelde olmayan tepkime (yalnız S2/M kapatır)
Gruplar t = 1e8 s'de |ee_S1| - |ee_O| farkına göre, eşik 0,01 (ortak çift kümesi).
Kullanım: python ayna/artan_ciftler.py <tsv> <reaction-atlas deposu> <kinetik_cikti>
Çift başına liste: ayna/sonuclar/cift_ee.csv (M koşusu varsa <kinetik_cikti>/M'den ee_M de).
"""
import sys
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from rdkit import RDLogger  # noqa: E402

RDLogger.DisableLog("rdApp.*")


def main(tsv, depo, cikti):
    sys.path.insert(0, depo)
    import kinetik as K
    en_iyi, elle = K.kayitlar(Path(tsv))
    m = K.model_kur(en_iyi, elle)
    idx = {s: i for i, s in enumerate(m.smiles_list)}
    cif = sorted({tuple(sorted((s, K.ayna_smi(s)))) for s in idx
                  if K.ayna_smi(s) != s and K.ayna_smi(s) in idx})
    # tür -> dokunan tepkimelerin (eşli, açık) sayısı
    esli, acik = np.zeros(len(idx), int), np.zeros(len(idx), int)
    for k, e in en_iyi.items():
        ak, _ = K.aynala_kayit(e)
        if ak == k:
            continue  # kendi aynası (akiral ya da enantiyomerleşme)
        hedef = esli if ak in en_iyi else acik
        for s in set(e["rc"]) | set(e["pc"]):
            hedef[idx[s]] += 1
    p = np.array([idx[a] for a, _ in cif]); q = np.array([idx[b] for _, b in cif])
    ee = {}
    for ad in ("O", "S1"):
        y = np.maximum(np.load(f"{cikti}/kinetik_{ad}.npz")["y"][-1], 0)
        a, b = y[p], y[q]
        ee[ad] = (np.where(a + b > 1e-12, np.abs(a - b) / np.maximum(a + b, 1e-300), np.nan))
    ok = ~np.isnan(ee["O"]) & ~np.isnan(ee["S1"])
    d = ee["S1"] - ee["O"]
    ne, na = esli[p] + esli[q], acik[p] + acik[q]
    pay = na / np.maximum(ne + na, 1)
    E = 0.01  # |ee| farkı eşiği (1 yüzde puanı); altı "değişmeyen"
    gruplar = {"azalan": ok & (d < -E), "artan": ok & (d > E), "değişmeyen": ok & (np.abs(d) <= E)}
    # M (yalnız ayna kapanışı) farklı tür listesiyle kurulur; çiftleri SMILES ile eşle
    eeM = np.full(len(cif), np.nan)
    fM = Path(cikti) / "M" / "kinetik_M.npz"
    if fM.exists() and np.load(fM)["t"][-1] >= 1e8 * 0.999:  # yalnız bitmiş koşu (ara kayıt değil)
        vm, _, _ = K.simetrize(en_iyi, ekle=True, enerji=False)
        mm = K.model_kur(vm, elle)
        im = {s: i for i, s in enumerate(mm.smiles_list)}
        y = np.maximum(np.load(fM)["y"][-1], 0)
        a = np.array([y[im[x]] for x, _ in cif]); b = np.array([y[im[z]] for _, z in cif])
        eeM = np.where(a + b > 1e-12, np.abs(a - b) / np.maximum(a + b, 1e-300), np.nan)
    with open(K.SONUC / "cift_ee.csv", "w", encoding="utf-8") as f:
        f.write("smiles_1,smiles_2,esli_tepkime,acik_tepkime,ee_O,ee_S1,ee_M\n")
        for i, (x, z) in enumerate(cif):
            f.write(f"{x},{z},{ne[i]},{na[i]},{ee['O'][i]:.17g},{ee['S1'][i]:.17g},{eeM[i]:.17g}\n")
    print(f"ortak çift: {ok.sum()}")
    print("grup         çift   açık payı medyan  açık=0 olan  eşli medyan  açık medyan  |ee_O| medyan  |ee_S1| medyan")
    for g, s in gruplar.items():
        print(f"{g:11s} {s.sum():5d}   {np.median(pay[s]):8.2f}       %{100*np.mean(na[s]==0):5.1f}"
              f"   {np.median(ne[s]):9.0f}   {np.median(na[s]):9.0f}   {np.median(ee['O'][s]):10.3f}   {np.median(ee['S1'][s]):10.3f}")


if __name__ == "__main__":
    main(*sys.argv[1:4])
