"""Hakem raporu için ek analizler (Makale A).

Kullanım: python ayna/hakem_analizleri.py <tsv> <reaction-atlas deposu> <kinetik_cikti>

1. Modeldeki tepkimelerin kaçı PBE0, kaçı ML enerji engeli kullanıyor.
2. Bileşik enerji farklarından beklenen denge ee'si, ee = tanh(ΔE / 2kT), ve O'daki ee ile ilişkisi.
3. O'da |ee| = 1/3 olan çiftler: derişimler ve onlara dokunan tepkimeler.
4. Bariyer karşılaştırmasındaki çift sayıları (ML / PBE0) neden ~2.100.
"""
import csv
import math
import sys
from collections import Counter
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from rdkit import RDLogger  # noqa: E402

RDLogger.DisableLog("rdApp.*")
SONUC = Path(__file__).parent / "sonuclar"
KT = 0.0019872 * 500.0  # kcal/mol, 500 K


def main(tsv, depo, cikti):
    sys.path.insert(0, depo)
    import kinetik as K
    en_iyi, elle = K.kayitlar(Path(tsv))

    # 1. enerji engeli kaynağı
    n_pbe0 = sum(e["pbe0"] for e in en_iyi.values())
    print(f"[1] model tepkimesi {len(en_iyi):,}: PBE0 {n_pbe0:,} (%{100*n_pbe0/len(en_iyi):.1f}), "
          f"ML {len(en_iyi)-n_pbe0:,} (%{100*(len(en_iyi)-n_pbe0)/len(en_iyi):.1f}); elle denge {len(elle)}")

    # 2. denge ee'si
    de = {}
    with open(SONUC / "es_enerji_farki.csv") as f:
        for r in csv.DictReader(f):
            de[tuple(sorted((r["smiles_1"], r["smiles_2"])))] = float(r["mutlak_fark_kcal_mol"])
    eq = np.tanh(np.array(list(de.values())) / (2 * KT))
    print(f"[2] {len(eq):,} çiftte denge |ee| = tanh(ΔE/2kT): medyan {np.median(eq):.3f}, "
          f"P90 {np.percentile(eq, 90):.3f}, >%10: %{100*np.mean(eq > 0.1):.1f}")
    cift = {}
    with open(SONUC / "cift_ee.csv") as f:
        for r in csv.DictReader(f):
            cift[tuple(sorted((r["smiles_1"], r["smiles_2"])))] = r
    ort = [(math.tanh(de[k] / (2 * KT)), abs(float(cift[k]["ee_O"]))) for k in de if k in cift]
    if ort:
        a = np.array(ort)
        from scipy.stats import spearmanr
        rho = spearmanr(a[:, 0], a[:, 1]).statistic
        print(f"    O'da da ölçülen {len(a):,} çift: medyan denge |ee| {np.median(a[:, 0]):.3f}, "
              f"medyan |ee_O| {np.median(a[:, 1]):.3f}, Spearman {rho:.2f}, "
              f"|ee_O| > denge |ee|: %{100*np.mean(a[:, 1] > a[:, 0]):.1f}")

    # 3. |ee| = 1/3 çiftleri
    m = K.model_kur(en_iyi, elle)
    idx = {s: i for i, s in enumerate(m.smiles_list)}
    d = np.load(Path(cikti) / "kinetik_O.npz")
    y = d["y"][-1]
    tepk = {s: [] for s in idx}
    for e in en_iyi.values():
        for s in set(e["rc"]) | set(e["pc"]):
            tepk[s].append(e)
    ucte = []
    for k, r in cift.items():
        if r["ee_O"] and abs(abs(float(r["ee_O"])) - 1 / 3) < 1e-3:
            a_, b_ = k
            ucte.append((a_, b_, y[idx[a_]], y[idx[b_]]))
    print(f"[3] |ee_O| = 1/3 (±0,001) çift: {len(ucte)}")
    oran = Counter()
    for a_, b_, ca, cb in ucte:
        yuksek, dusuk = (ca, cb) if ca > cb else (cb, ca)
        oran[(round(yuksek * 1e3, 3), round(dusuk * 1e3, 3))] += 1
    print("    (büyük, küçük) derişim mM, en sık:", oran.most_common(6))
    # dokunan tepkimelerin yapısı: küçük derişimli taraf hangi tepkimelerde, yön ve hız
    desen = Counter()
    for a_, b_, ca, cb in ucte[:400]:
        for s, c in ((a_, ca), (b_, cb)):
            imza = []
            for e in tepk[s]:
                rol = "g" if s in e["rc"] else "u"
                diger = e["pc"] if rol == "g" else e["rc"]
                imza.append((rol, len(e["rc"]), len(e["pc"]), K.ayna_smi(s) in diger))
            desen[(round(c * 1e3, 2), len(tepk[s]), tuple(sorted(imza)))] += 1
    print("    en sık tür imzası (derişim mM, tepkime sayısı, (rol, giren sayısı, ürün sayısı, aynası karşı tarafta mı)):")
    for k_, n in desen.most_common(8):
        print(f"      {n:4d}  {k_}")

    # 4. bariyer karşılaştırma çift sayıları
    with open(SONUC / "bariyer_farki.csv") as f:
        say = Counter(r["tur"] for r in csv.DictReader(f))
    print(f"[4] bariyer_farki.csv giren-ürün kümesi çiftleri: {dict(say)}")


if __name__ == "__main__":
    main(*sys.argv[1:4])
