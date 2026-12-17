"""Panel revizyonu için hızlı analizler (yeni kinetik koşu gerektirmez).

Kullanım: python ayna/revizyon_analizleri.py <tsv> <reaction-atlas deposu> <kinetik_cikti>

A (R2)  TS eşleme: RMSD dağılımı ve eşik duyarlılığı
B (R4)  kiralite algısı: SMILES tersine çevirme ile InChI karşılaştırması, atanmamış merkezler
C (R5)  termodinamik tutarlılık: ln(kf/kb) = -ΔG/kT'yi sağlayan tür serbest enerjileri var mı
D (R13) denge |ee| ile gözlenen |ee| korelasyonu: bootstrap aralığı, zamana göre
E (R14) S1 ve M etkilerinin çift düzeyinde örtüşmesi
F (R15) adı bilinen C3/C4 şekerleri: senaryolara göre |ee|
"""
import csv
import math
import sys
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import lsqr
from scipy.stats import spearmanr

sys.path.insert(0, str(Path(__file__).parent))
from rdkit import Chem, RDLogger  # noqa: E402

RDLogger.DisableLog("rdApp.*")
SONUC = Path(__file__).parent / "sonuclar"
KT_KCAL = 0.0019872 * 500.0
KT_EV = 8.617333e-5 * 500.0
rng = np.random.default_rng(0)


def oku(f):
    with open(SONUC / f) as h:
        return list(csv.DictReader(h))


def A_rmsd():
    r = oku("ts_eslesme.csv")
    x = np.array([float(t["rmsd_A"]) if t["rmsd_A"] else np.inf for t in r])
    print(f"[A] TS {len(x):,}; graf eşleşmesi yok %{100*np.mean(np.isinf(x)):.1f}")
    print("    eşik (Å):  " + "  ".join(f"{c:>5}" for c in (0.01, 0.05, 0.1, 0.2, 0.3, 0.5, 1.0)))
    print("    eşleşen %: " + "  ".join(f"{100*np.mean(x <= c):5.1f}" for c in (0.01, 0.05, 0.1, 0.2, 0.3, 0.5, 1.0)))
    k = np.histogram(np.log10(x[np.isfinite(x) & (x > 0)]), bins=np.arange(-4, 1.01, 0.5))[0]
    print("    log10 RMSD kutuları [-4..1, 0.5]: " + " ".join(map(str, k)))


def B_kiralite(tsv):
    from ayna_denetimi import aynala, kanonik
    say = {"ikisi_kiral": 0, "ikisi_akiral": 0, "smiles_kiral_inchi_akiral": 0,
           "smiles_akiral_inchi_kiral": 0, "inchi_yok": 0}
    atanmamis = 0
    with open(Path(tsv) / "compounds.tsv") as h:
        for b in csv.DictReader(h, delimiter="\t"):
            m = Chem.MolFromSmiles(b["smiles"])
            if m is None:
                continue
            am = aynala(m)
            k_smi = kanonik(am) != kanonik(m)
            try:
                i1, i2 = Chem.MolToInchi(m), Chem.MolToInchi(am)
            except Exception:
                say["inchi_yok"] += 1
                continue
            if not i1 or not i2:
                say["inchi_yok"] += 1
                continue
            k_in = i1 != i2
            say[{(True, True): "ikisi_kiral", (False, False): "ikisi_akiral",
                 (True, False): "smiles_kiral_inchi_akiral",
                 (False, True): "smiles_akiral_inchi_kiral"}[(k_smi, k_in)]] += 1
            merk = Chem.FindMolChiralCenters(m, includeUnassigned=True, useLegacyImplementation=False)
            atanmamis += any(c == "?" for _, c in merk)
    print(f"[B] kiralite SMILES/InChI: {say}; atanmamış stereomerkezli bileşik {atanmamis:,}")


def C_termo(K, ad, veri, elle):
    kay = [(e["rc"], e["pc"], e["kf"], e["kb"]) for e in veri.values()] + list(elle)
    turler = sorted({s for rc, pc, _, _ in kay for s in list(rc) + list(pc)})
    idx = {s: i for i, s in enumerate(turler)}
    sat, sut, deg, b, tavan = [], [], [], [], 0
    for j, (rc, pc, kf, kb) in enumerate(kay):
        if max(kf, kb) >= 1e10 * (1 - 1e-9):
            tavan += 1          # difüzyon tavanı ln K'yı bozar; ayrı sayılır
        for s, n in rc.items():
            sat.append(len(b)); sut.append(idx[s]); deg.append(-n)
        for s, n in pc.items():
            sat.append(len(b)); sut.append(idx[s]); deg.append(n)
        b.append(-math.log(kf / kb))   # ΔG/kT = -ln K
    A = sparse.csr_matrix((deg, (sat, sut)), shape=(len(b), len(turler)))
    b = np.array(b)
    g = lsqr(A, b, atol=1e-14, btol=1e-14, iter_lim=20000)[0]
    r = np.abs(A @ g - b)
    print(f"[C] {ad}: tepkime {len(b):,}, tavana değen {tavan:,}; döngü artığı (kT): medyan {np.median(r):.2e}, "
          f"P99 {np.percentile(r, 99):.2e}, en büyük {r.max():.2e}, >0,01 kT: {np.sum(r > 0.01):,}")
    return idx, g


def main(tsv, depo, cikti):
    sys.path.insert(0, depo)
    import kinetik as K
    A_rmsd()
    B_kiralite(tsv)
    en_iyi, elle = K.kayitlar(Path(tsv))
    senaryo = {"O": en_iyi,
               "S1": K.simetrize(en_iyi, ekle=False)[0],
               "M": K.simetrize(en_iyi, ekle=True, enerji=False)[0],
               "S2": K.simetrize(en_iyi, ekle=True)[0]}
    for ad, v in senaryo.items():
        C_termo(K, ad, v, elle)

    # ortak tür listesi ve yörüngeler
    tam = K.model_kur(senaryo["S2"], elle).smiles_list
    idx = {s: i for i, s in enumerate(tam)}
    smi = {"O": K.model_kur(en_iyi, elle).smiles_list}
    smi["S1"] = smi["O"]; smi["M"] = smi["S2"] = tam
    yol = {"O": "kinetik_O.npz", "S1": "kinetik_S1.npz", "M": "M/kinetik_M.npz", "S2": "kinetik_S2.npz"}
    Y = {}
    for ad, f in yol.items():
        d = np.load(Path(cikti) / f)
        y = np.full((len(d["t"]), len(tam)), 1e-3)
        y[:, np.array([idx[s] for s in smi[ad]])] = np.maximum(d["y"], 0)
        Y[ad] = (d["t"], y)

    # D: denge |ee| ile gözlenen |ee|
    de = {tuple(sorted((r["smiles_1"], r["smiles_2"]))): float(r["mutlak_fark_kcal_mol"])
          for r in oku("es_enerji_farki.csv")}
    ciftO = [(a, b) for a, b in de if a in set(smi["O"]) and b in set(smi["O"])]
    eq = np.array([math.tanh(de[c] / (2 * KT_KCAL)) for c in ciftO])
    p = np.array([idx[a] for a, _ in ciftO]); q = np.array([idx[b] for _, b in ciftO])
    t, y = Y["O"]
    print("[D] O: zaman, ölçülen çift, Spearman(denge |ee|, |ee_O|) ve %95 bootstrap aralığı")
    for j in range(1, len(t), 3):
        a, b = y[j, p], y[j, q]; ok = (a + b) > 1e-12
        ee = np.abs(a - b)[ok] / (a + b)[ok]; e = eq[ok]
        rho = spearmanr(e, ee).statistic
        bs = [spearmanr(e[i], ee[i]).statistic for i in (rng.integers(0, len(e), len(e)) for _ in range(300))]
        print(f"    t={t[j]:.0e}  n={ok.sum():,}  rho={rho:.3f}  [{np.percentile(bs, 2.5):.3f}, {np.percentile(bs, 97.5):.3f}]")

    # E: S1 ve M etkilerinin örtüşmesi (O, S1, M'de ölçülen çiftler)
    c = [r for r in oku("cift_ee.csv") if r["ee_O"] not in ("", "nan") and r["ee_S1"] not in ("", "nan")
         and r["ee_M"] not in ("", "nan")]
    o = np.array([abs(float(r["ee_O"])) for r in c])
    s1 = np.array([abs(float(r["ee_S1"])) for r in c]); m = np.array([abs(float(r["ee_M"])) for r in c])
    d1, dm = o - s1, o - m
    a1, am = d1 > 0.01, dm > 0.01
    print(f"[E] {len(c):,} çift; S1 düşürür & M düşürür {np.sum(a1 & am):,}, yalnız S1 {np.sum(a1 & ~am):,}, "
          f"yalnız M {np.sum(~a1 & am):,}, hiçbiri {np.sum(~a1 & ~am):,}")
    rho = spearmanr(d1, dm).statistic
    bs = [spearmanr(d1[i], dm[i]).statistic for i in (rng.integers(0, len(c), len(c)) for _ in range(300))]
    print(f"    düşüş miktarları Spearman {rho:.3f} [{np.percentile(bs, 2.5):.3f}, {np.percentile(bs, 97.5):.3f}]")

    # F: adı bilinen şekerler (enantiyomer çifti olarak; D/L etiketi verilmez)
    adlar = {"glyceraldehyde": "C([C@H](C=O)O)O", "erythrose": "C([C@H]([C@H](C=O)O)O)O",
             "threose": "C([C@H]([C@@H](C=O)O)O)O", "erythrulose": "C([C@H](C(=O)CO)O)O"}
    print("[F] tür          O'da iki eş  |ee| 1µs O / 1e8 s O, S1, M, S2   (ölçülemez = '-')")
    for ad_, s in adlar.items():
        k = Chem.MolToSmiles(Chem.MolFromSmiles(s))
        ka = K.ayna_smi(k)
        if k not in idx or ka not in idx:
            print(f"    {ad_:14s} ağda yok ({k} {k in idx}, ayna {ka in idx})")
            continue
        var = k in set(smi["O"]) and ka in set(smi["O"])
        hucre = []
        for sc, jj in (("O", 1), ("O", -1), ("S1", -1), ("M", -1), ("S2", -1)):
            tt, yy = Y[sc]; a, b = yy[jj, idx[k]], yy[jj, idx[ka]]
            hucre.append("-" if a + b <= 1e-12 else f"{abs(a - b) / (a + b):.3f}")
        print(f"    {ad_:14s} {'evet' if var else 'hayır':10s} " + "  ".join(hucre))


if __name__ == "__main__":
    main(*sys.argv[1:4])
