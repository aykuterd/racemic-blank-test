"""Hakem denetiminden sonra eklenen koşuların ana koşularla karşılaştırması (500 K, 1e8 s).

Kullanım: python ayna/hakem_karsilastir.py <tsv> <reaction-atlas deposu> <kinetik_cikti>
Koşular: ayna/hakem_hesaplari.sh. Henüz bitmemiş koşu atlanır.

"Ağdaki çift": iki enantiyomeri de O modelinde olan çift. Bir enantiyomeri O'da bulunmayan
çiftlerde eksik enantiyomer O, S1 ve E'de 1 mM'de sabit kalır; bu yüzden ayrı tutulur.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
SINIR = (0.01, 0.05, 0.10, 0.20, 0.50)
ESIK = 1e-12


def yukle(tsv, depo, cikti):
    """Biten koşular: ad -> {tür: 1e8 s derişimi}, ayrıca koşu tanımları."""
    sys.path.insert(0, depo)
    import kinetik as K
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.*")
    tsv, cikti = Path(tsv), Path(cikti)
    en, elle = K.kayitlar(tsv)
    kor = {k: e for k, e in en.items() if not K.korunumsuz(e)}
    # ad: (dosya, durum, seçilmiş tepkimeler, elle dengeler)
    kosu = {"O": ("kinetik_O", "O", en, elle), "S1": ("kinetik_S1", "S1", en, elle), "E": ("E/kinetik_E", "E", en, elle),
            "M": ("M/kinetik_M", "M", en, elle), "S2": ("kinetik_S2", "S2", en, elle), "EM": ("EM/kinetik_EM", "EM", en, elle),
            "EMx": ("EM_ellesiz/kinetik_EM", "EM", en, [])}
    for a, d, e, m in (("EMkirp", "EMkirp", en, elle), ("EMyol", "EMyol", en, []), ("korunum_O", "O", kor, []),
                       ("korunum_M", "M", kor, []), ("korunum_EM", "EM", kor, []), ("EMgur", "EMgur", en, []),
                       ("EMsil10", "EMsil10", en, []), ("EMsil01", "EMsil01", en, [])):
        if (cikti / "hakem" / a / "kinetik_ee.csv").exists():
            kosu[a] = (f"hakem/{a}/kinetik_{d}", d, e, m)
    C = {}
    for ad, (f, durum, e, m) in kosu.items():
        d = np.load(cikti / f"{f}.npz")
        sl = K.model_kur(K.durum_kur(durum, e, tsv)[0], m).smiles_list
        assert np.isclose(d["t"][-1], 1e8) and d["y"].shape[1] == len(sl), ad
        C[ad] = dict(zip(sl, np.maximum(d["y"][-1], 0)))
    return C, kosu


def main(tsv, depo, cikti):
    C, kosu = yukle(tsv, depo, cikti)
    import kinetik as K
    tsv, cikti = Path(tsv), Path(cikti)
    ham, tam = set(C["O"]), sorted(C["S2"])
    ayna = {s: K.ayna_smi(s) for s in tam}
    hepsi = [(s, a) for s, a in ayna.items() if s < a]
    yerli = np.array([a in ham and b in ham for a, b in hepsi])
    aki = [s for s, a in ayna.items() if s == a]
    # tepkimesi olmayan tür başlangıç derişiminde (1 mM) kalır
    P = {ad: np.array([[c.get(a, 1e-3), c.get(b, 1e-3)] for a, b in hepsi]) for ad, c in C.items()}
    top = {ad: p.sum(1) for ad, p in P.items()}
    ee = {ad: np.abs(p[:, 0] - p[:, 1]) / np.maximum(top[ad], 1e-300) for ad, p in P.items()}

    def tablo(adlar, baslik):
        ok = np.all([top[a] > ESIK for a in adlar], axis=0)
        for e, m in (("ağdaki çift", yerli & ok), ("bir enantiyomeri ağda olmayan çift", ~yerli & ok)):
            print(f"\n{baslik}; {e}: n={m.sum():,}\n  durum       " + "".join(f">%{100*s:<7.0f}" for s in SINIR) + "medyan  en büyük")
            for a in adlar:
                x = ee[a][m]
                print(f"  {a:11s} " + "".join(f"{100*np.mean(x > s):<8.1f}" for s in SINIR) + f"{np.median(x):<7.3f} {x.max():.2g}")

    tablo(("O", "S1", "E", "M", "S2", "EM"), "Altı durum")
    k = [a for a in ("korunum_O", "korunum_M", "korunum_EM") if a in C]
    if k:
        tablo(tuple(a[8:] for a in k) + tuple(k), "Korunuma uymayan tepkimeler çıkarılınca")
    b = [a for a in ("EMsil01", "EMsil10", "EMgur") if a in C]
    if b:
        tablo(("EMx", *b), "Bilerek bozulan EM")

    print("\nHer kayıtlı anda en büyük |ee| ve ağırlıklı |ee| (eşiği aşan bütün çiftler)")
    for ad in [a for a in ("S2", "EM", "EMx", "EMyol", "EMkirp", "korunum_EM") if a in C]:
        f, durum, e, m = kosu[ad]
        d = np.load(cikti / f"{f}.npz")
        sl = K.model_kur(K.durum_kur(durum, e, tsv)[0], m).smiles_list
        i = {s: j for j, s in enumerate(sl)}
        c = [(i[x], i[z]) for x, z in hepsi if x in i and z in i]
        Y = np.maximum(d["y"], 0)
        R, S = Y[:, [x for x, _ in c]], Y[:, [z for _, z in c]]
        t, f = R + S, np.abs(R - S)
        say = t > ESIK
        print(f"  {ad:11s} tek çift {np.max(np.where(say, f / np.maximum(t, 1e-300), 0)):.2g}  ağırlıklı {max((f * say).sum(1) / (t * say).sum(1)):.2g}")

    print("\nİki koşu arasında derişim farkı (en az birinde eşiği aşanlar)")
    for x, z in (("S2", "EM"), ("S2", "EMkirp"), ("EMkirp", "EM"), ("EM", "EMx"), ("EMx", "EMyol"),
                 ("EMx", "korunum_EM"), ("O", "korunum_O"), ("M", "korunum_M")):
        if x not in C or z not in C:
            continue
        r = []
        for g in ([(top[x][i], top[z][i]) for i in np.flatnonzero(yerli)],
                  [(C[x].get(s, 1e-3), C[z].get(s, 1e-3)) for s in aki]):
            g = np.array(g)
            g = g[g.max(1) > ESIK]
            o = np.abs(np.log10(np.maximum(g[:, 1], 1e-300) / np.maximum(g[:, 0], 1e-300)))
            r.append(f"n={len(g):,} >2 kat %{100*np.mean(o > np.log10(2)):.1f} >10 kat %{100*np.mean(o > 1):.1f}")
        print(f"  {x:7s}-> {z:11s} rasemat toplamı {r[0]} | akiral {r[1]}")
    print("\nŞekerler, [R]+[S] (M) ve |ee|")
    from ellesiz_karsilastir import SEKER
    for ad, s in SEKER.items():
        s = K.Chem.CanonSmiles(s)
        z = K.ayna_smi(s)
        print(f"  {ad:17s}" + "  ".join(f"{a}:{C[a][s] + (C[a][z] if z != s else 0):.2e}"
              + (f"/{abs(C[a][s] - C[a][z]) / (C[a][s] + C[a][z]):.3f}" if z != s else "") for a in C))


if __name__ == "__main__":
    main(*sys.argv[1:4])
