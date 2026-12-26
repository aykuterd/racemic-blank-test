"""Bütün koşularda, iki enantiyomeri de O modelinde olan çiftlerle |ee| > %10 oranı (kinetik koşu yapmaz).

Kullanım: python ayna/yerli_ciftler.py <tsv> <reaction-atlas deposu> <kinetik_cikti>

Her ayarda, o ayarda koşulan durumların hepsinde eşiği ([R]+[S] > 1e-12 M) geçen çiftler sayılır.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
SIRA = ("O", "S1", "E", "M", "S2", "EM")


def main(tsv, depo, cikti):
    sys.path.insert(0, depo)
    import kinetik as K
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.*")
    cikti = Path(cikti)
    en, elle = K.kayitlar(Path(tsv))
    ham = K.model_kur(en, elle).smiles_list
    tam = K.model_kur(K.simetrize(en, ekle=True)[0], elle).smiles_list
    sira = {"ham": {s: i for i, s in enumerate(ham)}, "tam": {s: i for i, s in enumerate(tam)}}
    cift = [(s, K.ayna_smi(s)) for s in ham]
    cift = [(s, a) for s, a in cift if s < a and a in sira["ham"]]
    yer = {k: np.array([[d[a], d[b]] for a, b in cift]) for k, d in sira.items()}
    print(f"O modelinde tür {len(ham):,}, iki enantiyomeri de olan çift {len(cift):,}")

    ana = {ad: next(f for f in (cikti / f"kinetik_{ad}.npz", cikti / ad / f"kinetik_{ad}.npz") if f.exists()) for ad in SIRA}
    ayar = {"ana": ana}
    for ad in ("T400", "T600", "siki_tol", "yuk_1e-4", "rastgele", "ortalama", "K_siz", "tohum_taban"):
        ayar[ad] = {f.parent.name: f for f in sorted((cikti / "duyarlilik" / ad).glob("*/kinetik_*.npz"))
                    if f.parent.name != "S2_kisa"}

    def oku(ad, f):
        d = np.load(f)
        k = "tam" if ad.startswith(("S2", "M", "EM")) else "ham"
        assert d["y"].shape[1] == len(sira[k]), f
        y = np.maximum(d["y"], 0)
        return d["t"], y[:, yer[k][:, 0]], y[:, yer[k][:, 1]]

    print("\nayar;t_s;çift;" + ";".join(SIRA) + "  (>%10 oranı; ortalama: S1ort, S2ort; K_siz: S1nk)")
    for a, ds in ayar.items():
        Y = {ad: oku(ad, f) for ad, f in ds.items()}
        adlar = [x for x in SIRA if x in Y] or list(Y)
        t = min((Y[x][0] for x in adlar), key=lambda v: v[-1])
        anlar = t[t > 0] if a == "ana" else t[-1:]
        for an in anlar:
            j = {x: int(np.flatnonzero(np.isclose(Y[x][0], an))[0]) for x in adlar}
            ok = np.all([Y[x][1][j[x]] + Y[x][2][j[x]] > 1e-12 for x in adlar], axis=0)
            g = {x: 100 * np.mean((np.abs(Y[x][1][j[x]] - Y[x][2][j[x]]) / np.maximum(Y[x][1][j[x]] + Y[x][2][j[x]], 1e-300))[ok] > .1) for x in adlar}
            print(f"{a};{an:.0e};{ok.sum()};" + ";".join(f"{x} {v:.1f}" for x, v in g.items()))

    print("\nderişim eşiği (500 K, 1e8 s);çift;" + ";".join(SIRA))
    son = {x: tuple(v[-1] for v in oku(x, f)[1:]) for x, f in ana.items()}
    for e in (1e-15, 1e-12, 1e-9, 1e-6, 1e-4):
        ok = np.all([a + b > e for a, b in son.values()], axis=0)
        print(f"{e:.0e};{ok.sum()};" + ";".join(f"{100*np.mean(np.abs(a-b)[ok]/(a+b)[ok] > .1):.1f}" for a, b in son.values()))
    ok = np.all([a + b > 1e-12 for a, b in son.values()], axis=0)
    print("\nağırlıklı |ee| (ortak): " + "  ".join(f"{x} {np.abs(a-b)[ok].sum()/(a+b)[ok].sum():.3g}" for x, (a, b) in son.items()))


if __name__ == "__main__":
    main(*sys.argv[1:4])
