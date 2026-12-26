"""İki kinetik durum arasında rasemat toplamları ([R]+[S]) ve akiral türler ne kadar değişiyor?

Kullanım: python ayna/rasemat_toplami.py <tsv> <reaction-atlas deposu> <kinetik_cikti>
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))


def main(tsv, depo, cikti):
    sys.path.insert(0, depo)
    import kinetik as K
    en, elle = K.kayitlar(Path(tsv))
    kucuk = K.model_kur(en, elle).smiles_list
    tam = K.model_kur(K.simetrize(en, ekle=True)[0], elle).smiles_list
    dosya = {"O": ("kinetik_O", kucuk), "S1": ("kinetik_S1", kucuk), "E": ("E/kinetik_E", kucuk),
             "M": ("M/kinetik_M", tam), "S2": ("kinetik_S2", tam), "EM": ("EM/kinetik_EM", tam)}
    C = {a: dict(zip(sl, np.maximum(np.load(Path(cikti) / f"{f}.npz")["y"][-1], 0)))
         for a, (f, sl) in dosya.items()}
    kset = set(kucuk)
    cift = [(s, K.ayna_smi(s)) for s in kucuk if s < K.ayna_smi(s) and K.ayna_smi(s) in kset]
    akiral = [s for s in kucuk if K.ayna_smi(s) == s]
    for x, z in (("O", "S1"), ("O", "E"), ("S2", "EM"), ("O", "S2"), ("O", "EM"), ("M", "EM")):
        a = np.array([C[x][p] + C[x][q] for p, q in cift]); b = np.array([C[z][p] + C[z][q] for p, q in cift])
        ok = (a > 1e-12) & (b > 1e-12); L = np.abs(np.log10(b[ok] / a[ok]))
        c = np.array([C[x][s] for s in akiral]); d = np.array([C[z][s] for s in akiral])
        ok2 = (c > 1e-12) & (d > 1e-12); L2 = np.abs(np.log10(d[ok2] / c[ok2]))
        print(f"{x}->{z}: rasemat n={ok.sum()} >2 kat %{100*np.mean(L > np.log10(2)):.1f} >10 kat %{100*np.mean(L > 1):.1f} "
              f"| akiral n={ok2.sum()} >2 kat %{100*np.mean(L2 > np.log10(2)):.1f}")
    seker = {"gliseraldehit": "C([C@H](C=O)O)O", "eritroz": "C([C@H]([C@H](C=O)O)O)O",
             "treoz": "C([C@H]([C@@H](C=O)O)O)O", "eritruloz": "C([C@H](C(=O)CO)O)O",
             "glikolaldehit": "C(C=O)O", "dihidroksiaseton": "C(C(=O)CO)O"}
    for ad, s in seker.items():
        k = K.Chem.MolToSmiles(K.Chem.MolFromSmiles(s)); z = K.ayna_smi(k)
        print(f"{ad:17s}", "  ".join(
            f"{a}:{C[a][k] + (C[a][z] if z != k else 0):.2e}"
            + (f"/ee {abs(C[a][k] - C[a][z]) / (C[a][k] + C[a][z]):.3f}" if z != k else "") for a in C))


if __name__ == "__main__":
    main(*sys.argv[1:4])
