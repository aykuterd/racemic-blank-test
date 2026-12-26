"""EM ile elle verilen dört denge olmadan çalıştırılan EM'nin karşılaştırması (500 K, 1e8 s).

Kullanım: python ayna/ellesiz_karsilastir.py <tsv> <reaction-atlas deposu> <kinetik_cikti>
Koşu: KINETIK_ELLESIZ=1 KINETIK_CIKTI=<out>/EM_ellesiz python ayna/kinetik.py <tsv> <ra> EM
"""
import csv
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
SEKER = {"gliseraldehit": "O=C[C@H](O)CO", "eritroz": "O=C[C@H](O)[C@H](O)CO", "treoz": "O=C[C@@H](O)[C@H](O)CO",
         "eritruloz": "O=C(CO)[C@H](O)CO", "glikolaldehit": "O=CCO", "dihidroksiaseton": "O=C(CO)CO"}


def main(tsv, depo, cikti):
    sys.path.insert(0, depo)
    import kinetik as K
    from rdkit import Chem, RDLogger
    from v2_analiz import dG_artik
    RDLogger.DisableLog("rdApp.*")
    cikti, tsv = Path(cikti), Path(tsv)
    en, elle = K.kayitlar(tsv)
    em = K.enerji_simetrize(en, tsv, ekle=True)[0]
    ham = set(K.model_kur(en, elle).smiles_list)
    y, tur = {}, {}
    for ad, e, f in (("EM", elle, "EM"), ("ellesiz", [], "EM_ellesiz")):
        d = np.load(cikti / f / "kinetik_EM.npz")
        tur[ad] = K.model_kur(em, e).smiles_list
        assert np.isclose(d["t"][-1], 1e8) and d["y"].shape[1] == len(tur[ad])
        y[ad] = dict(zip(tur[ad], np.maximum(d["y"][-1], 0)))
        r = list(csv.DictReader(open(cikti / f / "kinetik_ee.csv")))
        print(f"{ad}: tür {len(tur[ad]):,}, 1e8 s çift {r[-1]['cift']}, >%10 en çok {max(float(x['oran_gt_10yuzde']) for x in r)}, "
              f"tek çift en büyük (her an) {max(float(x['ee_max']) for x in r):.2g}, ağırlıklı en büyük {max(float(x['ee_agirlikli']) for x in r):.2g}")
    r = dG_artik([(e["rc"], e["pc"], e["kf"], e["kb"]) for e in em.values()], 1e99)
    print(f"ellesiz ayrıntılı denge (sınırdakiler dahil): n={len(r):,}, >1 kT {(r > 1).sum()}, en büyük {r.max():.2g} kT")
    ortak = set(tur["ellesiz"])
    print("ortak olmayan türler:", set(tur["EM"]) - ortak)
    ayna = {s: K.ayna_smi(s) for s in ortak}
    cift = [(s, a) for s, a in ayna.items() if s < a and a in ortak]
    aki = [(s,) for s, a in ayna.items() if s == a]
    for ad, g in (("çift, O'da olan", [c for c in cift if c[0] in ham and c[1] in ham]), ("çift, hepsi", cift), ("akiral", aki)):
        a, b = (np.array([sum(y[k][s] for s in c) for c in g]) for k in ("EM", "ellesiz"))
        ok = np.maximum(a, b) > 1e-12
        o = np.abs(np.log10(np.maximum(b[ok], 1e-300) / np.maximum(a[ok], 1e-300)))
        print(f"{ad}: n={ok.sum():,}, >2 kat %{100*np.mean(o > np.log10(2)):.1f}, >10 kat %{100*np.mean(o > 1):.1f}, medyan oran {10**np.median(o):.3f}")
    for ad, s in SEKER.items():
        s = Chem.CanonSmiles(s)
        g = {s, K.ayna_smi(s)}
        print(f"{ad}: EM {sum(y['EM'][x] for x in g):.2e}, ellesiz {sum(y['ellesiz'][x] for x in g):.2e}")
    for s in ("O", "[HH]", "[OH-]", "O=C=O", "O=C([O-])O"):
        print(f"{s}: EM {y['EM'][s]:.2e}, ellesiz {y['ellesiz'][s]:.2e}")


if __name__ == "__main__":
    main(*sys.argv[1:4])
