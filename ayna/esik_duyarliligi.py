"""Derişim eşiği ve çift kümesi duyarlılığı (Stanford 2. tur); yeni kinetik koşu yok.

Kullanım: python ayna/esik_duyarliligi.py <tsv> <reaction-atlas deposu> <kinetik_cikti>

t = 1e8 s, ortak tür listesi. Eşik: bir çift [R]+[S] > eşik ise ölçülür. İki küme: dört senaryonun
dördünde de eşiği geçen çiftler; bunlardan iki enantiyomeri de özgün ağda olanlar.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from rdkit import RDLogger  # noqa: E402

RDLogger.DisableLog("rdApp.*")


def main(tsv, depo, cikti):
    sys.path.insert(0, depo)
    from loguru import logger
    logger.remove()
    import kinetik as K
    en_iyi, elle = K.kayitlar(Path(tsv))
    ham = K.model_kur(en_iyi, elle).smiles_list
    tam = K.model_kur(K.simetrize(en_iyi, ekle=True)[0], elle).smiles_list
    idx = {s: i for i, s in enumerate(tam)}
    cift = sorted({tuple(sorted((s, K.ayna_smi(s)))) for s in idx
                   if K.ayna_smi(s) != s and K.ayna_smi(s) in idx})
    p = np.array([idx[a] for a, _ in cift]); q = np.array([idx[b] for _, b in cift])
    var = set(ham)
    ozgun = np.array([a in var and b in var for a, b in cift])
    son = {}
    for ad, f in (("O", "kinetik_O.npz"), ("S1", "kinetik_S1.npz"), ("M", "M/kinetik_M.npz"),
                  ("S2", "kinetik_S2.npz")):
        d = np.load(Path(cikti) / f)
        assert d["t"][-1] >= 1e8 * 0.999, ad
        y = np.full(len(tam), 1e-3)
        y[[idx[s] for s in (tam if ad in ("M", "S2") else ham)]] = np.maximum(d["y"][-1], 0)
        son[ad] = y
    print("eşik_M;küme;çift;" + ";".join(f"{a} >%10" for a in son) + ";O>S1>M")
    for esik in (1e-15, 1e-12, 1e-9, 1e-6, 1e-4):
        ok = np.logical_and.reduce([y[p] + y[q] > esik for y in son.values()])
        for ad_, m in (("ortak", ok), ("özgün", ok & ozgun)):
            oran = [100 * np.mean(np.abs(y[p][m] - y[q][m]) / (y[p][m] + y[q][m]) > .1) for y in son.values()]
            print(f"{esik:.0e};{ad_};{m.sum()};" + ";".join(f"{o:.1f}" for o in oran)
                  + f";{oran[0] > oran[1] > oran[2]}")


if __name__ == "__main__":
    main(*sys.argv[1:4])
