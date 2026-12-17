"""Kinetik vektör alanının ayna simetrisi denetimi (Stanford hakem önerisi).

Kullanım: python ayna/vektor_alani.py <tsv> <reaction-atlas deposu>

İki denetim, her senaryo (O, S1, M, S2) için:
1. Yönlü kanal denetimi: her tepkimenin (giren, ürün, kf, kb) aynası modelde aynı hız
   sabitleriyle var mı? Ayna yönü ters çeviriyorsa (kendi aynası olan ama girenleri ürünlere
   eşlenen tepkime) kf = kb gerekir. Elle verilen dengeler de dahil.
2. Rasemik çokluk üzerinde vektör alanı: rasemik bir c için (çiftlerde c_R = c_S) f_R(c) = f_S(c)
   olmalı. Rastgele rasemik derişimlerde göreli artık ||f_R - f_S|| / ||f_R + f_S||.
Hepsi sağlanırsa f(Pc) = P f(c) ve rasemik başlangıç tam rasemik kalır.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from rdkit import RDLogger  # noqa: E402

RDLogger.DisableLog("rdApp.*")
TOL = 1e-12  # göreli hız sabiti eşitliği


def kanal_denetimi(K, en_iyi, elle):
    kayit = [(e["rc"], e["pc"], e["kf"], e["kb"]) for e in en_iyi.values()] + list(elle)
    anahtar = lambda rc, pc: (tuple(sorted(rc.items())), tuple(sorted(pc.items())))
    tablo = {anahtar(rc, pc): (kf, kb) for rc, pc, kf, kb in kayit}
    yok = uyumsuz = yon_ters = yon_ters_bozuk = 0
    for rc, pc, kf, kb in kayit:
        arc = {K.ayna_smi(s): n for s, n in rc.items()}
        apc = {K.ayna_smi(s): n for s, n in pc.items()}
        a = anahtar(arc, apc)
        if a == anahtar(rc, pc):            # aynası kendisi, aynı yönde: kısıt yok
            continue
        if a == anahtar(pc, rc):            # aynası kendisinin tersi: kf = kb olmalı
            yon_ters += 1
            yon_ters_bozuk += abs(kf - kb) > TOL * max(kf, kb)
            continue
        if a in tablo:
            akf, akb = tablo[a]
        elif anahtar(apc, arc) in tablo:   # ayna kaydı ters yönde saklanmış
            akb, akf = tablo[anahtar(apc, arc)]
        else:
            yok += 1
            continue
        uyumsuz += abs(kf - akf) > TOL * max(kf, akf) or abs(kb - akb) > TOL * max(kb, akb)
    return len(kayit), yok, uyumsuz, yon_ters, yon_ters_bozuk


def rasemik_artik(K, model, n_ornek=5, tohum=0):
    from packages.kinetics.scipy_solver import _prepare_arrays
    a = _prepare_arrays(model)
    ns = a["n_species"]
    idx = {s: i for i, s in enumerate(model.smiles_list)}
    cift = sorted({tuple(sorted((s, K.ayna_smi(s)))) for s in idx
                   if K.ayna_smi(s) != s and K.ayna_smi(s) in idx})
    p = np.array([idx[x] for x, _ in cift]); q = np.array([idx[y] for _, y in cift])
    rng = np.random.default_rng(tohum)
    sonuc = []
    for _ in range(n_ornek):
        y = 10 ** rng.uniform(-6, -2, ns)
        y[q] = y[p]                         # rasemik: c_R = c_S
        f = np.zeros(ns)
        a["compute_rhs"](y, f, a["k_fwd"], a["k_bwd"], a["rs"], a["rsc"], a["rp"], a["ps"],
                         a["psc"], a["pp"], a["S_data"], a["S_indices"], a["S_indptr"],
                         ns, a["n_reactions"])
        fark, top = f[p] - f[q], np.abs(f[p]) + np.abs(f[q])
        sonuc.append((np.linalg.norm(fark) / np.linalg.norm(top),
                      int(np.sum(np.abs(fark) > 1e-9 * np.maximum(top, 1e-300)))))
    return len(cift), sonuc


def main(tsv, depo):
    sys.path.insert(0, depo)
    import kinetik as K
    en_iyi, elle = K.kayitlar(Path(tsv))
    print("senaryo  kayıt   aynası_yok  hız_uyumsuz  yön_ters(kf=kb gerekli)  bozuk | "
          "çift  rasemik göreli artık (5 örnek)  bozuk çift")
    for ad in ("O", "S1", "M", "S2"):
        if ad == "O":
            veri = en_iyi
        else:
            veri, _, _ = K.simetrize(en_iyi, ekle=(ad in ("S2", "M")), enerji=(ad != "M"))
        n, yok, uy, yt, ytb = kanal_denetimi(K, veri, elle)
        model = K.model_kur(veri, elle)
        nc, ras = rasemik_artik(K, model)
        print(f"{ad:7s} {n:7,d} {yok:10,d} {uy:12,d} {yt:14,d} {ytb:14,d} | {nc:5,d}  "
              + " ".join(f"{r:.1e}" for r, _ in ras) + f"  {max(b for _, b in ras):,d}", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:3])
