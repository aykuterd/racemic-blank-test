"""Hakem denetiminden sonra eklenen durumların kinetik koşudan önceki denetimi (500 K).

Kullanım: python ayna/durum_denetimi.py <tsv> <reaction-atlas deposu> [durum ...]
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))


def main(tsv, depo, *sec):
    sys.path.insert(0, depo)
    import kinetik as K
    from revizyon_analizleri import C_termo
    from vektor_alani import kanal_denetimi, rasemik_artik
    tsv = Path(tsv)
    en, elle = K.kayitlar(tsv)
    kor = {k: e for k, e in en.items() if not K.korunumsuz(e)}
    hh = sum("[HH]" in e["rc"] or "[HH]" in e["pc"] for e in en.values())
    print(f"seçilen {len(en):,}; korunum dışı ya da [HH] içeren {len(en) - len(kor)} ([HH] içeren {hh})")
    em = K.durum_kur("EM", en, tsv)[0]
    ikili = lambda v: {k: (e["kf"], e["kb"]) for k, e in v.items()}
    hepsi = ("EMyol", "EMkirp", "EMsil01", "EMsil10", "EMgur", "korunum_O", "korunum_M", "korunum_EM")
    for ad in sec or hepsi:
        v = K.durum_kur(ad.split("_")[-1], kor if "_" in ad else en, tsv)[0]
        kanal = kanal_denetimi(K, v, [])
        art = np.median([r for r, _ in rasemik_artik(K, K.model_kur(v, []))[1]])
        print(f"\n{ad}: tepkime {len(v):,}; kayıt, aynası yok, hız uyumsuz, yön ters, bozuk = {kanal}; rasemik artık {art:.2g}", flush=True)
        if ad.startswith("EMsil"):
            assert kanal[1] == len(em) - len(v) and kanal[2] == 0
        if ad in ("EMyol", "EMkirp", "korunum_EM"):
            assert kanal[1] == kanal[2] == kanal[4] == 0 and art < 1e-12
        if ad == "EMyol":  # iki yönün oranı değişmemeli, hız en çok iki kat artmalı
            o = np.array([[a / b for a, b in zip(ikili(v)[k], ikili(em)[k])] for k in em])
            assert np.allclose(o[:, 0], o[:, 1]) and o.min() > 0.999 and o.max() < 2.001
            print(f"  hızı iki katına çıkan {np.sum(o[:, 0] > 1.999):,}, sınır yüzünden daha az artan "
                  f"{np.sum((o[:, 0] > 1.001) & (o[:, 0] < 1.999)):,}", flush=True)
        C_termo(K, ad, v, [])


if __name__ == "__main__":
    main(*sys.argv[1:])
