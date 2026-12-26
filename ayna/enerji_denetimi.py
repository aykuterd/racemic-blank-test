"""E ve EM durumlarının denetimi (kinetik koşudan önce).

Kullanım: python ayna/enerji_denetimi.py <tsv> <reaction-atlas deposu>

1. Ayna simetrisi: hız tablosu ve rasemik artık (vektor_alani.py).
2. Ayrıntılı denge: ln(kf/kb) = -dG/kT'yi sağlayan enerji kümesi uydurması
   (revizyon_analizleri.C_termo), elle verilen dört denge olmadan ve onlarla.
EM'de ikisi de sağlanmalı; sağlanmazsa betik hata verir.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from revizyon_analizleri import C_termo  # noqa: E402
from vektor_alani import kanal_denetimi, rasemik_artik  # noqa: E402


def main(tsv, depo):
    sys.path.insert(0, depo)
    import kinetik as K
    en_iyi, elle = K.kayitlar(Path(tsv))
    print("elle dengeler:")
    for rc, pc, kf, kb in elle:
        print("  ", dict(rc), "->", dict(pc), kf, kb)
    veri = {"O": en_iyi, "S2": K.simetrize(en_iyi, ekle=True)[0]}
    for ad in ("E", "EM"):
        veri[ad], say = K.enerji_simetrize(en_iyi, Path(tsv), ekle=(ad == "EM"))
        print(ad, dict(say))
    for ad, v in veri.items():
        kanal = kanal_denetimi(K, v, elle)
        _, ras = rasemik_artik(K, K.model_kur(v, elle))
        art = np.median([r for r, _ in ras])
        print(f"{ad}: kayıt, aynası yok, hız uyumsuz, yön ters, bozuk = {kanal}; rasemik artık {art:.1e}")
        C_termo(K, ad + " (elle dengeler hariç)", v, [])
        C_termo(K, ad + " (elle dengeler dahil)", v, elle)
        if ad in ("E", "EM"):
            ortak = [k for k in en_iyi]
            fark = np.abs([np.log(v[k]["kf"] / en_iyi[k]["kf"]) for k in ortak]) / np.log(10)
            print(f"   özgün kayıtlarda |log10 kf değişimi|: medyan {np.median(fark):.2f}, "
                  f"P90 {np.percentile(fark, 90):.2f}, >1: %{100 * np.mean(fark > 1):.1f}")
        if ad == "EM":
            assert kanal[1] == kanal[2] == kanal[4] == 0 and art < 1e-12
            # yuvarlama dışında tam ayrıntılı denge: enerjilerden doğrudan
            _, ortak_e = K.tur_enerjileri(Path(tsv), en_iyi)
            kT = 8.617333262e-5 * K.SICAKLIK
            r = max(abs(np.log(e["kf"] / e["kb"]) + (sum(n * ortak_e[s] for s, n in e["pc"].items())
                    - sum(n * ortak_e[s] for s, n in e["rc"].items())) / kT) for e in v.values())
            print(f"   EM: ln(kf/kb) + dE/kT en büyük sapma {r:.1e}")
            assert r < 1e-5


if __name__ == "__main__":
    main(*sys.argv[1:3])
