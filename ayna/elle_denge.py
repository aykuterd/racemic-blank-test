"""Elle verilen dört denge ortak enerjilerle uyuşuyor mu? (makale v2, Bölüm 3.3)

Kullanım: python ayna/elle_denge.py <tsv> <reaction-atlas deposu>
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))


def main(tsv, depo):
    sys.path.insert(0, depo)
    import kinetik as K
    from rdkit import RDLogger
    from v2_analiz import dG_artik
    RDLogger.DisableLog("rdApp.*")
    from packages.kinetics.model import KB_EV
    tsv = Path(tsv)
    en, elle = K.kayitlar(tsv)
    ortak = K.tur_enerjileri(tsv, en)[1]
    kT = KB_EV * K.SICAKLIK
    top = lambda c: sum(n * ortak[s] for s, n in c.items())
    for g, u, kf, kb in elle:
        a, b = math.log(kf / kb), -(top(u) - top(g)) / kT
        print(f"{dict(g)} -> {dict(u)}: ln(kf/kb) {a:.2f}, -dE/kT {b:.2f}, fark {abs(a - b):.1f}")
    kay = [(e["rc"], e["pc"], e["kf"], e["kb"]) for e in K.enerji_simetrize(en, tsv, ekle=True)[0].values()]
    for ad, x in (("elle hariç", kay), ("elle dahil", kay + list(elle))):
        r = dG_artik(x, 1e99)
        print(f"EM, {ad}: n={len(r):,}, >1 kT: {(r > 1).sum()}, en büyük {r.max():.2g} kT")


if __name__ == "__main__":
    main(*sys.argv[1:3])
