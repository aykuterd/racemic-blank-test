"""R3: GetBestRMS'in 20.000 atom eşlemesi sınırına kaç karşılaştırmada çarpılıyor?

Kullanım: python ayna/atom_eslesme_siniri.py <tsv_klasörü> [örnek_sayısı]
Ayna dönüşüm çiftlerinden rastgele (tohum 0) karşılaştırmalar seçer; her biri için
eşleme sayısını sınırın bir fazlasıyla keser ve sınıra ulaşıldı mı sayar.
"""
import pickle
import random
import sys
from pathlib import Path

from rdkit import RDLogger

sys.path.insert(0, str(Path(__file__).resolve().parent))
import geometri as G  # noqa: E402

SINIR = 20000


def main(klasor, n=3000):
    RDLogger.DisableLog("rdApp.*")
    geo = pickle.load(open(klasor / "ts_geometri.pkl", "rb"))
    kar = [(a, b) for _, A, B in G.ayna_ciftleri(klasor, geo) for a in A for b in B
           if a[3] == b[3] and sorted(a[1]) == sorted(b[1])]  # yük ve element aynı
    print(f"karşılaştırma: {len(kar):,}")
    random.Random(0).shuffle(kar)
    sinirda = bos = 0
    for a, b in kar[:n]:
        ma, mb = G.mol_yap(a[1], a[2], a[3]), G.mol_yap(b[1], b[2], b[3])
        k = len(mb.GetSubstructMatches(ma, uniquify=False, useChirality=False, maxMatches=SINIR + 1))
        sinirda += k > SINIR
        bos += k == 0
    n = min(n, len(kar))
    print(f"örnek {n:,}: sınıra ulaşan {sinirda} (%{100*sinirda/n:.1f}); bağ grafiği hiç uymayan {bos} (%{100*bos/n:.1f})")


if __name__ == "__main__":
    main(Path(sys.argv[1]), int(sys.argv[2]) if len(sys.argv) > 2 else 3000)
