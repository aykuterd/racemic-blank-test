"""ReactionAtlas dökümünden reaksiyon düzeyinde ayna denetimi için gereken sütunları ayıklar.

Kullanım: python ayna/ayikla.py <dump.sql veya dump.sql.gz> <çıktı_klasörü>

PostgreSQL'e yüklemeden gzip'i akış olarak okur; her tablo için yalnız SECIM'deki
sütunları <tablo>.tsv olarak yazar (PostgreSQL COPY kaçışları olduğu gibi kalır,
NULL = \\N). Geometri ve Hessian blob'ları atlanır.
"""

import gzip
import sys
from pathlib import Path

SECIM = {
    "compounds": ["id", "smiles", "formula", "charge", "energy_pbe0"],
    "reactions": [
        "id", "discovery_method", "name",
        "barrier_forward", "barrier_backward",
        "barrier_forward_separated", "barrier_backward_separated",
        "barrier_forward_separated_pbe0", "barrier_backward_separated_pbe0",
        "manual_k_fwd", "manual_k_bwd",
    ],
    "reaction_reactants": ["reaction_id", "compound_id"],
    "reaction_products": ["reaction_id", "compound_id"],
}


def ayikla(dokum, cikti):
    cikti.mkdir(parents=True, exist_ok=True)
    tablo = dosya = indeks = None
    sayac = {}
    try:
        ac = gzip.open if dokum.suffix == ".gz" else open
        with ac(dokum, "rt", encoding="utf-8", errors="replace", newline="\n") as f:
            for satir in f:
                if tablo is None:
                    if satir.startswith("COPY public."):
                        ad = satir[12:satir.index(" (")]
                        if ad in SECIM:
                            sutunlar = satir[satir.index("(") + 1:satir.index(")")].split(", ")
                            indeks = [sutunlar.index(s) for s in SECIM[ad]]
                            tablo, sayac[ad] = ad, 0
                            dosya = open(cikti / f"{ad}.tsv", "w", encoding="utf-8")
                            dosya.write("\t".join(SECIM[ad]) + "\n")
                            print(f"{ad} okunuyor...", flush=True)
                elif satir == "\\.\n":
                    dosya.close()
                    print(f"{tablo}: {sayac[tablo]:,} satır", flush=True)
                    tablo = dosya = None
                    if len(sayac) == len(SECIM) and all(
                            (cikti / f"{t}.tsv").exists() for t in SECIM):
                        break  # gereken her şey alındı, dosyanın kalanını okuma
                else:
                    alanlar = satir.rstrip("\n").split("\t")
                    dosya.write("\t".join(alanlar[i] for i in indeks) + "\n")
                    sayac[tablo] += 1
    except EOFError:
        # ponytail: yarım indirilmiş dosyayla deneme için; tam dökümde buraya düşmemeli
        print("UYARI: gzip beklenenden önce bitti (dosya eksik)", flush=True)
        if dosya:
            dosya.close()
    eksik = set(SECIM) - set(sayac)
    if eksik:
        print(f"UYARI: bulunamayan tablolar: {sorted(eksik)}")
    return sayac


if __name__ == "__main__":
    ayikla(Path(sys.argv[1]), Path(sys.argv[2]))
